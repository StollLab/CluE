use crate::clue_println;
use crate::clue_errors::CluEError;
use crate::config::{BondSelection, Config, InferBonds, InferBondsSetting,
  MetalRadii, RadiusTable};
use crate::cluster::adjacency::AdjacencyList;
use crate::elements::Element;
use crate::physical_constants::ANGSTROM;
use crate::space_3d::Vector3D;
use crate::structure::{Structure, reciprocal_vectors};
use crate::structure::atomic_radii::{VdwSource, covalent_radius,
  is_free_cation, van_der_waals_radius};
use crate::structure::bins::{bin_particles, neighbor_bin_particles};

use rayon::prelude::*;
use std::collections::HashMap;

// This module adds bonds from interatomic distances to the bonds of the
// structure file (`structure.infer_bonds`).
// The rule, d < fudge_factor*(r1 + r2) + tolerance, has the form of the
// bond guessing of MDAnalysis (`guess_bonds`: van der Waals radii,
// fudge_factor 0.55) and of the connect-the-dots rule of RDKit and Open
// Babel (covalent radii + 0.45 Å, minimum distance 0.4 Å). As in PyMOL, two
// hydrogens, atoms of different alternate locations, and free cations
// (`atomic_radii::is_free_cation()`) are not bonded.

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `BondReport` counts what `Structure::infer_bonds_with()` did, for the
/// messages of `Structure::infer_bonds()`.
/// `skipped` is `true` if `where = "missing"` and every atom that can get
/// inferred bonds has a bond in the file, so that no pair was tested.
/// `n_file_bonds` counts the bonds of the file; `n_inferred` the bonds
/// added; `n_pruned_hydrogens` the hydrogens that had more than one
/// inferred bond and kept the shortest; `n_hydrogens_without_bonds` the
/// hydrogens without any bond afterwards.
/// `n_overvalent` counts the carbon and nitrogen atoms with more than four
/// bonds, at least one of them inferred: such an atom is not the centre of
/// a methyl or NH3+ rotor (`Structure::find_exchange_groups()`).
/// `overvalent_partners` lists the elements of the atoms inferred to be
/// bonded to them.
/// `free_cations` and `no_radius` count the atoms of each free cation
/// element and of each element without a radius in the table;
/// `alvarez_elements` lists the elements present whose van der Waals
/// radius is from Alvarez 2013; `uses_metal_radii` is `true` if covalent
/// radii are used for Mn, Fe, or Co.
#[derive(Debug,Clone,Default,PartialEq)]
pub struct BondReport{
  pub skipped: bool,
  pub n_file_bonds: usize,
  pub n_inferred: usize,
  pub n_pruned_hydrogens: usize,
  pub n_hydrogens_without_bonds: usize,
  pub n_overvalent: usize,
  pub overvalent_partners: Vec::<Element>,
  pub free_cations: Vec::<(Element,usize)>,
  pub no_radius: Vec::<(Element,usize)>,
  pub alvarez_elements: Vec::<Element>,
  pub uses_metal_radii: bool,
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
// `Geometry` is how distances are measured: plainly, or as minimum-image
// distances in a unit cell with edges `edges` and reciprocal vectors
// `reciprocal`, sorted into `n_bins` bins along each edge.
enum Geometry{
  Open,
  Periodic{
    edges: [Vector3D;3],
    reciprocal: [Vector3D;3],
    n_bins: [i64;3],
  },
}

impl Geometry{
  //----------------------------------------------------------------------------
  // This function returns the vector from `r_i` to the closest image of
  // `r_j`. In a unit cell, the fractional differences are rounded; this
  // gives the closest image of every atom within the bond cutoff, since
  // the cutoff is less than half the width of the cell.
  fn displacement(&self, r_i: &Vector3D, r_j: &Vector3D) -> Vector3D{
    let delta = r_j - r_i;
    match self{
      Geometry::Open => delta,
      Geometry::Periodic{edges, reciprocal, ..} => {
        let mut lattice_vector = Vector3D::zeros();
        for (edge, g) in edges.iter().zip(reciprocal.iter()){
          let n = g.dot(&delta).round();
          if n != 0.0{
            lattice_vector = &lattice_vector + &edge.scale(n);
          }
        }
        &delta - &lattice_vector
      },
    }
  }
  //----------------------------------------------------------------------------
  // This function returns the bin of `r` in a unit cell: the fractional
  // coordinates, wrapped into [0,1), times the numbers of bins.
  fn periodic_bin(r: &Vector3D, reciprocal: &[Vector3D;3], n_bins: &[i64;3])
    -> [i64;3]
  {
    let mut bin = [0;3];
    for k in 0..3{
      let f = reciprocal[k].dot(r);
      let u = f - f.floor();
      bin[k] = ((u*n_bins[k] as f64).floor() as i64).clamp(0, n_bins[k] - 1);
    }
    bin
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

impl Structure{
  //----------------------------------------------------------------------------
  /// This function adds bonds inferred from interatomic distances to
  /// `connections` with the settings of `structure.infer_bonds`
  /// (`InferBondsSetting::resolve()`; nothing with `infer_bonds = false`),
  /// and prints what it did. `filename` names the structure file in the
  /// messages. It changes only `connections`.
  pub(crate) fn infer_bonds(&mut self, config: &Config, filename: &str)
    -> Result<(),CluEError>
  {
    let Some(settings) = InferBondsSetting::resolve(&config.infer_bonds)
    else{
      return Ok(());
    };
    let report = self.infer_bonds_with(&settings, filename)?;
    for message in bond_report_messages(&report, &settings, filename){
      clue_println!("{}", message);
    }
    Ok(())
  }
  //----------------------------------------------------------------------------
  /// This function adds bonds inferred from interatomic distances to
  /// `connections` with `settings` (unset settings take their defaults,
  /// `InferBonds::set_defaults()`), and returns what it did.
  /// Atoms i and j are bonded if
  /// `min_distance <= d_ij < fudge_factor*(r_i + r_j) + tolerance`, where
  /// d_ij is the minimum-image distance if the structure was expanded to
  /// P 1 when it was read (`symmetry_expanded`) and fits its
  /// unit cell (`check_structure_fits_cell()`), and the plain distance
  /// otherwise; neither is an electron, a free cation, or an atom without
  /// a radius; they are not both hydrogen; and if both have an alternate
  /// location, it is the same. With `where = "missing"`, at least one of
  /// them has no bond in the file. Then a hydrogen with more than one
  /// inferred bond keeps only the shortest. With `where = "replace"`, the
  /// bonds of the file are removed first.
  /// For a symmetry-expanded structure, a unit cell narrower than twice the
  /// largest cutoff is an error, because an atom could then be bonded to 
  /// two images of another atom.
  pub fn infer_bonds_with(&mut self, settings: &InferBonds, filename: &str)
    -> Result<BondReport,CluEError>
  {
    let mut settings = settings.clone();
    settings.set_defaults();
    let (Some(selection), Some(radii), Some(fudge_factor), Some(tolerance),
        Some(min_distance)) = (settings.selection, settings.radii,
        settings.fudge_factor, settings.tolerance, settings.min_distance)
    else{
      unreachable!("InferBonds::set_defaults() sets every setting");
    };
    let metal_radii = settings.metal_radii.unwrap_or(MetalRadii::LowSpin);

    let n = self.bath_particles.len();
    if self.connections.len() < n{
      // Particles without a vertex have no bonds.
      let mut connections = AdjacencyList::with_capacity(n);
      for ii in 0..self.connections.len(){
        let Some(neighbors) = self.connections.get_neighbors(ii) else{
          continue;
        };
        connections.activate(ii);
        for &jj in neighbors.iter(){
          connections.connect(ii,jj);
        }
      }
      self.connections = connections;
    }
    let mut report = BondReport::default();

    // Bonds of the file.
    let has_file_bond = (0..n).map(|ii| self.connections.get_neighbors(ii)
        .is_some_and(|neighbors| neighbors.iter().any(|&jj| jj != ii)))
      .collect::<Vec::<bool>>();
    report.n_file_bonds = (0..n).map(|ii| self.connections.get_neighbors(ii)
        .map_or(0, |neighbors| neighbors.iter().filter(|&&jj| jj > ii).count()))
      .sum();

    // Radii of the atoms that can get inferred bonds.
    let mut radius = vec![None; n];
    for (ii, particle) in self.bath_particles.iter().enumerate(){
      let element = particle.element;
      if element == Element::Electron{
        continue;
      }
      let r = match radii{
        RadiusTable::VanDerWaals => van_der_waals_radius(&element)
          .map(|(r, source)| {
            if source == VdwSource::Alvarez2013 && !is_free_cation(&element)
              && !report.alvarez_elements.contains(&element)
            {
              report.alvarez_elements.push(element);
            }
            r
          }),
        RadiusTable::Covalent => covalent_radius(&element, metal_radii),
      };
      let Some(r) = r else{
        count_element(&mut report.no_radius, element);
        continue;
      };
      if is_free_cation(&element){
        count_element(&mut report.free_cations, element);
        continue;
      }
      if radii == RadiusTable::Covalent && matches!(element,
          Element::Manganese | Element::Iron | Element::Cobalt)
      {
        report.uses_metal_radii = true;
      }
      radius[ii] = Some(r);
    }
    let candidates = (0..n).filter(|&ii| radius[ii].is_some())
      .collect::<Vec::<usize>>();

    if selection == BondSelection::Missing
      && candidates.iter().all(|&ii| has_file_bond[ii])
    {
      report.skipped = true;
      report.n_hydrogens_without_bonds = self.count_hydrogens_without_bonds();
      return Ok(report);
    }

    // The largest cutoff, from the largest radius present.
    let r_max = candidates.iter().filter_map(|&ii| radius[ii])
      .fold(0.0, f64::max);
    let max_cutoff = fudge_factor*2.0*r_max + tolerance;

    let mut pairs = Vec::<(usize,usize,f64)>::new();
    if !candidates.is_empty() && max_cutoff > 0.0 && max_cutoff > min_distance{
      let geometry = self.bond_geometry(max_cutoff, filename)?;

      // Bins of edge (or width) at least the cutoff: atoms within the
      // cutoff are in the same or neighboring bins.
      let bins = match &geometry{
        Geometry::Open => bin_particles(&self.bath_particles, &candidates,
            max_cutoff),
        Geometry::Periodic{reciprocal, n_bins, ..} => {
          let mut bins = HashMap::<[i64;3],Vec::<usize>>::new();
          for &ii in candidates.iter(){
            bins.entry(Geometry::periodic_bin(
                  &self.bath_particles[ii].coordinates, reciprocal, n_bins))
              .or_default().push(ii);
          }
          bins
        },
      };

      let particles = &self.bath_particles;
      let connections = &self.connections;
      let neighbors_of = |ii: usize| -> Vec::<usize>{
        let r = &particles[ii].coordinates;
        match &geometry{
          Geometry::Open => neighbor_bin_particles(&bins, r, max_cutoff)
            .collect(),
          Geometry::Periodic{reciprocal, n_bins, ..} => {
            let bin = Geometry::periodic_bin(r, reciprocal, n_bins);
            let mut neighbor_bins = Vec::<[i64;3]>::with_capacity(27);
            for dx in -1..=1{
              for dy in -1..=1{
                for dz in -1..=1{
                  neighbor_bins.push([(bin[0] + dx).rem_euclid(n_bins[0]),
                    (bin[1] + dy).rem_euclid(n_bins[1]),
                    (bin[2] + dz).rem_euclid(n_bins[2])]);
                }
              }
            }
            // With two bins along an edge, -1 and +1 are the same bin.
            neighbor_bins.sort();
            neighbor_bins.dedup();
            neighbor_bins.iter().filter_map(|b| bins.get(b))
              .flat_map(|indices| indices.iter().copied()).collect()
          },
        }
      };

      let pairs_of_atoms = candidates.par_iter().map(|&ii| {
        let p_i = &particles[ii];
        let Some(r_i) = radius[ii] else{ return Vec::new(); };
        let mut found = Vec::<(usize,usize,f64)>::new();
        for jj in neighbors_of(ii){
          if jj <= ii{ continue; }
          let p_j = &particles[jj];
          let Some(r_j) = radius[jj] else{ continue; };
          if p_i.element == Element::Hydrogen
            && p_j.element == Element::Hydrogen
          {
            continue;
          }
          if let (Some(a_i), Some(a_j)) = (&p_i.alt_loc, &p_j.alt_loc){
            if a_i != a_j{ continue; }
          }
          match selection{
            BondSelection::Missing => {
              if has_file_bond[ii] && has_file_bond[jj]{ continue; }
              if connections.are_connected(ii,jj){ continue; }
            },
            BondSelection::Add => {
              if connections.are_connected(ii,jj){ continue; }
            },
            BondSelection::Replace => (),
          }
          let d = geometry.displacement(&p_i.coordinates, &p_j.coordinates)
            .norm();
          if d >= min_distance && d < fudge_factor*(r_i + r_j) + tolerance{
            found.push((ii,jj,d));
          }
        }
        found.sort_by_key(|&(_, jj, _)| jj);
        found
      }).collect::<Vec::<Vec::<(usize,usize,f64)>>>();
      pairs = pairs_of_atoms.into_iter().flatten().collect();
    }

    // A hydrogen keeps only its shortest inferred bond (ties: the lower
    // index of the other atom).
    let is_hydrogen = |ii: usize|
      self.bath_particles[ii].element == Element::Hydrogen;
    let mut shortest = vec![None::<(f64,usize)>; n];
    let mut n_bonds = vec![0_usize; n];
    for &(ii, jj, d) in pairs.iter(){
      for (h, other) in [(ii,jj), (jj,ii)]{
        if !is_hydrogen(h){ continue; }
        n_bonds[h] += 1;
        let is_shorter = match shortest[h]{
          None => true,
          Some((d_min, other_min)) => d < d_min
            || (d == d_min && other < other_min),
        };
        if is_shorter{
          shortest[h] = Some((d, other));
        }
      }
    }
    report.n_pruned_hydrogens = n_bonds.iter().filter(|&&k| k > 1).count();
    let keeps = |h: usize, other: usize| !is_hydrogen(h)
      || shortest[h].is_some_and(|(_, other_min)| other_min == other);
    let kept = pairs.iter().filter(|&&(ii, jj, _)| keeps(ii,jj) && keeps(jj,ii))
      .map(|&(ii, jj, _)| (ii,jj)).collect::<Vec::<(usize,usize)>>();

    if selection == BondSelection::Replace{
      self.connections = AdjacencyList::with_capacity(n);
    }
    for &(ii, jj) in kept.iter(){
      self.connections.connect(ii,jj);
    }
    report.n_inferred = kept.len();
    report.n_hydrogens_without_bonds = self.count_hydrogens_without_bonds();

    // Carbon and nitrogen atoms with more than four bonds, at least one of
    // them inferred.
    let mut is_overvalent = vec![false; n];
    for &(ii, jj) in kept.iter(){
      for (center, partner) in [(ii,jj), (jj,ii)]{
        let element = self.bath_particles[center].element;
        if !matches!(element, Element::Carbon | Element::Nitrogen)
          || self.connections.get_neighbors(center)
            .map_or(0, |neighbors| neighbors.len()) <= 4
        {
          continue;
        }
        if !is_overvalent[center]{
          is_overvalent[center] = true;
          report.n_overvalent += 1;
        }
        let partner_element = self.bath_particles[partner].element;
        if !report.overvalent_partners.contains(&partner_element){
          report.overvalent_partners.push(partner_element);
        }
      }
    }

    Ok(report)
  }
  //----------------------------------------------------------------------------
  // This function returns how distances are measured for bonds up to
  // `max_cutoff` long: as minimum-image distances if the structure was 
  // expanded to P 1 when it was read (`symmetry_expanded`),
  // since the expansion moves the images into the unit cell and so splits
  // molecules across the cell boundary, and if it fits its unit cell 
  // (`check_structure_fits_cell()`); plainly otherwise. 
  // Without expansion, the atoms are taken to be placed as the file meant
  // them: boxes of molecules packed without a margin at the cell faces
  // have atoms that overlap periodic images of other atoms, which 
  // minimum-image distances would bond. A unit cell that does not describe
  // the structure is reported or rejected by `reconnect_bonds()`.
  fn bond_geometry(&self, max_cutoff: f64, filename: &str)
    -> Result<Geometry,CluEError>
  {
    if !self.symmetry_expanded || self.cell_offsets.len() != 3{
      return Ok(Geometry::Open);
    }
    let Some(reciprocal) = reciprocal_vectors(&self.cell_offsets) else{
      return Ok(Geometry::Open);
    };
    if self.check_structure_fits_cell(&reciprocal).is_err(){
      return Ok(Geometry::Open);
    }

    // 1/|g_k| is the width of the cell normal to the other two edges.
    let widths = reciprocal.iter().map(|g| 1.0/g.norm())
      .collect::<Vec::<f64>>();
    let min_width = widths.iter().copied().fold(f64::INFINITY, f64::min);
    if 2.0*max_cutoff >= min_width{
      return Err(CluEError::CellTooSmallForBondInference(filename.to_string(),
            min_width/ANGSTROM, max_cutoff/ANGSTROM));
    }
    let mut n_bins = [1_i64;3];
    for (n_k, width) in n_bins.iter_mut().zip(widths.iter()){
      *n_k = (width/max_cutoff).floor() as i64;
    }
    Ok(Geometry::Periodic{
      edges: [self.cell_offsets[0].clone(), self.cell_offsets[1].clone(),
        self.cell_offsets[2].clone()],
      reciprocal,
      n_bins,
    })
  }
  //----------------------------------------------------------------------------
  // This function returns the number of hydrogen atoms without any bond.
  fn count_hydrogens_without_bonds(&self) -> usize{
    self.bath_particles.iter().enumerate()
      .filter(|(ii, particle)| particle.element == Element::Hydrogen
          && !self.connections.get_neighbors(*ii)
          .is_some_and(|neighbors| neighbors.iter().any(|jj| jj != ii)))
      .count()
  }
  //----------------------------------------------------------------------------
}

//------------------------------------------------------------------------------
// This function adds one atom of `element` to `counts`.
fn count_element(counts: &mut Vec::<(Element,usize)>, element: Element){
  match counts.iter_mut().find(|(e, _)| *e == element){
    Some((_, n)) => *n += 1,
    None => counts.push((element, 1)),
  }
}
//------------------------------------------------------------------------------
// This function returns the messages that say what
// `Structure::infer_bonds_with()` did for the structure file `filename`
// with `settings` (with their defaults).
fn bond_report_messages(report: &BondReport, settings: &InferBonds,
    filename: &str) -> Vec::<String>
{
  let mut messages = Vec::<String>::new();
  let Some(radii) = settings.radii else{ return messages; };
  let selection = settings.selection.unwrap_or(BondSelection::Missing);
  let kept = if selection == BondSelection::Replace{
    format!("and, with structure.infer_bonds.where = \"{}\", no bonds from \
the file", selection)
  }else{
    "bonds from the file are kept".to_string()
  };

  // Elements without a radius.
  for (element, count) in report.no_radius.iter(){
    let (name, other) = match radii{
      RadiusTable::VanDerWaals => ("van der Waals",
          covalent_radius(element, MetalRadii::LowSpin).is_some()),
      RadiusTable::Covalent => ("covalent",
          van_der_waals_radius(element).is_some()),
    };
    let other_radii = match radii{
      RadiusTable::VanDerWaals => RadiusTable::Covalent,
      RadiusTable::Covalent => RadiusTable::VanDerWaals,
    };
    let hint = if other{
      format!(" structure.infer_bonds.radii = \"{}\" has a radius for it.",
          other_radii)
    }else{
      String::new()
    };
    messages.push(format!("No {} radius for {} ({} {}) in \"{}\"; {} no \
inferred bonds ({}).{}", name, element, count,
      singular_or_plural(*count, "atom", "atoms"), filename,
      singular_or_plural(*count, "this atom gets", "these atoms get"), kept,
      hint));
  }

  if report.skipped{
    messages.push(format!("Every atom of \"{}\" that can get inferred bonds \
has a bond in the file, so no bonds were inferred \
(structure.infer_bonds.where = \"{}\").", filename, selection));
    return messages;
  }

  let source = match radii{
    RadiusTable::VanDerWaals => {
      let mut source = "van der Waals radii of Mantina et al. 2009"
        .to_string();
      if !report.alvarez_elements.is_empty(){
        source.push_str(&format!(", and of Alvarez 2013 for {}",
              join_elements(&report.alvarez_elements)));
      }
      source
    },
    RadiusTable::Covalent => {
      let mut source = "covalent radii of Cordero et al. 2008".to_string();
      if report.uses_metal_radii{
        if let Some(metal_radii) = settings.metal_radii{
          source.push_str(&format!(", {} radii for Mn, Fe, Co \
(structure.infer_bonds.metal_radii)", metal_radii));
        }
      }
      source
    },
  };
  let mut message = format!("Inferred {} {} for \"{}\" \
(structure.infer_bonds.where = \"{}\", {}, d < {}*(r1+r2) + {:.2} Å, \
minimum {:.2} Å); the file gave {} {}{}.", report.n_inferred,
    singular_or_plural(report.n_inferred, "bond", "bonds"), filename,
    selection, source, settings.fudge_factor.unwrap_or(0.0),
    settings.tolerance.unwrap_or(0.0)/ANGSTROM,
    settings.min_distance.unwrap_or(0.0)/ANGSTROM, report.n_file_bonds,
    singular_or_plural(report.n_file_bonds, "bond", "bonds"),
    if selection != BondSelection::Replace || report.n_file_bonds == 0 { "" }
    else if report.n_file_bonds == 1 { ", which is not used" }
    else { ", which are not used" });
  if report.n_pruned_hydrogens > 0{
    message.push_str(&format!(" {} more than one inferred bond and kept the \
shortest.", count_with_noun(report.n_pruned_hydrogens, "hydrogen atom had",
          "hydrogen atoms had")));
  }
  if report.n_hydrogens_without_bonds > 0{
    message.push_str(&format!(" {} no bond.",
          count_with_noun(report.n_hydrogens_without_bonds,
          "hydrogen atom has", "hydrogen atoms have")));
  }
  if !report.free_cations.is_empty(){
    let n = report.free_cations.iter().map(|(_, k)| k).sum::<usize>();
    let elements = report.free_cations.iter().map(|(e, _)| *e)
      .collect::<Vec::<Element>>();
    message.push_str(&format!(" {} ({}) got no inferred bonds ({}).",
          count_with_noun(n, "free cation", "free cations"),
          join_elements(&elements), kept));
  }
  messages.push(message);
  if report.n_overvalent > 0{
    messages.push(format!("Warning: {} more than four bonds in \"{}\" after \
bond inference (inferred bonds to {}); such an atom is not the centre of a \
methyl or NH3+ rotor (exchange group). Check the structure or \
structure.infer_bonds.", count_with_noun(report.n_overvalent,
          "carbon or nitrogen atom has", "carbon or nitrogen atoms have"),
        filename, join_elements(&report.overvalent_partners)));
  }
  messages
}
//------------------------------------------------------------------------------
/// This function returns `singular` if `n` is 1 and `plural` otherwise.
pub(crate) fn singular_or_plural<'a>(n: usize, singular: &'a str,
    plural: &'a str) -> &'a str
{
  if n == 1 { singular } else { plural }
}
//------------------------------------------------------------------------------
/// This function returns `n` followed by `singular` if `n` is 1 and by
/// `plural` otherwise, such as "1 atom" or "2 atoms".
pub(crate) fn count_with_noun(n: usize, singular: &str, plural: &str)
  -> String
{
  format!("{} {}", n, singular_or_plural(n, singular, plural))
}
//------------------------------------------------------------------------------
// This function lists the symbols of `elements`, separated by commas.
fn join_elements(elements: &[Element]) -> String{
  elements.iter().map(|e| e.to_string()).collect::<Vec::<String>>()
    .join(", ")
}
//------------------------------------------------------------------------------

#[cfg(test)]
mod tests{
  use super::*;
  use crate::structure::exchange_groups::ExchangeGroup;
  use crate::structure::particle::Particle;
  use crate::structure::read_structure_file;
  use crate::structure::raw_structure::site_tolerance;
  use std::collections::BTreeSet;

  // Bonds as sorted index pairs.
  type Bonds = BTreeSet::<(usize,usize)>;

  //----------------------------------------------------------------------------
  // This function returns the bonds of `connections` as sorted index pairs.
  fn bond_set(connections: &AdjacencyList) -> Bonds{
    let mut bonds = Bonds::new();
    for ii in 0..connections.len(){
      for &jj in connections.get_neighbors(ii).unwrap_or(&Vec::new()).iter(){
        if jj != ii{
          bonds.insert((usize::min(ii,jj), usize::max(ii,jj)));
        }
      }
    }
    bonds
  }
  //----------------------------------------------------------------------------
  // This function reads the structure file `filename`.
  fn read(filename: &str) -> Structure{
    read_structure_file(filename, 0, site_tolerance(None),
      crate::structure::ReaderSettings::default()).unwrap()
  }
  //----------------------------------------------------------------------------
  // This function returns the settings `where`, `radii` with their defaults.
  fn settings(selection: BondSelection, radii: RadiusTable) -> InferBonds{
    InferBonds{selection: Some(selection), radii: Some(radii), 
      ..InferBonds::default()}
  }
  //----------------------------------------------------------------------------
  // This function returns the bonds inferred for the structure file 
  // `filename` with where = "replace" and `radii`, the bonds of the file,
  // and the report.
  fn replace_bonds(filename: &str, radii: RadiusTable) 
    -> (Bonds, Bonds, BondReport)
  {
    let mut structure = read(filename);
    let file_bonds = bond_set(&structure.connections);
    let report = structure.infer_bonds_with(
        &settings(BondSelection::Replace, radii), filename).unwrap();
    (bond_set(&structure.connections), file_bonds, report)
  }
  //----------------------------------------------------------------------------
  // This function describes the bonds of `bonds` that are not in `other`.
  fn describe(structure: &Structure, bonds: &Bonds, 
      other: &Bonds) -> Vec::<String>
  {
    bonds.difference(other).map(|&(ii,jj)| {
      let p_i = &structure.bath_particles[ii];
      let p_j = &structure.bath_particles[jj];
      format!("{}{:?}{:?}-{}{:?}{:?} {:.3} A", p_i.element, p_i.name,
          p_i.serial, p_j.element, p_j.name, p_j.serial,
          (&p_i.coordinates - &p_j.coordinates).norm()/ANGSTROM)
    }).collect()
  }
  //----------------------------------------------------------------------------
  // This function returns the bonds of `bonds` as sorted serial pairs.
  fn serial_pairs(structure: &Structure, bonds: &Bonds)
    -> BTreeSet::<(u32,u32)>
  {
    bonds.iter().map(|&(ii,jj)| {
      let s_i = structure.bath_particles[ii].serial.unwrap();
      let s_j = structure.bath_particles[jj].serial.unwrap();
      (u32::min(s_i,s_j), u32::max(s_i,s_j))
    }).collect()
  }
  //----------------------------------------------------------------------------
  // This function returns the numbers of methyl and primary ammonium groups
  // that `Structure::find_exchange_groups()` finds in `structure`.
  fn count_exchange_groups(structure: &Structure) -> (usize, usize){
    let groups = structure.find_exchange_groups();
    let n_methyls = groups.iter()
      .filter(|g| matches!(g, ExchangeGroup::Methyl(_))).count();
    (n_methyls, groups.len() - n_methyls)
  }
  //----------------------------------------------------------------------------
  // This test explicitly checks that CluE is able to recover the correct
  // number of methyl groups: the methyl and primary ammonium groups found
  // with the bonds of the file are also found when every bond is inferred
  // (where = "replace"), with either radius table.
  #[test]
  fn test_infer_methyls(){
    let filenames = ["./assets/TEMPO.pdb",
      "./assets/a_TEMPO_a_water_a_glycerol.pdb",
      "./assets/TEMPO_3gly_1npr_50A.pdb",
      "./assets/1omp_K26R1_0.003228966616048703.pdb",
    ];

    let n_methyls = [4,4,255,220];
    let n_ammonia = [0,0,0,36];

    for (ii,filename) in filenames.iter().enumerate(){
      let structure = read(filename);
      assert_eq!(count_exchange_groups(&structure),
          (n_methyls[ii], n_ammonia[ii]), "{} file bonds", filename);

      for radii in [RadiusTable::VanDerWaals, RadiusTable::Covalent]{
        let mut structure = read(filename);
        structure.infer_bonds_with(&settings(BondSelection::Replace, radii),
            filename).unwrap();
        let (clue_n_methyls, clue_n_ammonia)
          = count_exchange_groups(&structure);
        assert_eq!(clue_n_methyls, n_methyls[ii], "{} {:?}", filename, radii);
        assert_eq!(clue_n_ammonia, n_ammonia[ii], "{} {:?}", filename, radii);
      }
    }
  }
  //----------------------------------------------------------------------------
  // With where = "replace", the inferred bonds of structures with complete
  // CONECT records equal the bonds of the file, with both radius tables, 
  // except for the 1omp bonds listed below.
  #[test]
  fn test_replace_equals_file_bonds(){
    for filename in ["./assets/TEMPO.pdb", 
      "./assets/a_TEMPO_a_water_a_glycerol.pdb",
      "./assets/TEMPO_3gly_1npr_50A.pdb"]
    {
      for radii in [RadiusTable::VanDerWaals, RadiusTable::Covalent]{
        let (inferred, file_bonds, report) = replace_bonds(filename, radii);
        let structure = read(filename);
        assert_eq!(inferred, file_bonds, "{} {:?}: extra {:?}, missing {:?}",
            filename, radii, describe(&structure, &inferred, &file_bonds),
            describe(&structure, &file_bonds, &inferred));
        assert_eq!(report.n_file_bonds, file_bonds.len());
        assert_eq!(report.n_inferred, inferred.len());
        assert_eq!(report.n_pruned_hydrogens, 0);
      }
    }

    // 1omp: no extra bonds. Not inferred, with either table: H 411, which
    // the file bonds to C 373 (0.54 A away), O 374, and N 393, keeps only 
    // the bond to C 373; the file bonds H 1420 to O 4785 (1.497 A) and 
    // H 2863 to O 5734 (1.153 A) besides their bonds to O 1411 and N 2851;
    // 2863 keeps the shorter. The S-S bond of the spin label (SG 398 - 
    // SD 399, 1.999 A) is longer than the van der Waals cutoff 
    // 0.55*(1.80 + 1.80) A = 1.98 A, but shorter than the covalent cutoff
    // 1.05 + 1.05 + 0.45 A = 2.55 A.
    let filename = "./assets/1omp_K26R1_0.003228966616048703.pdb";
    let structure = read(filename);
    let common = [(374,411), (393,411), (1420,4785), (2863,5734)];
    for (radii, disulfide) in [(RadiusTable::VanDerWaals, true), 
      (RadiusTable::Covalent, false)]
    {
      let (inferred, file_bonds, report) = replace_bonds(filename, radii);
      assert!(inferred.is_subset(&file_bonds), "{:?}: {:?}", radii,
          describe(&structure, &inferred, &file_bonds));
      let missing = file_bonds.difference(&inferred).copied()
        .collect::<Bonds>();
      let mut expected = common.iter().copied()
        .collect::<BTreeSet::<(u32,u32)>>();
      if disulfide{
        expected.insert((398,399));
      }
      assert_eq!(serial_pairs(&structure, &missing), expected, "{:?}", radii);
      assert_eq!(report.n_pruned_hydrogens, 2);
      assert_eq!(report.n_hydrogens_without_bonds, 0);
    }
  }
  //----------------------------------------------------------------------------
  // The default (where = "missing") does not change structures in which
  // every atom has a bond in the file, including activated vertices.
  #[test]
  fn test_missing_keeps_complete_files(){
    for filename in ["./assets/TEMPO.pdb", 
      "./assets/1omp_K26R1_0.003228966616048703.pdb",
      "./assets/1omp_K26R1_0.003228966616048703.cif"]
    {
      let mut structure = read(filename);
      let file_connections = structure.connections.clone();
      let report = structure.infer_bonds_with(&InferBonds::default(), 
          filename).unwrap();
      assert!(report.skipped, "{}", filename);
      assert_eq!(report.n_inferred, 0);
      for ii in 0..structure.number(){
        assert_eq!(structure.connections.get_neighbors(ii),
            file_connections.get_neighbors(ii), "{} {}", filename, ii);
      }
    }
  }
  //----------------------------------------------------------------------------
  // With where = "missing", atoms without file bonds get their bonds: 
  // TEMPO without the bonds of its hydrogens gets the bonds of the file 
  // back; a file bond longer than the cutoff is kept; two atoms that both
  // have file bonds are not bonded, but they are with where = "add".
  #[test]
  fn test_missing_and_add(){
    let filename = "./assets/TEMPO.pdb";
    let full = read(filename);
    let file_bonds = bond_set(&full.connections);
    let is_h = |ii: usize| full.bath_particles[ii].element == Element::Hydrogen;
    // A long bond between two heavy atoms far apart.
    let heavy = (0..full.number()).filter(|&ii| !is_h(ii))
      .collect::<Vec::<usize>>();
    let (far_i, far_j) = heavy.iter().flat_map(|&ii| heavy.iter()
        .map(move |&jj| (ii,jj))).max_by(|a, b| {
          let d = |(ii,jj): (usize,usize)| (&full.bath_particles[ii]
              .coordinates - &full.bath_particles[jj].coordinates).norm();
          d(*a).partial_cmp(&d(*b)).unwrap()
        }).unwrap();

    let mut structure = read(filename);
    let mut connections = AdjacencyList::with_capacity(structure.number());
    for &(ii,jj) in file_bonds.iter(){
      if !is_h(ii) && !is_h(jj){
        connections.connect(ii,jj);
      }
    }
    connections.connect(far_i, far_j);
    structure.connections = connections;
    let n_h = (0..full.number()).filter(|&ii| is_h(ii)).count();

    let report = structure.infer_bonds_with(&InferBonds::default(), 
        filename).unwrap();
    let mut expected = file_bonds.clone();
    expected.insert((usize::min(far_i,far_j), usize::max(far_i,far_j)));
    assert_eq!(bond_set(&structure.connections), expected);
    assert_eq!(report.n_inferred, n_h);
    assert!(!report.skipped);

    // Two carbons that both have file bonds: bonded only with "add".
    for (selection, bonded) in [(BondSelection::Missing, false), 
      (BondSelection::Add, true)]
    {
      let particles = vec![
        Particle::new(Element::Carbon, 0.0, 0.0, 0.0),
        Particle::new(Element::Carbon, 1.5*ANGSTROM, 0.0, 0.0),
        Particle::new(Element::Oxygen, -1.4*ANGSTROM, 0.0, 0.0),
        Particle::new(Element::Oxygen, 2.9*ANGSTROM, 0.0, 0.0),
      ];
      let mut connections = AdjacencyList::with_capacity(4);
      connections.connect(0,2);
      connections.connect(1,3);
      let mut structure = Structure::new(particles, connections, Vec::new());
      structure.infer_bonds_with(&settings(selection, 
            RadiusTable::VanDerWaals), "test").unwrap();
      assert_eq!(structure.connections.are_connected(0,1), bonded);
      assert!(structure.connections.are_connected(0,2));
      assert!(structure.connections.are_connected(1,3));
    }
  }
  //----------------------------------------------------------------------------
  // This function returns the bonds inferred with where = "replace" and
  // `radii` for `particles` without a unit cell, and the report.
  fn infer_for(particles: Vec::<Particle>, radii: RadiusTable) 
    -> (Bonds, BondReport)
  {
    let n = particles.len();
    let mut structure = Structure::new(particles, 
        AdjacencyList::with_capacity(n), Vec::new());
    let report = structure.infer_bonds_with(
        &settings(BondSelection::Replace, radii), "test").unwrap();
    (bond_set(&structure.connections), report)
  }
  //----------------------------------------------------------------------------
  // This function returns a particle of `element` at x angstroms on the 
  // x axis.
  fn at_x(element: Element, x: f64) -> Particle{
    Particle::new(element, x*ANGSTROM, 0.0, 0.0)
  }
  //----------------------------------------------------------------------------
  // Two hydrogens, atoms of different alternate locations, electrons, and 
  // atoms closer than the minimum distance are not bonded; the cutoff 
  // is d < 0.55*(r1 + r2) with van der Waals radii, d < r1 + r2 + 0.45 A with
  // covalent radii.
  #[test]
  fn test_exclusions_and_cutoff(){
    let vdw = RadiusTable::VanDerWaals;
    // H-H at 0.74 A.
    let (bonds, _) = infer_for(vec![at_x(Element::Hydrogen, 0.0),
      at_x(Element::Hydrogen, 0.74)], vdw);
    assert!(bonds.is_empty());

    // Alternate locations: A-B not bonded; A-A, A-none bonded.
    for (alt_0, alt_1, bonded) in [(Some("A"), Some("B"), false),
      (Some("A"), Some("A"), true), (Some("A"), None, true)]
    {
      let mut p0 = at_x(Element::Carbon, 0.0);
      let mut p1 = at_x(Element::Carbon, 1.5);
      p0.alt_loc = alt_0.map(|s| s.to_string());
      p1.alt_loc = alt_1.map(|s| s.to_string());
      let (bonds, _) = infer_for(vec![p0, p1], vdw);
      assert_eq!(!bonds.is_empty(), bonded, "{:?} {:?}", alt_0, alt_1);
    }

    // Electrons.
    let (bonds, _) = infer_for(vec![at_x(Element::Electron, 0.0),
      at_x(Element::Carbon, 1.0)], vdw);
    assert!(bonds.is_empty());

    // The minimum distance (0.4 A) and the cutoff (C-C: 1.87 A).
    for (x, bonded) in [(0.39, false), (0.41, true), (1.86, true), 
      (1.88, false)]
    {
      let (bonds, _) = infer_for(vec![at_x(Element::Carbon, 0.0),
        at_x(Element::Carbon, x)], vdw);
      assert_eq!(!bonds.is_empty(), bonded, "{}", x);
    }
    // Covalent: C-C cutoff 0.76 + 0.76 + 0.45 = 1.97 A.
    for (x, bonded) in [(1.96, true), (1.98, false)]{
      let (bonds, _) = infer_for(vec![at_x(Element::Carbon, 0.0),
        at_x(Element::Carbon, x)], RadiusTable::Covalent);
      assert_eq!(!bonds.is_empty(), bonded, "{}", x);
    }
  }
  //----------------------------------------------------------------------------
  // A hydrogen between two carbons keeps the shorter bond.
  #[test]
  fn test_hydrogen_keeps_shortest_bond(){
    let (bonds, report) = infer_for(vec![at_x(Element::Carbon, 0.0),
      at_x(Element::Hydrogen, 1.1), at_x(Element::Carbon, 2.5)],
      RadiusTable::VanDerWaals);
    assert_eq!(bonds, BTreeSet::from([(0,1)]));
    assert_eq!(report.n_pruned_hydrogens, 1);
    assert_eq!(report.n_hydrogens_without_bonds, 0);
  }
  //----------------------------------------------------------------------------
  // Elements without a radius get no inferred bonds and are reported; with
  // van der Waals radii, elements without a Mantina radius take Alvarez's.
  #[test]
  fn test_elements_without_radius(){
    // Bk (Z = 97) has no covalent radius; its file bond is kept.
    let particles = vec![at_x(Element::Berkelium, 0.0), 
      at_x(Element::Oxygen, 2.0), at_x(Element::Oxygen, -2.0)];
    let mut connections = AdjacencyList::with_capacity(3);
    connections.connect(0,2);
    let mut structure = Structure::new(particles, connections, Vec::new());
    let report = structure.infer_bonds_with(&settings(BondSelection::Add,
          RadiusTable::Covalent), "test").unwrap();
    assert_eq!(report.no_radius, vec![(Element::Berkelium, 1)]);
    assert_eq!(bond_set(&structure.connections), BTreeSet::from([(0,2)]));

    // Cu (Alvarez 2.38 A): Cu-N cutoff 0.55*(2.38 + 1.55) = 2.16 A.
    let (bonds, report) = infer_for(vec![at_x(Element::Copper, 0.0),
      at_x(Element::Nitrogen, 2.0)], RadiusTable::VanDerWaals);
    assert_eq!(bonds, BTreeSet::from([(0,1)]));
    assert_eq!(report.alvarez_elements, vec![Element::Copper]);
    assert!(report.no_radius.is_empty());
    // Pm has no van der Waals radius.
    let (bonds, report) = infer_for(vec![at_x(Element::Promethium, 0.0),
      at_x(Element::Oxygen, 2.0)], RadiusTable::VanDerWaals);
    assert!(bonds.is_empty());
    assert_eq!(report.no_radius, vec![(Element::Promethium, 1)]);
  }
  //----------------------------------------------------------------------------
  // metal_radii selects the Cordero radius of Fe: Fe-N cutoffs are 
  // 1.32 + 0.71 + 0.45 = 2.48 A (low spin) and 2.68 A (high spin).
  #[test]
  fn test_metal_radii(){
    for (metal_radii, bonded) in [(MetalRadii::LowSpin, false), 
      (MetalRadii::HighSpin, true)]
    {
      let particles = vec![at_x(Element::Iron, 0.0), 
        at_x(Element::Nitrogen, 2.55)];
      let mut structure = Structure::new(particles, 
          AdjacencyList::with_capacity(2), Vec::new());
      let mut s = settings(BondSelection::Replace, RadiusTable::Covalent);
      s.metal_radii = Some(metal_radii);
      let report = structure.infer_bonds_with(&s, "test").unwrap();
      assert_eq!(structure.connections.are_connected(0,1), bonded);
      assert!(report.uses_metal_radii);
    }
  }
  //----------------------------------------------------------------------------
  // A free cation gets no inferred bond with any `where`; its file bond is
  // kept with "missing" and "add".
  #[test]
  fn test_free_cations(){
    // Na-O cutoff without the exclusion: 0.55*(2.27 + 1.52) = 2.08 A.
    for selection in [BondSelection::Missing, BondSelection::Add, 
      BondSelection::Replace]
    {
      let particles = vec![at_x(Element::Sodium, 0.0), 
        at_x(Element::Oxygen, 2.0), at_x(Element::Oxygen, -2.0)];
      let mut connections = AdjacencyList::with_capacity(3);
      connections.connect(0,2);
      let mut structure = Structure::new(particles, connections, Vec::new());
      let report = structure.infer_bonds_with(&settings(selection, 
            RadiusTable::VanDerWaals), "test").unwrap();
      assert!(!structure.connections.are_connected(0,1), "{:?}", selection);
      assert_eq!(structure.connections.are_connected(0,2), 
          selection != BondSelection::Replace, "{:?}", selection);
      assert_eq!(report.free_cations, vec![(Element::Sodium, 1)]);
    }
  }
  //----------------------------------------------------------------------------
  // A methyl group (C1, bonded in the file to C2 and three staggered 
  // hydrogens) with an ion 3.1 A from C1, perpendicular to the C1-C2 bond.
  // Covalent cutoffs (d < r1 + r2 + 0.45 A): Gd-C 1.96 + 0.76 + 0.45 =
  // 3.17 A, so Gd is bonded to C1, which then has five bonds and is no 
  // longer a methyl rotor, and a warning is reported; Cs-C would be 3.65 A,
  // but Cs is a free cation. Gd-H 2.72 A < 2.76 A (nearest H) and Gd-C2
  // 3.17 A < 3.46 A: no other bonds.
  #[test]
  fn test_overvalent_carbon(){
    let h = |phi: f64| {
      let phi = phi.to_radians();
      let s = 1.09*(8.0f64/9.0).sqrt();
      Particle::new(Element::Hydrogen, 1.09/3.0*ANGSTROM,
          s*phi.cos()*ANGSTROM, s*phi.sin()*ANGSTROM)
    };
    for ion in [None, Some(Element::Gadolinium), Some(Element::Caesium)]{
      let mut particles = vec![at_x(Element::Carbon, 0.0),
        at_x(Element::Carbon, -1.53), h(60.0), h(180.0), h(300.0)];
      let mut connections = AdjacencyList::with_capacity(5);
      for jj in 1..5{
        connections.connect(0,jj);
      }
      if let Some(element) = ion{
        particles.push(Particle::new(element, 0.0, 3.1*ANGSTROM, 0.0));
      }
      for selection in [BondSelection::Missing, BondSelection::Add]{
        let mut structure = Structure::new(particles.clone(), 
            connections.clone(), Vec::new());
        let report = structure.infer_bonds_with(&settings(selection,
              RadiusTable::Covalent), "test").unwrap();
        let mut expected = BTreeSet::from([(0,1), (0,2), (0,3), (0,4)]);
        let gd = ion == Some(Element::Gadolinium);
        if gd{
          expected.insert((0,5));
        }
        assert_eq!(bond_set(&structure.connections), expected, 
            "{:?} {:?}", ion, selection);
        assert_eq!(count_exchange_groups(&structure),
            (if gd {0} else {1}, 0), "{:?} {:?}", ion, selection);
        assert_eq!(report.n_overvalent, if gd {1} else {0});
        assert_eq!(report.overvalent_partners, 
            if gd {vec![Element::Gadolinium]} else {vec![]});
        assert_eq!(report.free_cations, 
            if ion == Some(Element::Caesium) {vec![(Element::Caesium, 1)]}
            else {vec![]});
      }
    }
  }
  //----------------------------------------------------------------------------
  // Bonds across the cell boundary are found with minimum-image distances
  // in symmetry-expanded structures, in an oblique cell and in a cell with
  // two bins along an edge; a cell narrower than twice the cutoff is then
  // an error. Without expansion, plain distances are used.
  #[test]
  fn test_periodic_bonds(){
    let gamma = 120.0f64.to_radians();
    let a = 5.0;
    let cell = vec![
      Vector3D::from([a, 0.0, 0.0]).scale(ANGSTROM),
      Vector3D::from([a*gamma.cos(), a*gamma.sin(), 0.0]).scale(ANGSTROM),
      Vector3D::from([0.0, 0.0, 10.0]).scale(ANGSTROM),
    ];
    // Two carbons 1.5 A apart across the boundary along a, and two oxygens
    // 1.5 A apart across the boundary along c. The cell is 4.33 A wide
    // along a and b, which gives two bins along these edges.
    let particles = vec![
      Particle::new(Element::Carbon, 0.2*ANGSTROM, 1.0*ANGSTROM,
          5.0*ANGSTROM),
      Particle::new(Element::Carbon, (a - 1.3)*ANGSTROM, 1.0*ANGSTROM,
          5.0*ANGSTROM),
      Particle::new(Element::Oxygen, 0.0, 0.0, 1.0*ANGSTROM),
      Particle::new(Element::Oxygen, 0.0, 0.0, 9.5*ANGSTROM),
    ];
    for expanded in [true, false]{
      let mut structure = Structure::new(particles.clone(),
          AdjacencyList::with_capacity(4), cell.clone());
      structure.symmetry_expanded = expanded;
      structure.infer_bonds_with(&settings(BondSelection::Replace,
            RadiusTable::VanDerWaals), "test").unwrap();
      let expected = if expanded{
        BTreeSet::from([(0,1), (2,3)])
      }else{
        BTreeSet::new()
      };
      assert_eq!(bond_set(&structure.connections), expected, "{}", expanded);
    }

    // A cell 3 A wide, less than twice the C-C cutoff of 1.97 A: an error
    // only with expansion.
    let mut narrow = cell.clone();
    narrow[0] = Vector3D::from([3.0, 0.0, 0.0]).scale(ANGSTROM);
    narrow[1] = Vector3D::from([0.0, 3.0, 0.0]).scale(ANGSTROM);
    for expanded in [true, false]{
      let particles = vec![at_x(Element::Carbon, 0.0),
        at_x(Element::Carbon, 1.5)];
      let mut structure = Structure::new(particles,
          AdjacencyList::with_capacity(2), narrow.clone());
      structure.symmetry_expanded = expanded;
      let result = structure.infer_bonds_with(&settings(
            BondSelection::Replace, RadiusTable::Covalent), "test");
      assert_eq!(matches!(result, 
            Err(CluEError::CellTooSmallForBondInference(..))), expanded);
    }

    // The result does not depend on the binning: with the cell (taken as
    // expanded), the bonds are those found with plain distances, and bonds
    // across the boundary.
    let structure_file = "./assets/TEMPO_3gly_1npr_50A.pdb";
    let mut periodic = read(structure_file);
    assert_eq!(periodic.cell_offsets.len(), 3);
    periodic.symmetry_expanded = true;
    let mut open = read(structure_file);
    assert!(!open.symmetry_expanded);
    let s = settings(BondSelection::Replace, RadiusTable::Covalent);
    periodic.infer_bonds_with(&s, structure_file).unwrap();
    open.infer_bonds_with(&s, structure_file).unwrap();
    let periodic_bonds = bond_set(&periodic.connections);
    let open_bonds = bond_set(&open.connections);
    assert!(open_bonds.is_subset(&periodic_bonds));
    for &(ii,jj) in periodic_bonds.difference(&open_bonds){
      let d = (&periodic.bath_particles[ii].coordinates
          - &periodic.bath_particles[jj].coordinates).norm();
      assert!(d > 10.0*ANGSTROM);
    }
  }
  //----------------------------------------------------------------------------
  // A box of molecules packed without a margin at the cell faces: with
  // minimum-image distances, atoms that overlap periodic images of other 
  // atoms would be bonded; the box is not symmetry-expanded, so plain 
  // distances are used and the inferred bonds are those of the file.
  #[test]
  fn test_packed_box_has_no_bonds_across_the_boundary(){
    let filename = "./assets/TEMPO_wat_gly_70A.pdb";
    for radii in [RadiusTable::Covalent, RadiusTable::VanDerWaals]{
      let (inferred, file_bonds, report) = replace_bonds(filename, radii);
      assert_eq!(inferred, file_bonds, "{:?}", radii);
      assert_eq!(report.n_pruned_hydrogens, 0);
    }
  }
  //----------------------------------------------------------------------------
  // A symmetry-expanded core CIF file (P 4) whose _geom_bond rows leave out
  // the bonds of its riding hydrogens: those are inferred, across the cell
  // boundary too. The file's C13-C14 bonds between symmetry images, 2.021 A
  // long next to the four-fold axis, are longer than the covalent C-C 
  // cutoff of 1.97 A; they are kept with where = "missing".
  #[test]
  fn test_symmetry_expanded_cif(){
    let filename = "./assets/VO(TCPP-Zn2-bpy).cif";
    let structure = read(filename);
    assert!(structure.symmetry_expanded);
    let is_h = |ii: usize| 
      structure.bath_particles[ii].element == Element::Hydrogen;
    let names = |ii: usize| structure.bath_particles[ii].name.clone()
      .unwrap();

    let (inferred, file_bonds, _) = replace_bonds(filename, 
        RadiusTable::Covalent);
    let extra = inferred.difference(&file_bonds).copied()
      .collect::<Bonds>();
    let missing = file_bonds.difference(&inferred).copied()
      .collect::<Bonds>();
    assert_eq!(extra.len(), 40);
    for &(ii,jj) in extra.iter(){
      // One carbon and one hydrogen without a file bond.
      assert!(is_h(ii) != is_h(jj));
      let h = if is_h(ii) { ii } else { jj };
      assert!(!file_bonds.iter().any(|&(a,b)| a == h || b == h));
    }
    assert_eq!(missing.len(), 4);
    for &(ii,jj) in missing.iter(){
      let mut pair = [names(ii), names(jj)];
      pair.sort();
      assert_eq!(pair, ["C13".to_string(), "C14".to_string()]);
    }

    // where = "missing": the file bonds and the hydrogen bonds.
    let mut structure = read(filename);
    let report = structure.infer_bonds_with(&InferBonds::default(), 
        filename).unwrap();
    let mut expected = file_bonds.clone();
    expected.extend(extra.iter().copied());
    assert_eq!(bond_set(&structure.connections), expected);
    assert_eq!(report.n_hydrogens_without_bonds, 0);
  }
  //----------------------------------------------------------------------------
  // The messages name the settings, the radius sources, and the counts.
  #[test]
  fn test_bond_report_messages(){
    let mut settings = settings(BondSelection::Missing, 
        RadiusTable::VanDerWaals);
    settings.set_defaults();
    let report = BondReport{
      n_file_bonds: 31,
      n_inferred: 4812,
      n_pruned_hydrogens: 3,
      n_hydrogens_without_bonds: 12,
      free_cations: vec![(Element::Sodium, 4)],
      no_radius: vec![(Element::Promethium, 2)],
      alvarez_elements: vec![Element::Copper],
      ..BondReport::default()
    };
    assert_eq!(bond_report_messages(&report, &settings, "1abc.pdb"), [
      "No van der Waals radius for Pm (2 atoms) in \"1abc.pdb\"; these atoms \
get no inferred bonds (bonds from the file are kept). \
structure.infer_bonds.radii = \"covalent\" has a radius for it.",
      "Inferred 4812 bonds for \"1abc.pdb\" (structure.infer_bonds.where = \
\"missing\", van der Waals radii of Mantina et al. 2009, and of Alvarez 2013 \
for Cu, d < 0.55*(r1+r2) + 0.00 Å, minimum 0.40 Å); the file gave 31 bonds. \
3 hydrogen atoms had more than one inferred bond and kept the shortest. 12 \
hydrogen atoms have no bond. 4 free cations (Na) got no inferred bonds \
(bonds from the file are kept)."]);

    let mut settings = settings_covalent_replace();
    settings.metal_radii = Some(MetalRadii::HighSpin);
    settings.set_defaults();
    let report = BondReport{n_inferred: 2, uses_metal_radii: true,
      no_radius: vec![(Element::Berkelium, 1)], ..BondReport::default()};
    assert_eq!(bond_report_messages(&report, &settings, "x.cif"), [
      "No covalent radius for Bk (1 atom) in \"x.cif\"; this atom gets no \
inferred bonds (and, with structure.infer_bonds.where = \"replace\", no bonds \
from the file). structure.infer_bonds.radii = \"van-der-waals\" has a radius \
for it.",
      "Inferred 2 bonds for \"x.cif\" (structure.infer_bonds.where = \
\"replace\", covalent radii of Cordero et al. 2008, high-spin radii for Mn, \
Fe, Co (structure.infer_bonds.metal_radii), d < 1*(r1+r2) + 0.45 Å, \
minimum 0.40 Å); the file gave 0 bonds."]);

    // A count of 1 takes the singular.
    let report = BondReport{n_file_bonds: 1, n_inferred: 1,
      n_pruned_hydrogens: 1, n_hydrogens_without_bonds: 1,
      free_cations: vec![(Element::Potassium, 1)], ..BondReport::default()};
    assert_eq!(bond_report_messages(&report, &settings, "y.pdb"), [
      "Inferred 1 bond for \"y.pdb\" (structure.infer_bonds.where = \
\"replace\", covalent radii of Cordero et al. 2008, d < 1*(r1+r2) + 0.45 Å, \
minimum 0.40 Å); the file gave 1 bond, which is not used. 1 hydrogen atom \
had more than one inferred bond and kept the shortest. 1 hydrogen atom has \
no bond. 1 free cation (K) got no inferred bonds (and, with \
structure.infer_bonds.where = \"replace\", no bonds from the file)."]);
    let report = BondReport{n_file_bonds: 2, ..BondReport::default()};
    assert!(bond_report_messages(&report, &settings, "y.pdb")[0]
      .ends_with("the file gave 2 bonds, which are not used."));

    // Carbon or nitrogen atoms with more than four bonds.
    let report = BondReport{n_inferred: 3, n_overvalent: 2,
      overvalent_partners: vec![Element::Gadolinium, Element::Carbon],
      ..BondReport::default()};
    assert_eq!(bond_report_messages(&report, &settings, "z.pdb")[1],
      "Warning: 2 carbon or nitrogen atoms have more than four bonds in \
\"z.pdb\" after bond inference (inferred bonds to Gd, C); such an atom is \
not the centre of a methyl or NH3+ rotor (exchange group). Check the \
structure or structure.infer_bonds.");
    let report = BondReport{n_inferred: 1, n_overvalent: 1,
      overvalent_partners: vec![Element::Gadolinium], 
      ..BondReport::default()};
    assert!(bond_report_messages(&report, &settings, "z.pdb")[1]
      .starts_with("Warning: 1 carbon or nitrogen atom has more than four \
bonds"));

    let mut settings = InferBonds::default();
    settings.set_defaults();
    let report = BondReport{skipped: true, ..BondReport::default()};
    assert_eq!(bond_report_messages(&report, &settings, "t.pdb"), [
      "Every atom of \"t.pdb\" that can get inferred bonds has a bond in the \
file, so no bonds were inferred (structure.infer_bonds.where = \
\"missing\")."]);
  }
  //----------------------------------------------------------------------------
  fn settings_covalent_replace() -> InferBonds{
    settings(BondSelection::Replace, RadiusTable::Covalent)
  }
  //----------------------------------------------------------------------------
  // Structure::infer_bonds() uses structure.infer_bonds of the config: 
  // nothing with false, the default table when it is not set.
  #[test]
  fn test_infer_bonds_from_config(){
    let filename = "./assets/TEMPO.pdb";
    let without_bonds = || {
      let mut structure = read(filename);
      structure.connections = AdjacencyList::with_capacity(structure.number());
      structure
    };
    let file_bonds = bond_set(&read(filename).connections);
    for (setting, expected) in [(Some(InferBondsSetting::Off), 
      BTreeSet::new()), (None, file_bonds.clone()), 
      (Some(InferBondsSetting::On(InferBonds::default())), file_bonds)]
    {
      let mut config = Config::new();
      config.infer_bonds = setting.clone();
      let mut structure = without_bonds();
      structure.infer_bonds(&config, filename).unwrap();
      assert_eq!(bond_set(&structure.connections), expected, "{:?}", setting);
    }
  }
  //----------------------------------------------------------------------------
}
