use crate::clue_println;
use crate::clue_errors::CluEError;
use crate::cluster::adjacency::AdjacencyList;
use crate::physical_constants::ANGSTROM;
use crate::space_3d::Vector3D;
use crate::structure::{Structure, particle::Particle, reciprocal_vectors};
use crate::structure::symmetry::{SymmetryCode, SymmetryOperation};

/// `DEFAULT_SITE_TOLERANCE` is the distance within which two symmetry images
/// of one atom are the same site, when `structure.clash_distance_pbc` does
/// not set it.
/// Coordinates in structure files are rounded to about four decimal places,
/// which moves the images of an atom on a special position apart by up to
/// about 1e-3 angstroms for cell edges of 10 to 30 angstroms; distinct atoms
/// are at least about 0.7 angstroms apart.
/// It equals the default `clash_distance`, so that an atom with spin that a
/// smaller tolerance splits into close images gives a clash error.
pub const DEFAULT_SITE_TOLERANCE: f64 = 0.01*ANGSTROM;

// Images of one atom that are kept as separate atoms but are closer than
// this are reported as possible disorder about a symmetry element.
// Images of distinct atoms under different operators that are closer than
// this overlap (`overlapping_atoms()`); bonded atoms are at least about
// 0.7 angstroms apart.
const NEAR_IMAGE_DISTANCE: f64 = 0.5*ANGSTROM;
// If the operators come from a space group symbol
// (`RawStructure::operators_from_symbol`) and at least this fraction of the
// atoms of the file have images that overlap images of other atoms, the
// expansion is an error: the file likely holds more than the asymmetric
// unit (for example the whole unit cell) or uses another origin choice.
// Otherwise overlapping atoms are reported; they are often partly occupied
// disorder across a symmetry element.
const OVERLAP_ERROR_FRACTION: f64 = 0.1;

//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// This function returns the distance within which two symmetry images of
/// one atom are the same site: `clash_distance_pbc` (in meters) if it is
/// set, finite, and positive, and `DEFAULT_SITE_TOLERANCE` otherwise.
/// Zero or a negative distance does not turn the merging off, since atoms
/// on special positions would then be duplicated.
pub fn site_tolerance(clash_distance_pbc: Option<f64>) -> f64{
  match clash_distance_pbc{
    Some(d) if d.is_finite() && d > 0.0 => d,
    _ => DEFAULT_SITE_TOLERANCE,
  }
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
/// `SiteSymmetry` is the site symmetry of an atom as a structure file gives
/// it, used to check the number of symmetry images of the atom.
/// `Order(v)` is the site-symmetry order: the number of operators that leave
/// the site in place, so the atom has n_ops/v images.
/// `Multiplicity(v)` is the site multiplicity: the atom has v images.
/// `Ambiguous(v)` is a value that may be either, as in the deprecated CIF
/// item `_atom_site_symmetry_multiplicity`; one interpretation is used for
/// all atoms of a structure.
/// IUCr core dictionary (coreCIF 2.4.5):
/// https://www.iucr.org/cif/cifdic_html/1/cif_core.dic/Iatom_site_site_symmetry_order.html
/// https://www.iucr.org/cif/cifdic_html/1/cif_core.dic/Iatom_site_site_symmetry_multiplicity.html
/// https://www.iucr.org/cif/cifdic_html/1/cif_core.dic/Iatom_site_symmetry_multiplicity.html
#[derive(Debug,Clone,Copy,PartialEq,Eq)]
pub enum SiteSymmetry{
  Order(usize),
  Multiplicity(usize),
  Ambiguous(usize),
}
//------------------------------------------------------------------------------
/// `RawBond` is a bond between the images of atoms `i` and `j` named by
/// `code_i` and `code_j`.
#[derive(Debug,Clone,Copy,PartialEq,Eq)]
pub struct RawBond{
  pub i: usize,
  pub j: usize,
  pub code_i: SymmetryCode,
  pub code_j: SymmetryCode,
}
//------------------------------------------------------------------------------
/// `RawStructure` is a structure as a file gives it, before the symmetry
/// operators are applied.
/// `filename` is used in messages.
/// `particles` are the atoms of the asymmetric unit, with coordinates in
/// meters in the frame of `cell_edges`.
/// `site_symmetry` lists the site symmetry of each particle; it may be
/// shorter than `particles` or empty, and missing entries are `None`.
/// `bonds` index into `particles`.
/// `cell_edges` are the unit cell edges a, b, and c, or empty.
/// `space_group` is the name of the space group, if the file gives one.
/// `operators` are the symmetry operators of the file, in file order, so
/// that the operator of a `SymmetryCode` with `operator = n` is
/// `operators[n]`; it is empty if the file lists none.
/// `operators_from_symbol` is `true` if `operators` were generated from the
/// space group symbol (PDB CRYST1; CIF Hall or Hermann-Mauguin symbol
/// without an operator loop) rather than listed in the file; then
/// overlapping images of different atoms are an error
/// (`OVERLAP_ERROR_FRACTION`), since the file may hold more than the
/// asymmetric unit or use another origin choice.
/// `cell_frame_error` is the error to stop with if the cell is used, when
/// the file says that its coordinates may be in another frame than the one
/// of `cell_edges` (PDB SCALE records that do not fit the CRYST1 cell): the
/// expansion to P 1 is then this error, and otherwise the `Structure`
/// keeps it (`Structure::cell_frame_error`).
#[derive(Debug,Clone)]
pub struct RawStructure{
  pub filename: String,
  pub particles: Vec::<Particle>,
  pub site_symmetry: Vec::<Option<SiteSymmetry>>,
  pub bonds: Vec::<RawBond>,
  pub cell_edges: Vec::<Vector3D>,
  pub space_group: Option<String>,
  pub operators: Vec::<SymmetryOperation>,
  pub operators_from_symbol: bool,
  pub cell_frame_error: Option<CluEError>,
}
//------------------------------------------------------------------------------
impl RawStructure{
  /// This function builds the `Structure` that `Structure::new()` builds
  /// from the particles, bonds, and cell, after the symmetry operators
  /// are applied.
  ///
  /// If the file lists no operators, or only the identity, the particles are
  /// used as they are and `space_group` is kept.
  /// Bonds between images under the identity are kept if the file has a unit
  /// cell or if the images are not translated; `reconnect_bonds()` moves the
  /// bonded atoms next to each other later.
  /// Other bonds are not added, and they are counted in a message.
  /// A bond of an atom to itself with the same symmetry code at both ends
  /// is not a bond: like `AdjacencyList::connect(m,m)`, it only marks the
  /// atom (each of its images) as a vertex of the bond graph.
  ///
  /// Otherwise the structure is expanded to space group P 1: each operator
  /// is applied to each particle.
  /// The particles keep their coordinates, and their images under the other
  /// operators are moved into the unit cell (fractional coordinates in
  /// [0,1)).
  /// Images of one particle closer than `site_tolerance` (meters, see
  /// `site_tolerance()`) are one site; images of different particles are
  /// never merged.
  /// The images of the identity keep the order and serials of `particles`;
  /// the other images follow, by operator and then by particle, with serials
  /// after the largest serial.
  /// `Particle::symmetry_image` is `Some(0)` for the images of the identity
  /// and `Some(k)` for the images of the k-th other operator, in file
  /// order; it stays `None` without expansion.
  /// The number of images of each particle is checked against
  /// `site_symmetry`.
  /// Each bond is added for every operator between the images of its atoms;
  /// atoms bonded across the cell boundary are moved next to each other
  /// later by `reconnect_bonds()`.
  pub fn into_structure(self, site_tolerance: f64)
    -> Result<Structure,CluEError>
  {
    let filename = self.filename.clone();
    let (structure, report) = self.build_structure(site_tolerance)?;
    report.print(&filename, site_tolerance);
    Ok(structure)
  }
  //----------------------------------------------------------------------------
  // This function does what `into_structure()` does, and returns what it
  // reports instead of printing it.
  fn build_structure(self, site_tolerance: f64)
    -> Result<(Structure,SymmetryReport),CluEError>
  {
    let listed_operators = !self.operators.is_empty();
    let operators = if listed_operators{
      self.operators.clone()
    }else{
      vec![SymmetryOperation::identity()]
    };

    // Codes that name no operator.
    for bond in self.bonds.iter(){
      for code in [&bond.code_i, &bond.code_j]{
        if listed_operators && code.operator >= operators.len(){
          return Err(CluEError::SymmetryCodeUnknownOperator(
                self.filename.clone(), code.to_string(), operators.len()));
        }
      }
    }

    // Repeated operators would make the site-symmetry check count images
    // twice.
    for (k, op_k) in operators.iter().enumerate(){
      if let Some(m) = operators[..k].iter()
        .position(|op| op.equals_up_to_lattice(op_k))
      {
        return Err(CluEError::SymmetryOperatorsRepeated(self.filename.clone(),
              m + 1, k + 1));
      }
    }

    let Some(identity) = operators.iter().position(|op| op.is_identity())
    else{
      return Err(CluEError::SymmetryOperatorsWithoutIdentity(
            self.filename.clone()));
    };

    if operators.iter().all(|op| op.is_identity()){
      self.check_site_symmetry(&vec![1; self.particles.len()],
          operators.len(), listed_operators)?;
      Ok(self.into_structure_without_expansion(&operators))
    }else{
      self.expand_to_p1(&operators, identity, site_tolerance)
    }
  }
  //----------------------------------------------------------------------------
  // This function builds the `Structure` without applying symmetry
  // operators, which are all the identity, as described in
  // `into_structure()`.
  fn into_structure_without_expansion(self, operators: &[SymmetryOperation])
    -> (Structure,SymmetryReport)
  {
    let has_cell = reciprocal_vectors(&self.cell_edges).is_some();
    let mut connections = AdjacencyList::with_capacity(self.particles.len());
    let mut report = SymmetryReport::default();

    for bond in self.bonds.iter(){
      // Operators that the file does not list.
      if bond.code_i.operator >= operators.len()
        || bond.code_j.operator >= operators.len()
      {
        report.n_unknown_operator += 1;
        continue;
      }

      let translated = bond.code_i.translation != bond.code_j.translation;
      if translated && !has_cell{
        report.n_without_cell += 1;
        continue;
      }
      if bond.i == bond.j{
        if bond.code_i == bond.code_j{
          // A bond of an atom to itself only activates its vertex, as
          // `AdjacencyList::connect()` does (PDB CONECT records can give it).
          connections.connect(bond.i, bond.i);
        }else{
          report.n_self_image += 1;
        }
        continue;
      }
      connections.connect(bond.i, bond.j);
    }

    let mut structure = Structure::new(self.particles, connections,
        self.cell_edges);
    structure.space_group = self.space_group;
    structure.cell_frame_error = self.cell_frame_error;
    (structure, report)
  }
  //----------------------------------------------------------------------------
  // This function expands the structure to space group P 1 with `operators`,
  // where `operators[identity]` is the identity, as described in
  // `into_structure()`.
  // It errs with `cell_frame_error` if that is set, since the operators act
  // in the frame of the cell.
  fn expand_to_p1(self, operators: &[SymmetryOperation], identity: usize,
      site_tolerance: f64) -> Result<(Structure,SymmetryReport),CluEError>
  {
    if let Some(err) = self.cell_frame_error{
      return Err(err);
    }
    let Some(reciprocal) = reciprocal_vectors(&self.cell_edges) else{
      return Err(CluEError::SymmetryWithoutCell(self.filename.clone()));
    };
    let edges = &self.cell_edges;
    let cartesian = |f: &[f64;3]| &(&edges[0].scale(f[0])
        + &edges[1].scale(f[1])) + &edges[2].scale(f[2]);
    // Cartesian distance between fractional coordinates f0 and f1, using the
    // lattice translation that makes each fractional difference at most 1/2.
    // This is the shortest distance when it is small compared with the
    // cell, which is the case for the distances compared here.
    let distance = |f0: &[f64;3], f1: &[f64;3]|{
      let d = [0,1,2].map(|ii| {
        let x = f0[ii] - f1[ii];
        x - x.round()
      });
      cartesian(&d).norm()
    };

    let compositions = compose_operators(operators, &self.filename)?;

    let n_ops = operators.len();
    let n0 = self.particles.len();
    let fractional = self.particles.iter()
      .map(|p| [reciprocal[0].dot(&p.coordinates),
          reciprocal[1].dot(&p.coordinates), reciprocal[2].dot(&p.coordinates)])
      .collect::<Vec::<[f64;3]>>();

    // `image_of[i][k]` is the index of the image of particle i under
    // operator k, and `images[i]` lists the indices and fractional
    // coordinates of the images of particle i.
    let mut image_of = vec![vec![0; n_ops]; n0];
    let mut images = vec![Vec::<(usize,[f64;3])>::new(); n0];
    let mut particles = Vec::<Particle>::with_capacity(n0*n_ops);
    let mut has_near_images = vec![false; n0];
    // The atom, operator, and fractional coordinates of each particle.
    let mut image_records = Vec::<(usize,usize,[f64;3])>::with_capacity(
        n0*n_ops);

    let mut next_serial = self.particles.iter().filter_map(|p| p.serial).max()
      .map(|s| s as u64 + 1);
    let mut report = SymmetryReport{
      expansion: Some((n0, n_ops)),
      ..Default::default()
    };

    let mut op_order = vec![identity];
    op_order.extend((0..n_ops).filter(|&k| k != identity));
    for (image, &k) in op_order.iter().enumerate(){
      for (i, f_i) in fractional.iter().enumerate(){
        // The atoms of the file keep their coordinates, so that positions
        // given in the frame of the file still refer to them; the other
        // images are moved into the unit cell.
        let f = if k == identity{
          *f_i
        }else{
          wrap(operators[k].apply(f_i))
        };

        // The closest earlier image of the same particle.
        let closest = images[i].iter()
          .map(|(idx, f_e)| (*idx, distance(&f, f_e)))
          .min_by(|a, b| a.1.total_cmp(&b.1));
        if let Some((idx, d)) = closest{
          if d < site_tolerance{
            image_of[i][k] = idx;
            continue;
          }
          if d < NEAR_IMAGE_DISTANCE{
            has_near_images[i] = true;
          }
        }

        let mut particle = self.particles[i].clone();
        particle.coordinates = cartesian(&f);
        particle.symmetry_image = Some(image as u32);
        if k != identity{
          particle.serial = match next_serial{
            Some(s) if s <= u32::MAX as u64 => {
              next_serial = Some(s + 1);
              Some(s as u32)
            },
            _ => {
              report.n_without_serial += 1;
              None
            },
          };
        }
        image_of[i][k] = particles.len();
        images[i].push((particles.len(), f));
        image_records.push((i, k, f));
        particles.push(particle);
      }
    }

    let image_counts = images.iter().map(|v| v.len())
      .collect::<Vec::<usize>>();
    self.check_site_symmetry(&image_counts, n_ops, true)?;

    // Images of distinct atoms on top of each other.
    let overlapping = overlapping_atoms(&image_records, n0, &self.cell_edges,
        &reciprocal, NEAR_IMAGE_DISTANCE);
    let n_overlapping = overlapping.iter().filter(|&&o| o).count();
    if self.operators_from_symbol && n_overlapping > 0
      && n_overlapping as f64 >= OVERLAP_ERROR_FRACTION*n0 as f64
    {
      return Err(CluEError::SymmetryImagesOverlap(self.filename.clone(),
            n_overlapping, n0, NEAR_IMAGE_DISTANCE/ANGSTROM));
    }
    report.overlapping_labels = (0..n0).filter(|&i| overlapping[i])
      .map(|i| particle_label(&self.particles[i], i))
      .collect::<Vec::<String>>();

    // Bonds: operator k takes the image of atom i under operator s to its
    // image under the operator k∘s, up to a lattice translation.
    let mut connections = AdjacencyList::with_capacity(particles.len());
    for bond in self.bonds.iter(){
      let mut is_self_image = false;
      for k in 0..n_ops{
        let idx_i = image_of[bond.i][compositions[k][bond.code_i.operator]];
        let idx_j = image_of[bond.j][compositions[k][bond.code_j.operator]];
        if idx_i == idx_j{
          if bond.i == bond.j && bond.code_i == bond.code_j{
            // A bond of an atom to itself only activates its vertex, as
            // in `into_structure_without_expansion()`.
            connections.connect(idx_i, idx_i);
          }else{
            is_self_image = true;
          }
          continue;
        }
        connections.connect(idx_i, idx_j);
      }
      if is_self_image{
        report.n_self_image += 1;
      }
    }

    report.near_image_labels = (0..n0).filter(|&i| has_near_images[i])
      .map(|i| particle_label(&self.particles[i], i))
      .collect::<Vec::<String>>();
    report.n_particles = particles.len();

    let mut structure = Structure::new(particles, connections,
        self.cell_edges);
    structure.space_group = Some("P 1".to_string());
    structure.symmetry_expanded = true;
    Ok((structure, report))
  }
  //----------------------------------------------------------------------------
  // This function checks that particle i has `image_counts[i]` images with
  // `n_ops` operators, as its site symmetry requires.
  // The checks are skipped if the file lists no operators
  // (`listed_operators == false`).
  // `Ambiguous` values are read as orders if every one of them fits as an
  // order, and as multiplicities if every one fits as a multiplicity.
  // Otherwise the error names the first particle whose value fits neither
  // or, if there is none, the first particle whose value does not fit the
  // reading that more particles fit.
  fn check_site_symmetry(&self, image_counts: &[usize], n_ops: usize,
      listed_operators: bool) -> Result<(),CluEError>
  {
    if !listed_operators{
      return Ok(());
    }
    let fits_order = |v: usize, n: usize| v > 0 && v*n == n_ops;
    let fits_multiplicity = |v: usize, n: usize| v == n;
    let error = |i: usize, description: String|
      CluEError::SymmetryImageCountMismatch(self.filename.clone(),
          particle_label(&self.particles[i], i), image_counts[i],
          description);
    let order_description = |v: usize| format!("its site-symmetry order {}, \
which gives {}/{} images with {} symmetry operators", v, n_ops, v, n_ops);

    let mut ambiguous = Vec::<(usize,usize)>::new();
    for (i, &n) in image_counts.iter().enumerate(){
      match self.site_symmetry.get(i).copied().flatten(){
        Some(SiteSymmetry::Order(v)) => if !fits_order(v,n){
          return Err(error(i, order_description(v)));
        },
        Some(SiteSymmetry::Multiplicity(v)) => if !fits_multiplicity(v,n){
          return Err(error(i, format!("its site multiplicity {}", v)));
        },
        Some(SiteSymmetry::Ambiguous(v)) => ambiguous.push((i,v)),
        None => (),
      }
    }

    let n_order = ambiguous.iter()
      .filter(|&&(i,v)| fits_order(v, image_counts[i])).count();
    let n_multiplicity = ambiguous.iter()
      .filter(|&&(i,v)| fits_multiplicity(v, image_counts[i])).count();
    if n_order == ambiguous.len() || n_multiplicity == ambiguous.len(){
      return Ok(());
    }

    let fits_neither = ambiguous.iter().find(|&&(i,v)|
        !fits_order(v, image_counts[i])
        && !fits_multiplicity(v, image_counts[i]));
    let read_as_order = n_order >= n_multiplicity;
    let &(i, v) = match fits_neither{
      Some(entry) => entry,
      None => ambiguous.iter().find(|&&(i,v)| if read_as_order{
          !fits_order(v, image_counts[i])
        }else{
          !fits_multiplicity(v, image_counts[i])
        }).unwrap_or(&ambiguous[0]),
    };
    Err(error(i, format!("its site symmetry value {}, read for every atom \
of the file either as the site-symmetry order (giving {}/{} images with {} \
symmetry operators) or as the site multiplicity", v, n_ops, v, n_ops)))
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
// This function returns `compositions`, where operator
// `compositions[k][s]` equals operator k applied after operator s, up to a
// lattice translation.
// It errs if a composition is not in the list, since then the operators are
// not the operators of a space group.
pub(crate) fn compose_operators(operators: &[SymmetryOperation], 
    filename: &str)
  -> Result<Vec::<Vec::<usize>>,CluEError>
{
  let n_ops = operators.len();
  let mut compositions = vec![vec![0; n_ops]; n_ops];
  for (k, op_k) in operators.iter().enumerate(){
    for (s, op_s) in operators.iter().enumerate(){
      let composition = op_k.after(op_s);
      let Some(m) = operators.iter()
        .position(|op| op.equals_up_to_lattice(&composition))
      else{
        return Err(CluEError::SymmetryOperatorsNotAGroup(filename.to_string(),
              k + 1, s + 1));
      };
      compositions[k][s] = m;
    }
  }
  Ok(compositions)
}
//------------------------------------------------------------------------------
// This function moves fractional coordinates into [0,1).
fn wrap(f: [f64;3]) -> [f64;3]{
  f.map(|x| {
    let w = x - x.floor();
    // x slightly below an integer can round to 1.
    if w >= 1.0 { 0.0 } else { w }
  })
}
//------------------------------------------------------------------------------
// This function returns, for each of the `n_atoms` atoms of a file, `true`
// if one of its images is closer than `cutoff` (meters) to an image of a
// different atom under a different operator.
// `images` lists the atom, the operator, and the fractional coordinates of
// each image; `cell_edges` are the cell edges and `reciprocal` their
// reciprocal vectors. Distances are minimum-image distances, so images
// across the cell boundary are compared too.
// Images of two atoms under the same operator are as far apart as the
// atoms in the file, so they are not compared.
// The images are sorted into periodic bins of the fractional coordinates,
// at least `cutoff` wide, so that each image is compared with the images
// of its own and the 26 neighbouring bins only.
fn overlapping_atoms(images: &[(usize,usize,[f64;3])], n_atoms: usize,
    cell_edges: &[Vector3D], reciprocal: &[Vector3D;3], cutoff: f64)
  -> Vec::<bool>
{
  let mut overlapping = vec![false; n_atoms];
  // Bins per edge: the width of the cell normal to the other two edges
  // is 1/|g_k|.
  let n_bins = [0,1,2].map(|d| 
      ((1.0/(reciprocal[d].norm()*cutoff)).floor() as i64).max(1));
  let bin_of = |f: &[f64;3]| [0,1,2].map(|d| {
    let w = wrap(*f)[d];
    ((w*n_bins[d] as f64).floor() as i64).min(n_bins[d] - 1)
  });
  let mut bins = std::collections::HashMap::<[i64;3],Vec::<usize>>::new();
  for (idx, (_, _, f)) in images.iter().enumerate(){
    bins.entry(bin_of(f)).or_default().push(idx);
  }

  for (idx, (atom, op, f)) in images.iter().enumerate(){
    let bin = bin_of(f);
    // The neighbouring bins, each once (there are fewer than 27 if an edge
    // has fewer than 3 bins).
    let mut neighbors = Vec::<[i64;3]>::with_capacity(27);
    for dx in -1..=1{
      for dy in -1..=1{
        for dz in -1..=1{
          let shifted = [dx, dy, dz];
          let b = [0,1,2].map(|d| (bin[d] + shifted[d]).rem_euclid(n_bins[d]));
          if !neighbors.contains(&b){
            neighbors.push(b);
          }
        }
      }
    }
    for b in neighbors.iter(){
      let Some(members) = bins.get(b) else{ continue; };
      for &other in members.iter().filter(|&&other| other > idx){
        let (other_atom, other_op, f_other) = &images[other];
        if other_atom == atom || other_op == op{
          continue;
        }
        let d = [0,1,2].map(|ii| {
          let x = f[ii] - f_other[ii];
          x - x.round()
        });
        let r = &(&cell_edges[0].scale(d[0]) + &cell_edges[1].scale(d[1]))
          + &cell_edges[2].scale(d[2]);
        if r.norm() < cutoff{
          overlapping[*atom] = true;
          overlapping[*other_atom] = true;
        }
      }
    }
  }
  overlapping
}
//------------------------------------------------------------------------------
// This function returns a label for `particle`, which has index `idx`,
// for messages: its name in quotes, or its number from 1.
fn particle_label(particle: &Particle, idx: usize) -> String{
  match &particle.name{
    Some(name) => format!("\"{}\"", name),
    None => format!("number {}", idx + 1),
  }
}
//------------------------------------------------------------------------------
// `SymmetryReport` holds what `RawStructure::into_structure()` reports.
// `expansion` is the number of particles and of operators of an expansion
// to P 1, and `n_particles` the number of particles after it.
// `near_image_labels` labels the particles with images that are kept as
// separate particles but are closer than `NEAR_IMAGE_DISTANCE`.
// `overlapping_labels` labels the particles with images closer than
// `NEAR_IMAGE_DISTANCE` to images of other particles (`overlapping_atoms()`).
// `n_self_image` counts bonds between an atom and one of its own symmetry
// images or periodic copies, which is the same particle of the unit cell.
// `n_unknown_operator` counts bonds with operators that the file does not
// list, and `n_without_cell` bonds to other unit cells in a structure
// without a unit cell.
// None of these bonds are added.
// `n_without_serial` counts images whose serial would not fit in a `u32`.
#[derive(Debug,Clone,Default,PartialEq)]
struct SymmetryReport{
  expansion: Option<(usize,usize)>,
  n_particles: usize,
  near_image_labels: Vec::<String>,
  overlapping_labels: Vec::<String>,
  n_self_image: usize,
  n_unknown_operator: usize,
  n_without_cell: usize,
  n_without_serial: usize,
}
//------------------------------------------------------------------------------
impl SymmetryReport{
  // This function prints the report for the file `filename`, read with
  // the site tolerance `site_tolerance` (meters).
  fn print(&self, filename: &str, site_tolerance: f64){
    if let Some((n0, n_ops)) = self.expansion{
      clue_println!("The {} atoms of \"{}\" were expanded with {} symmetry \
operators to {} atoms in the unit cell (space group P 1).", n0, filename,
          n_ops, self.n_particles);
    }
    if !self.near_image_labels.is_empty(){
      clue_println!("{} atoms of \"{}\" have symmetry images that are between \
{} and {} \u{212B} apart, so they were kept as separate atoms; this is often \
disorder about a symmetry element: {}.", self.near_image_labels.len(),
          filename, site_tolerance/ANGSTROM, NEAR_IMAGE_DISTANCE/ANGSTROM,
          self.near_image_labels.join(", "));
    }
    if !self.overlapping_labels.is_empty(){
      clue_println!("{} atoms of \"{}\" have symmetry images closer than {} \
\u{212B} to symmetry images of other atoms, so the unit cell has overlapping \
atoms; this is often partly occupied disorder across a symmetry element, \
whose atoms are all kept as full atoms: {}.", self.overlapping_labels.len(),
          filename, NEAR_IMAGE_DISTANCE/ANGSTROM, 
          self.overlapping_labels.join(", "));
    }
    if self.n_without_serial > 0{
      clue_println!("{} symmetry images of \"{}\" have no serial, because the \
serials would be larger than {}.", self.n_without_serial, filename, u32::MAX);
    }
    if self.n_self_image > 0{
      clue_println!("{} bonds of \"{}\" join an atom to one of its own \
symmetry images or periodic copies, which is the same particle in the unit \
cell, so they were not added.", self.n_self_image, filename);
    }
    if self.n_unknown_operator > 0{
      clue_println!("{} bonds of \"{}\" use symmetry operators that the file \
does not list, so they were not added.", self.n_unknown_operator, filename);
    }
    if self.n_without_cell > 0{
      clue_println!("{} bonds of \"{}\" are to atoms in other unit cells, but \
the file has no unit cell, so they were not added.", self.n_without_cell,
          filename);
    }
  }
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


//<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
#[cfg(test)]
mod tests{
  use super::*;
  use crate::elements::Element;
  use crate::structure::cell::cell_edges_from_parameters;
  //----------------------------------------------------------------------------
  // This function returns the unit cell of assets/VO(TCPP-Zn2-bpy).cif.
  fn vo_cell() -> Vec::<Vector3D>{
    cell_edges_from_parameters(16.644, 16.644, 13.854, 90.0, 90.0, 90.0)
  }
  //----------------------------------------------------------------------------
  // This function returns the operators of space group P4, as listed in
  // assets/VO(TCPP-Zn2-bpy).cif.
  fn p4() -> Vec::<SymmetryOperation>{
    ["x, y, z", "-x, -y, z", "-y, x, z", "y, -x, z"].iter()
      .map(|s| SymmetryOperation::parse(s).unwrap())
      .collect::<Vec::<SymmetryOperation>>()
  }
  //----------------------------------------------------------------------------
  // This function returns the particle `name` of `element` at fractional
  // coordinates `f` in the unit cell `cell`, with serial `serial`.
  fn atom(name: &str, element: Element, f: [f64;3], serial: u32, 
      cell: &[Vector3D]) -> Particle
  {
    let r = &(&cell[0].scale(f[0]) + &cell[1].scale(f[1])) 
      + &cell[2].scale(f[2]);
    let mut particle = Particle::new(element, r.x(), r.y(), r.z());
    particle.name = Some(name.to_string());
    particle.serial = Some(serial);
    particle
  }
  //----------------------------------------------------------------------------
  // This function returns a `RawStructure` of `particles` in the VO cell 
  // with the operators `operators`.
  fn raw(particles: Vec::<Particle>, operators: Vec::<SymmetryOperation>)
    -> RawStructure
  {
    RawStructure{
      filename: "test.cif".to_string(),
      particles,
      site_symmetry: Vec::new(),
      bonds: Vec::new(),
      cell_edges: vo_cell(),
      space_group: Some("P 4".to_string()),
      operators,
      operators_from_symbol: false,
      cell_frame_error: None,
    }
  }
  //----------------------------------------------------------------------------
  // This function returns the bond between atoms `i` and `j` with the 
  // symmetry codes `code_i` and `code_j`.
  fn bond(i: usize, j: usize, code_i: &str, code_j: &str) -> RawBond{
    RawBond{i, j, code_i: SymmetryCode::parse(code_i).unwrap(), 
      code_j: SymmetryCode::parse(code_j).unwrap()}
  }
  //----------------------------------------------------------------------------
  // This function returns the fractional coordinates of `r` in `cell`.
  fn fractional(r: &Vector3D, cell: &[Vector3D]) -> [f64;3]{
    let g = reciprocal_vectors(cell).unwrap();
    [g[0].dot(r), g[1].dot(r), g[2].dot(r)]
  }
  //----------------------------------------------------------------------------
  // This function returns the distance between `r0` and the closest 
  // periodic copy of `r1` in `cell`.
  fn minimum_image_distance(r0: &Vector3D, r1: &Vector3D, cell: &[Vector3D])
    -> f64
  {
    let d = fractional(&(r1 - r0), cell).map(|x| x - x.round());
    (&(&cell[0].scale(d[0]) + &cell[1].scale(d[1])) + &cell[2].scale(d[2]))
      .norm()
  }
  //----------------------------------------------------------------------------
  // This function returns the number of bonds in `structure`.
  fn count_bonds(structure: &Structure) -> usize{
    (0..structure.connections.len())
      .filter_map(|idx| structure.connections.get_neighbors(idx))
      .map(|neighbors| neighbors.len()).sum::<usize>()/2
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_site_tolerance(){
    assert_eq!(site_tolerance(None), DEFAULT_SITE_TOLERANCE);
    assert_eq!(DEFAULT_SITE_TOLERANCE, 1e-12);
    for d in [0.0, -1e-11, f64::NAN, f64::INFINITY]{
      assert_eq!(site_tolerance(Some(d)), DEFAULT_SITE_TOLERANCE, "{}", d);
    }
    assert_eq!(site_tolerance(Some(1e-11)), 1e-11);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_expand_general_and_special_position(){
    let cell = vo_cell();
    // C5 is on a general position and V1 on the 4-fold axis.
    let c5 = [0.3544, 0.3544, 0.2530];
    let particles = vec![
      atom("C5", Element::Carbon, c5, 1, &cell),
      atom("V1", Element::Vanadium, [0.5, 0.5, 0.23265], 2, &cell),
    ];
    let (structure, report) = raw(particles, p4()).build_structure(1e-12)
      .unwrap();

    assert_eq!(structure.bath_particles.len(), 5);
    assert_eq!(structure.space_group, Some("P 1".to_string()));
    assert_eq!(report.expansion, Some((2,4)));
    assert_eq!(report.n_particles, 5);
    assert!(report.near_image_labels.is_empty());

    // Identity images first, then the images of operators 2, 3, and 4;
    // V1 has no other image.
    let names = structure.bath_particles.iter()
      .map(|p| p.name.clone().unwrap()).collect::<Vec::<String>>();
    assert_eq!(names, ["C5", "V1", "C5", "C5", "C5"]);
    let serials = structure.bath_particles.iter()
      .map(|p| p.serial.unwrap()).collect::<Vec::<u32>>();
    assert_eq!(serials, [1, 2, 3, 4, 5]);
    assert!(structure.bath_particles.iter().all(|p| p.active));

    // The images of C5 are related by 90 degree rotations about c, through
    // the origin: (x,y), (-x,-y), (-y,x), and (y,-x), in the unit cell.
    let expected = [[c5[0],c5[1]], [1.0-c5[0],1.0-c5[1]], [1.0-c5[1],c5[0]], 
      [c5[1],1.0-c5[0]]];
    for (idx, xy) in [0,2,3,4].iter().zip(expected.iter()){
      let f = fractional(&structure.bath_particles[*idx].coordinates, &cell);
      assert!((f[0] - xy[0]).abs() < 1e-12, "{} {:?}", idx, f);
      assert!((f[1] - xy[1]).abs() < 1e-12, "{} {:?}", idx, f);
      assert!((f[2] - c5[2]).abs() < 1e-12, "{} {:?}", idx, f);
    }
    // The images are at the same distance from the axis and 90 degrees 
    // apart about it.
    let axis_offset = |idx: usize| {
      let f = fractional(&structure.bath_particles[idx].coordinates, &cell)
        .map(|x| x - x.round());
      Vector3D::from([f[0]*cell[0].x(), f[1]*cell[1].y(), 0.0])
    };
    let u = axis_offset(0);
    for idx in [2,3,4]{
      let v = axis_offset(idx);
      assert!((u.norm() - v.norm()).abs() < 1e-22);
      let cos = u.dot(&v)/(u.norm()*v.norm());
      assert!((cos - if idx == 2{ -1.0 }else{ 0.0 }).abs() < 1e-12);
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_expansion_order_and_serials(){
    let cell = vo_cell();
    // The identity is not the first operator.
    let operators = ["-x, -y, z", "x, y, z", "-y, x, z", "y, -x, z"].iter()
      .map(|s| SymmetryOperation::parse(s).unwrap())
      .collect::<Vec::<SymmetryOperation>>();
    let particles = vec![
      atom("A", Element::Carbon, [0.1, 0.2, 0.3], 10, &cell),
      atom("B", Element::Carbon, [-0.3, 0.25, 1.4], 20, &cell),
    ];
    let (structure, _report) = raw(particles, operators).build_structure(1e-12)
      .unwrap();

    let names = structure.bath_particles.iter()
      .map(|p| p.name.clone().unwrap()).collect::<Vec::<String>>();
    assert_eq!(names, ["A", "B", "A", "B", "A", "B", "A", "B"]);
    let serials = structure.bath_particles.iter()
      .map(|p| p.serial.unwrap()).collect::<Vec::<u32>>();
    assert_eq!(serials, [10, 20, 21, 22, 23, 24, 25, 26]);

    // The particles of the file keep their coordinates: B stays at
    // (-0.3, 0.25, 1.4), outside the unit cell.
    let f = fractional(&structure.bath_particles[1].coordinates, &cell);
    for (x, y) in f.iter().zip([-0.3, 0.25, 1.4].iter()){
      assert!((x - y).abs() < 1e-12, "{:?}", f);
    }
    // The other images are moved into the unit cell: the image of A under
    // operator 1, "-x,-y,z", is (0.9, 0.8, 0.3), and that of B is
    // (0.3, 0.75, 0.4).
    for (idx, expected) in [(2, [0.9, 0.8, 0.3]), (3, [0.3, 0.75, 0.4])]{
      let f = fractional(&structure.bath_particles[idx].coordinates, &cell);
      for (x, y) in f.iter().zip(expected.iter()){
        assert!((x - y).abs() < 1e-12, "{} {:?}", idx, f);
      }
    }

    // Without serials, images have no serials.
    let mut particles = vec![atom("A", Element::Carbon, [0.1, 0.2, 0.3], 1, 
        &cell)];
    particles[0].serial = None;
    let (structure, report) = raw(particles, p4()).build_structure(1e-12)
      .unwrap();
    assert!(structure.bath_particles.iter().all(|p| p.serial.is_none()));
    assert_eq!(report.n_without_serial, 3);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_bond_across_the_cell_boundary(){
    let cell = vo_cell();
    // C4 and C5 of assets/VO(TCPP-Zn2-bpy).cif, bonded as "C4 C5 4_565",
    // with _geom_bond_distance 1.372(5) angstroms.
    let particles = vec![
      atom("C4", Element::Carbon, [0.3300, 0.5668, 0.2510], 1, &cell),
      atom("C5", Element::Carbon, [0.3544, 0.3544, 0.2530], 2, &cell),
    ];
    let mut raw_structure = raw(particles, p4());
    raw_structure.bonds = vec![bond(0, 1, "1_555", "4_565")];
    let (structure, report) = raw_structure.build_structure(1e-12).unwrap();

    assert_eq!(structure.bath_particles.len(), 8);
    assert_eq!(report.n_self_image, 0);
    assert_eq!(count_bonds(&structure), 4);

    // Each C4 is bonded to one C5, 1.373 angstroms away across the cell 
    // boundary or inside the cell.
    for idx in 0..8{
      let p = &structure.bath_particles[idx];
      let neighbors = structure.connections.get_neighbors(idx).unwrap();
      assert_eq!(neighbors.len(), 1);
      let q = &structure.bath_particles[neighbors[0]];
      assert_ne!(p.name, q.name);
      let d = minimum_image_distance(&p.coordinates, &q.coordinates, &cell)
        /ANGSTROM;
      // The distance from the coordinates of the file is 1.37326 angstroms.
      assert!((d - 1.37326).abs() < 1e-5, "{}", d);
      assert!((d - 1.372).abs() < 5e-3, "{}", d);
    }

    // The bond written from the other end, "C5 C4 3_655", gives the same 
    // bonds.
    let particles = structure.bath_particles[0..2].to_vec();
    let mut raw_structure = raw(particles, p4());
    raw_structure.bonds = vec![bond(1, 0, "1_555", "3_655")];
    let (structure2, _report) = raw_structure.build_structure(1e-12).unwrap();
    for idx in 0..8{
      assert_eq!(structure.connections.get_neighbors(idx),
          structure2.connections.get_neighbors(idx));
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_bonds_to_own_images(){
    let cell = vo_cell();
    // C13 of the VO file is bonded to its own image, "C13 C13 3", and
    // N2 is on the 4-fold axis.
    let particles = vec![
      atom("C13", Element::Carbon, [0.0066, 0.0656, 0.5476], 1, &cell),
      atom("N2", Element::Nitrogen, [0.0, 0.0, 0.4960], 2, &cell),
    ];
    let mut raw_structure = raw(particles, p4());
    raw_structure.bonds = vec![bond(0, 0, "1_555", "3"),
      bond(1, 1, "1_555", "2_555"), bond(1, 0, "1_555", "4")];
    let (structure, report) = raw_structure.clone().build_structure(1e-12)
      .unwrap();

    // The images of C13 form a ring of 4 bonds, each N2 bond to C13 gives 
    // 4 bonds, and the bond of N2 to itself is not added.
    assert_eq!(structure.bath_particles.len(), 5);
    assert_eq!(report.n_self_image, 1);
    assert_eq!(count_bonds(&structure), 8);
    assert_eq!(structure.connections.get_neighbors(1).unwrap(), 
        &vec![0, 2, 3, 4]);
    for idx in [0,2,3,4]{
      assert_eq!(structure.connections.get_neighbors(idx).unwrap().len(), 3);
    }

    // A bond of an atom to itself with the same code at both ends (a PDB
    // CONECT record that names its own atom) is not counted, and it
    // activates the vertex of each image, as `AdjacencyList::connect(m,m)`
    // does.
    raw_structure.bonds = vec![bond(0, 0, "2_555", "2_555"),
      bond(1, 1, "1_555", "1_555")];
    let (structure, report) = raw_structure.build_structure(1e-12).unwrap();
    assert_eq!(report.n_self_image, 0);
    assert_eq!(count_bonds(&structure), 0);
    for idx in 0..5{
      assert_eq!(structure.connections.get_neighbors(idx), Some(&vec![]),
          "{}", idx);
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_identity_only(){
    let cell = vo_cell();
    let particles = vec![
      atom("A", Element::Carbon, [0.1, 0.2, 0.3], 1, &cell),
      atom("B", Element::Carbon, [0.1, 0.2, 0.9], 2, &cell),
      atom("C", Element::Carbon, [-0.1, 0.2, 0.5], 3, &cell),
    ];
    let bonds = vec![bond(0, 1, "1_555", "1_554"), bond(0, 2, "1", "1_555"),
      bond(1, 1, "1_555", "1_556"), bond(1, 2, "1_555", "2_555")];

    // The file lists only the identity: bonds to other cells are kept.
    let mut raw_structure = raw(particles.clone(), 
        vec![SymmetryOperation::identity()]);
    raw_structure.bonds = bonds[0..3].to_vec();
    raw_structure.bonds.push(bond(2, 2, "1_555", "1_555"));
    let (structure, report) = raw_structure.clone().build_structure(1e-12)
      .unwrap();

    let mut connections = AdjacencyList::with_capacity(3);
    connections.connect(0,1);
    connections.connect(0,2);
    connections.connect(2,2);
    let expected = Structure::new(particles.clone(), connections, vo_cell());
    assert_eq!(structure.bath_particles.len(), 3);
    for (p, q) in structure.bath_particles.iter()
      .zip(expected.bath_particles.iter())
    {
      assert_eq!(p.coordinates, q.coordinates);
      assert_eq!((&p.name, p.serial, p.element), (&q.name, q.serial, q.element));
    }
    for idx in 0..3{
      assert_eq!(structure.connections.get_neighbors(idx), 
          expected.connections.get_neighbors(idx));
    }
    assert_eq!(structure.cell_offsets, expected.cell_offsets);
    assert_eq!(structure.space_group, Some("P 4".to_string()));
    assert_eq!(report, SymmetryReport{n_self_image: 1, ..Default::default()});

    // Without a unit cell, bonds to other cells are not added.
    raw_structure.cell_edges = Vec::new();
    let (structure, report) = raw_structure.build_structure(1e-12).unwrap();
    assert_eq!(count_bonds(&structure), 1);
    assert!(structure.connections.are_connected(0,2));
    assert_eq!(report.n_without_cell, 2);
    assert!(structure.cell_offsets.is_empty());

    // Without operators, bonds that use other operators are not added, and
    // the space group is kept.
    let mut raw_structure = raw(particles.clone(), Vec::new());
    raw_structure.bonds = bonds.clone();
    let (structure, report) = raw_structure.build_structure(1e-12).unwrap();
    assert_eq!(count_bonds(&structure), 2);
    assert_eq!(report.n_unknown_operator, 1);
    assert_eq!(structure.space_group, Some("P 4".to_string()));

    // With listed operators, a code must name one of them.
    let mut raw_structure = raw(particles, vec![SymmetryOperation::identity()]);
    raw_structure.bonds = bonds;
    assert_eq!(raw_structure.build_structure(1e-12).unwrap_err(),
        CluEError::SymmetryCodeUnknownOperator("test.cif".to_string(),
          "2_555".to_string(), 1));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_operator_errors(){
    let cell = vo_cell();
    let particles = vec![atom("A", Element::Carbon, [0.1, 0.2, 0.3], 1, 
        &cell)];
    let operators = |list: &[&str]| list.iter()
      .map(|s| SymmetryOperation::parse(s).unwrap())
      .collect::<Vec::<SymmetryOperation>>();

    let raw_structure = raw(particles.clone(), 
        operators(&["-x,-y,z", "-y,x,z"]));
    assert_eq!(raw_structure.build_structure(1e-12).unwrap_err(),
        CluEError::SymmetryOperatorsWithoutIdentity("test.cif".to_string()));

    // "-x,-y,z" after "-y,x,z" is "y,-x,z", which is missing.
    let raw_structure = raw(particles.clone(), 
        operators(&["x,y,z", "-x,-y,z", "-y,x,z"]));
    assert_eq!(raw_structure.build_structure(1e-12).unwrap_err(),
        CluEError::SymmetryOperatorsNotAGroup("test.cif".to_string(), 2, 3));

    let raw_structure = raw(particles.clone(),
        operators(&["x,y,z", "-x,-y,z", "-x,-y,z+1"]));
    assert_eq!(raw_structure.build_structure(1e-12).unwrap_err(),
        CluEError::SymmetryOperatorsRepeated("test.cif".to_string(), 2, 3));

    let mut raw_structure = raw(particles, p4());
    raw_structure.cell_edges = Vec::new();
    assert_eq!(raw_structure.build_structure(1e-12).unwrap_err(),
        CluEError::SymmetryWithoutCell("test.cif".to_string()));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_site_tolerance_merges_images(){
    let cell = vo_cell();
    // An atom 0.002 angstroms from the 4-fold axis: its images are 0.0028
    // and 0.004 angstroms apart.
    let dx = 0.002/16.644;
    let particles = vec![atom("C1", Element::Carbon, [dx, 0.0, 0.3], 1, 
        &cell)];
    let raw_structure = raw(particles, p4());

    let tolerance = site_tolerance(None);
    let (structure, report) = raw_structure.clone().build_structure(tolerance)
      .unwrap();
    assert_eq!(structure.bath_particles.len(), 1);
    assert!(report.near_image_labels.is_empty());

    let tolerance = site_tolerance(Some(0.001*ANGSTROM));
    let (structure, report) = raw_structure.build_structure(tolerance)
      .unwrap();
    assert_eq!(structure.bath_particles.len(), 4);
    assert_eq!(report.near_image_labels, ["\"C1\""]);

    // An atom 0.1 angstroms from the axis has 4 images, reported as close.
    let dx = 0.1/16.644;
    let particles = vec![atom("C2", Element::Carbon, [dx, 0.0, 0.3], 1, 
        &cell)];
    let (structure, report) = raw(particles, p4())
      .build_structure(site_tolerance(None)).unwrap();
    assert_eq!(structure.bath_particles.len(), 4);
    assert_eq!(report.near_image_labels, ["\"C2\""]);
  }
  //----------------------------------------------------------------------------
  // This function expands one general atom, "G", and one atom on the 4-fold
  // axis, "S", in P4, with the site symmetries `site_symmetry`; more general
  // atoms are added for longer lists.
  fn expand_with(site_symmetry: Vec::<Option<SiteSymmetry>>)
    -> Result<(Structure,SymmetryReport),CluEError>
  {
    let cell = vo_cell();
    let mut particles = vec![
      atom("G", Element::Carbon, [0.1, 0.2, 0.3], 1, &cell),
      atom("S", Element::Carbon, [0.5, 0.5, 0.3], 2, &cell),
    ];
    for ii in 2..site_symmetry.len(){
      particles.push(atom(&format!("G{}", ii), Element::Carbon, 
            [0.1, 0.2, 0.1*ii as f64], ii as u32 + 1, &cell));
    }
    let mut raw_structure = raw(particles, p4());
    raw_structure.site_symmetry = site_symmetry;
    raw_structure.build_structure(1e-12)
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_site_symmetry_check(){
    use SiteSymmetry::*;
    let mismatch = |atom: &str, n: usize, description: &str| Err(
        CluEError::SymmetryImageCountMismatch("test.cif".to_string(),
          format!("\"{}\"", atom), n, description.to_string()));

    // Orders and multiplicities that fit, and missing values.
    for site_symmetry in [vec![Some(Order(1)), Some(Order(4))],
      vec![Some(Multiplicity(4)), Some(Multiplicity(1))],
      vec![None, Some(Order(4))], vec![Some(Order(1))], Vec::new()]
    {
      assert!(expand_with(site_symmetry.clone()).is_ok(), "{:?}", 
          site_symmetry);
    }

    // Orders and multiplicities that do not fit.
    assert_eq!(expand_with(vec![Some(Order(4)), None]).map(|_| ()), 
        mismatch("G", 4, "its site-symmetry order 4, which gives 4/4 images \
with 4 symmetry operators"));
    assert_eq!(expand_with(vec![None, Some(Multiplicity(4))]).map(|_| ()), 
        mismatch("S", 1, "its site multiplicity 4"));

    // Ambiguous values that all fit as orders, as in the VO file, or all as
    // multiplicities.
    assert!(expand_with(vec![Some(Ambiguous(1)), Some(Ambiguous(4))]).is_ok());
    assert!(expand_with(vec![Some(Ambiguous(4)), Some(Ambiguous(1))]).is_ok());

    let ambiguous = |atom: &str, n: usize, v: usize| mismatch(atom, n, 
        &format!("its site symmetry value {}, read for every atom of the file \
either as the site-symmetry order (giving 4/{} images with 4 symmetry \
operators) or as the site multiplicity", v, v));

    // A value that fits neither.
    assert_eq!(expand_with(vec![Some(Ambiguous(1)), Some(Ambiguous(4)),
        Some(Ambiguous(2))]).map(|_| ()), ambiguous("G2", 4, 2));

    // Values that fit one reading each: G and S fit orders, G2 only a 
    // multiplicity.
    assert_eq!(expand_with(vec![Some(Ambiguous(1)), Some(Ambiguous(4)),
        Some(Ambiguous(4))]).map(|_| ()), ambiguous("G2", 4, 4));
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_screw_axis_in_oblique_cell(){
    // Space group P2_1 ("x,y,z" and "-x,y+1/2,-z") in a monoclinic cell,
    // with a bond across two faces of the cell.
    let cell = cell_edges_from_parameters(7.0, 9.0, 11.0, 90.0, 110.0, 90.0);
    let operators = ["x,y,z", "-x,y+1/2,-z"].iter()
      .map(|s| SymmetryOperation::parse(s).unwrap())
      .collect::<Vec::<SymmetryOperation>>();
    let f_a = [0.95, 0.97, 0.10];
    let f_b = [0.05, 0.02, 0.12];
    let mut raw_structure = raw(vec![
        atom("A", Element::Carbon, f_a, 1, &cell),
        atom("B", Element::Carbon, f_b, 2, &cell)], operators);
    raw_structure.cell_edges = cell.clone();
    raw_structure.bonds = vec![bond(0, 1, "1_555", "1_665")];
    let (structure, report) = raw_structure.build_structure(1e-12).unwrap();
    assert_eq!(report.expansion, Some((2,2)));

    // The images of the screw axis are (-x, y+1/2, -z) in the unit cell.
    let expected = [f_a, f_b, [0.05, 0.47, 0.90], [0.95, 0.52, 0.88]];
    assert_eq!(structure.bath_particles.len(), 4);
    for (idx, f_expected) in expected.iter().enumerate(){
      let f = fractional(&structure.bath_particles[idx].coordinates, &cell);
      for (x, y) in f.iter().zip(f_expected.iter()){
        assert!((x - y).abs() < 1e-12, "{} {:?}", idx, f);
      }
    }

    // Both bonds have the length of the bond in the file, which is to B in
    // the cell at (1,1,0): the cell edges, a = 7 and c = 11 at beta = 110
    // degrees, give |(0.1 a + 0.02 c cos(beta), 0.05 b, 0.02 c sin(beta))|.
    let beta = 110.0_f64.to_radians();
    let length = f64::sqrt((0.7 + 0.22*beta.cos()).powi(2) + 0.45_f64.powi(2)
        + (0.22*beta.sin()).powi(2));
    assert_eq!(count_bonds(&structure), 2);
    for (i, j) in [(0,1), (2,3)]{
      assert!(structure.connections.are_connected(i, j));
      let d = minimum_image_distance(&structure.bath_particles[i].coordinates,
          &structure.bath_particles[j].coordinates, &cell)/ANGSTROM;
      assert!((d - length).abs() < 1e-9, "{} {}", d, length);
    }
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_hexagonal_three_fold_axis(){
    // Space group P3 in a hexagonal cell, a = 10 angstroms.
    let cell = cell_edges_from_parameters(10.0, 10.0, 6.0, 90.0, 90.0, 120.0);
    let operators = ["x,y,z", "-y,x-y,z", "-x+y,-x,z"].iter()
      .map(|s| SymmetryOperation::parse(s).unwrap())
      .collect::<Vec::<SymmetryOperation>>();

    // A general position: 3 images at the same distance from the 3-fold
    // axis through the origin, 120 degrees apart.
    let mut raw_structure = raw(vec![atom("G", Element::Carbon,
        [0.2, 0.1, 0.3], 1, &cell)], operators.clone());
    raw_structure.cell_edges = cell.clone();
    let (structure, _report) = raw_structure.build_structure(1e-12).unwrap();
    assert_eq!(structure.bath_particles.len(), 3);
    let axis_offset = |idx: usize| {
      let f = fractional(&structure.bath_particles[idx].coordinates, &cell)
        .map(|x| x - x.round());
      let r = &cell[0].scale(f[0]) + &cell[1].scale(f[1]);
      Vector3D::from([r.x(), r.y(), 0.0])
    };
    let u = axis_offset(0);
    for idx in [1,2]{
      let v = axis_offset(idx);
      assert!((u.norm() - v.norm()).abs()/u.norm() < 1e-12);
      assert!((u.dot(&v)/(u.norm()*v.norm()) + 0.5).abs() < 1e-12);
    }

    // The 3-fold axis at (1/3, 2/3, z), written with four decimals as in
    // files: its images are about 1e-3 angstroms apart, so they are one
    // site with the default tolerance and three with 1e-4 angstroms.
    let mut raw_structure = raw(vec![atom("S", Element::Carbon,
        [0.3333, 0.6667, 0.3], 1, &cell)], operators);
    raw_structure.cell_edges = cell;
    let (structure, _report) = raw_structure.clone()
      .build_structure(site_tolerance(None)).unwrap();
    assert_eq!(structure.bath_particles.len(), 1);
    let (structure, report) = raw_structure
      .build_structure(1e-4*ANGSTROM).unwrap();
    assert_eq!(structure.bath_particles.len(), 3);
    assert_eq!(report.near_image_labels, ["\"S\""]);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_into_structure(){
    let cell = vo_cell();
    let particles = vec![
      atom("C5", Element::Carbon, [0.3544, 0.3544, 0.2530], 1, &cell),
      atom("V1", Element::Vanadium, [0.5, 0.5, 0.23265], 2, &cell),
    ];
    let structure = raw(particles, p4()).into_structure(site_tolerance(None))
      .unwrap();
    assert_eq!(structure.bath_particles.len(), 5);
  }
  //----------------------------------------------------------------------------
  // `overlapping_atoms()` against all pairs of images and all lattice
  // translations up to 2 cells, in a triclinic cell, with fractional
  // coordinates inside and outside [0,1).
  #[test]
  fn test_overlapping_atoms(){
    use rand::Rng;
    use rand_chacha::{rand_core::SeedableRng, ChaCha20Rng};
    let cell = cell_edges_from_parameters(10.0, 11.0, 12.0, 80.0, 95.0,
        105.0);
    let reciprocal = reciprocal_vectors(&cell).unwrap();
    let cutoff = 0.8*ANGSTROM;
    let n_atoms = 40;
    let mut rng = ChaCha20Rng::seed_from_u64(0);
    let images = (0..200).map(|_| (rng.gen_range(0..n_atoms),
          rng.gen_range(0..4), [0,1,2].map(|_| rng.gen_range(-0.5..1.5))))
      .collect::<Vec::<(usize,usize,[f64;3])>>();

    let mut expected = vec![false; n_atoms];
    for (idx, (atom, op, f)) in images.iter().enumerate(){
      for (other_atom, other_op, g) in images[idx+1..].iter(){
        if other_atom == atom || other_op == op{
          continue;
        }
        let mut closest = f64::INFINITY;
        for n in 0..125{
          let shift = [n/25 - 2, (n/5)%5 - 2, n%5 - 2];
          let d = [0,1,2].map(|ii| f[ii] - g[ii] + shift[ii] as f64);
          let r = &(&cell[0].scale(d[0]) + &cell[1].scale(d[1]))
            + &cell[2].scale(d[2]);
          closest = closest.min(r.norm());
        }
        if closest < cutoff{
          expected[*atom] = true;
          expected[*other_atom] = true;
        }
      }
    }
    let n_expected = expected.iter().filter(|&&o| o).count();
    assert!(n_expected > 5 && n_expected < n_atoms - 5, "{}", n_expected);
    assert_eq!(overlapping_atoms(&images, n_atoms, &cell, &reciprocal, 
          cutoff), expected);
  }
  //----------------------------------------------------------------------------
  // Test 7 of plan_pdb_symmetry.md: images of different atoms on top of
  // each other are an error if the operators come from a space group
  // symbol, and are reported otherwise.
  #[test]
  fn test_expand_overlapping_atoms(){
    let cell = vo_cell();
    let c5 = [0.3544, 0.3544, 0.2530];
    let v1 = [0.5, 0.5, 0.23265];
    let asymmetric = vec![atom("C5", Element::Carbon, c5, 1, &cell),
      atom("V1", Element::Vanadium, v1, 2, &cell)];
    // The asymmetric unit: nothing overlaps.
    let (_, report) = raw(asymmetric.clone(), p4()).build_structure(1e-12)
      .unwrap();
    assert!(report.overlapping_labels.is_empty());

    // The whole unit cell with the operators of P 4: the images of the four
    // carbons are on top of each other; V1 is on the 4-fold axis, so its
    // images are V1 itself.
    let (whole_cell, _) = raw(asymmetric, p4()).build_structure(1e-12)
      .unwrap();
    let whole_cell = whole_cell.bath_particles;
    assert_eq!(whole_cell.len(), 5);
    let (_, report) = raw(whole_cell.clone(), p4()).build_structure(1e-12)
      .unwrap();
    assert_eq!(report.overlapping_labels, ["\"C5\"", "\"C5\"", "\"C5\"",
        "\"C5\""]);
    let mut from_symbol = raw(whole_cell, p4());
    from_symbol.operators_from_symbol = true;
    assert_eq!(from_symbol.build_structure(1e-12).unwrap_err(),
        CluEError::SymmetryImagesOverlap("test.cif".to_string(), 4, 5, 0.5));

    // Disorder: C5B is 0.17 angstroms from the image of C5 under "-y,x,z".
    let c5b = [-0.3544 + 0.01, 0.3544, 0.2530];
    let disordered = vec![atom("C5", Element::Carbon, c5, 1, &cell),
      atom("C5B", Element::Carbon, c5b, 2, &cell),
      atom("V1", Element::Vanadium, v1, 3, &cell)];
    let (structure, report) = raw(disordered.clone(), p4())
      .build_structure(1e-12).unwrap();
    assert_eq!(structure.bath_particles.len(), 9);
    assert_eq!(report.overlapping_labels, ["\"C5\"", "\"C5B\""]);
    // Direct call of the message (AGENTS.md load/call check).
    report.print("test.cif", 1e-12);
    let mut from_symbol = raw(disordered, p4());
    from_symbol.operators_from_symbol = true;
    assert!(matches!(from_symbol.build_structure(1e-12),
        Err(CluEError::SymmetryImagesOverlap(_, 2, 3, _))));
  }
  //----------------------------------------------------------------------------
  // Test 10 of plan_pdb_symmetry.md: `Particle::symmetry_image`.
  #[test]
  fn test_symmetry_image(){
    let cell = vo_cell();
    let particles = vec![
      atom("C5", Element::Carbon, [0.3544, 0.3544, 0.2530], 1, &cell),
      atom("V1", Element::Vanadium, [0.5, 0.5, 0.23265], 2, &cell),
    ];
    // The identity is the third operator of the file, so the images of the
    // other operators are numbered in file order without it.
    let operators = ["-x, -y, z", "-y, x, z", "x, y, z", "y, -x, z"].iter()
      .map(|s| SymmetryOperation::parse(s).unwrap())
      .collect::<Vec::<SymmetryOperation>>();
    let (structure, _) = raw(particles.clone(), operators).build_structure(
        1e-12).unwrap();
    let images = structure.bath_particles.iter()
      .map(|p| (p.name.clone().unwrap(), p.symmetry_image))
      .collect::<Vec::<(String,Option<u32>)>>();
    // V1 is on the 4-fold axis: its only image is the identity image.
    let expected = [("C5", 0), ("V1", 0), ("C5", 1), ("C5", 2), ("C5", 3)]
      .map(|(name, k)| (name.to_string(), Some(k)));
    assert_eq!(images, expected);
    // The identity image of C5 is the atom of the file, the image 1 is
    // under "-x, -y, z" (moved into the cell), the image 3 under
    // "y, -x, z".
    let f = |idx: usize| fractional(&structure.bath_particles[idx].coordinates,
        &cell);
    let close = |a: [f64;3], b: [f64;3]| (0..3).all(|d| (a[d]-b[d]).abs()
        < 1e-12);
    assert!(close(f(0), [0.3544, 0.3544, 0.2530]));
    assert!(close(f(2), [1.0-0.3544, 1.0-0.3544, 0.2530]));
    assert!(close(f(4), [0.3544, 1.0-0.3544, 0.2530]));

    // Without expansion (only the identity): `None`.
    let (structure, _) = raw(particles, vec![SymmetryOperation::parse(
          "x,y,z").unwrap()]).build_structure(1e-12).unwrap();
    assert!(structure.bath_particles.iter().all(|p| p.symmetry_image
          .is_none()));
  }
  //----------------------------------------------------------------------------
}
//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
