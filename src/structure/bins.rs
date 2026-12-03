use crate::space_3d::Vector3D;
use crate::structure::particle::Particle;

use std::collections::HashMap;

// This module sorts particles into cubic bins, so that the particles 
// within a distance of a particle are found among those of 27 bins
// (`Structure::extend_structure()` clash checks, `Structure::infer_bonds()`).

//------------------------------------------------------------------------------
// This function returns the cubic bin, with edge `bin_size`, 
// that contains `r`.
fn bin_of(r: &Vector3D, bin_size: f64) -> [i64;3]{
  [ (r.x()/bin_size).floor() as i64,
    (r.y()/bin_size).floor() as i64,
    (r.z()/bin_size).floor() as i64 ]
}
//------------------------------------------------------------------------------
// This function sorts the particles with indices `indices` into cubic bins
// with edge `bin_size`, so that particles closer than `bin_size` are 
// in the same or neighboring bins.
pub(crate) fn bin_particles(particles: &[Particle], indices: &[usize],
    bin_size: f64)
  -> HashMap::<[i64;3],Vec::<usize>>
{
  let mut bins = HashMap::<[i64;3],Vec::<usize>>::new();
  for &idx in indices.iter(){
    bins.entry(bin_of(&particles[idx].coordinates, bin_size))
      .or_default().push(idx);
  }
  bins
}
//------------------------------------------------------------------------------
// This function returns the indices of the particles in `bins` that are
// in the bin containing `r` or in its 26 neighboring bins.
pub(crate) fn neighbor_bin_particles<'a>(
    bins: &'a HashMap::<[i64;3],Vec::<usize>>, r: &Vector3D, bin_size: f64) -> impl Iterator<Item = usize> + 'a
{
  let [ix,iy,iz] = bin_of(r, bin_size);
  (-1..=1).flat_map(move |dx| (-1..=1).flat_map(move |dy| 
      (-1..=1).map(move |dz| [ix + dx, iy + dy, iz + dz])))
    .filter_map(move |bin| bins.get(&bin))
    .flat_map(|indices| indices.iter().copied())
}
//------------------------------------------------------------------------------
