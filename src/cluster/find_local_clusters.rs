//! The cluster selection of local cluster correlation expansion (LCCE),
//! G. Jeschke, "Quantitative Simulation of Dynamical Decoupling by Local
//! Cluster Correlation Expansion", preprint (2026), 
//! DOI 10.21203/rs.3.rs-11846201/v1.
//!
//! For each bath spin, n-LCCE uses one cluster, the spin and its n-1 nearest
//! neighbors; Eq. (4) divides out the correlations that several of these 
//! local clusters share, and Eq. (5) adds the spin pairs that are in no 
//! local cluster. Here, the set of the connected subclusters of all local 
//! clusters, each taken once, and of all connected pairs goes into the 
//! ordinary CCE: every correlation then enters the product once, which is
//! what the division in Eq. (4) does.
//!
//! Three things are more general than in the paper: the vertices are blocks
//! of spins (pCCE), the pair cost need not be the distance (`Localizer`), and
//! each block can have several local clusters
//! (`cluster_expansion.clustering.local.number`, and ties).
use crate::clue_errors::CluEError;
use crate::clue_println;
use crate::cluster::{
  adjacency::AdjacencyList,
  build_adjacency_list::are_spins_eligible,
  Cluster,
  cluster_set::ClusterSet,
  find_clusters::find_clusters,
  partition::PartitionTable,
};
use crate::config::{Config,LocalClustering,Localizer};
use crate::math;
use crate::quantum::tensors::HamiltonianTensors;
use crate::structure::Structure;

use rayon::prelude::*;
use std::cmp::{Ordering,Reverse};
use std::collections::{BinaryHeap,HashSet};

// A warning is printed if a block has more local clusters than this. Their
// number is not limited: ties of k equivalent neighbors for m places give
// k!/(m!(k-m)!) local clusters.
const MANY_LOCAL_CLUSTERS: usize = 100;

//------------------------------------------------------------------------------
/// This function returns the block clusters of local CCE with up to 
/// `max_cluster_size` blocks: the connected subclusters of the local 
/// clusters (`find_local_clusters()`), and every connected pair of blocks,
/// each cluster once.
/// Like `find_clusters()`, the set has `max_cluster_size + 1` sizes, of
/// which the first holds the empty cluster only.
pub fn find_local_cluster_set(block_adjacency_list: &AdjacencyList,
    partition_table: &PartitionTable, tensors: &HamiltonianTensors, 
    structure: &Structure, config: &Config, settings: &LocalClustering,
    max_cluster_size: usize) -> Result<ClusterSet,CluEError>
{
  let local_clusters = find_local_clusters(block_adjacency_list, 
      partition_table, tensors, structure, config, settings, 
      max_cluster_size)?;

  let n_many = local_clusters.iter()
    .filter(|clusters| clusters.len() > MANY_LOCAL_CLUSTERS).count();
  let n_max = local_clusters.iter().map(|clusters| clusters.len()).max()
    .unwrap_or(0);

  // Blocks that are close to each other often have the same local cluster.
  let distinct = math::unique(local_clusters.into_iter().flatten()
      .collect::<Vec::<Vec::<usize>>>());
  clue_println!("Found {} distinct local clusters (localizer: {}).", 
      distinct.len(), settings.localizer);
  if n_many > 0{
    clue_println!("Warning: {} blocks have more than {} local clusters each \
(at most {}), because clusters with the same cost are all used.", n_many, 
        MANY_LOCAL_CLUSTERS, n_max);
  }

  build_local_cluster_set(&distinct, block_adjacency_list, max_cluster_size)
}
//------------------------------------------------------------------------------
/// This function returns the local clusters of each bath block: sets of the 
/// block and `max_cluster_size - 1` of its neighbors, as sorted block 
/// indices.
/// The cost of a set is the sum of the costs from the block to each of its 
/// neighbors, and the sets of the `settings.number` lowest unique costs are
/// returned; for `number = 1`, these are the lowest-cost neighbors, with
/// every choice if several are equal within `settings.tolerance`.
/// Only blocks that could be connected (`are_spins_eligible()`) are
/// neighbors. A block with fewer of them than needed has one local cluster,
/// with all of them.
pub fn find_local_clusters(block_adjacency_list: &AdjacencyList,
    partition_table: &PartitionTable, tensors: &HamiltonianTensors, 
    structure: &Structure, config: &Config, settings: &LocalClustering,
    max_cluster_size: usize) -> Result<Vec::<Vec::<Vec::<usize>>>,CluEError>
{
  if max_cluster_size == 0{
    return Ok(Vec::<Vec::<Vec::<usize>>>::new());
  }

  // Block 0 is the central spin.
  let blocks = block_adjacency_list.get_active_vertices().into_iter()
    .filter(|&block| block != 0).collect::<Vec::<usize>>();

  let find = |&block: &usize| -> Result<Vec::<Vec::<usize>>,CluEError>{
    let mut neighbors = Vec::<(f64,usize)>::with_capacity(blocks.len());
    for &other in blocks.iter(){
      if other == block{ continue; }
      if let Some(cost) = get_block_cost(
          &partition_table.block_to_elements[block],
          &partition_table.block_to_elements[other],
          settings.localizer, tensors, structure, config)?
      {
        neighbors.push((cost,other));
      }
    }
    neighbors.sort_by(|a,b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));

    let costs = neighbors.iter().map(|(cost,_)| *cost)
      .collect::<Vec::<f64>>();
    let sets = find_lowest_cost_sets(&costs, 
        usize::min(max_cluster_size - 1, costs.len()), settings.number,
        settings.tolerance);

    Ok(sets.into_iter().map(|set| {
      let mut cluster = set.into_iter().map(|ii| neighbors[ii].1)
        .collect::<Vec::<usize>>();
      cluster.push(block);
      cluster.sort();
      cluster
    }).collect())
  };

  if config.run_in_parallel == Some(true){
    blocks.par_iter().map(find).collect()
  }else{
    blocks.iter().map(find).collect()
  }
}
//------------------------------------------------------------------------------
// This function returns the cost between two blocks with the spins 
// `spins_a` and `spins_b` (tensor indices): the lowest cost of the pairs of
// a spin of each block that could be neighbors (`are_spins_eligible()`).
// It returns `None` if there is no such pair.
fn get_block_cost(spins_a: &[usize], spins_b: &[usize], localizer: Localizer,
    tensors: &HamiltonianTensors, structure: &Structure, config: &Config)
  -> Result<Option<f64>,CluEError>
{
  let mut block_cost: Option<f64> = None;
  for &idx0 in spins_a.iter(){
    for &idx1 in spins_b.iter(){
      if !are_spins_eligible(idx0,idx1,tensors,config){ continue; }
      let cost = get_pair_cost(idx0,idx1,localizer,tensors,structure)?;
      block_cost = Some(match block_cost{
        Some(lowest) => lowest.min(cost),
        None => cost,
      });
    }
  }
  Ok(block_cost)
}
//------------------------------------------------------------------------------
// This function returns the cost of the spins with tensor indices `idx0` and
// `idx1`: their distance (m), or 1/b (1/Hz) with b = |D_xx + D_yy| 
// (as in `are_spins_neighbors()`). Without a coupling, 1/b is infinite.
fn get_pair_cost(idx0: usize, idx1: usize, localizer: Localizer,
    tensors: &HamiltonianTensors, structure: &Structure) 
  -> Result<f64,CluEError>
{
  let cost = match localizer{
    Localizer::Distance => {
      let bath_idx0 = structure.get_bath_index_of_nth_active(idx0)?;
      let bath_idx1 = structure.get_bath_index_of_nth_active(idx1)?;
      let r0 = &structure.bath_particles[bath_idx0].coordinates;
      let r1 = &structure.bath_particles[bath_idx1].coordinates;
      (r1 - r0).norm()
    },
    Localizer::CouplingXXYY => match tensors.spin2_tensors.get(idx0,idx1){
      Some(dipdip) => 1.0/( dipdip.xx() + dipdip.yy() ).abs(),
      None => f64::INFINITY,
    },
  };
  // A NaN could not be compared; it is the last choice.
  if cost.is_nan(){
    return Ok(f64::INFINITY);
  }
  Ok(cost)
}
//------------------------------------------------------------------------------
// `CandidateSet` is a set of indices into a list of costs, sorted, with the
// sum of their costs. It is ordered by cost, and then by indices.
#[derive(Debug,Clone)]
struct CandidateSet{
  cost: f64,
  indices: Vec::<usize>,
}
impl CandidateSet{
  fn new(indices: Vec::<usize>, costs: &[f64]) -> Self{
    let cost = indices.iter().map(|&ii| costs[ii]).sum::<f64>();
    CandidateSet{cost, indices}
  }
}
impl Ord for CandidateSet{
  fn cmp(&self, other: &Self) -> Ordering{
    self.cost.total_cmp(&other.cost)
      .then_with(|| self.indices.cmp(&other.indices))
  }
}
impl PartialOrd for CandidateSet{
  fn partial_cmp(&self, other: &Self) -> Option<Ordering>{
    Some(self.cmp(other))
  }
}
impl PartialEq for CandidateSet{
  fn eq(&self, other: &Self) -> bool{ self.cmp(other) == Ordering::Equal }
}
impl Eq for CandidateSet{}
//------------------------------------------------------------------------------
// This function returns the sets of `size` entries of `costs` whose summed
// costs are among the `number` lowest unique sums, as sorted indices.
// `costs` must be sorted, not negative, and not NaN.
// A sum c is equal to the lowest sum c0 of its group if 
// c - c0 <= tolerance*c; two infinite sums are equal.
//
// The sets are visited in the order of their sums with a priority queue. The
// first is {0, ..., size-1}, and a visited set adds the sets in which one
// index is one larger. Their sums are not lower, since `costs` is sorted, and
// every set is reached this way, so no set is visited too late.
fn find_lowest_cost_sets(costs: &[f64], size: usize, number: usize, 
    tolerance: f64) -> Vec::<Vec::<usize>>
{
  let mut sets = Vec::<Vec::<usize>>::new();
  if size > costs.len() || number == 0{
    return sets;
  }

  let first = (0..size).collect::<Vec::<usize>>();
  let mut seen = HashSet::<Vec::<usize>>::from([first.clone()]);
  let mut queue = BinaryHeap::from([
      Reverse(CandidateSet::new(first,costs))]);

  let mut n_unique = 0;
  let mut lowest = 0.0;
  while let Some(Reverse(set)) = queue.pop(){
    // An infinite sum would pass the second check for every `lowest`.
    let is_equal = set.cost == lowest || (set.cost.is_finite()
      && set.cost - lowest <= tolerance*set.cost);
    if n_unique == 0 || !is_equal{
      if n_unique == number{ break; }
      n_unique += 1;
      lowest = set.cost;
    }

    for ii in 0..size{
      let next = set.indices[ii] + 1;
      let end = set.indices.get(ii+1).copied().unwrap_or(costs.len());
      if next == end{ continue; }
      let mut indices = set.indices.clone();
      indices[ii] = next;
      if seen.insert(indices.clone()){
        queue.push(Reverse(CandidateSet::new(indices,costs)));
      }
    }
    sets.push(set.indices);
  }

  sets
}
//------------------------------------------------------------------------------
// This function returns the set of the empty cluster, every active block,
// every connected pair of blocks (the remote pairs of Eq. (5), and those
// that are in a local cluster), and the connected subclusters of the
// `local_clusters` (sorted block indices), each cluster once.
// The clusters of each size are sorted: saved batches of signals are matched 
// to clusters by their position, so the order must be the same in each run.
fn build_local_cluster_set(local_clusters: &[Vec::<usize>], 
    block_adjacency_list: &AdjacencyList, max_cluster_size: usize)
  -> Result<ClusterSet,CluEError>
{
  // The empty cluster, the blocks, and the connected pairs.
  let start_set = find_clusters(block_adjacency_list, 
      usize::min(max_cluster_size,2))?;
  let mut cluster_sets = start_set.clusters.into_iter()
    .map(|clusters| clusters.into_iter().map(|c| c.vertices)
        .collect::<HashSet::<Vec::<usize>>>())
    .collect::<Vec::<HashSet::<Vec::<usize>>>>();
  cluster_sets.resize(max_cluster_size + 1, HashSet::new());

  for local_cluster in local_clusters.iter(){
    // The graph of the local cluster, whose vertex ii is local_cluster[ii].
    let mut graph = AdjacencyList::active_with_capacity(local_cluster.len());
    for (ii, &block0) in local_cluster.iter().enumerate(){
      for (jj, &block1) in local_cluster.iter().enumerate().skip(ii + 1){
        if block_adjacency_list.are_connected(block0,block1){
          graph.connect(ii,jj);
        }
      }
    }

    let subclusters = find_clusters(&graph, local_cluster.len())?.clusters;
    for (size, clusters) in subclusters.into_iter().enumerate().skip(3){
      for cluster in clusters.into_iter(){
        // `local_cluster` is sorted, so the block indices are as well.
        cluster_sets[size].insert(cluster.vertices.iter()
            .map(|&ii| local_cluster[ii]).collect());
      }
    }
  }

  Ok(ClusterSet::from(cluster_sets.into_iter().map(|set| {
    let mut clusters = set.into_iter().collect::<Vec::<Vec::<usize>>>();
    clusters.sort();
    clusters.into_iter().map(Cluster::from).collect()
  }).collect()))
}
//------------------------------------------------------------------------------


#[cfg(test)]
mod tests{
  use super::*;
  use crate::cluster::{
    build_adjacency_list::build_adjacency_list,
    partition::{
      expand_block_clusters, get_partition_table, partition_system,
    },
  };
  use crate::io::FromTOMLString;
  use crate::space_3d::Vector3D;

  use rand_chacha::{rand_core::SeedableRng, ChaCha20Rng};

  //----------------------------------------------------------------------------
  // This function returns the lowest-cost sets by brute force: all sets of
  // `size` entries, sorted by cost and grouped as in the documentation of 
  // `find_lowest_cost_sets()`.
  fn brute_force_sets(costs: &[f64], size: usize, number: usize, 
      tolerance: f64) -> Vec::<Vec::<usize>>
  {
    let mut all = (0..1_usize << costs.len())
      .filter(|bits| bits.count_ones() as usize == size)
      .map(|bits| CandidateSet::new(
            (0..costs.len()).filter(|ii| bits >> ii & 1 == 1).collect(), costs))
      .collect::<Vec::<CandidateSet>>();
    all.sort();
    let mut out = Vec::<Vec::<usize>>::new();
    let mut unique = Vec::<f64>::new();
    for set in all.into_iter(){
      if unique.last().is_none_or(|&c0| set.cost - c0 > tolerance*set.cost){
        unique.push(set.cost);
      }
      if unique.len() > number{ break; }
      out.push(set.indices);
    }
    out
  }
  //----------------------------------------------------------------------------
  // The example of plan_lcce.md: cluster costs 2, 2, 3, 4, 4, 5. Clusters of
  // one neighbor have the costs of the neighbors.
  #[test]
  fn test_find_lowest_cost_sets_counts_unique_costs(){
    let costs = [2.0,2.0,3.0,4.0,4.0,5.0];
    for (number, n_sets) in [(0,0),(1,2),(2,3),(3,5),(4,6),(5,6)]{
      let sets = find_lowest_cost_sets(&costs,1,number,1e-12);
      let expected = (0..n_sets).map(|ii| vec![ii])
        .collect::<Vec::<Vec::<usize>>>();
      assert_eq!(sets, expected, "number = {}", number);
    }
  }
  //----------------------------------------------------------------------------
  // Two of the neighbors at 1.6, 2.4, 2.5, 2.9 and 3.5 have the summed costs
  // 4.0 (ab), 4.1 (ac), 4.5 (ad), 4.9 (bc), 5.1 (ae), ...
  #[test]
  fn test_find_lowest_cost_sets_sums_the_costs(){
    let costs = [1.6,2.4,2.5,2.9,3.5];
    let sets = find_lowest_cost_sets(&costs,2,5,1e-12);
    assert_eq!(sets, vec![vec![0,1],vec![0,2],vec![0,3],vec![1,2],vec![0,4]]);
  }
  //----------------------------------------------------------------------------
  #[test]
  fn test_find_lowest_cost_sets_matches_brute_force(){
    use rand::Rng;
    let mut rng = ChaCha20Rng::seed_from_u64(0);
    for _trial in 0..200{
      // Small integers give many ties.
      let mut costs = (0..rng.gen_range(1..9))
        .map(|_| rng.gen_range(1..7) as f64).collect::<Vec::<f64>>();
      costs.sort_by(f64::total_cmp);
      for size in 0..=costs.len(){
        for number in 1..5{
          for tolerance in [0.0, 1e-12, 0.2]{
            assert_eq!(find_lowest_cost_sets(&costs,size,number,tolerance),
                brute_force_sets(&costs,size,number,tolerance),
                "{:?} {} {} {}", costs, size, number, tolerance);
          }
        }
      }
    }
  }
  //----------------------------------------------------------------------------
  // The tolerance is relative, and is measured from the lowest cost of a
  // group, not from the previous cost.
  #[test]
  fn test_find_lowest_cost_sets_tolerance(){
    for unit in [1.0, 1e-10, 1e10]{
      let costs = [1.0*unit, 1.0009*unit, 1.0018*unit];
      let sets = |number, tolerance| 
        find_lowest_cost_sets(&costs,1,number,tolerance).len();
      assert_eq!(sets(1,1e-12), 1);
      assert_eq!(sets(1,1e-3), 2);
      assert_eq!(sets(2,1e-3), 3);
      assert_eq!(sets(1,2e-3), 3);
    }
    // An infinite cost is used only after all finite ones, and two infinite
    // costs are equal.
    let costs = [1.0, f64::INFINITY, f64::INFINITY];
    assert_eq!(find_lowest_cost_sets(&costs,1,1,1e-12).len(), 1);
    assert_eq!(find_lowest_cost_sets(&costs,1,2,1e-12).len(), 3);
  }
  //----------------------------------------------------------------------------
  // The clusters of a graph 1-2-3-4  5-6, with the local clusters {1,2,3} and
  // {1,2,4}. {1,2,4} and {1,4}, {2,4} are not connected; 3-4 and 5-6 are
  // remote pairs.
  #[test]
  fn test_build_local_cluster_set(){
    let mut graph = AdjacencyList::with_capacity(7);
    for (a,b) in [(1,2),(2,3),(3,4),(5,6)]{
      graph.connect(a,b);
    }
    let set = build_local_cluster_set(&[vec![1,2,3],vec![1,2,4]],&graph,4)
      .unwrap();
    let vertices = set.clusters.iter()
      .map(|clusters| clusters.iter().map(|c| c.vertices.clone()).collect())
      .collect::<Vec::<Vec::<Vec::<usize>>>>();
    assert_eq!(vertices, vec![
        vec![vec![]],
        vec![vec![1],vec![2],vec![3],vec![4],vec![5],vec![6]],
        vec![vec![1,2],vec![2,3],vec![3,4],vec![5,6]],
        vec![vec![1,2,3]],
        vec![],
    ]);
    for (clusters, indices) in set.clusters.iter()
      .zip(set.cluster_indices.iter())
    {
      assert_eq!(clusters.len(), indices.len());
    }

    // Without pairs, and without spins.
    for (max_size, n_clusters) in [(0,vec![1]),(1,vec![1,6])]{
      let set = build_local_cluster_set(&[],&graph,max_size).unwrap();
      assert_eq!(set.clusters.iter().map(|c| c.len())
          .collect::<Vec::<usize>>(), n_clusters);
    }
  }
  //----------------------------------------------------------------------------
  // `TestBath` is the bath of TEMPO, 18 1H and one 14N, with `clustering` as
  // the lines of [cluster_expansion.clustering].
  struct TestBath{
    config: Config,
    structure: Structure,
    tensors: HamiltonianTensors,
    partition_table: PartitionTable,
    graph: AdjacencyList,
  }
  impl TestBath{
    //--------------------------------------------------------------------------
    fn new(clustering: &str) -> Self{
      let config = Config::from_toml_string(&format!(r##"
        structure.file = "./assets/TEMPO.pdb"
        central_spin.position = [28,29]
        structure.radius = 73.5676
        conditions.magnetic_field = 1.2
        structure.replicate_unit_cell = false
        pulse_sequence.sequence = "hahn"
        pulse_sequence.tau_increments = [1e-2]
        pulse_sequence.number_timepoints = [101]
        [cluster_expansion.clustering]
        {}
        "##, clustering)).unwrap();
      Self::from_config(config, |_| ())
    }
    //--------------------------------------------------------------------------
    // `edit` changes the structure before the tensors are built.
    fn from_config(config: Config, edit: impl Fn(&mut Structure)) -> Self{
      let mut rng = ChaCha20Rng::seed_from_u64(0);
      let mut structure = Structure::build_structure(&mut rng, &config)
        .unwrap();
      structure.map_nth_active_to_reference_indices();
      edit(&mut structure);
      let tensors = HamiltonianTensors::generate(&mut rng, &structure, &config)
        .unwrap();
      let spin_graph = build_adjacency_list(&tensors,&structure,&config)
        .unwrap();
      let partition_table = get_partition_table(&mut rng,&spin_graph,&tensors,
          &structure,&config).unwrap();
      let graph = partition_system(&spin_graph,&partition_table).unwrap();
      TestBath{config, structure, tensors, partition_table, graph}
    }
    //--------------------------------------------------------------------------
    fn local_clusters(&self, settings: &LocalClustering, size: usize) 
      -> Vec::<Vec::<Vec::<usize>>>
    {
      find_local_clusters(&self.graph,&self.partition_table,&self.tensors,
          &self.structure,&self.config,settings,size).unwrap()
    }
    //--------------------------------------------------------------------------
    fn cluster_set(&self, settings: &LocalClustering, size: usize) 
      -> ClusterSet
    {
      find_local_cluster_set(&self.graph,&self.partition_table,&self.tensors,
          &self.structure,&self.config,settings,size).unwrap()
    }
    //--------------------------------------------------------------------------
    fn position(&self, spin: usize) -> &Vector3D{
      let idx = self.structure.get_bath_index_of_nth_active(spin).unwrap();
      &self.structure.bath_particles[idx].coordinates
    }
    //--------------------------------------------------------------------------
    fn nitrogen(&self) -> usize{
      (1..self.tensors.len())
        .find(|&n| self.tensors.spin_multiplicities[n] == 3).unwrap()
    }
    //--------------------------------------------------------------------------
  }
  //----------------------------------------------------------------------------
  fn sorted_clusters(set: &ClusterSet) -> Vec::<Vec::<Vec::<usize>>>{
    set.clusters.iter().map(|clusters| {
      let mut vertices = clusters.iter().map(|c| c.vertices.clone())
        .collect::<Vec::<Vec::<usize>>>();
      vertices.sort();
      vertices
    }).collect()
  }
  //----------------------------------------------------------------------------
  // With number = 1 and the distance, the local cluster of each proton is the
  // proton and its nearest protons, as in the paper. The 14N is closer to 
  // many protons than other protons are, but cannot be connected to them, so
  // it takes no place; it has no neighbors itself.
  #[test]
  fn test_local_clusters_are_the_nearest_protons(){
    let bath = TestBath::new("");
    let nitrogen = bath.nitrogen();
    let settings = LocalClustering::default();
    for size in 1..6{
      let local_clusters = bath.local_clusters(&settings,size);
      assert_eq!(local_clusters.len(), 19);
      for (ii, clusters) in local_clusters.iter().enumerate(){
        let spin = ii + 1;
        assert_eq!(clusters.len(), 1);
        if spin == nitrogen{
          assert_eq!(clusters[0], vec![nitrogen]);
          continue;
        }
        let distance = |n: usize| 
          (bath.position(n) - bath.position(spin)).norm();
        let mut protons = (1..=19).filter(|&n| n != nitrogen)
          .collect::<Vec::<usize>>();
        protons.sort_by(|&a,&b| distance(a).total_cmp(&distance(b)));
        protons.truncate(size);
        protons.sort();
        assert_eq!(clusters[0], protons);
      }
    }
  }
  //----------------------------------------------------------------------------
  // The localizer "coupling_xx_yy" takes the protons with the strongest
  // couplings.
  #[test]
  fn test_local_clusters_of_the_coupling(){
    let bath = TestBath::new("");
    let nitrogen = bath.nitrogen();
    let settings = LocalClustering{localizer: Localizer::CouplingXXYY,
      ..LocalClustering::default()};
    let mut differs = false;
    let nearest = bath.local_clusters(&LocalClustering::default(),3);
    for (ii, clusters) in bath.local_clusters(&settings,3).iter().enumerate(){
      let spin = ii + 1;
      if spin == nitrogen{ continue; }
      let b = |n: usize| {
        let d = bath.tensors.spin2_tensors.get(spin,n).unwrap();
        (d.xx() + d.yy()).abs()
      };
      let mut protons = (1..=19).filter(|&n| n != nitrogen && n != spin)
        .collect::<Vec::<usize>>();
      protons.sort_by(|&m,&n| b(n).total_cmp(&b(m)));
      let mut expected = vec![spin, protons[0], protons[1]];
      expected.sort();
      assert_eq!(*clusters, vec![expected]);
      differs |= *clusters != nearest[ii];
    }
    assert!(differs);
  }
  //----------------------------------------------------------------------------
  // Protons 2 to 5 are at the same distance from proton 1 (a square with
  // proton 1 in its center): all choices of the neighbors are used.
  #[test]
  fn test_ties_give_all_local_clusters(){
    let clean = TestBath::new("");
    let protons = (1..=19).filter(|&n| n != clean.nitrogen())
      .collect::<Vec::<usize>>();
    let place = |structure: &mut Structure| {
      for (ii, (x,y)) in [(0.0,0.0),(1.0,0.0),(-1.0,0.0),(0.0,1.0),(0.0,-1.0)]
        .iter().enumerate()
      {
        let idx = structure.get_bath_index_of_nth_active(protons[ii]).unwrap();
        structure.bath_particles[idx].coordinates 
          = Vector3D::from([2e-10*x + 5e-9, 2e-10*y, 0.0]);
      }
    };
    let bath = TestBath::from_config(clean.config.clone(), place);
    let settings = LocalClustering::default();

    for (size, n_choices) in [(2,4),(3,6),(4,4),(5,1)]{
      let clusters = &bath.local_clusters(&settings,size)[protons[0] - 1];
      assert_eq!(clusters.len(), n_choices, "{}", size);
      for cluster in clusters.iter(){
        assert_eq!(cluster.len(), size);
        assert!(cluster.contains(&protons[0]));
        assert!(cluster.iter().all(|n| protons[..5].contains(n)));
      }
      assert_eq!(math::unique(clusters.clone()).len(), n_choices);
    }
  }
  //----------------------------------------------------------------------------
  // Local CCE with pairs has every pair of CCE, in the same order.
  #[test]
  fn test_2_lcce_clusters_equal_2_cce_clusters(){
    for clustering in ["", "pair_cutoffs.distance = 3.0", 
      "partitioning = \"rotors\""]
    {
      let bath = TestBath::new(clustering);
      let global = find_clusters(&bath.graph,2).unwrap();
      let local = bath.cluster_set(&LocalClustering::default(),2);
      assert_eq!(local, global, "{}", clustering);
    }
  }
  //----------------------------------------------------------------------------
  // The LCCE clusters are clusters of CCE with the same cutoffs, and every
  // connected subcluster of a cluster is in the set. With a `number` that
  // includes every set of neighbors, they are all clusters of CCE.
  #[test]
  fn test_local_clusters_and_global_clusters(){
    for clustering in ["", "pair_cutoffs.distance = 3.0"]{
      let bath = TestBath::new(clustering);
      let global = sorted_clusters(&find_clusters(&bath.graph,3).unwrap());
      let mut previous = 0;
      for number in [1,2,5]{
        let settings = LocalClustering{number, ..LocalClustering::default()};
        let local = bath.cluster_set(&settings,3);
        assert_eq!(local.len(), 4);
        for (size, clusters) in sorted_clusters(&local).iter().enumerate(){
          for cluster in clusters.iter(){
            assert!(global[size].binary_search(cluster).is_ok());
          }
        }
        assert!(local.clusters[3].len() < global[3].len());
        assert!(local.clusters[3].len() > previous);
        previous = local.clusters[3].len();
      }
      // 17 other protons give at most 136 pairs of neighbors.
      let settings = LocalClustering{number: 136, 
        ..LocalClustering::default()};
      assert_eq!(sorted_clusters(&bath.cluster_set(&settings,3)), global);
    }
  }
  //----------------------------------------------------------------------------
  // The methyl groups are blocks. With max_cluster_size = the number of 
  // blocks, LCCE is CCE.
  #[test]
  fn test_blocks_are_not_divided(){
    let bath = TestBath::new("partitioning = \"rotors\"");
    let n_blocks = bath.partition_table.number_blocks() - 1;
    assert!(n_blocks < 19);
    let settings = LocalClustering::default();

    // The clusters of all sizes, with n = the number of blocks.
    let global = find_clusters(&bath.graph,n_blocks).unwrap();
    let local = bath.cluster_set(&settings,n_blocks);
    assert_eq!(sorted_clusters(&local), sorted_clusters(&global));

    // A larger max_cluster_size than the bath has blocks gives empty sizes.
    let larger = bath.cluster_set(&settings,n_blocks + 2);
    assert_eq!(larger.len(), n_blocks + 3);
    assert!(larger.clusters[n_blocks + 2].is_empty());

    // Each expanded cluster holds all spins of a block, or none.
    let expanded = expand_block_clusters(bath.cluster_set(&settings,3),
        &bath.partition_table).unwrap();
    let mut n_methyl = 0;
    for cluster in expanded.clusters.iter().flatten(){
      for spins in bath.partition_table.block_to_elements.iter(){
        let n = spins.iter().filter(|s| cluster.vertices.contains(s)).count();
        assert!(n == 0 || n == spins.len());
        n_methyl += (n == 3) as usize;
      }
    }
    assert!(n_methyl > 0);
  }
  //----------------------------------------------------------------------------
  // The serial and the parallel search give the same clusters.
  #[test]
  fn test_parallel_and_serial_search_are_equal(){
    let mut bath = TestBath::new("");
    let settings = LocalClustering{number: 2, ..LocalClustering::default()};
    bath.config.run_in_parallel = Some(true);
    let parallel = bath.cluster_set(&settings,4);
    bath.config.run_in_parallel = Some(false);
    assert_eq!(bath.cluster_set(&settings,4), parallel);
  }
  //----------------------------------------------------------------------------
}
