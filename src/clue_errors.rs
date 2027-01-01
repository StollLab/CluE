use crate::config::toml_keys::*;
use serde::Serialize;
use std::fmt;

/// `CluEError` contains the possible errors.
// After adding a new error, please update fmt() below as well.
#[derive(PartialEq,Debug,Clone,Serialize)]
pub enum CluEError{
  AllSignalsNotSameLength(String),
  AllVectorsNotSameLength(String),
  AmbiguousConectSerial(String,usize,usize,String,bool),
  AmbiguousSpaceGroupSymbol(String,String,String),
  AnalyticCCEPairNotSpinHalf(String,usize,usize,usize,usize),
  AnalyticCCEPairZeemanMismatch(String,usize,usize,f64),
  BondsAreNotDefined(String),
  BothStevensAndIST,
  CannotAddPointToGrid(usize,usize),
  CannotConvertSerialToIndex(u32),
  CannotCreateDir(String,String),
  CannotDiagonalizeHamiltonian(String),
  CannotDiagonalizeOperator(String),
  CannotExpandBlockClusters,
  CannotFindCellID(usize),
  CannotFindSpinOp(String),
  CannotFindParticleForRefIndex(usize),
  CannotFindBathIndexFromRefIndex(usize),
  CannotFindRefIndexFromBathIndex(usize),
  CannotFindRefIndexFromNthActive(usize),
  CannotNormalizeVector,
  CannotAverageResonanceFrequency(f64),
  CannotCreateFile(String,String),
  CannotOpenFile(String,String),
  CannotReadStructureWeights(String,usize,String),
  CannotParseCellType(String),
  CannotParseClusterMethod(String),
  CannotParseElement(String),
  CannotParseGridEntry(String,usize,String),
  CannotParseLine(String),
  CannotParseLineInFile(String,usize,String),
  CannotParseManifest(String,String),
  CannotParseSignalEntry(String,usize,String),
  CannotParseIsotope(String),
  CannotParseOrientations(String),
  CannotParsePartitioningMethod(String),
  CannotParsePulseSequence(String),
  CannotParseCosubstitute(String,String),
  CannotParseSpinOp(String),
  CannotPruneClustersMisMatchedSizes,
  CannotReadGrid(String,String),
  CannotReadTOML(String),
  CannotReadTOMLFile(String),
  CannotReadFile(String,String),
  CannotSampleBinomialDistribution(usize,f64),
  CannotTakeTrace(String),
  CannotWriteCSV(String,String),
  CannotWriteFile(String,String),
  CompressedStructureFile(String),
  CentroidGroupHasDistanceSelection(String),
  CellTooSmallForBondInference(String,f64,f64),
  CentroidOfNoParticles,
  CifCellConventionMismatch(String),
  CifInvalidCell(String,String),
  CifMissingItem(String,String,String),
  CifModelNotFound(String,usize,usize),
  CifMultipleAtomBlocks(String,Vec::<String>),
  CifNoAtomBlock(String),
  CifSyntax(String,usize,String),
  CifUnknownBondAtom(String,usize,String),
  CifValueNotANumber(String,String,usize,String),
  CifUnexpectedValueType(String,String,usize),
  ClusterFileContainsNoHeader(String),
  ClusterFileWithoutEmptyCluster(String),
  ClusterHasNoSignal(String),
  ClusterLineFormatError(String),
  ClusterTOMLCannotRead(String),
  ClusterTOMLIncorrectNumberOfClusters,
  ClusterTOMLNoClusters,
  ClusterTOMLNoNumberClusters,
  PulseSequenceNotSupported(String,String),
  NoRotatingFrameFrequency,
  PathwayLevelNotInTransition(usize,[usize;2]),
  PulseSequenceNotImplemented(String,String),
  DensityMatrixTraceVanishes(String,f64),
  CentralSpinDoesNotHaveAnActiveIndex,
  CentralSpinStateDoesNotFitCluster(usize,usize),
  CentralSpinMultiplicityChanged(usize,usize),
  CentralSpinPositionNotFinite(String),
  CentralSpinSelectsNoParticles(String),
  CentralSpinSpansMolecules(Vec::<(String,Vec::<u32>)>),
  BathSpinAtCentralSpinPosition(String,String,usize,usize),
  DuplicateGroupName(String),
  DuplicateSerial(String,u32),
  ExpectedClusterSetWithNSizes(usize,usize),
  ExpectedTOMLArray(String),
  DuplicateStructureFile(String,String,String),
  ExpectedTOMLFloat(String),
  ExpectedTOMLUInt(String),
  FailedKMeans,
  FiltersOverlap(String,String),
  GroupHasNoSelection(String),
  IncompleteConfig(Vec::<String>),
  IncorrectNumberOfCellOffsets(usize,usize),
  InvalidAxes,
  InvalidClusterPartitionKey,
  InvalidDetectionFrame(String),
  InvalidDetectionOperator(String),
  InvalidIST(String),
  InvalidKMeansIterCap,
  InvalidKMeansSize,
  InvalidNumberOfKMeansClusters(usize,usize),
  InvalidPartitionTableEntry(usize,usize,String),
  InvalidPulseStep(usize,Box<CluEError>),
  InvalidAbundanceTolerance(String,f64),
  InvalidDropProbability(String,f64),
  InvalidIsotopeAbundance(String,String,f64),
  InvalidSelectionElement(String,usize,String,String),
  InvalidSpinGridWeights(f64),
  InvalidSpinGridWeightTolerance(f64),
  InvalidSpinMultiplicity(usize),
  InvalidOrientationGridWeightTolerance(f64),
  IsotopeAbundancesDoNotSumToOne(String,String,f64,f64),
  InvalidStevens(String),
  InvalidStevensCoefficientShape(usize,usize,usize),
  InvalidStructureFile(String),
  InvalidStructureGlob(String,String),
  InvalidStructureWeight(String,String),
  InvalidHallSymbol(String,String),
  InvalidSymmetryCode(String),
  InvalidSymmetryOperation(String,String),
  InvalidTOMLKeys(Vec::<String>),
  InvalidTOMLValue(String,String,String),
  LengthMismatchTimepointsIncrements(String,usize,usize),
  MeanFieldECCENotImplemented,
  MismatchedGroupNames(String,String),
  MissingDMatrix(usize),
  MissingFieldInCSVFile(String,String),
  MissingFilter(String),
  MissingGroupName,
  MissingHeader(usize,usize,String),
  MissingTOMLKey(String,String),
  MultipleStructureFiles(usize),
  MutuallyExclusiveKeys(String,String),
  NANTensorBathDipoleDipole(String,String,String,String),
  NANTensorBathZeeman(String,String),
  NANTensorCentralSpinZeeman,
  NANTensorExchangeCoupling(String,String,String,String),
  NANTensorHyperfine(String,String),
  NANTensorQuadrupole(String,String),
  NANTensorZerofield(String,String),
  NeighborListAndPartitionTableAreNotCompatible,
  NestedStructureWeightsFile(String,String),
  NoApplyPBC,
  NoClusterBatchSize,
  NoClusterMethod,
  NoClusterSource,
  NoDetectionFrame,
  NoDropUnpolarizedDensityMatrix,
  NoCentralSpinDensityMatrix,
  NoCentralSpinDetectionOperator,
  NoCentralSpinIdentity,
  NoCentralSpinMultiplicity,
  NoCentralSpinPosition,
  NoCentralSpinTransition,
  NoCentralParticle,
  NoEnsembleCCE,
  NoGMatrixSpecifier,
  NoInputFile,
  NoKMeansIterCap,
  NoKMeansSize,
  NoMagneticField,
  NoMeanFields,
  NoModelIndex,
  NoMaxClusterSize,
  NoMaxISTRank,
  NoNumberSystemInstances,
  NoOrientationGrid,
  OrientationGridWeightsDoNotSumToOne(f64,f64),
  OutputBatchSizeMismatch(String,usize,usize),
  OutputConfigMismatch(String,Vec::<String>,Option<(String,String)>),
  OutputFewerRuns(String,String,usize,usize),
  OutputNeedsSeed(String,u64),
  OutputSeedMismatch(String,u64,u64),
  OutputSeedSequenceChanged(String,String),
  OutputStructureRemoved(String,String,String),
  OutputVersionMismatch(String,String,String),
  NoPartitioningMethod,
  NoPulseSequence,
  NoRadius,
  NoRunInParallel,
  NoRngSeed,
  NoDensityMatrixWithMultiplicity(usize),
  NoDetOpWithMultiplicity(usize),
  NoPulseOpWithMultiplicity(String,usize),
  NoSpinOpForClusterSize(usize,usize),
  NoSpinOpWithMultiplicity(usize),
  NoSpinWithIndex(usize,usize),
  NoStevensOp(i32,i32),
  NoStructureFile,
  NotA3DRotationMatrix(String),
  NotA3DVector(usize),
  NotALebedevGrid(usize),
  NotAProperSubset(String,String),
  NoTemperature,
  NoTensorSpecifier,
  NoTensorValues,
  NoTimeAxis,
  NoTimeIncrements,
  NoTimeIncrements2,
  NoTimepoints,
  NoTimepoints2,
  NoUnitOfDistance,
  NoUnitOfEnergy,
  NoUnitOfMagneticField,
  NoUnitOfTime,
  ParticlesClash(String,String,String,String,f64,f64),
  PdbNcsCopiesMissing(String,u32),
  PdbScaleMismatch(String,String),
  Python(String),
  ParticleIsNotActive(usize),
  PropagatorAndDensityNotSameDimension(usize,usize),
  PartitionIsIncomplete,
  RenamedPartitioningMethod(String,String),
  ResidueNumberAboveMaxInPDB(String,String,usize),
  SecondaryFilterRequiresAnIndex(String),
  SerialNotANumberInPDB(String,usize,String),
  SignalTauAxesLength(String,usize,usize,usize),
  SpaceGroupIncompatibleCell(String,String,String),
  SpaceGroupNotP1(String),
  SpaceGroupNumberMismatch(String,String,u32,String,u16),
  SpinGridWeightsDoNotSumToOne(f64,f64),
  SpinAlreadyPartitioned(usize,i32),
  StructureGlobNoMatch(String),
  StructureLargerThanCell(String,f64),
  StructureWeightsFileWithWeight(String),
  SymmetryCodeUnknownOperator(String,String,usize),
  SymmetryImageCountMismatch(String,String,usize,String),
  SymmetryImagesOverlap(String,usize,usize,f64),
  SymmetryOperatorsNotAGroup(String,usize,usize),
  SymmetryOperatorsRepeated(String,usize,usize),
  SymmetryOperatorsWithoutIdentity(String),
  SymmetryWithoutCell(String),
  TensorNotSet(usize),
  TooManyAtomsInPDB(String,usize),
  TooManyResiduesInPDB(String,String,usize),
  TOMLArrayContainsMultipleTypes,
  TOMLArrayDoesNotSpecifyATensor,
  TOMLArrayDoesNotSpecifyAVector,
  TOMLArrayIsEmpty,
  TOMLArrayIsNotAMatrix,
  TOMLArrayIsNotAComplexNumber,
  TomlPulseStepSpecifier(String),
  UnavailableSpinOp(usize,usize),
  UnassignedCosubstitutionGroup(usize),
  UnequalLengths(String,usize,String,usize),
  UnexpectedPulseStep(usize,String),
  UnknownPulse(String),
  UnknownSpaceGroupNumber(String,u32),
  UnknownSpaceGroupSymbol(String,String),
  UnrecognizedOption(String),
  UnrecognizedOutput(String,Vec::<String>),
  UnrecognizedVectorSpecifier(String),
  UnrecognizedUnit(String,String,String),
  VectorSpecifierDoesNotSpecifyUniqueVector(String),
  WrongBatchSignalLength(String,usize,usize),
  WrongClusterSizeForAnalyticCCE(String,usize),
  WrongDelayDimension(usize),
  WrongNumberOfBatchSignals(String,usize,usize),
  WrongNumberOfAxes(usize,usize),
  WrongNumberOfCellEdges(usize),
  WrongTauDimension(usize,usize),
  ZeroClusterBatchSize,
  ZeroMaxClusterSize,
}

impl fmt::Display for CluEError{
  // This function defines the error messages.
  fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
    match self{

      CluEError::AllSignalsNotSameLength(filename) => write!(f,
          "for \"{}\", signals must all have the same length", filename),

      CluEError::AllVectorsNotSameLength(filename) => write!(f,
          "cannot write \"{}\": all data columns must have the same length",
          filename),

      CluEError::AnalyticCCEPairNotSpinHalf(method, idx0, idx1, mult0, mult1)
        => write!(f,
          "cluster_expansion.method = \"{}\" treats pairs of spin-1/2 bath \
spins only, but spins {} and {} (indices among the active spins, with 0 for \
the central spin) have multiplicities {} and {}; use \
cluster_expansion.method = \"cce\" or \"gcce\", or exclude these spins",
          method, idx0, idx1, mult0, mult1),

      CluEError::AnalyticCCEPairZeemanMismatch(method, idx0, idx1, delta_z)
        => write!(f,
          "cluster_expansion.method = \"{}\" treats pairs of spins with \
equal nuclear Zeeman frequencies only, but the Zeeman vectors of spins {} \
and {} (indices among the active spins, with 0 for the central spin) \
differ by {} Hz (different isotopes or chemical shifts); use \
cluster_expansion.method = \"cce\" or \"gcce\", or keep the default \
cluster_expansion.clustering.pair_cutoffs.delta_zeeman",
          method, idx0, idx1, delta_z),

      CluEError:: BondsAreNotDefined(label) => write!(f,
          "{} needs bonds, but the particle has none; bonds are read \
from the CONECT records of the structure file", label),

      CluEError:: BothStevensAndIST => write!(f,
          "{} and {} are mutually exclusive",KEY_IST_COEF,KEY_STEVENS_COEF),

      CluEError::CannotAddPointToGrid(point_dim, grid_dim) => write!(f,
          "cannot add {}D point to {}D grid",point_dim, grid_dim),

      CluEError::CannotConvertSerialToIndex(serial) => write!(f,
          "cannot convert serial id, {}, to an index",serial),

      CluEError::CannotDiagonalizeHamiltonian(matrix) => write!(f,
          "cannot diagonalize the Hamiltonian, {}",matrix),

      CluEError::CannotDiagonalizeOperator(matrix) => write!(f,
          "cannot diagonalize the operator, {}",matrix),

      CluEError::CannotCreateDir(path,reason) => write!(f,
          "cannot create directory \"{}\": {}",path,reason),

      CluEError::CannotExpandBlockClusters => write!(f,
          "cannot expand block clusters"),

      CluEError::CannotFindCellID(idx) => write!(f,
          "cannot determine cell id for particle {}",idx),

      CluEError::CannotFindSpinOp(sop) => write!(f,
          "cannot find spin operator \"{}\"",sop),

      CluEError::CannotFindParticleForRefIndex(ref_index) => write!(f,
          "no active bath particle matches reference index \"{}\"",
          ref_index),

      CluEError::CannotFindBathIndexFromRefIndex(ref_index) => write!(f,
          "cannot find bath index for reference index \"{}\"", ref_index),

      CluEError::CannotFindRefIndexFromBathIndex(bath_index) => write!(f,
          "cannot find reference index for bath index \"{}\"", bath_index),

      CluEError::CannotFindRefIndexFromNthActive(n) => write!(f,
          "cannot find reference index for the {}th active particle", n),

      CluEError::CannotNormalizeVector => write!(f,
          "cannot normalize vector"),

      CluEError::CannotCreateFile(file,reason) => write!(f,
          "cannot create \"{}\": {}", file, reason),

      CluEError::CannotOpenFile(file,reason) => write!(f,
          "cannot open \"{}\": {}", file, reason),

      CluEError::CannotParseCellType(cell_type) => write!(f,
          "cannot parse \"{}\" as cells; the options are \"all\", \
\"primary\", \"extra\", and \"asymmetric\"", cell_type),

      CluEError::CannotParseClusterMethod(method) => write!(f,
          "cannot parse \"{}\" as a cluster method; the options are \
\"cce\", \"gcce\", \"appa\", and \"lce\"", method),

      CluEError::CannotParseElement(element) => write!(f,
          "cannot parse \"{}\" as an element", element),

      CluEError::CannotParseGridEntry(filename,line,entry) => write!(f,
          "cannot read grid from \"{}\": \"{}\" on line {} is not a number",
          filename, entry, line),

      CluEError::CannotParseOrientations(ori) => write!(f,
          "cannot parse orientations.grid = \"{}\"; the options are \
\"lebedev\", \"random\", \"file\", \"vector\", \"circle\", and \
\"vector_grid\"", ori),

      CluEError::CannotParseLine(line) => write!(f,
          "cannot parse line \"{}\"", line),

      CluEError::CannotParseLineInFile(file,line_number,line) => write!(f,
          "cannot parse line {} of \"{}\": \"{}\"", line_number, file, line),

      CluEError::CannotParseSignalEntry(file,row,entry) => write!(f,
          "cannot read signals from \"{}\": \"{}\" in data row {} is not \
a complex number", file, entry, row),

      CluEError::CannotParseIsotope(isotope) => write!(f,
          "cannot parse \"{}\" as an isotope", isotope),

      CluEError::CannotParsePartitioningMethod(part_method) => write!(f,
          "cannot parse partitioning method \"{}\"; the options are \
\"{}\", \"{}\", \"{}\", and \"{}\"", part_method, 
          KEY_PARTITION_PARTICLE, KEY_PARTITION_ROTORS, 
          KEY_PARTITION_KMEANS, KEY_PARTITION_RESTRICTED_KMEANS),

      CluEError::CannotParsePulseSequence(seq) => write!(f,
          "cannot parse \"{}\" as a pulse sequence; the options are \
\"hahn\", \"fid\", \"free_evolution\", \"refocused_hahn_echo\", \
\"cp-N\" for an integer N >= 0, or an array of pulse steps", seq),

      CluEError::CannotParseCosubstitute(group,cosubstitute) => write!(f,
          "group \"{}\": cannot parse cosubstitute = \"{}\"; the options \
are \"same_molecule\", \"group\", and \"particle\" (\"bonded\" is not \
supported)", group, cosubstitute),

      CluEError::CannotParseSpinOp(s) => write!(f,
          "cannot parse \"{}\" as a spin operator; the options are \
\"Sx\", \"Sy\", \"Sz\", \"S+\", \"S-\", and \"S^2\" \
(or the same in lowercase)", s),

      CluEError::CannotSampleBinomialDistribution(n,p) => write!(f,
          "cannot sample from the binomial distribution B(n={},p={})",
          n,p),

      CluEError::CannotTakeTrace(matrix) => write!(f,
          "cannot take the trace of {}",matrix),

      CluEError::CannotPruneClustersMisMatchedSizes => write!(f,
          "cannot prune clusters because clusters_to_keep has the wrong size"),

      CluEError::CannotReadGrid(filename,reason) => write!(f,
          "cannot read grid from \"{}\": {}; \
the grid should be specified as a csv file with one column per dimension, \
followed by a column for the weights", filename,reason),

      CluEError::CannotReadTOML(msg) => write!(f,
          "cannot parse TOML: {}",msg),

      CluEError::CannotReadTOMLFile(msg) => write!(f,
          "cannot parse the config as TOML: {}",msg),

      CluEError::CannotReadFile(file,reason) => write!(f,
          "cannot read \"{}\": {}", file, reason),

      CluEError::CifCellConventionMismatch(file) => write!(f,
          "the coordinates of \"{}\" are in another frame than the one CluE \
builds from the unit cell (a along x, b in the xy plane): \
_atom_sites.fract_transf_matrix or _atom_sites.fract_transf_vector does not \
match _cell; write the coordinates in that frame (as the PDB SCALE records \
of a standard entry do) or give the structure without a unit cell", file),

      CluEError::CompressedStructureFile(file) => write!(f,
          "\"{}\" is compressed; decompress it (for example with gunzip) and \
set structure.file to the decompressed file", file),

      CluEError::CifInvalidCell(file,block) => write!(f,
          "the unit cell of data block \"{}\" in \"{}\" has no volume or is \
the 1 \u{212B} placeholder cell, so the fractional coordinates of its atoms \
cannot be converted", block, file),

      CluEError::CifMissingItem(file,block,tag) => write!(f,
          "data block \"{}\" in \"{}\" has no value for {}", block, file, tag),

      CluEError::CifModelNotFound(file,model,n_models) => write!(f,
          "structure.pdb_model_index = {}, but \"{}\" has {} model{} \
(the first is 0)", model, file, n_models, if *n_models == 1 {""} else {"s"}),

      CluEError::CifMultipleAtomBlocks(file,blocks) => write!(f,
          "\"{}\" has atoms in several data blocks ({}); write the structure \
to be read into a file of its own", file, blocks.join(", ")),

      CluEError::CifNoAtomBlock(file) => write!(f,
          "\"{}\" has no data block with atoms (_atom_site)", file),

      CluEError::CifUnknownBondAtom(file,line_number,label) => write!(f,
          "the bond on line {} of \"{}\" names the atom \"{}\", which is not \
in _atom_site", line_number, file, label),

      CluEError::CifValueNotANumber(file,tag,line_number,value) => write!(f,
          "{} on line {} of \"{}\" is \"{}\", which is not a number",
          tag, line_number, file, value),

      CluEError::CifSyntax(file,line_number,reason) => write!(f,
          "cannot read line {} of the CIF file \"{}\": {}",
          line_number, file, reason),

      CluEError::CifUnexpectedValueType(file,tag,line_number) => write!(f,
          "{} on line {} of \"{}\" is a CIF 2.0 list or table, but CluE \
reads a single value for it", tag, line_number, file),

      CluEError::CannotAverageResonanceFrequency(total_weight) => write!(f,
          "cannot average the resonance frequency of the central spin over \
the orientations, since their weights sum to {}; set \
conditions.rotating_frame_frequency", total_weight),

      CluEError::ClusterFileContainsNoHeader(file) => write!(f,
          "cluster file \"{}\" does not contain the correct header: \
\"#[clusters, number_clusters = [N1,N2,...Nn] ]\", where Ni is the number \
of clusters of size i in the file, and the list runs from clusters of \
size 1 to clusters of size n", file),

      CluEError::ClusterHasNoSignal(cluster) => write!(f,
          "expected cluster {} to have a signal, but found none", cluster),

      CluEError::ClusterLineFormatError(line) => write!(f,
          "cluster line \"{}\" is not formatted correctly", line),

      CluEError::ClusterTOMLCannotRead(msg) => write!(f,
          "cannot read cluster toml: \"{}\"", msg),

      CluEError::ClusterFileWithoutEmptyCluster(file) => write!(f,
          "the first list of \"clusters\" in the cluster file \"{}\" must hold \
the empty cluster and nothing else: clusters = [[[]], [[1], [2], ...], ...]", 
          file),

      CluEError::ClusterTOMLNoClusters => write!(f,
          "no clusters in clusters.toml"),

      CluEError::ClusterTOMLNoNumberClusters => write!(f,
          "no number_clusters in clusters.toml"),

      CluEError::ClusterTOMLIncorrectNumberOfClusters=> write!(f,
          "in clusters.toml, number_clusters is incorrect"),

      CluEError::CannotWriteCSV(file,reason) => write!(f,
          "cannot write CSV file \"{}\": {}", file, reason),

      CluEError::CannotWriteFile(file,reason) => write!(f,
          "cannot write to \"{}\": {}", file,reason),

      CluEError::CellTooSmallForBondInference(file,width,cutoff) 
        => write!(f,
          "the unit cell of \"{}\" is {:.3} angstroms wide, less than twice \
the largest bond cutoff of structure.infer_bonds ({:.3} angstroms), so an \
atom could be bonded to two images of another atom; use a smaller \
structure.infer_bonds.fudge_factor or tolerance, or \
structure.infer_bonds = false", file, width, cutoff),

      CluEError::CentroidOfNoParticles => write!(f,
          "cannot find the centroid of an empty set of particles"),

      CluEError::CentroidGroupHasDistanceSelection(label) => write!(f,
          "group \"{}\" is used to place the central spin and cannot use \
require.distance, since distances are measured from the central spin",
          label),

      CluEError::NoRotatingFrameFrequency => write!(f,
          "the frequency of the rotating frame is not set for a custom pulse \
sequence"),
      CluEError::PathwayLevelNotInTransition(level,[i, j]) => write!(f,
          "a coherence transfer pathway has the energy level {}, which is not in \
central_spin.transition = [{}, {}]; cluster_expansion.method = \"cce\" has only \
these two levels", level, i, j),
      CluEError::PulseSequenceNotImplemented(place,seq) => write!(f,
        "{} does not support {}", place, seq),

      CluEError::PulseSequenceNotSupported(method,seq) => write!(f,
        "cluster method \"{}\" only supports pulse_sequence.sequence = \
\"{}\"",
        method,seq),

      CluEError::DuplicateGroupName(name) => write!(f,
          "group \"{}\" is given in more than one [[groups]] entry; group \
names must be unique", name),

      CluEError::DuplicateSerial(file,serial) => write!(f,
          "the serial number {} occurs more than once in \"{}\"; with \
structure.serials = \"sequential\", the atoms are numbered in file order \
instead", serial, file),

      CluEError::DensityMatrixTraceVanishes(trace,value) => write!(f,
          "cannot normalize the thermal density matrix: |{}| = {:e} is \
below 1e-12; check the temperature and the energy scale of the Hamiltonian",
          trace, value),

      CluEError::CentralSpinStateDoesNotFitCluster(dim,d_s) => write!(f,
          "the {}-dimensional central-spin density matrix does not fit the \
{}-dimensional cluster Hamiltonian, whose dimension must be a multiple of it",
          d_s, dim),

      CluEError::CentralSpinMultiplicityChanged(expected,got) => write!(f,
          "the central-spin Hamiltonian has {} levels, but the spin \
operators were built for a central spin with {}", got, expected),

      CluEError::CentralSpinDoesNotHaveAnActiveIndex => write!(f,
          "the central spin (reference index 0) is always active and has no \
position among the active bath particles"),

      CluEError::CentralSpinPositionNotFinite(position) => write!(f,
          "the central spin position, {} angstroms, is not finite; check \
central_spin.position and the coordinates in the structure file",
          position),

      CluEError::CentralSpinSelectsNoParticles(selection) => write!(f,
          "the central spin position is the centroid of {}", selection),

      CluEError::CentralSpinSpansMolecules(groups) => {
        let list = groups.iter()
          .map(|(label,images)| format!("\"{}\" {} {}", label, 
                if images.len() == 1 {"image"} else {"images"},
                images.iter().map(|k| k.to_string())
                  .collect::<Vec::<String>>().join(", ")))
          .collect::<Vec::<String>>().join("; ");
        write!(f,
          "the groups that place the central spin select atoms of several \
symmetry images of the structure file expanded to P 1 ({}) that are not one \
bonded molecule, so the spin would be spread over several molecules; set \
cells = \"asymmetric\" in the groups to select only the atoms of the file, \
add the bonds between the images if they form one molecule (e.g. \
structure.infer_bonds.where = \"add\"), or give the position as serials or \
as rows [x, y, z, weight]", list)
      },

      CluEError::BathSpinAtCentralSpinPosition(label,isotope,point,n_points)
        => {
        let position = if *n_points == 1{
          "the central spin position".to_string()
        }else{
          format!("central_spin.position[{}], a point of the central spin \
distribution", point)
        };
        write!(f,
          "{} ({}) is at {}, so its point-dipole hyperfine coupling is \
undefined; give it a hyperfine tensor in its group (e.g. {}.hyperfine), or \
remove it from the bath (drop_probability = 1.0 in its group)",
          label, isotope, position, isotope)
      },

      CluEError::ExpectedClusterSetWithNSizes(n_exp,n_act) => write!(f,
          "expected a cluster set with {} sizes, but got {} sizes",
          n_exp, n_act),

      CluEError::ExpectedTOMLArray(type_str) => write!(f,
          "expected array, but got {}",type_str),

      CluEError::ExpectedTOMLFloat(type_str) => write!(f,
          "expected float, but got {}",type_str),

      CluEError::ExpectedTOMLUInt(type_str) => write!(f,
          "expected int > 0, but got {}",type_str),

      CluEError::FailedKMeans => write!(f,
          "k-means failed"),

      CluEError::FiltersOverlap(label0,label1) => write!(f,
          "groups \"{}\" and \"{}\" overlap: \
particles must not reside in more than one group",label0,label1),

      CluEError::GroupHasNoSelection(label) => write!(f,
          "group \"{}\" has no require or forbid table, so it selects no \
atoms; require = {{}} selects all atoms (of the cells set by cells)",
          label),

      CluEError::IncompleteConfig(problems) => write!(f,
          "the input is incomplete:\n  {}", problems.join("\n  ")),

      CluEError::IncorrectNumberOfCellOffsets(n,n_ref)=> write!(f,
          "expected {} cell offsets, but {} were provided",n_ref, n),

      CluEError::InvalidAxes => write!(f,
          "invalid axes; the axes must be among x, y, and z"),

      CluEError::InvalidClusterPartitionKey => write!(f,
          "invalid cluster partition key"),

      CluEError::InvalidDetectionFrame(frame) => write!(f,
          "cannot parse central_spin.frame = \"{}\"; the options are \
\"{}\" and \"{}\"", frame, KEY_CENTRAL_SPIN_FRAME_EIGEN,
          KEY_CENTRAL_SPIN_FRAME_ZEEMAN),

      CluEError::InvalidDetectionOperator(reason) => write!(f,
          "invalid central-spin operator (detection operator, density matrix, \
or pulse): {}",reason),

      CluEError::InvalidIST(ist) => write!(f,
          "invalid {} \"{}\"",KEY_IST_COEF,ist),

      CluEError::InvalidPartitionTableEntry(serial,block,reason) => write!(f,
          "cluster_expansion.clustering.partition_table entry (serial {}, \
block {}): {}",
          serial,block,reason),

      CluEError::InvalidPulseStep(index,error) => write!(f,
          "pulse_sequence.sequence[{}]: {}",index,error),

      CluEError::InvalidKMeansIterCap => write!(f,
          "cluster_expansion.clustering.kmeans_iter_cap must be at least 1"),

      CluEError::InvalidKMeansSize => write!(f,
          "cluster_expansion.clustering.kmeans_size must be at least 1"),

      CluEError::InvalidNumberOfKMeansClusters(k,n) => write!(f,
          "k-means cannot split {} points into {} clusters; the number of \
clusters must be between 1 and the number of points",n,k),

      CluEError::InvalidAbundanceTolerance(group,tolerance) => write!(f,
          "group \"{}\": abundance_tolerance = {} must be at least 0 and \
less than 1", group, tolerance),

      CluEError::InvalidDropProbability(group,p) => write!(f,
          "group \"{}\": drop_probability = {} is outside the interval \
[0, 1]", group, p),

      CluEError::InvalidIsotopeAbundance(group,isotope,abundance) => write!(f,
          "group \"{}\": isotopes.{} = {} is not a non-negative number",
          group, isotope, abundance),

      CluEError::IsotopeAbundancesDoNotSumToOne(group,abundances,sum,tol) 
        => write!(f,
          "group \"{}\": the isotope abundances ({}) sum to {}, which \
differs from 1 by more than abundance_tolerance = {}; list every isotope, \
for example isotopes = {{1H = 0.7, 2H = 0.3}}", 
          group, abundances, sum, tol),

      CluEError::InvalidSelectionElement(key,index,expected,found)
        => write!(f,
          "{}[{}] must be {}, but got {}",
          key, index, expected, found),

      CluEError::InvalidSpinGridWeights(sum) => write!(f,
          "the weights of central_spin.position sum to {}, but they must \
sum to a positive number", sum),

      CluEError::InvalidSpinGridWeightTolerance(tolerance) => write!(f,
          "central_spin.weight_tolerance = {} must be at least 0 and less \
than 1", tolerance),

      CluEError::InvalidOrientationGridWeightTolerance(tolerance) => write!(f,
          "orientations.weight_tolerance = {} must be at least 0 and less \
than 1", tolerance),

      CluEError::InvalidSpinMultiplicity(n) => write!(f,
          "invalid spin multiplicity \"{}\"",n),

      CluEError::InvalidStevens(ist) => write!(f,
          "invalid {} \"{}\"",KEY_STEVENS_COEF,ist),

      CluEError::InvalidStevensCoefficientShape(index,n_rows,n_cols) 
        => write!(f,
          "Stevens coefficient entry {} is a {}×{} matrix, but each entry \
must have one column", index, n_rows, n_cols),

      CluEError::InvalidTOMLKeys(problems) => write!(f,
          "the input contains keys that are not allowed where they \
appear:\n  {}", problems.join("\n  ")),

      CluEError::InvalidTOMLValue(key,expected,found) => write!(f,
          "{} must be {}, but got {}",key,expected,found),

      CluEError::LengthMismatchTimepointsIncrements(suffix,n_dts,dts) 
        => write!(f,
          "pulse_sequence.number_timepoints{} has {} entries, but \
pulse_sequence.tau{}_increments has {}; they must have the same length", 
          suffix, n_dts, suffix, dts),

      CluEError::MeanFieldECCENotImplemented => write!(f,
          "mean field averaging is not implemented for ensemble CCE \
(cluster_expansion.mean_fields = true with cluster_expansion.ensemble = true)"),

      CluEError::MismatchedGroupNames(name0,name1) => write!(f,
          "group names \"{}\" and \"{}\" do not match",name0,name1),

      CluEError::MissingDMatrix(l) => write!(f,
          "no D matrix for l = {}",l),

      CluEError::MissingFilter(label) => write!(f,
          "no group with label \"{}\"",label),

      CluEError::MissingFieldInCSVFile(field,file_name) => write!(f,
          "CSV file \"{}\" has no column \"{}\"",file_name,field),

      CluEError::MissingTOMLKey(key,required_by) => write!(f,
          "{} is required for {}",key,required_by),

      CluEError::MutuallyExclusiveKeys(key0,key1) => write!(f,
          "{} and {} are mutually exclusive",key0,key1),

      CluEError::MissingGroupName => write!(f,
          "no group name specified"),

      CluEError::MissingHeader(n_headers, n_cols,filename) => write!(f,
          "in \"{}\", every entry must have a header, \
but there are {} headers and {} columns of data",filename,n_headers,n_cols),

      CluEError::NANTensorBathDipoleDipole(idx0,isotope0,idx1,isotope1) 
        => write!(f,
          "the dipole-dipole tensor for {} ({}) and {} ({}) contains NaNs",
          idx0,isotope0,idx1,isotope1),

      CluEError::NANTensorBathZeeman(idx,isotope) => write!(f,
          "the Zeeman tensor for {} ({}) contains NaNs",idx,isotope),

      CluEError::NANTensorCentralSpinZeeman => write!(f,
          "the Zeeman tensor for the central particle contains NaNs"),

      CluEError::NANTensorExchangeCoupling(idx0,isotope0,idx1,isotope1) 
        => write!(f,
          "the exchange tensor for {} ({}) and {} ({}) contains NaNs",
          idx0,isotope0,idx1,isotope1),

      CluEError::NANTensorHyperfine(idx,isotope) => write!(f,
          "the hyperfine tensor for {} ({}) contains NaNs",idx,isotope),

      CluEError::NANTensorQuadrupole(idx,isotope) => write!(f,
          "the electric quadrupole tensor for {} ({}) contains NaNs",
          idx,isotope),

      CluEError::NANTensorZerofield(idx,isotope) => write!(f,
          "the zero-field tensor for {} ({}) contains NaNs",
          idx,isotope),

      CluEError::NeighborListAndPartitionTableAreNotCompatible  => write!(f,
          "neighbor list and partition table are incompatible"),

      CluEError::NoApplyPBC => write!(f,
          "structure.replicate_unit_cell is not set (true, false, or \
[n1, n2, n3])"),

      CluEError::NoClusterBatchSize => write!(f,
          "batch size for clusters not specified"),

      CluEError::NoClusterMethod => write!(f,
          "no cluster method specified"),

      CluEError::NoClusterSource => write!(f,
          "no cluster source specified"),

      CluEError::NoDetectionFrame=> write!(f,
          "no frame for the central spin"),

      CluEError::NoDropUnpolarizedDensityMatrix => write!(f,
          "central_spin.drop_unpolarized_density_matrix is not set"),

      CluEError::NoCentralSpinDensityMatrix=> write!(f,
          "no density matrix for the central spin"),

      CluEError::NoCentralSpinDetectionOperator=> write!(f,
          "no detection operator"),

      CluEError::NoCentralSpinIdentity => write!(f,
          "central_spin.identity is not set"),

      CluEError::NoCentralSpinMultiplicity => write!(f,
          "the central spin multiplicity is not set"),

      CluEError::NoCentralSpinPosition => write!(f,
          "central_spin.position is not set"),

      CluEError::NoCentralSpinTransition => write!(f,
          "central_spin.transition is not set"),

      CluEError::NoCentralParticle => write!(f,
          "the structure has no central spin; the central spin is added \
when the structure is built from the config"),

      CluEError::NoEnsembleCCE => write!(f,
          "cluster_expansion.ensemble is not set"),

      CluEError::NoGMatrixSpecifier => write!(f,
          "no g-matrix specifier"),

      CluEError::NoInputFile => write!(f,
          "no input file"),

      CluEError::NoKMeansIterCap => write!(f,
          "k-means requires cluster_expansion.clustering.kmeans_iter_cap to \
be set"),

      CluEError::NoKMeansSize => write!(f,
          "k-means requires cluster_expansion.clustering.kmeans_size to be \
set"),

      CluEError::NoMagneticField => write!(f,
          "please specify the applied magnetic field"),

      CluEError::NoMeanFields => write!(f,
          "cluster_expansion.mean_fields is not set"),

      CluEError::NoModelIndex => write!(f,
          "PDB model not selected"),

      CluEError::NoMaxClusterSize => write!(f,
          "maximum cluster size not set"),

      CluEError::NoMaxISTRank => write!(f,
          "maximum irreducible spherical tensor rank not set"),

      CluEError::NoNumberSystemInstances => write!(f,
          "run.number_runs is not set"),

      CluEError::NoOrientationGrid => write!(f,
          "orientations.grid is not set"),

      CluEError::OrientationGridWeightsDoNotSumToOne(sum,tolerance) => write!(f,
          "the weights of the orientation grid sum to {}, which differs \
from 1 by more than orientations.weight_tolerance = {}", sum, tolerance),

      CluEError::NoPartitioningMethod => write!(f,
          "no partitioning method is defined"),

      CluEError::NoPulseSequence => write!(f,
          "no pulse sequence is defined"),

      CluEError::NoRadius => write!(f,
          "structure.radius is not set"),

      CluEError::NotA3DRotationMatrix(matrix) => write!(f,
          "the matrix\n{}\ndoes not correspond to a valid rotation matrix", 
          matrix),

      CluEError::NotA3DVector(dim) => write!(f,
          "vector is {}-dimensional, not 3-dimensional", 
          dim),

      CluEError::NotALebedevGrid(n_ori) => write!(f,
          "orientations.number = {} is not a valid Lebedev grid size; \
please choose one of {{6, 14, 26, 38, 50, 74, 86, 110, 146, 170, \
194, 230, 266, 302, 350, 434, 590, 770, 974, 1202, \
1454, 1730, 2030, 2354, 2702, 3074, 3470, 3890, 4334, 4802, 5294, 5810}}",
          n_ori),

      CluEError::NotAProperSubset(subcluster, cluster) => write!(f,
          "{} is not a proper subset of {}", subcluster, cluster),

      CluEError::NoTemperature => write!(f,
          "conditions.temperature is not set"),

      CluEError::NoTensorSpecifier => write!(f,
          "no specifier for tensor"),

      CluEError::NoTensorValues => write!(f,
          "no values specified for tensor"),

      CluEError::NoTimeAxis => write!(f,
          "the time-axis has not been built"),

      CluEError::NoTimeIncrements => write!(f,
          "pulse_sequence.tau_increments is not set"),

      CluEError::NoTimeIncrements2 => write!(f,
          "pulse_sequence.tau2_increments is not set"),

      CluEError::NoTimepoints => write!(f,
          "pulse_sequence.number_timepoints is not set; please specify how \
many timepoints there are for each tau increment"),

      CluEError::NoTimepoints2 => write!(f,
          "pulse_sequence.number_timepoints2 is not set; please specify how \
many timepoints there are for each tau2 increment"),

      CluEError::NoUnitOfDistance => write!(f,
          "please specify a unit of distance"),

      CluEError::NoUnitOfEnergy => write!(f,
          "please specify a unit of energy"),

      CluEError::NoUnitOfMagneticField => write!(f,
          "please specify a unit of magnetic field"),

      CluEError::NoUnitOfTime => write!(f,
          "please specify a unit of time"),

      CluEError::NoRunInParallel => write!(f,
          "run.parallel is not set"),

      CluEError::NoRngSeed => write!(f,
          "run.rng_seed is not set"),

      CluEError::CannotParseManifest(filename,reason) => write!(f,
          "cannot read the output record \"{}\": {}", filename, reason),

      CluEError::UnrecognizedOutput(dir,listing) => write!(f,
          "the output directory \"{}\" is not empty, but it has no {}, so \
it was not written by this version of CluE; it contains {}; move these \
files or set a different output.directory", dir, 
          crate::output_manifest::MANIFEST_FILE, listing.join(", ")),

      CluEError::OutputVersionMismatch(dir,old,new) => write!(f,
          "the output in \"{}\" was written by CluE {}, but this is CluE {}; \
move it or set a different output.directory", dir, old, new),

      CluEError::OutputConfigMismatch(dir,differences,rustc) => {
        write!(f, "the output in \"{}\" belongs to a different simulation; \
the settings differ (- recorded, + now):\n  {}", dir, 
            differences.join("\n  "))?;
        match rustc{
          Some((old,new)) => write!(f, "\nThis output was written by a CluE \
build compiled with {}; this build uses {}. Different Rust compilers can \
format the configuration differently, so the differences listed above may \
be formatting only. If so, the existing output is still valid; move it or \
set a different output.directory", old, new),
          None => write!(f, "\nMove the output or set a different \
output.directory"),
        }
      },

      CluEError::OutputNeedsSeed(dir,seed) => write!(f,
          "the output in \"{}\" was computed with run.rng_seed = {}, but \
run.rng_seed is not set; set rng_seed = {} in the [run] table to resume it, \
or set a different output.directory", dir, seed, seed),

      CluEError::OutputSeedMismatch(dir,old,new) => write!(f,
          "the output in \"{}\" was computed with run.rng_seed = {}, but \
run.rng_seed is {}; set rng_seed = {} to resume it, or set a different \
output.directory", dir, old, new, old),

      CluEError::OutputStructureRemoved(dir,file,id) => write!(f,
          "the output in \"{}\" contains structure \"{}\" ({}), which is \
not an input structure, or whose file contents changed; structures can be \
added to an output, but not removed or changed; restore the structure file \
or set a different output.directory", dir, file, id),

      CluEError::OutputFewerRuns(dir,file,old,new) => write!(f,
          "the output in \"{}\" has {} instances of structure \"{}\", but \
run.number_runs = {}; number_runs can be increased to resume an output, but \
not decreased; set number_runs to at least {} or set a different \
output.directory", dir, old, file, new, old),

      CluEError::OutputSeedSequenceChanged(dir,detail) => write!(f,
          "the seeds recorded in \"{}\" differ from the seeds this build \
derives from run.rng_seed ({}), so the output cannot be resumed; move it or \
set a different output.directory", dir, detail),

      CluEError::OutputBatchSizeMismatch(dir,old,new) => write!(f,
          "the auxiliary signals in \"{}\" were saved in batches of \
run.cluster_batch_size = {}, but it is {}; set cluster_batch_size = {} to \
resume the output", dir, old, new, old),

      CluEError::NoDensityMatrixWithMultiplicity(spin_multiplicity) => write!(f,
          "no bath-spin-{} density matrices are built for the central spin", 
          (*spin_multiplicity as f64 - 1.0)/2.0),

      CluEError::NoDetOpWithMultiplicity(spin_multiplicity) => write!(f,
          "no bath-spin-{} operators are built for the central spin", 
          (*spin_multiplicity as f64 - 1.0)/2.0),

      CluEError::NoPulseOpWithMultiplicity(p,spin_multiplicity) => write!(f,
          "pulse {} has no bath-spin-{} operator", 
          p,(*spin_multiplicity as f64 - 1.0)/2.0),

      CluEError::NoSpinOpForClusterSize(cluster_size,max_size) => write!(f,
          "no spin operators for clusters of size {} are built, \
only sizes up to {}",cluster_size,max_size),

      CluEError::NoSpinOpWithMultiplicity(spin_multiplicity) => write!(f,
          "no spin-{} operators are built", 
          (*spin_multiplicity as f64 - 1.0)/2.0),

      CluEError::NoSpinWithIndex(index,n) => write!(f,
          "there is no spin with index {}; the spin indices are 0 to {}", 
          index, n.saturating_sub(1)),

      CluEError::NoStevensOp(k,q) => write!(f,
          "cannot get Stevens operator O_{}^{}",k,q),

      CluEError::NoStructureFile => write!(f,
          "no structure file defined"),

      CluEError::CannotReadStructureWeights(file,line,msg) => write!(f,
          "cannot read the structure weights file \"{}\", line {}: {}",
          file, line, msg),

      CluEError::DuplicateStructureFile(path,first,second) => write!(f,
          "the structure file \"{}\" is given twice, by \"{}\" and by \
\"{}\"; each file can be given only once (files with identical contents but \
different names are allowed)", path, first, second),

      CluEError::InvalidStructureFile(problem) => write!(f,
          "{}", problem),

      CluEError::InvalidStructureGlob(pattern,msg) => write!(f,
          "cannot expand the glob \"{}\": {}", pattern, msg),

      CluEError::InvalidStructureWeight(entry,weight) => write!(f,
          "the weight of \"{}\" is {}; weights must be finite numbers greater \
than 0 (to drop a file, leave it out)", entry, weight),

      CluEError::MultipleStructureFiles(n) => write!(f,
          "structure.file gives {} structure files, but one structure is \
built here; build each structure with Structure::build_structure_from_file", 
          n),

      CluEError::NestedStructureWeightsFile(file,inner) => write!(f,
          "the structure weights file \"{}\" lists the csv file \"{}\"; \
a weights file lists structure files, not other weights files", file, inner),

      CluEError::StructureGlobNoMatch(pattern) => write!(f,
          "the glob \"{}\" matches no file", pattern),

      CluEError::StructureWeightsFileWithWeight(file) => write!(f,
          "\"{}\" is a structure weights file and has a weight in \
structure.file; set the weights in the csv file", file),

      CluEError::AmbiguousConectSerial(file,n_records,line_number,field,
          repeated) => write!(f,
          "{} CONECT {} of \"{}\" {} atoms by a serial number that {}, the \
first in line {} (\"{}\"), so the bonded atoms are not known; with \
structure.serials = \"sequential\", serial numbers of the file may repeat. \
Set structure.infer_bonds.where = \"replace\" to skip the CONECT records and \
infer every bond from distances, or remove these CONECT records from the file",
          n_records, if *n_records == 1 {"record"} else {"records"}, file,
          if *n_records == 1 {"names"} else {"name"},
          if *repeated {"occurs more than once in the model"}
          else {"is not a decimal number"}, line_number, field),

      CluEError::AmbiguousSpaceGroupSymbol(file,symbol,candidates) 
        => write!(f,
          "the space group \"{}\" of \"{}\" does not fix the origin: it \
fits {}; add the origin choice to the symbol (\":1\" or \":2\") or list the \
symmetry operators in the file", symbol, file, candidates),

      CluEError::InvalidHallSymbol(hall,reason) => write!(f,
          "cannot read the Hall symbol \"{}\": {}", hall, reason),

      CluEError::SpaceGroupIncompatibleCell(file,symbol,reason) => write!(f,
          "the space group \"{}\" does not fit the unit cell of \"{}\": {}",
          symbol, file, reason),

      CluEError::UnknownSpaceGroupNumber(file,number) => write!(f,
          "\"{}\" gives the space group number {}, but space groups are \
numbered 1 to 230", file, number),

      CluEError::UnknownSpaceGroupSymbol(file,symbol) => write!(f,
          "the space group \"{}\" of \"{}\" is not one of the 530 settings \
of the 230 space groups (International Tables for Crystallography Vol. B, \
Table A1.4.2.7); write it as in that table, such as \"P 1 21/c 1\" or \
\"F d -3 m :2\", or list the symmetry operators in the file", symbol, file),

      CluEError::InvalidSymmetryCode(code) => write!(f,
          "cannot read the symmetry code \"{}\"; symmetry codes are \"n\" or \
\"n_klm\", where n >= 1 numbers the symmetry operators and the digits k, l, \
and m are the lattice translations plus 5", code),

      CluEError::InvalidSymmetryOperation(operation,reason) => write!(f,
          "cannot read the symmetry operator \"{}\": {}", operation, reason),

      CluEError::SymmetryCodeUnknownOperator(file,code,n_ops) => write!(f,
          "the symmetry code \"{}\" in \"{}\" names an operator that the \
file does not list; it lists {} symmetry operators", code, file, n_ops),

      CluEError::SymmetryImageCountMismatch(file,atom,n_images,site) 
        => write!(f,
          "atom {} of \"{}\" has {} symmetry images in the unit cell, which \
does not fit {}; check the symmetry operators and the coordinates of the \
atom, or set structure.clash_distance_pbc, the distance within which images \
of an atom are merged", atom, file, n_images, site),

      CluEError::SymmetryImagesOverlap(file,n_overlapping,n_atoms,distance)
        => write!(f,
          "{} of the {} atoms of \"{}\" have symmetry images closer than {} \
\u{212B} to symmetry images of other atoms; the file likely holds more than \
the asymmetric unit (for example the whole unit cell), or its symmetry \
operators or space group (origin choice) do not fit its coordinates. Give a \
file of the asymmetric unit with fitting operators, or a file of the whole \
unit cell in space group P 1 without symmetry operators", n_overlapping,
          n_atoms, file, distance),

      CluEError::SymmetryOperatorsNotAGroup(file,op0,op1) => write!(f,
          "the symmetry operators of \"{}\" are not those of a space group: \
operator {} applied after operator {} is not in the list", file, op0, op1),

      CluEError::SymmetryOperatorsRepeated(file,op0,op1) => write!(f,
          "the symmetry operators {} and {} of \"{}\" are the same, up to a \
lattice translation; list each operator once", op0, op1, file),

      CluEError::SymmetryOperatorsWithoutIdentity(file) => write!(f,
          "the symmetry operators of \"{}\" do not include the identity \
\"x,y,z\"", file),

      CluEError::SymmetryWithoutCell(file) => write!(f,
          "\"{}\" lists symmetry operators, but has no unit cell to apply \
them in", file),

      CluEError::PdbNcsCopiesMissing(file,serial) => write!(f,
          "the MTRIX records of \"{}\" give the noncrystallographic \
symmetry operator {} without its copies (column 60, iGiven, is not 1), so \
the file holds only part of the asymmetric unit; CluE does not apply MTRIX \
operators: write the copies that the operator generates into the file",
          file, serial),

      CluEError::PdbScaleMismatch(file,reason) => write!(f,
          "the SCALE records of \"{}\" do not fit its CRYST1 unit cell: {}; \
the coordinates may be in another frame than the one CluE builds from the \
cell (a along x, b in the xy plane), in which the structure is expanded with \
its symmetry operators, molecules are made whole, and the cell is \
replicated. Write the coordinates in that frame with fitting SCALE records, \
or, for a structure without symmetry operators, set \
structure.replicate_unit_cell = false", file, reason),

      CluEError::ParticlesClash(idx0,elmt0,idx1,elmt1,r,r_clash) => write!(f,
          "{} ({}) and {} ({}) are {} Å apart, closer than the \
clash distance of {} Å",idx0,elmt0,idx1,elmt1,r,r_clash),

      CluEError::Python(msg) => write!(f,
          "{}",msg),

      CluEError::ParticleIsNotActive(ref_index) => write!(f,
          "particle \"{}\" is not active", ref_index),

      CluEError::PropagatorAndDensityNotSameDimension(h,rho) => write!(f,
          "the propagator and density matrix are \"{}\" and \"{}\" dimensional \
respectively: they must have the same dimension",
          h,rho),


      CluEError::PartitionIsIncomplete => write!(f,
          "the partition must assign every spin to a block, with blocks \
numbered 0, 1, ..., n-1 without gaps; block numbers in \
cluster_expansion.clustering.partition_table must be 1, 2, ..., k"),

      CluEError::RenamedPartitioningMethod(old,new) => write!(f,
          "partitioning = \"{}\" was renamed to \"{}\"", old, new),

      CluEError::ResidueNumberAboveMaxInPDB(filename,line,max) => write!(f,
          "\"{}\" has a residue sequence number that is not a decimal \
number, as written for numbers above {}, in line \"{}\"; with \
structure.residue_numbers = \"sequential\", residues are numbered in file \
order instead", filename, max, line),

      CluEError::SecondaryFilterRequiresAnIndex(group) => write!(f,
          "secondary particle group, \"{}\", requires a particle index",
          group),

      CluEError::SerialNotANumberInPDB(file,line_number,line) => write!(f,
          "line {} of \"{}\" has a serial number (columns 7-11) that is not a \
decimal number, as written for more than 99999 atoms: \"{}\"; with \
structure.serials = \"sequential\", the atoms are numbered in file order \
instead", line_number, file, line),

      CluEError::SignalTauAxesLength(filename,n_tau,n_tau2,n_data) 
        => write!(f,
          "cannot write \"{}\": the time columns have {} (tau) and {} (tau2) \
entries, but the signals have {} time points", 
          filename, n_tau, n_tau2, n_data),

      CluEError::SpaceGroupNotP1(space_group) => write!(f,
          "the structure has space group \"{}\" and was not expanded to \
space group P 1, but structure.replicate_unit_cell only applies lattice \
translations; CluE expands a structure with the symmetry operators of its \
file, or with those of its space group symbol (PDB CRYST1, CIF Hall or \
Hermann-Mauguin symbol), but not from a space group number alone. Give the \
symbol or the operators in the file, expand the structure to P 1, or set \
structure.replicate_unit_cell = false", space_group),

      CluEError::SpaceGroupNumberMismatch(file,tag,given,symbol,number)
        => write!(f,
          "{} of \"{}\" is {}, but its space group \"{}\" is No. {}; \
correct one of them", tag, file, given, symbol, number),

      CluEError::SpinGridWeightsDoNotSumToOne(sum,tolerance) => write!(f,
          "the weights of central_spin.position sum to {}, which differs \
from 1 by more than central_spin.weight_tolerance = {}", sum, tolerance),

      CluEError::SpinAlreadyPartitioned(idx,blk) => write!(f,
          "spin {} already partitioned into block {}", idx,blk),

      CluEError::StructureLargerThanCell(axis,span) => write!(f,
          "the structure spans {:.2} unit cells along cell edge {}, \
so the unit cell in the structure file does not describe its periodicity; \
correct or remove the unit cell (CRYST1) record",span,axis),

      CluEError::TensorNotSet(index) => write!(f,
          "no tensor set for particle {}",index),

      CluEError::TooManyAtomsInPDB(filename,max) => write!(f,
          "\"{}\" has more than {} atoms (ATOM/HETATM records) in the \
selected model, more than the PDB format can number with unique serial \
numbers; with structure.serials = \"sequential\", the atoms are numbered in \
file order instead, or use a PDBx/mmCIF file",
          filename, max),

      CluEError::TooManyResiduesInPDB(filename,chain_id,max) => write!(f,
          "chain \"{}\" of \"{}\" has more than {} residues in the \
selected model, which the PDB format cannot number with unique residue \
sequence numbers; with structure.residue_numbers = \"sequential\", residues \
are numbered in file order instead", chain_id, filename, max),

      CluEError::TOMLArrayContainsMultipleTypes => write!(f,
          "TOML array contains data of different types"),

      CluEError::TOMLArrayDoesNotSpecifyATensor => write!(f,
          "cannot interpret TOML array as a tensor"),

      CluEError::TOMLArrayDoesNotSpecifyAVector => write!(f,
          "cannot interpret TOML array as a vector"),

      CluEError::TOMLArrayIsEmpty => write!(f,
          "TOML array is empty"),

      CluEError::TOMLArrayIsNotAMatrix => write!(f,
          "TOML array is not a matrix"),

      CluEError::TOMLArrayIsNotAComplexNumber => write!(f,
          "TOML array is not a complex number"),

      CluEError::TomlPulseStepSpecifier(msg) => write!(f,
          "{}",msg),

      CluEError::UnassignedCosubstitutionGroup(index)=> write!(f,
          "particle {} cannot be assigned to a cosubstitution group",
          index),

      CluEError::UnavailableSpinOp(op_pos,n_ops) => write!(f,
          "spin operator index, {}, exceeds vector length of {}",
          op_pos,n_ops),

      CluEError::UnequalLengths(vec0,len0,vec1,len1) => write!(f,
          "unequal lengths, {} has length {}, but {} has length {}",
          vec0,len0,vec1,len1),

      CluEError::UnexpectedPulseStep(position,expected) => write!(f,
          "pulse step {} should be {}",position,expected),

      CluEError::UnknownPulse(pulse) => write!(f,
          "no pulse named \"{}\"",pulse),

      CluEError::UnrecognizedOption(option) => write!(f,
          "unrecognized option \"{}\"",option),

      CluEError::UnrecognizedVectorSpecifier(specifier) => write!(f,
          "unrecognized vector specifier \"{}\"",specifier),

      CluEError::UnrecognizedUnit(quantity,unit,options) => write!(f,
          "unrecognized unit of {} \"{}\"; the options are {}",
          quantity,unit,options),

      CluEError::VectorSpecifierDoesNotSpecifyUniqueVector(specifier) 
        => write!(f,
          "vector specifier does not specify a unique vector: {}",specifier),

      CluEError::WrongClusterSizeForAnalyticCCE(method, given_size) 
        => write!(f,
          "cluster_expansion.method = \"{}\" treats clusters of one or two \
spins only, but got a cluster of {} spins; with \
cluster_expansion.max_cluster_size <= 2 and \
cluster_expansion.clustering.partitioning = \"singles\", such a cluster \
comes from a cluster_expansion.clustering.partition_table block with \
several spins or from a cluster_expansion.clustering.file",
          method, given_size),

      CluEError::WrongDelayDimension(d_given) => write!(f,
          "delay{} was provided, but only 1 and 2 are available",d_given),

      CluEError::WrongNumberOfAxes(num_axes, expected_num) => write!(f,
          "{} axes were provided, but {} are expected",num_axes, expected_num),

      CluEError::WrongNumberOfCellEdges(n) => write!(f,
          "expected 3 unit cell edges, but got {}",n),

      CluEError::WrongTauDimension(delay_dim, tau_dim) => write!(f,
          "\"{}\" cannot be used with \"{}\"; use \"delay\" with \"tau\" \
or \"-tau\", and \"delay2\" with \"tau2\" or \"-tau2\"",
          if *delay_dim == 2 {"delay2"} else {"delay"},
          if *tau_dim == 2 {"tau2"} else {"tau"}),

      CluEError::WrongBatchSignalLength(filename,found,expected) => write!(f,
          "the signals in \"{}\" have {} time points, but the run has {}; \
the file was written by a run with a different time axis",
          filename, found, expected),

      CluEError::WrongNumberOfBatchSignals(filename,found,expected) => write!(f,
          "\"{}\" has {} signals, but the batch has {} clusters; the file was \
written for a different cluster set or run.cluster_batch_size",
          filename, found, expected),

      CluEError::ZeroClusterBatchSize => write!(f,
          "run.cluster_batch_size must be at least 1"),

      CluEError::ZeroMaxClusterSize => write!(f,
          "the maximum cluster size must be at least 1"),
    }
  }
}

/// This implementation lets a `CluEError` be used wherever a
/// `std::error::Error` is expected, for example as `Box<dyn Error>`.
/// `source()` is left as `None`: `InvalidPulseStep` already includes the
/// message of the error it wraps in its own message.
impl std::error::Error for CluEError{}

//>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>


#[cfg(test)]
mod tests{
  use super::*;
  //----------------------------------------------------------------------------
  // This test checks the text of messages whose wording, spacing, or 
  // key names were corrected.
  #[test]
  fn test_error_messages(){
    let s = |x: &str| x.to_string();
    let cases = vec![
      (CluEError::NoSpinOpForClusterSize(3,2),
       "no spin operators for clusters of size 3 are built, only sizes up to 2"),
      (CluEError::PropagatorAndDensityNotSameDimension(4,2),
       "the propagator and density matrix are \"4\" and \"2\" dimensional \
respectively: they must have the same dimension"),
      (CluEError::ParticlesClash(s("bath particle 0"),s("H"),
          s("bath particle 1"),s("H"),0.5,1.0),
       // The message uses the Angstrom sign, U+212B.
       "bath particle 0 (H) and bath particle 1 (H) are 0.5 \u{212B} apart, \
closer than the clash distance of 1 \u{212B}"),
      (CluEError::CentralSpinDoesNotHaveAnActiveIndex,
       "the central spin (reference index 0) is always active and has no \
position among the active bath particles"),
      (CluEError::NoCentralSpinMultiplicity,
       "the central spin multiplicity is not set"),
      (CluEError::AllVectorsNotSameLength(s("a.csv")),
       "cannot write \"a.csv\": all data columns must have the same length"),
      (CluEError::AllSignalsNotSameLength(s("a.csv")),
       "for \"a.csv\", signals must all have the same length"),
      (CluEError::CannotFindParticleForRefIndex(7),
       "no active bath particle matches reference index \"7\""),
      (CluEError::AnalyticCCEPairNotSpinHalf(s("appa"),1,2,3,3),
       "cluster_expansion.method = \"appa\" treats pairs of spin-1/2 bath \
spins only, but spins 1 and 2 (indices among the active spins, with 0 for \
the central spin) have multiplicities 3 and 3; use \
cluster_expansion.method = \"cce\" or \"gcce\", or exclude these spins"),
      (CluEError::AnalyticCCEPairZeemanMismatch(s("lce"),1,2,0.5),
       "cluster_expansion.method = \"lce\" treats pairs of spins with equal \
nuclear Zeeman frequencies only, but the Zeeman vectors of spins 1 and 2 \
(indices among the active spins, with 0 for the central spin) differ by \
0.5 Hz (different isotopes or chemical shifts); use \
cluster_expansion.method = \"cce\" or \"gcce\", or keep the default \
cluster_expansion.clustering.pair_cutoffs.delta_zeeman"),
      (CluEError::WrongClusterSizeForAnalyticCCE(s("appa"),3),
       "cluster_expansion.method = \"appa\" treats clusters of one or two \
spins only, but got a cluster of 3 spins; with \
cluster_expansion.max_cluster_size <= 2 and \
cluster_expansion.clustering.partitioning = \"singles\", such a cluster \
comes from a cluster_expansion.clustering.partition_table block with \
several spins or from a cluster_expansion.clustering.file"),
      (CluEError::PulseSequenceNotImplemented(
          s("cluster_expansion.method = \"cce\""),
          s("custom pulse sequences")),
       "cluster_expansion.method = \"cce\" does not support custom pulse \
sequences"),
      (CluEError::PathwayLevelNotInTransition(2,[0,1]),
       "a coherence transfer pathway has the energy level 2, which is not in \
central_spin.transition = [0, 1]; cluster_expansion.method = \"cce\" has only \
these two levels"),
      (CluEError::PulseSequenceNotSupported(s("lce"),s("hahn")),
       "cluster method \"lce\" only supports pulse_sequence.sequence = \
\"hahn\""),
      (CluEError::NoApplyPBC,
       "structure.replicate_unit_cell is not set (true, false, or \
[n1, n2, n3])"),
      (CluEError::CentroidGroupHasDistanceSelection(s("ring")),
       "group \"ring\" is used to place the central spin and cannot use \
require.distance, since distances are measured from the central spin"),
      (CluEError::PartitionIsIncomplete,
       "the partition must assign every spin to a block, with blocks \
numbered 0, 1, ..., n-1 without gaps; block numbers in \
cluster_expansion.clustering.partition_table must be 1, 2, ..., k"),
      (CluEError::NoCentralSpinIdentity, "central_spin.identity is not set"),
      (CluEError::NoCentralSpinPosition, "central_spin.position is not set"),
      (CluEError::NoCentralParticle,
       "the structure has no central spin; the central spin is added \
when the structure is built from the config"),
      (CluEError::CentralSpinStateDoesNotFitCluster(6,4),
       "the 4-dimensional central-spin density matrix does not fit the \
6-dimensional cluster Hamiltonian, whose dimension must be a multiple of it"),
      (CluEError::CentralSpinMultiplicityChanged(2,3),
       "the central-spin Hamiltonian has 3 levels, but the spin operators \
were built for a central spin with 2"),
      (CluEError::NoSpinWithIndex(5,3),
       "there is no spin with index 5; the spin indices are 0 to 2"),
      (CluEError::InvalidStevensCoefficientShape(1,5,2),
       "Stevens coefficient entry 1 is a 5×2 matrix, but each entry must \
have one column"),
      (CluEError::CannotReadTOML(s("expected `=`")),
       "cannot parse TOML: expected `=`"),
      (CluEError::Python(s("invalid python code")), "invalid python code"),
      (CluEError::CannotWriteCSV(s("a.csv"),s("permission denied")),
       "cannot write CSV file \"a.csv\": permission denied"),
      (CluEError::CannotWriteFile(s("tensors.txt"),
          s("No space left on device (os error 28)")),
       "cannot write to \"tensors.txt\": No space left on device \
(os error 28)"),
      (CluEError::CannotCreateDir(s("out/info"),s("File exists (os error 17)")),
       "cannot create directory \"out/info\": File exists (os error 17)"),
      (CluEError::CannotReadGrid(s("grid.csv"),
          s("the file contains no grid points")),
       "cannot read grid from \"grid.csv\": the file contains no grid points; \
the grid should be specified as a csv file with one column per dimension, \
followed by a column for the weights"),
      (CluEError::NoCentralSpinTransition,
       "central_spin.transition is not set"),
      (CluEError::NoEnsembleCCE, "cluster_expansion.ensemble is not set"),
      (CluEError::NoMeanFields, "cluster_expansion.mean_fields is not set"),
      (CluEError::ZeroClusterBatchSize, 
       "run.cluster_batch_size must be at least 1"),
      (CluEError::WrongNumberOfBatchSignals(s("b.csv"),3,2),
       "\"b.csv\" has 3 signals, but the batch has 2 clusters; the file was \
written for a different cluster set or run.cluster_batch_size"),
      (CluEError::WrongBatchSignalLength(s("b.csv"),5,8),
       "the signals in \"b.csv\" have 5 time points, but the run has 8; \
the file was written by a run with a different time axis"),
      (CluEError::NoOrientationGrid, "orientations.grid is not set"),
      (CluEError::NoTimeIncrements2, 
       "pulse_sequence.tau2_increments is not set"),
      (CluEError::SignalTauAxesLength(s("a.csv"),3,4,5),
       "cannot write \"a.csv\": the time columns have 3 (tau) and 4 (tau2) \
entries, but the signals have 5 time points"),
      (CluEError::MissingHeader(1,2,s("a.csv")),
       "in \"a.csv\", every entry must have a header, but there are 1 \
headers and 2 columns of data"),
      (CluEError::CannotParseCellType(s("all_cells")),
       "cannot parse \"all_cells\" as cells; the options are \"all\", \
\"primary\", \"extra\", and \"asymmetric\""),
      (CluEError::SpaceGroupNotP1(s("No. 14")),
       "the structure has space group \"No. 14\" and was not expanded to \
space group P 1, but structure.replicate_unit_cell only applies lattice \
translations; CluE expands a structure with the symmetry operators of its \
file, or with those of its space group symbol (PDB CRYST1, CIF Hall or \
Hermann-Mauguin symbol), but not from a space group number alone. Give the \
symbol or the operators in the file, expand the structure to P 1, or set \
structure.replicate_unit_cell = false"),
      (CluEError::CentralSpinSpansMolecules(vec![
          (s("N"),vec![0]), (s("O"),vec![0, 1])]),
       "the groups that place the central spin select atoms of several \
symmetry images of the structure file expanded to P 1 (\"N\" image 0; \
\"O\" images 0, 1) that are not one bonded molecule, so the spin would be \
spread over several molecules; set cells = \"asymmetric\" in the groups to \
select only the atoms of the file, add the bonds between the images if they \
form one molecule (e.g. structure.infer_bonds.where = \"add\"), or give the \
position as serials or as rows [x, y, z, weight]"),
      (CluEError::BathSpinAtCentralSpinPosition(
          s("bath particle 27 (serial 28, cell 0)"),s("14N"),0,2),
       "bath particle 27 (serial 28, cell 0) (14N) is at \
central_spin.position[0], a point of the central spin distribution, so its \
point-dipole hyperfine coupling is undefined; give it a hyperfine tensor in \
its group (e.g. 14N.hyperfine), or remove it from the bath \
(drop_probability = 1.0 in its group)"),
      (CluEError::BathSpinAtCentralSpinPosition(
          s("bath particle 27 (serial 28, cell 0)"),s("14N"),0,1),
       "bath particle 27 (serial 28, cell 0) (14N) is at the central spin \
position, so its point-dipole hyperfine coupling is undefined; give it a \
hyperfine tensor in its group (e.g. 14N.hyperfine), or remove it from the \
bath (drop_probability = 1.0 in its group)"),
      (CluEError::InvalidSpinGridWeights(0.0),
       "the weights of central_spin.position sum to 0, but they must sum to \
a positive number"),
      (CluEError::SpinGridWeightsDoNotSumToOne(0.9,1e-9),
       "the weights of central_spin.position sum to 0.9, which differs from 1 \
by more than central_spin.weight_tolerance = 0.000000001"),
      (CluEError::DensityMatrixTraceVanishes(s("Tr[exp(-βH)]"),1e-15),
       "cannot normalize the thermal density matrix: |Tr[exp(-βH)]| = 1e-15 \
is below 1e-12; check the temperature and the energy scale of the \
Hamiltonian"),
      (CluEError::CannotCreateFile(s("out/a.csv"),s("permission denied")),
       "cannot create \"out/a.csv\": permission denied"),
      (CluEError::GroupHasNoSelection(s("methyl")),
       "group \"methyl\" has no require or forbid table, so it selects no \
atoms; require = {} selects all atoms (of the cells set by cells)"),
      (CluEError::MutuallyExclusiveKeys(s("exchange_coupling"),
          s("c3_tunnel_splitting")),
       "exchange_coupling and c3_tunnel_splitting are mutually exclusive"),
      (CluEError::UnexpectedPulseStep(1,s("a pi pulse")),
       "pulse step 1 should be a pi pulse"),
      (CluEError::UnknownPulse(s("pi/4")), "no pulse named \"pi/4\""),
      (CluEError::WrongNumberOfCellEdges(2),
       "expected 3 unit cell edges, but got 2"),
      (CluEError::CannotParseLineInFile(s("a.pdb"),5,s("CONECT x")),
       "cannot parse line 5 of \"a.pdb\": \"CONECT x\""),
      (CluEError::DuplicateSerial(s("a.pdb"),7),
       "the serial number 7 occurs more than once in \"a.pdb\"; with \
structure.serials = \"sequential\", the atoms are numbered in file order \
instead"),
      (CluEError::TooManyAtomsInPDB(s("a.pdb"),100000),
       "\"a.pdb\" has more than 100000 atoms (ATOM/HETATM records) in the \
selected model, more than the PDB format can number with unique serial \
numbers; with structure.serials = \"sequential\", the atoms are numbered in \
file order instead, or use a PDBx/mmCIF file"),
      (CluEError::SerialNotANumberInPDB(s("a.pdb"),3,s("ATOM  A0000")),
       "line 3 of \"a.pdb\" has a serial number (columns 7-11) that is not a \
decimal number, as written for more than 99999 atoms: \"ATOM  A0000\"; with \
structure.serials = \"sequential\", the atoms are numbered in file order \
instead"),
      (CluEError::AmbiguousConectSerial(s("a.pdb"),2,9,s("5"),true),
       "2 CONECT records of \"a.pdb\" name atoms by a serial number that \
occurs more than once in the model, the first in line 9 (\"5\"), so the \
bonded atoms are not known; with structure.serials = \"sequential\", serial \
numbers of the file may repeat. Set structure.infer_bonds.where = \
\"replace\" to skip the CONECT records and infer every bond from distances, \
or remove these CONECT records from the file"),
      (CluEError::AmbiguousConectSerial(s("a.pdb"),1,4,s("A0000"),false),
       "1 CONECT record of \"a.pdb\" names atoms by a serial number that is \
not a decimal number, the first in line 4 (\"A0000\"), so the bonded atoms \
are not known; with structure.serials = \"sequential\", serial numbers of \
the file may repeat. Set structure.infer_bonds.where = \"replace\" to skip \
the CONECT records and infer every bond from distances, or remove these \
CONECT records from the file"),
      (CluEError::CifSyntax(s("a.cif"),7,s("loop_ has no data names")),
       "cannot read line 7 of the CIF file \"a.cif\": loop_ has no data \
names"),
      (CluEError::CifUnexpectedValueType(s("a.cif"),s("_cell.length_a"),3),
       "_cell.length_a on line 3 of \"a.cif\" is a CIF 2.0 list or table, \
but CluE reads a single value for it"),
      (CluEError::CifCellConventionMismatch(s("a.cif")),
       "the coordinates of \"a.cif\" are in another frame than the one CluE \
builds from the unit cell (a along x, b in the xy plane): \
_atom_sites.fract_transf_matrix or _atom_sites.fract_transf_vector does not \
match _cell; write the coordinates in that frame (as the PDB SCALE records \
of a standard entry do) or give the structure without a unit cell"),
      (CluEError::CompressedStructureFile(s("a.cif.gz")),
       "\"a.cif.gz\" is compressed; decompress it (for example with gunzip) \
and set structure.file to the decompressed file"),
      (CluEError::CifInvalidCell(s("a.cif"),s("x")),
       "the unit cell of data block \"x\" in \"a.cif\" has no volume or is \
the 1 \u{212B} placeholder cell, so the fractional coordinates of its atoms \
cannot be converted"),
      (CluEError::CifMissingItem(s("a.cif"),s("x"),s("_cell_length_a")),
       "data block \"x\" in \"a.cif\" has no value for _cell_length_a"),
      (CluEError::CifModelNotFound(s("a.cif"),1,1),
       "structure.pdb_model_index = 1, but \"a.cif\" has 1 model (the first \
is 0)"),
      (CluEError::CifModelNotFound(s("a.cif"),3,2),
       "structure.pdb_model_index = 3, but \"a.cif\" has 2 models (the first \
is 0)"),
      (CluEError::CifMultipleAtomBlocks(s("a.cif"),vec![s("x"),s("y")]),
       "\"a.cif\" has atoms in several data blocks (x, y); write the structure \
to be read into a file of its own"),
      (CluEError::CifNoAtomBlock(s("a.cif")),
       "\"a.cif\" has no data block with atoms (_atom_site)"),
      (CluEError::CifUnknownBondAtom(s("a.cif"),9,s("C7")),
       "the bond on line 9 of \"a.cif\" names the atom \"C7\", which is not \
in _atom_site"),
      (CluEError::CifValueNotANumber(s("a.cif"),s("_cell_length_a"),4,s("?")),
       "_cell_length_a on line 4 of \"a.cif\" is \"?\", which is not a number"),
      (CluEError::NoRngSeed, "run.rng_seed is not set"),
      (CluEError::CannotParseManifest(s("out/clue_manifest.toml"),
          s("missing field `rng_seed`")),
       "cannot read the output record \"out/clue_manifest.toml\": missing \
field `rng_seed`"),
      (CluEError::UnrecognizedOutput(s("out"),vec![s("a.csv"),s("b")]),
       "the output directory \"out\" is not empty, but it has no \
clue_manifest.toml, so it was not written by this version of CluE; it \
contains a.csv, b; move these files or set a different output.directory"),
      (CluEError::OutputVersionMismatch(s("out"),s("0.9.0"),s("1.0.0")),
       "the output in \"out\" was written by CluE 0.9.0, but this is CluE \
1.0.0; move it or set a different output.directory"),
      (CluEError::OutputConfigMismatch(s("out"),
          vec![s("radius:"),s("  - 8.0,"),s("  + 9.0,")], None),
       "the output in \"out\" belongs to a different simulation; the \
settings differ (- recorded, + now):\n  radius:\n    - 8.0,\n    + 9.0,\n\
Move the output or set a different output.directory"),
      (CluEError::OutputConfigMismatch(s("out"), vec![s("  + x,")], 
          Some((s("rustc 1.0.0"),s("rustc 2.0.0")))),
       "the output in \"out\" belongs to a different simulation; the \
settings differ (- recorded, + now):\n    + x,\nThis output was written by \
a CluE build compiled with rustc 1.0.0; this build uses rustc 2.0.0. \
Different Rust compilers can format the configuration differently, so the \
differences listed above may be formatting only. If so, the existing output \
is still valid; move it or set a different output.directory"),
      (CluEError::OutputNeedsSeed(s("out"),42),
       "the output in \"out\" was computed with run.rng_seed = 42, but \
run.rng_seed is not set; set rng_seed = 42 in the [run] table to resume it, \
or set a different output.directory"),
      (CluEError::OutputSeedMismatch(s("out"),42,7),
       "the output in \"out\" was computed with run.rng_seed = 42, but \
run.rng_seed is 7; set rng_seed = 42 to resume it, or set a different \
output.directory"),
      (CluEError::OutputStructureRemoved(s("out"),s("a.pdb"),s("structure_1")),
       "the output in \"out\" contains structure \"a.pdb\" (structure_1), which is \
not an input structure, or whose file contents changed; structures can be \
added to an output, but not removed or changed; restore the structure file \
or set a different output.directory"),
      (CluEError::OutputFewerRuns(s("out"),s("a.pdb"),3,2),
       "the output in \"out\" has 3 instances of structure \"a.pdb\", but \
run.number_runs = 2; number_runs can be increased to resume an output, but \
not decreased; set number_runs to at least 3 or set a different \
output.directory"),
      (CluEError::OutputSeedSequenceChanged(s("out"),s("instance 2")),
       "the seeds recorded in \"out\" differ from the seeds this build \
derives from run.rng_seed (instance 2), so the output cannot be resumed; \
move it or set a different output.directory"),
      (CluEError::OutputBatchSizeMismatch(s("out"),1000,500),
       "the auxiliary signals in \"out\" were saved in batches of \
run.cluster_batch_size = 1000, but it is 500; set cluster_batch_size = 1000 \
to resume the output"),
      (CluEError::CannotReadStructureWeights(s("w.csv"),3,s("blank")),
       "cannot read the structure weights file \"w.csv\", line 3: blank"),
      (CluEError::DuplicateStructureFile(s("/d/a.pdb"),s("a.pdb"),s("*.pdb")),
       "the structure file \"/d/a.pdb\" is given twice, by \"a.pdb\" and by \
\"*.pdb\"; each file can be given only once (files with identical contents \
but different names are allowed)"),
      (CluEError::InvalidIsotopeAbundance(s("g"),s("13C"),-0.2),
       "group \"g\": isotopes.13C = -0.2 is not a non-negative number"),
      (CluEError::IsotopeAbundancesDoNotSumToOne(s("g"),s("13C 0.3"),0.3,1e-9),
       "group \"g\": the isotope abundances (13C 0.3) sum to 0.3, which \
differs from 1 by more than abundance_tolerance = 0.000000001; list every \
isotope, for example isotopes = {1H = 0.7, 2H = 0.3}"),
      (CluEError::RenamedPartitioningMethod(s("exchange_groups"),s("rotors")),
       "partitioning = \"exchange_groups\" was renamed to \"rotors\""),
      (CluEError::DuplicateGroupName(s("g")),
       "group \"g\" is given in more than one [[groups]] entry; group names \
must be unique"),
      (CluEError::InvalidStructureFile(s("\"a.pdb\" does not exist")),
       "\"a.pdb\" does not exist"),
      (CluEError::InvalidStructureGlob(s("[a"),s("invalid range pattern")),
       "cannot expand the glob \"[a\": invalid range pattern"),
      (CluEError::InvalidStructureWeight(s("a.pdb"),s("0")),
       "the weight of \"a.pdb\" is 0; weights must be finite numbers greater \
than 0 (to drop a file, leave it out)"),
      (CluEError::MultipleStructureFiles(2),
       "structure.file gives 2 structure files, but one structure is built \
here; build each structure with Structure::build_structure_from_file"),
      (CluEError::NestedStructureWeightsFile(s("w.csv"),s("v.csv")),
       "the structure weights file \"w.csv\" lists the csv file \"v.csv\"; a \
weights file lists structure files, not other weights files"),
      (CluEError::StructureGlobNoMatch(s("f_*.pdb")),
       "the glob \"f_*.pdb\" matches no file"),
      (CluEError::StructureWeightsFileWithWeight(s("w.csv")),
       "\"w.csv\" is a structure weights file and has a weight in \
structure.file; set the weights in the csv file"),
      (CluEError::AmbiguousSpaceGroupSymbol(s("a.pdb"),s("F d -3 m"),
          s("\"F d -3 m :1\" and \"F d -3 m :2\"")),
       "the space group \"F d -3 m\" of \"a.pdb\" does not fix the origin: \
it fits \"F d -3 m :1\" and \"F d -3 m :2\"; add the origin choice to the \
symbol (\":1\" or \":2\") or list the symmetry operators in the file"),
      (CluEError::InvalidHallSymbol(s("P 22"),s("a reason")),
       "cannot read the Hall symbol \"P 22\": a reason"),
      (CluEError::SpaceGroupIncompatibleCell(s("a.pdb"),s("P 4"),
          s("a reason")),
       "the space group \"P 4\" does not fit the unit cell of \"a.pdb\": a \
reason"),
      (CluEError::UnknownSpaceGroupNumber(s("a.cif"),231),
       "\"a.cif\" gives the space group number 231, but space groups are \
numbered 1 to 230"),
      (CluEError::UnknownSpaceGroupSymbol(s("a.pdb"),s("P 7")),
       "the space group \"P 7\" of \"a.pdb\" is not one of the 530 settings \
of the 230 space groups (International Tables for Crystallography Vol. B, \
Table A1.4.2.7); write it as in that table, such as \"P 1 21/c 1\" or \
\"F d -3 m :2\", or list the symmetry operators in the file"),
      (CluEError::SymmetryImagesOverlap(s("a.pdb"),4,4,0.5),
       "4 of the 4 atoms of \"a.pdb\" have symmetry images closer than 0.5 \
\u{212B} to symmetry images of other atoms; the file likely holds more than \
the asymmetric unit (for example the whole unit cell), or its symmetry \
operators or space group (origin choice) do not fit its coordinates. Give a \
file of the asymmetric unit with fitting operators, or a file of the whole \
unit cell in space group P 1 without symmetry operators"),
      (CluEError::InvalidSymmetryCode(s("0_555")),
       "cannot read the symmetry code \"0_555\"; symmetry codes are \"n\" or \
\"n_klm\", where n >= 1 numbers the symmetry operators and the digits k, l, \
and m are the lattice translations plus 5"),
      (CluEError::InvalidSymmetryOperation(s("2x,y,z"),s("a reason")),
       "cannot read the symmetry operator \"2x,y,z\": a reason"),
      (CluEError::SymmetryCodeUnknownOperator(s("a.cif"),s("5_555"),4),
       "the symmetry code \"5_555\" in \"a.cif\" names an operator that the \
file does not list; it lists 4 symmetry operators"),
      (CluEError::SymmetryImageCountMismatch(s("a.cif"),s("\"C1\""),4,
          s("its site multiplicity 1")),
       "atom \"C1\" of \"a.cif\" has 4 symmetry images in the unit cell, which \
does not fit its site multiplicity 1; check the symmetry operators and the \
coordinates of the atom, or set structure.clash_distance_pbc, the distance \
within which images of an atom are merged"),
      (CluEError::SymmetryOperatorsNotAGroup(s("a.cif"),2,3),
       "the symmetry operators of \"a.cif\" are not those of a space group: \
operator 2 applied after operator 3 is not in the list"),
      (CluEError::SymmetryOperatorsRepeated(s("a.cif"),2,3),
       "the symmetry operators 2 and 3 of \"a.cif\" are the same, up to a \
lattice translation; list each operator once"),
      (CluEError::SymmetryOperatorsWithoutIdentity(s("a.cif")),
       "the symmetry operators of \"a.cif\" do not include the identity \
\"x,y,z\""),
      (CluEError::PdbNcsCopiesMissing(s("a.pdb"),2),
       "the MTRIX records of \"a.pdb\" give the noncrystallographic \
symmetry operator 2 without its copies (column 60, iGiven, is not 1), so the \
file holds only part of the asymmetric unit; CluE does not apply MTRIX \
operators: write the copies that the operator generates into the file"),
      (CluEError::PdbScaleMismatch(s("a.pdb"),s("SCALE2 is missing")),
       "the SCALE records of \"a.pdb\" do not fit its CRYST1 unit cell: \
SCALE2 is missing; the coordinates may be in another frame than the one CluE \
builds from the cell (a along x, b in the xy plane), in which the structure \
is expanded with its symmetry operators, molecules are made whole, and the \
cell is replicated. Write the coordinates in that frame with fitting SCALE \
records, or, for a structure without symmetry operators, set \
structure.replicate_unit_cell = false"),
      (CluEError::SpaceGroupNumberMismatch(s("a.cif"),
          s("_space_group_IT_number"),14,s("-P 2yc"),13),
       "_space_group_IT_number of \"a.cif\" is 14, but its space group \
\"-P 2yc\" is No. 13; correct one of them"),
      (CluEError::SymmetryWithoutCell(s("a.cif")),
       "\"a.cif\" lists symmetry operators, but has no unit cell to apply \
them in"),
    ];
    for (error, message) in cases{
      assert_eq!(error.to_string(), message, "{:?}", error);
    }

    // CluEError implements std::error::Error, with the same text as Display
    // and no source, also for the variant that wraps another error.
    let boxed: Box<dyn std::error::Error> = Box::new(CluEError::NoApplyPBC);
    assert_eq!(boxed.to_string(), CluEError::NoApplyPBC.to_string());
    assert!(boxed.source().is_none());
    let step = CluEError::InvalidPulseStep(2,Box::new(CluEError::NoApplyPBC));
    assert!(std::error::Error::source(&step).is_none());
    let as_box = || -> Result<(),Box<dyn std::error::Error>>{
      Err(CluEError::NoApplyPBC)?
    };
    assert_eq!(as_box().unwrap_err().to_string(),
        CluEError::NoApplyPBC.to_string());

    // Messages do not end with a period, since main.rs adds one.
    let header = CluEError::ClusterFileContainsNoHeader(s("c.txt")).to_string();
    assert!(!header.ends_with('.'));

    // Units list the options for the quantity.
    let err = crate::physical_constants::distance_unit_to_meters("in")
      .unwrap_err();
    assert_eq!(err.to_string(), 
        "unrecognized unit of distance \"in\"; the options are \
fm, pm, nm, μm, mm, cm, m, km, \u{212B}");

    // Lebedev grid sizes name the key.
    let err = crate::integration_grid::IntegrationGrid::lebedev(7)
      .unwrap_err();
    assert!(err.to_string().starts_with(
          "orientations.number = 7 is not a valid Lebedev grid size"));
    assert!(err.to_string().contains("194, 230,"));
    assert!(err.to_string().contains("4802, 5294,"));
  }
  //----------------------------------------------------------------------------
}
