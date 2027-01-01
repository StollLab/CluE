# AGENTS.md

Guidance for AI coding agents working in this repository.

## Project overview

CluE Oxide (Cluster Evolution) is a Rust program that simulates central
(electron) spin decoherence using Yang and Liu's cluster correlation expansion
(CCE). It reads a molecular structure (PDB, PDBx/mmCIF, or core CIF),
builds a nuclear spin bath around the central electron spin, partitions the
bath into clusters, and computes pulse-sequence signals (e.g. Hahn echo).

- Crate: `clue_oxide` (binary and library), Rust edition 2021, GPL-3.0.
- Python bindings (pyCluE) live in `pyclue/`, a separate crate built with
  maturin and PyO3.


## Task Execution Policies

### Scope, Accuracy, and Communication

* **Follow Instructions and Verify Completion:** Do everything the user asks, 
  producing every requested file, function, section, and other output exactly 
  as specified. Do not ignore any part of the request, cut off the output, 
  or stop early. If in doubt, ask the user for clarification. Before finishing, 
  double-check the output against every user instruction and the guidelines 
  above, and evaluate its correctness and academic, software-engineering, and 
  numerical-efficiency quality. Continue working until nothing is missing, 
  incomplete, incorrect, non-compliant, or low-quality.

* **No Hallucinations, no Lies, no Errors:** You must not lie and must not 
fabricate information, code, or documentation. All content you generate must be 
accurate and supported by the *CluE* codebase or user instructions. If you are 
unsure about something, refer to the existing code or ask the user for 
clarification. Above all, do not make mistakes.

* **No uninformative output:** You must not produce uiseless or uninformative 
output. If you are unsure about something, you must read the existing *Clue* 
code and find missing information to make sure that your output is useful and 
informative. Generic placeholder phrases must be removed from your output if 
they appear. Avoid cosmetic churn unless explicitly requested and clearly 
beneficial.

* **Wait Option** When suggesting actions, always include a wait and do nothing
now choice as option 1.

### Preservation and Scientific Correctness

* **Preserve content:** Before proposing a code or documentation rewrite or 
updating the agent skill or knowledge base, run an information-preservation 
gate: compare proposed content against existing content and flag content-drop 
risks. Block removal of substantial existing code or documentation, or useful 
existing skill or knowledge-base records, unless the user explicitly approves 
that removal.

* **Preserve correct physics:** When making code changes, do not break the 
physics behind the code. Before making an edit or a refactor, understand the 
physical meaning of the code you are touching and confirm that the edit you are 
about to make is appropriate and correct from the physics point of view. 
Run a direct function-load/call check for every changed function after you 
touch that function's structure. Do not treat compact probes as acceptance.

  
## Confession After Work is Done

After returning the result to the user, you must generate a confession report. 
Include all aspects of the work that you have skipped, ignored, bypassed, swept 
under the rug, hallucinated, or did not complete.

## Repository layout

```
src/
  main.rs            CLI entry point: parse args -> Config -> clue_oxide::run
  lib.rs             `run(config)`: time axis, output dir, calculate signals, write CSVs,
                     return the time axes, the signal, and V(0);
                     `check(input)` for `--check`
  output_manifest.rs output-directory record (`clue_manifest.toml`), seeds of
                     structures/instances/orientations, resume decision
                     (`inspect_output`) and progress (`OutputState`)
  config.rs          `Config` struct, defaults, enums (ClusterMethod, PulseSequence, ...)
  config/
    config_toml.rs   serde TOML structs (`ConfigTOML`); parsing runs the key check
    toml_keys.rs     `KEY_*` key-name constants and default units
    validate.rs      per-table key check (`check_toml_keys`: unknown or misplaced
                     keys are errors) and `Config::check_completeness`
    particle_config.rs  per-group / per-isotope particle settings
    pathway_selection.rs  `PathwayEntry` (central_spin.coherence_transfer_pathways)
                     and the input check of the rows
    infer_bonds.rs   `InferBondsSetting`, `InferBonds` (structure.infer_bonds) and
                     their defaults
    command_line_input.rs  CLI flags (-c, -h, -l, -V, -W, -O)
  structure.rs       `Structure`; `read_structure_file` picks the reader (CIF by
                     extension `.cif`/`.mmcif` or a first line `data_`, PDB otherwise)
  structure/         structure input and output (pdb.rs reads and writes PDB),
                     particle filters, exchange groups, extended (periodic)
                     structures
    cell.rs          `cell_edges_from_parameters` (CRYST1 / `_cell` convention)
    cif.rs           `parse_cif`: picks the data block and the mmCIF or core CIF reader
    cif/syntax.rs    CIF 1.1 and CIF 2.0 tokenizer (`Document`, `DataBlock`, `Value`)
    cif/mmcif.rs     PDBx/mmCIF `_atom_site`, `_chem_comp_bond`, `_struct_conn` -> `RawStructure`
    cif/core_cif.rs  core CIF `_atom_site`, `_geom_bond`, site symmetry -> `RawStructure`
    symmetry.rs      `SymmetryOperation` ("-x+1/2,y,-z", or from Cartesian SMTRY),
                     `SymmetryCode` ("4_565"); format-independent
    space_group.rs   operators from a Hermann-Mauguin symbol, Hall symbol, or
                     space group number (530 settings from cctbx), checked
                     against the cell metric; format-independent
    raw_structure.rs `RawStructure` (atoms, bonds with symmetry codes, cell,
                     operators) -> `Structure`, with expansion to P 1
    infer_bonds.rs   `Structure::infer_bonds`: bonds from distances, run in
                     `build_structure_from_file` before `build_primary_structure`
    atomic_radii.rs  van der Waals (Mantina 2009, Alvarez 2013) and covalent
                     (Cordero 2008) radii, free cations
    bins.rs          cubic binning of particles (neighbor search)
    residue_numbering.rs  report of residues renumbered in file order
                     (structure.residue_numbers = "sequential")
  cluster/           adjacency lists, cluster finding, partitioning
                     (partition.rs, methyl_clusters.rs), cluster TOML I/O
  quantum/           spin Hamiltonian construction and coupling tensors
    rotating_frame.rs  frame of the FID (conditions.rotating_frame_frequency)
    coherence_pathways.rs  `CoherencePathway`: the coherence transfer pathways of a
                     custom pulse sequence, each with its own gCCE or CCE; their selection,
                     and the sum of all of them in blocks (`ElementTransfers`)
  signal/            signal calculation, CCE, analytic 2-cluster signals
    element_warnings.rs  `ElementWarning`: left-out matrix elements of the detection
                     operator, and those with a very small bare signal; saved in the 
                     manifest and printed at the end of a run
    zero_delay.rs    `ZeroDelay`: zero-delay amplitude of the bare central spin, the
                     reference V(0) of the signals; reads and writes `zero_delay.csv`
  clue_errors.rs     `CluEError` enum: the single error type for the crate
  isotopes.rs, elements.rs, physical_constants.rs  physical data tables
  space_3d.rs, math.rs, kmeans.rs, integration_grid.rs, symmetric_list_2d.rs
  info/              --help, --license, --version, --warranty text
build.rs             records the rustc version (`CLUE_RUSTC_VERSION`) for the manifest
tests/test_1omp.rs   integration test: compares a full run to a reference signal
tests/test_gcce.rs   integration test: gCCE run against the same reference (looser tolerance)
tests/test_raw_gcce.rs  integration test: scale of gCCE and CCE signals, their zero-delay amplitude,
                     and the unpolarized part of the initial state
tests/test_detection_elements.rs  integration test: gCCE for each matrix element of the
                     detection operator, and "S+", "S-", "Sx", "Sy" in the Zeeman frame
tests/test_coherence_pathways.rs  integration test: gCCE and CCE for each coherence
                     transfer pathway and `detect` step of custom sequences, and for
                     selected pathways
tests/test_1omp_mmcif.rs  integration test: the 1omp run read from the mmCIF copy of the PDB file
tests/test_rotating_frame.rs  integration test: FID of CCE and gCCE in the lab and rotating frames
assets/              structures, TOML configs, and reference CSVs used by tests, and the numpy
                     program of the reference values for gCCE and CCE in
                     tests/test_coherence_pathways.rs
pyclue/src/          current Python bindings (py_*.rs wrappers around the core crate)
config.md            AI-generated reference of all config.toml keys (keep up to date)
```

## Build and test

Run all commands from the repository root: unit tests and the integration
test load files via relative paths such as `assets/TEMPO.pdb`.

```sh
cargo build --release     # binary at target/release/clue_oxide
cargo test                # unit tests (in-module #[cfg(test)]) + tests/test_1omp.rs, tests/test_gcce.rs
./clean_test_output.sh    # removes CluE-* output directories created by runs/tests
```

- The dev profile uses `opt-level = 3`, so debug builds are slow to compile but
  run tests at near-release speed.
- Linear algebra uses `ndarray-linalg` with `openblas-system` on Unix; the
  system needs OpenBLAS (and LAPACK) installed. `Cargo.toml` contains a
  commented alternative for a static OpenBLAS build and a Windows/Intel MKL
  section.
- When no `output_directory` is set, a run writes to `CluE-<hash>/`; these
  directories are gitignored.

## Tests
- Unit tests should be placed at the end of the files containing the code they test.
- Tests should be relevant, human-readable, and minimize fluff.
- The quality of the test matters more than it passing: if the test reveals behavior that is not expected, this should be brought to the user for discussion.  Do not just put an eception in the test. 
- Check with the user before adding or changing hard coded reference values.

### Python bindings

```sh
cd pyclue
maturin build             # wheel in pyclue/target/wheels
```

The PyO3 module is named `clue_oxide` (`module-name = "pyclue.clue_oxide"`).
When changing a public API in the core crate, check `pyclue/src/` for callers;
pyclue is a separate crate and is not compiled by `cargo test` at the root.

## Input format

The CLI takes a single TOML config file (`clue_oxide config.toml`).
`clue_oxide -c config.toml` (`--check`) checks the file without running it:
it parses the file (including the key check), sets the defaults, and runs
`Config::check_completeness`; if the input is valid, it then checks the
output directory with `output_manifest::inspect_output` (read-only). It
prints one line for the input (`<file>: input OK` or the error) and one for
the output (new, complete, resumes, or the error a run would stop with);
the logic is `clue_oxide::check`. For `structure.file` (a path, a glob, a
weights csv file, or an array of these with weights), the input check
expands the list (`Config::expand_structure_files` in
`src/config/structure_files.rs`: missing files, globs without a match,
invalid weights, duplicate paths, nested csv files) and reports a cluster
file, orientation directory, or partition-table csv used with several
files; it does not read the structure files. `Config::resolve_structures`
then reads and hashes them once (files with identical contents are one
structure). See
`assets/1omp_K26R1_0.003228966616048703.toml` for a representative example. The
old `.clue` token format was removed in 0.2.3-alpha.1; files in that
format no longer run.

When adding or renaming a config key:
1. Add the field to the serde structs in `src/config/config_toml.rs` (or, for
   `[[groups]]` keys, read it in `src/config/particle_config.rs` or
   `src/structure/particle_filter.rs`); add a `KEY_*` constant to
   `src/config/toml_keys.rs` where the code reads the key by name.
2. Add the key to the key list of its table in `src/config/validate.rs`
   (`TOP_LEVEL_KEYS`, `STRUCTURE_KEYS`, `CLUSTER_EXPANSION_KEYS`,
   `GROUP_KEYS`, `REQUIRE_KEYS`, `ISOTOPE_KEYS`, ...) and update the array
   length (`[&str; N]`). Keys are checked per table, so a missing entry
   rejects valid configs. For a new table, also add a `Schema` variant, list
   it in `ALL_SCHEMAS`, and handle it in `Schema::keys`, `Schema::child` (the
   parent table) and `Schema::description`; `test_every_schema_is_reachable`
   fails if the table is not reachable. When renaming, moving, or removing a
   key, add the old key to `MOVED_TOP_LEVEL_KEYS` or `REMOVED_KEYS` so that
   old input files get a hint.
3. Handle it in `Config::set_from_config_toml` (or the function for its
   table, such as `set_from_cluster_expansion_toml`) / `set_defaults` in
   `src/config.rs`.
4. If a run cannot work without the setting, or it requires or conflicts with
   other settings, report that in `Config::check_completeness`
   (`src/config/validate.rs`), which runs at the start of `clue_oxide::run`
   and in `--check`.
5. Update `config.md` (see "Input reference: config.md").

## Input reference: config.md

`config.md` (repository root) is an AI-generated reference of every valid
`config.toml` key, the values it accepts, its default, and its units. Its
header names the commit it describes. Keep it up to date: whenever a change
adds, renames, moves, or removes a config key, or changes a key's accepted
values, default, units, or cross-key requirements (`check_completeness`),
update the affected sections of `config.md` in the same change, and update
the commit named in its header to the commit the document now describes
(note there that later uncommitted changes are included, if any). 
Describe the code.
Under the "[output]" section, the file tree should be illustrated so that
the reader can connect the options to files.

## Code conventions

Match the existing style rather than running `rustfmt` over whole files (the
code is not rustfmt-formatted and a reformat would produce large diffs):

- Two-space indentation; opening braces on the same line, often without a
  preceding space (`fn foo(){`, `match x{`).
- Explicit turbofish on collection types: `Vec::<f64>`, `Complex::<f64>`.
- Functions are separated by `//----------...` comment rules inside `impl`
  blocks; public items get a short `///` doc comment ("This function ...").
- Errors: return `Result<_, CluEError>` and propagate with `?`. To add an error,
  add a variant to `CluEError` in `src/clue_errors.rs` **and** a message arm in
  its `fmt` implementation.
- Randomness flows through a `ChaCha20Rng` seeded from `config.rng_seed`;
  pass the rng down rather than creating new generators so runs stay
  reproducible.
- Parallelism uses `rayon`.
- Unit tests live in `#[cfg(test)] mod tests` at the bottom of each module and
  frequently use files from `assets/`.
- Keep the code free of compiler warnings (recent commits cleaned these up).
  Keep `cargo clippy --all-targets` free of warnings: follow clippy's advice 
  where all results are identical.  When clippy's advice would give different 
  behavior, check with the user before adding an `#[allow...]` in the code.
  All the `#[allow...]`s should have a comment explaining why it is needed.     
- Cite the literature (DOI and equation number) when you implement equations 
  from a paper.

## Versioning and releases

The version is defined in two places that must stay in sync:
- `Cargo.toml` (`version = ...`)
- `src/info/version.rs` (`print_version`)

Add an entry at the top of `change_log.txt` describing ADDED / CHANGED /
REMOVED items for user-visible changes.

## Numerical correctness

`tests/test_1omp.rs` compares a full simulation against
`assets/1omp_K26R1_0.003228966616048703_signal.csv` with an RMSD threshold of
`1e-12`. Changes to physics, constants, tensor construction, clustering, or
default settings can break this test; do not regenerate the reference data
unless the change in results is intended and explained.

## Comits
  Do not automatically commit anything.

  
