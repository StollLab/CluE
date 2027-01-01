# CluE Oxide input file reference (`config.toml`)

> **AI-generated document.** This file was written by an AI coding agent
> (Claude Opus 5.5, via Claude Code) from the source code. It has not been
> reviewed line by line by a maintainer. Where it and the code disagree, the
> code is right; please report or fix the discrepancy.
>
> **Code version.** This reference describes the input format of commit
> `650d3ee` ("implemented coherence pathway selection", branch `dev`, crate
> version `1.0.0-dev`), with the uncommitted changes of step 6c of
> `plan_norm.md` (custom pulse sequences with `method = "cce"`) included. Keys,
> defaults, or behavior added or changed after that are not covered.

The sources of truth are:

| What | Where |
|------|-------|
| Allowed keys per table | `src/config/validate.rs` (`*_KEYS`, `Schema`) |
| Typed fields of each table | `src/config/config_toml.rs` |
| Conversion to `Config`, units, defaults | `src/config.rs` (`set_from_config_toml`, `set_defaults`) |
| Cross-key requirements | `Config::check_completeness` in `src/config/validate.rs` |
| `[[groups]]` | `src/config/particle_config.rs`, `src/structure/particle_filter.rs` |
| `pulse_sequence.sequence` | `src/config/pulse_sequence.rs` |
| `central_spin.coherence_transfer_pathways` | `src/config/pathway_selection.rs` |
| `structure.file` | `src/config/structure_files.rs` |
| `structure.infer_bonds` | `src/config/infer_bonds.rs`, `src/structure/infer_bonds.rs`, `src/structure/atomic_radii.rs` |
| `structure.residue_numbers` | `ResidueNumbering` in `src/config.rs`, `SequentialResidues` in `src/structure/pdb.rs`, `read_atoms` in `src/structure/cif/mmcif.rs`, `src/structure/residue_numbering.rs` |
| `structure.serials` | `SerialNumbering` in `src/config.rs`, `ReaderSettings` in `src/structure.rs`, `parse_atoms` and `parse_connections` in `src/structure/pdb.rs`, `read_atoms` in `src/structure/cif/mmcif.rs`, `src/structure/serial_numbering.rs` |

## Contents

1. [General rules](#1-general-rules)
2. [Minimal example](#2-minimal-example)
3. [`[units]`](#3-units)
4. [`[structure]`](#4-structure)
5. [`[central_spin]`](#5-central_spin)
6. [`[conditions]`](#6-conditions)
7. [`[orientations]`](#7-orientations)
8. [`[pulse_sequence]`](#8-pulse_sequence)
9. [`[cluster_expansion]`](#9-cluster_expansion)
10. [`[cluster_expansion.clustering]`](#10-cluster_expansionclustering)
11. [`[cluster_expansion.clustering.pair_cutoffs]`](#11-cluster_expansionclusteringpair_cutoffs)
12. [`[run]`](#12-run)
13. [`[output]`](#13-output)
14. [`[[groups]]`](#14-groups)
15. [Shared value forms: tensors, axes, matrices](#15-shared-value-forms)
16. [Cross-key requirements](#16-cross-key-requirements)
17. [Removed and moved keys](#17-removed-and-moved-keys)

---

## 1. General rules

- **One TOML file.** Run with `clue_oxide config.toml`. Check it without
  running with `clue_oxide -c config.toml` (`--check`): this parses the file,
  applies defaults, runs the cross-key checks of section 16, expands
  `structure.file` (without reading the structures), and reports what a run
  would do with the output directory. Errors that need the structure (group
  names used as references, overlapping groups, empty selections, the number
  of tensor axes) are found only by a run.
- **The top level holds only tables**: `units`, `structure`, `central_spin`,
  `groups` (array of tables), `conditions`, `orientations`, `pulse_sequence`,
  `cluster_expansion`, `run`, `output`. Dotted keys are equivalent to tables
  (`structure.radius = 10` at the top level is the same as `radius = 10`
  under `[structure]`).
- **Unknown or misplaced keys are errors.** Every key is checked against the
  table that contains it. All bad keys are reported together with their full
  path, e.g. `groups[2].require.elemnts: unknown key`, and a key used in the
  wrong table names the table it belongs in. Keys of the pre-1.0.0 format get
  a hint to their replacement (section 17).
- **Relative paths** (`structure.file`, `orientations.file`,
  `central_spin.position` csv files, cluster files, partition-table csv
  files, `output.directory`) are relative to the **current working
  directory**, not to the directory of the input file.
- **Integers vs. floats.** Keys stored as plain numbers (for example
  `structure.radius`, `conditions.magnetic_field`, `tau_increments`,
  `pair_cutoffs`, `orientations.vector`) accept TOML integers or floats.
  Keys that CluE parses by hand require **floats** and reject integers:
  tensor `values` and arrays, axis vectors, matrices
  (`detection_operator`, `density_matrix`), coordinate positions,
  `drop_probability`, `abundance_tolerance`, `exchange_coupling`,
  `c3_tunnel_splitting`. Write `1.0`, not `1`. The values of the group
  key `isotopes` accept both. In
  `central_spin.position`, integers have a different meaning (serial
  numbers) than floats (coordinates).
- **Strings are case sensitive** unless stated otherwise (only
  `cluster_expansion.method` is case insensitive).
- **Units.** Dimensioned inputs are read in the units of `[units]`
  (section 3). Exceptions are stated per key (temperature is always in K,
  g-values are dimensionless, `pair_cutoffs.delta_zeeman` is always in Hz).

## 2. Minimal example

```toml
[structure]
file = "assets/TEMPO.pdb"
radius = 20                      # Å

[central_spin]
position = [28, 29]              # centroid of the atoms with serials 28, 29

[conditions]
magnetic_field = 1.2             # T

[pulse_sequence]
sequence = "hahn"
number_timepoints = [101]
tau_increments = [0.01]          # μs

[cluster_expansion]
method = "cce"
max_cluster_size = 2
```

`assets/1omp_K26R1_0.003228966616048703.toml` (CCE) and
`assets/1omp_K26R1_0.003228966616048703_gcce.toml` (gCCE) are complete
examples used by the integration tests.

The settings without a default, which every run needs, are:
`structure.file`, `structure.radius`, `central_spin.position`,
`conditions.magnetic_field`, `pulse_sequence.sequence`,
`pulse_sequence.number_timepoints`, `pulse_sequence.tau_increments`,
`cluster_expansion.method`, and `cluster_expansion.max_cluster_size`.

---

## 3. `[units]`

All four keys are optional strings. The strings must match exactly
(including the non-ASCII characters `Å` U+00C5 and `μ` U+03BC; `"A"` and
`"us"` are rejected).

| Key | Default | Allowed values |
|-----|---------|----------------|
| `distance` | `"Å"` | `"fm"`, `"pm"`, `"nm"`, `"μm"`, `"mm"`, `"cm"`, `"m"`, `"km"`, `"Å"` |
| `energy` | `"MHz"` | `"Hz"`, `"kHz"`, `"MHz"`, `"GHz"`, `"THz"`, `"meV"`, `"eV"`, `"Eh"`, `"J"`, `"kJ"`, `"kJ/mol"`, `"cal/mol"`, `"cal"`, `"kcal"`, `"cm^-1"` |
| `magnetic_field` | `"T"` | `"mT"`, `"T"`, `"mG"`, `"G"`, `"kG"` |
| `time` | `"μs"` | `"ps"`, `"fs"`, `"ns"`, `"μs"`, `"ms"`, `"s"` |

Energies are converted to frequencies (Hz), so `"MHz"` means h·MHz. The
time unit is also used for the time column of the output signal files.

## 4. `[structure]`

| Key | Type | Default | Meaning |
|-----|------|---------|---------|
| `file` | string or array | **required** | Structure file(s); see below. |
| `radius` | number (distance) | **required** | Bath radius around the central spin. A particle (or, for an exchange group such as a methyl, the group's centroid) farther than this from the central spin is inactive. |
| `pdb_model_index` | non-negative integer | `0` | Model to read: the n-th `MODEL`/`ENDMDL` block of a PDB file, or the n-th distinct `_atom_site.pdbx_PDB_model_num` (in order of first appearance) of a PDBx/mmCIF file. A core CIF file has one model. |
| `residue_numbers` | `"file"` or `"sequential"` | `"file"` | Where the residue sequence numbers of the atoms come from. `"file"`: the numbers of the file; a PDB chain with more than 9 999 residues, or a PDB residue number that is not a decimal number (hybrid-36, hexadecimal, `****`), is an error. `"sequential"`: residues are numbered 1, 2, … in file order through the model, and these limits do not apply; see below. |
| `serials` | `"file"` or `"sequential"` | `"file"` | Where the serial numbers of the atoms come from. `"file"`: the serials of the file; a repeated serial, a PDB model with more than 100 000 `ATOM`/`HETATM` records, or a PDB serial that is not a decimal number (hybrid-36, `*****`, blank) is an error. `"sequential"`: atoms are numbered 1, 2, … in file order through the model, and these limits do not apply; PDB `CONECT` records that name a repeated serial then need `infer_bonds.where = "replace"`; see below. |
| `replicate_unit_cell` | `true`, `false`, or `[n1, n2, n3]` | `true` | Periodic replication of the unit cell. `true`: as many cells as needed to fill `radius`. `false`: no replication. `[n1, n2, n3]`: that many extra cells on each side along each cell edge (integers 0 ≤ n ≤ 2147483647); a message is printed if fewer than needed to fill `radius`. Without cell information, nothing is replicated. A structure whose file is not in space group P 1 is first expanded to P 1 with its symmetry operators or space group symbol (see "Unit cell and crystal symmetry" below); replicating a structure that was not expanded and whose space group is not P 1 (a CIF file that gives only the space group number) is an error. |
| `clash_distance` | number (distance) | `0.01` Å (1e-12 m) | If two active particles of the primary cell are closer than this, the run stops with an error naming them. A non-positive value disables the check. |
| `infer_bonds` | `true`, `false`, or a table | `true` (the table with its defaults) | Bonds inferred from interatomic distances, added to the bonds of the structure file; see below. `false`: bonds of the file only. |
| `clash_distance_pbc` | number (distance) | unset | Two uses. (1) With replication, an active particle in another unit cell that is closer than this to an active particle of a lower-numbered cell is made inactive; unset, 0, or non-finite disables this. (2) When a file is expanded to P 1 (PDB `REMARK 290 SMTRY` or CRYST1 space group, CIF operator loop, Hall or Hermann-Mauguin symbol), symmetry images of one atom closer than this are one site; if unset, not finite, or not positive, 0.01 Å is used. |

### `structure.file`

Accepted forms:

```toml
file = "frame.pdb"                         # one file
file = "frames/*.pdb"                      # a glob: every matching file
file = "weights.csv"                       # a weights csv file
file = ["a.pdb", "b.cif"]                  # several entries
file = [{file = "a.pdb", weight = 2.0},    # entries with weights
        {file = "frames/*.pdb", weight = 0.5},
        "c.pdb"]
```

- **Reader choice.** A file whose name ends in `.cif` or `.mmcif` (any case),
  or whose first non-blank, non-comment line starts with `data_`, is read as
  CIF (PDBx/mmCIF or core CIF, CIF 1.1 or 2.0). Every other file is read as
  PDB. Compressed (`.gz`) files are not read.
- **Globs.** A pattern containing `*`, `?`, or `[` that is not the name of an
  existing file is a glob; its matches are sorted lexicographically and
  directories are skipped. A glob without matches is an error.
- **Weights.** An entry's `weight` (integer or float, finite and > 0,
  default 1) applies to every file the entry expands to. Weights are relative
  weights of the structures in the average over structures. Table entries
  allow only the keys `file` and `weight`.
- **Weights csv file** (any entry ending in `.csv`, any case): a header line
  `file,weight`, then one structure path or glob per row; a blank weight is
  1. Lines starting with `#` and blank lines are skipped. A csv entry cannot
  have its own `weight`, and a csv file cannot list another csv file.
- A file given more than once (also via different paths to the same file) is
  an error. Files with identical contents are merged into one structure whose
  weight is the sum of their weights.
- With more than one structure file, `cluster_expansion.clustering.file` and
  a csv `cluster_expansion.clustering.partition_table` are not allowed
  (they refer to the atoms of one structure).

### Unit cell and crystal symmetry

The unit cell comes from the PDB `CRYST1` record (the placeholder cubic
cell of 1 Å with 90° angles means no cell) or the CIF `_cell_length_*` and
`_cell_angle_*` items (mmCIF `_cell.*`). The cell edges follow the PDB
orthogonalisation: a along x, b in the xy plane. A file whose coordinates
are an asymmetric unit is expanded to the full unit cell (space group
P 1) when it is read, before bonds are inferred and groups are applied:

| File | Symmetry operators used |
|------|-------------------------|
| PDB with `REMARK 290 SMTRY` records | The SMTRY operators. If the `CRYST1` space group is not P 1, its operators are compared with them; a message says if they differ (an origin shift also makes them differ) or cannot be compared. The SMTRY operators are used either way. |
| PDB without SMTRY records, `CRYST1` space group other than P 1, with a cell | The operators of the space group symbol. An unknown symbol, a symbol of a group with two origin choices without `:1` or `:2`, or a cell that does not fit the symbol is an error. |
| PDB without SMTRY records, space group but no cell | None; a message says that the symbol was not used. |
| CIF block with an operator loop (`_space_group_symop_operation_xyz`, `_symmetry_equiv_pos_as_xyz`, and their mmCIF forms) | The listed operators; the symbols and the number are not read. |
| CIF block without an operator loop, with a cell | The Hall symbol (`_space_group_name_Hall`, `_symmetry_space_group_name_Hall`) if given, otherwise the Hermann-Mauguin symbol (`_space_group_name_H-M_alt`, `_symmetry_space_group_name_H-M`). If both are given and the Hermann-Mauguin symbol gives other operators, a message says so and the Hall symbol is used. A space group number (`_space_group_IT_number`, `_symmetry_Int_Tables_number`) must be that of the symbol used, otherwise it is an error; a number that is not a whole number from 1 to 230 is an error. |
| CIF block with only a space group number (not 1) | None (a number does not fix the setting); a message. The space group is kept as `"No. <n>"`, so `replicate_unit_cell` other than `false` is an error. |
| Space group P 1 (in any spelling, e.g. `"P1"`, `"p 1"`), or no space group | None. |

Space group symbols: Hermann-Mauguin symbols with or without spaces, in any
case, with `_` or parentheses for screw axes (`"P 21/c"`, `"P2_1/c"`,
`"P2(1)/c"`), short monoclinic symbols (unique axis b, e.g. `"P 21/c"` is
`"P 1 21/c 1"`), full symbols for other cell choices (e.g. `"P 1 1 21/b"`),
and a setting suffix `:1` or `:2` (origin choice) or `:H` or `:R`
(hexagonal or rhombohedral axes). The 24 groups with two origin choices
(Nos. 48, 50, 59, 68, 70, 85, 86, 88, 125, 126, 129, 130, 133, 134, 137,
138, 141, 142, 201, 203, 222, 224, 227, 228) need the suffix, since the
two origins give different structures. A rhombohedral symbol without a
suffix uses hexagonal axes if they fit the cell, otherwise rhombohedral
axes. `"H 3"`-style symbols are the hexagonal setting. The table of the 530
settings and the Hall-symbol generator follow cctbx `sgtbx` (Hall, Acta
Cryst. A37, 517 (1981); Grosse-Kunstleve, Acta Cryst. A55, 383 (1999)).

Checks of the expansion:

- **Cell metric.** Every operator of a space group symbol must map the
  lattice onto itself: for the metric tensor G of the cell and each
  rotation R, every element of RᵀGR − G divided by the lengths of its two
  edges must be at most 1e-3. A symbol of another crystal system than the
  cell (e.g. `"P 4"` with a ≠ b) is an error.
- **Sites.** Images of one atom closer than the site distance
  (`clash_distance_pbc`, default 0.01 Å) are one atom (atoms on special
  positions). The atoms of the file keep their coordinates and serials;
  images are moved into the unit cell and get serials after the largest
  serial of the file.
- **Overlapping images.** Atoms with an image closer than 0.5 Å to an image
  of another atom under another operator are listed in a message. If the
  operators come from a space group symbol and at least 10% of the atoms
  overlap, it is an error: the file likely holds more than the asymmetric
  unit (for example the whole cell) or uses another origin choice. With
  operators listed in the file it is only reported (often partly occupied
  disorder across a symmetry element).
- **Bonds.** The bonds of the file are repeated for every operator. CIF
  bond symmetry codes (`_geom_bond_site_symmetry_*`,
  `_struct_conn.ptnr*_symmetry`) number the operators of the operator loop;
  in a block without one, bonds whose codes name an operator other than 1
  are left out, with a message (`infer_bonds` can add them).
- **PDB `MTRIX` records.** A noncrystallographic operator whose copies are
  not in the file (column 60, iGiven, not `1`, and the operator is not the
  identity) is an error, since the file then holds only part of the
  asymmetric unit; CluE does not apply `MTRIX` operators.
- **PDB `SCALE` records.** `SCALEn` must be the inverse of the cell matrix
  of `CRYST1` (applied to each cell edge it must give 1 or 0 within 1e-3
  plus the rounding of six decimals, with |Un| ≤ 1e-3). If not, the
  coordinates may be in another frame; this is an error when the cell is
  used: for the expansion, to make molecules whole (only a warning, and
  molecules are left as they are, with `replicate_unit_cell = false`), and
  for replication. A PDBx/mmCIF `_atom_sites.fract_transf_matrix` that does
  not fit the cell is always an error.

After the expansion, the images of an atom have its atom name, residue,
residue number, and chain ID, so `require.residues`, `require.names`, and
the like also select every image. `cells = "asymmetric"` in a group
restricts it to the atoms of the file (section 14). The images of a spin
label are bath atoms: their nuclei are bath spins, but their unpaired
electrons are not modelled.

### `structure.residue_numbers`

The residue sequence number of an atom is what `require.residue_numbers`,
`forbid.residue_numbers`, and `bonded_to.residue_numbers` select (section
14); `structure.residue_numbers` (a different key from those) sets where it
comes from.

- **`"file"`** (default): PDB columns 23-26, read as a non-negative
  decimal number (blank and negative numbers give no number); PDBx/mmCIF
  `_atom_site.auth_seq_id`, else `_atom_site.label_seq_id`. The PDB format
  has four columns, so programs write larger systems with numbers that wrap
  (`resSeq % 10000`) or that are not decimal; such PDB files stop with an
  error that names this key: a chain with more than 9 999 residues in the
  selected model, or a residue number that is not a decimal number.
- **`"sequential"`**: residues are numbered from 1 in file order, through
  the whole selected model (numbers do not restart in each chain), so each
  number names one residue of the file. Every atom record takes part,
  including those whose element cannot be read and that are left out (such
  as the virtual site `MW` of 4-site water); a residue of only such records
  leaves a gap in the numbers of the atoms that are read. The 9 999-residue
  limit does not apply, and non-decimal, blank, and negative numbers are
  allowed.
  - **PDB**: a new residue starts at an `ATOM`/`HETATM` record if its
    columns 18-27 (residue name, chain ID, residue number, insertion code)
    differ from those of the previous record, or if a `TER` record came
    after the previous record. Residues 27 and 27A are therefore two
    residues (with `"file"` both are 27).
  - **PDB, residue number `****`**: some programs write `****` for numbers
    that do not fit, so neighboring residues have the same columns 18-27.
    For records whose columns 23-26 are `****`, a new residue also starts
    when the atom name together with its alternate location (column 17)
    already occurs in the current residue; alternate locations of one atom
    stay in one residue. A message gives the number of such records and of
    the residues formed from them: a residue that lists an atom name twice
    is split, and adjacent residues of one type that share no atom name
    (incomplete residues) are merged.
  - **PDBx/mmCIF**: a new residue starts at a row whose residue instance
    (`label_asym_id`; `label_seq_id`, or `auth_seq_id` if that is `.`;
    `pdbx_PDB_ins_code`) differs from that of the previous row of the model.
  - **Core CIF** files have no residue numbers; the key has no effect.
  - A message names the number of residues whose number in file order
    differs from the number in the file (blank, negative, non-decimal, and
    wrapped numbers count as differing) and the first of them, since a
    `require.residue_numbers` written for the numbers of the file then
    selects other atoms. For example, in `assets/a_TEMPO_a_water_a_glycerol.pdb`
    the water `SOL 1502` is residue 3.
  - In PDB files without element columns (77-78), an atom whose element is
    read from its name (`"CL"` chlorine rather than carbon) is the only atom
    of its residue by these residues; with `"file"`, by its columns 18-27
    anywhere in the file.

Symmetry images (expansion to P 1) and replicated cells keep the residue
number of their atom, so with either value a number is unique only among
the atoms of the file. Written PDB files (`output.primary_cell`,
`output.bath_spins`) have four columns for residue numbers and write
numbers above 9 999 modulo 10 000; such a file reads back with
`"sequential"`. The setting enters the physics fingerprint: an output
directory of a run with the other value is not resumed.

```toml
[structure]
file = "glass_70A.pdb"         # 30 000 waters in chain A, numbers wrap
radius = 30
residue_numbers = "sequential"
```

### `structure.serials`

The serial number of an atom is what `require.serials`, `forbid.serials`,
and `bonded_to.serials` (section 14), `central_spin.position = [s1, s2,
...]` (section 5), and `cluster_expansion.clustering.partition_table`
(section 10) name; `structure.serials` (a different key from the selection
key `serials`) sets where it comes from.

- **`"file"`** (default): PDB columns 7-11, PDBx/mmCIF `_atom_site.id`
  (if an ID of the model is not a number, the rows are numbered from 1 in
  file order, with a message). A serial that occurs twice in the model is
  an error that names this key. In PDB files this includes an atom whose
  element cannot be read (such as the virtual site `MW` of 4-site water)
  that shares a serial with another record, in either order (in mmCIF
  files, such rows are not checked). The PDB format has five columns, so
  programs write larger systems with serials that wrap (`serial % 100000`)
  or that are not decimal (hybrid-36 `A0000`, `*****`); for PDB files,
  these are errors that name this key:
  - a model with more than 100 000 `ATOM`/`HETATM` records (every record
    counts, also one whose element cannot be read): 100 000 is the number
    of distinct serials 0…99 999, so wrapped serials repeat after it. This
    error comes before the repeated serial. A `primary_cell.pdb` with
    99 999 particles and the central spin (serial 0) has 100 000 records
    and reads back;
  - a serial (columns 7-11) that is not a decimal number; the error names
    the line.
- **`"sequential"`**: atoms are numbered from 1 in file order, through the
  whole selected model. Every `ATOM`/`HETATM` record (PDB) or `_atom_site`
  row of the model (mmCIF) takes a number, including those whose element
  cannot be read and that are left out, so such a record leaves a gap in
  the numbers of the atoms that are read; PDB `TER` records take no
  number. For a PDB file whose serials start at 1 and increase by 1, the
  number is the serial without the wrap. The serials of the file may
  repeat or be missing, and there is no limit on the number of atoms.
  - **Messages**: if serials of the file occur more than once or are not
    decimal numbers, a message gives the number of records, the number of
    repeated serials and the first of them, and the number of records
    without a decimal serial, so that a broken file (for example two
    structures joined) is visible. A second message gives the number of
    records whose number differs from the serial of the file and the
    first of them: selections, `central_spin.position`, and
    `partition_table` written for the serials of the file (for example
    copied from a viewer) then name other atoms, as in a file whose
    serials have gaps or whose `TER` records take serials.
  - **PDB `CONECT` records** name atoms by the serials of the file, and are
    read with those. A `CONECT` record whose first atom is left out (such
    as a virtual site) is skipped, as with `"file"`. Otherwise, a record
    that names a serial occurring more than once in the model, or that has
    a field that is not a decimal number (hybrid-36 serials are not
    decoded), does not say which atoms are bonded: it is an error that
    gives the number of such records and the first, unless
    `structure.infer_bonds.where = "replace"`, which does not use the bonds
    of the file; then these records are skipped, with a message. With
    `infer_bonds = false`, `where = "missing"`, or `where = "add"`, the
    error applies. A file without `CONECT` records, or whose `CONECT`
    records name only serials that occur once, reads with the default
    `where = "missing"`. A serial that occurs nowhere in the model is an
    error with either value. `--check` does not read structure files, so
    it does not report these errors.
  - **PDBx/mmCIF**: `_atom_site.id` may repeat or not be a number. Bonds
    (`_chem_comp_bond`, `_struct_conn`) name atoms by residue, atom name,
    and alternate location, so they do not depend on the serials.
- **Core CIF** files number their atoms 1, 2, … in file order with either
  value; the key has no effect.

Symmetry images (expansion to P 1) get the serials after the largest one,
with either value. Written PDB files (`output.primary_cell`,
`output.bath_spins`) write serials above 99 999 modulo 100 000; such a file
reads back with `"sequential"`. The setting enters the physics
fingerprint: an output directory of a run with the other value, or of a
build before this key, is not resumed.

```toml
[structure]
file = "water_box_100k.pdb"    # 120 000 atoms, serials wrap, no CONECT
radius = 30
serials = "sequential"
residue_numbers = "sequential"
```

### `structure.infer_bonds`

CluE builds molecules, makes them whole across the cell boundary, finds
methyl and NH3+ rotors, and evaluates `bonded_to` selections, `same_molecule`
cosubstitution, and `*_bonded_to` / `*_same_molecule_as` tensor axes from
the bonds. The bonds of the file are PDB `CONECT` records, mmCIF
`_chem_comp_bond` and covalent `_struct_conn` rows, and core CIF `_geom_bond`
rows. `infer_bonds` adds bonds from distances, before any of these are
built. Its table (`[structure.infer_bonds]`, an inline table, or dotted keys
such as `infer_bonds.where = "add"` in `[structure]`) has these keys, all
optional:

| Key | Type | Default | Meaning |
|-----|------|---------|---------|
| `where` | `"missing"`, `"add"`, `"replace"` | `"missing"` | `"missing"`: a bond is inferred only if at least one of the two atoms has no bond in the file; a file in which every atom has a bond is unchanged. `"add"`: every inferred bond, together with the bonds of the file. `"replace"`: inferred bonds only; the bonds of the file are not used. With `structure.serials = "sequential"`, `"replace"` is needed for a PDB file with `CONECT` records that name a repeated serial; the reader then skips those records. Every bond then comes from distances, also where the `CONECT` records were unambiguous (for example a ligand with an unusual geometry). |
| `radii` | `"covalent"`, `"van-der-waals"` | `"covalent"` | Atomic radii. Covalent: Cordero et al. 2008 (DOI 10.1039/b801115j, Table 2; C sp3), Z = 1–96. Van der Waals: Mantina et al. 2009 (DOI 10.1021/jp8111556, Table 12; 44 main-group elements), Alvarez 2013 (DOI 10.1039/c3dt50599e, Table 1) for the other elements (for Ac, Pa, Cm, Bk, Cf, Es rough estimates); none for Pm and Z ≥ 100. |
| `fudge_factor` | number > 0 | `1.0` with covalent radii, `0.55` with van der Waals radii | Factor on the sum of the radii. |
| `tolerance` | number ≥ 0 (distance) | `0.45` Å with covalent radii, `0` with van der Waals radii | Added to the scaled sum of the radii. |
| `min_distance` | number ≥ 0 (distance) | `0.4` Å | Atoms closer than this are not bonded. |
| `metal_radii` | `"low-spin"`, `"high-spin"` | `"low-spin"` (with covalent radii) | Cordero radius of Mn, Fe, Co. Only with covalent radii: with `radii = "van-der-waals"` it is an error. The low-spin radius is wrong for high-spin centres such as Mn(II) and Fe(III). |

Rule: atoms i and j are bonded if
`min_distance <= d < fudge_factor*(r_i + r_j) + tolerance`, where d is the
minimum-image distance if the file was expanded to P 1 with its symmetry
operators (PDB `REMARK 290 SMTRY` or `CRYST1` space group, CIF operator
loop, Hall or Hermann-Mauguin symbol; see "Unit cell and crystal
symmetry"; the expansion
moves images into the unit cell and so splits molecules across the cell
boundary) and the structure fits its cell (it spans at most two cells along
each edge), and the plain distance otherwise. Atoms of a file without
symmetry expansion are taken as placed, so no bonds are inferred across the
cell boundary: boxes packed without a margin at the cell faces have atoms
that overlap periodic images of other atoms, which minimum-image distances
would bond. A molecule that such a file splits across the boundary gets
no inferred bonds across it; give those bonds in the file, or write the
molecule whole. The user's `fudge_factor` and `tolerance` are used as given
with either radius table. Not bonded: two hydrogens (including D and T); atoms whose
alternate locations differ (both set: PDB altLoc, mmCIF
`_atom_site.label_alt_id`, core CIF `_atom_site_disorder_group` other than
0, `.`, `?`, or a negative group); electrons; free cations (Li, Na, K, Rb,
Cs, Mg, Ca, Sr, Ba), which keep their file bonds except with `"replace"`
(Li, Rb, Cs, and Ba have covalent cutoffs to carbon of up to 3.65 Å, so a
counterion would otherwise be bonded to a nearby methyl carbon; bonds of
organolithium compounds are therefore not inferred); and atoms whose
element has no radius in the table (a message names the element and, if
the other table has a radius, suggests it). Then a hydrogen with more than
one inferred bond keeps only the shortest (bonds of the file are not
removed). Coordinates, isotopes, and couplings are not changed.

The default, covalent radii with `1.0`, `0.45` Å, and `0.4` Å, is the
connect-the-dots rule of RDKit and Open Babel. Van der Waals radii with
`0.55` have the rule and factor of the bond guessing of MDAnalysis
(`guess_bonds`; its radius table differs from Mantina's for some elements,
e.g. Br 1.85 Å against 1.83 Å); with them, an S–S bond longer than 1.98 Å
(0.55·(1.80 + 1.80) Å), such as the 1.999 Å S–S bond of the spin label R1
in `assets/1omp_K26R1_0.003228966616048703.pdb`, is not inferred, and a
Zn–Zn bond longer than 2.63 Å is not either.

One message per structure gives the number of inferred bonds and of file
bonds, the radii used, the hydrogens that kept their shortest bond, the
hydrogens without any bond, and the free cations; with `"missing"` and every
atom bonded in the file, one short line says that no bonds were inferred.
A warning follows if a carbon or nitrogen atom has more than four bonds,
at least one of them inferred, and names the elements of the inferred
partners: such an atom is not the centre of a methyl or NH3+ rotor
(exchange group). Bonds are not removed.

For a symmetry-expanded file, a unit cell narrower (perpendicular width)
than twice the largest cutoff
`fudge_factor*2*r_max + tolerance` (r_max: the largest radius of the
elements present) is an error, since an atom could be bonded to two images
of another atom. `infer_bonds` enters the physics fingerprint, so an output
directory is resumed only with the same setting.

```toml
[structure]
file = "md_snapshot.pdb"
infer_bonds = false                 # bonds of the file only
```

```toml
[structure]
file = "1abc.pdb"
infer_bonds.where = "add"
infer_bonds.radii = "covalent"      # fudge_factor 1.0, tolerance 0.45 Å
infer_bonds.metal_radii = "high-spin"
```

## 5. `[central_spin]`

| Key | Type | Default | Meaning |
|-----|------|---------|---------|
| `position` | see below | **required** | Position of the central spin. The structure is translated so that this point (the weighted mean, for a distribution or sites) is the origin. |
| `identity` | isotope string | `"e"` | Particle type of the central spin: `"e"` (electron) or an isotope string such as `"1H"`, `"14N"` (mass number followed by the element symbol). |
| `multiplicity` | integer ≥ 2 | 2S+1 of `identity` | Spin multiplicity of the central spin. |
| `g_matrix` | tensor (dimensionless) | isotropic, g = free-electron g | g-matrix of the central spin. See section 15. |
| `zerofield` | tensor (energy) | none | Zero-field splitting tensor D. Spherical/Stevens coefficients (section 15) are allowed here. |
| `transition` | `[i, j]` integers | `[0, 1]` if multiplicity = 2, otherwise none | The two energy levels (0 = ground state) driven by the ideal `pi/2` and `pi` pulses and used by CCE. `cce` takes level l as the state m_S with the l-th lowest energy ⟨m_S\|H_S\|m_S⟩ (Zeeman and zero-field terms, equal energies in ascending order of m_S), at each orientation; it assumes that the levels are states of m_S, so use `gcce` if the zero-field term mixes them strongly. Required by `cce` and `gcce` when multiplicity > 2; must be two different levels in 0…m−1. |
| `detection_operator` | `[i, j]`, matrix, or spin-operator name | none | Detected observable; **required for `gcce`**. `[i, j]` (integers): \|v_i⟩⟨v_j\| between energy levels i and j (0 = ground). A matrix (m×m, floats or complex, section 15). A name: `"Sx"`, `"Sy"`, `"Sz"`, `"S+"`, `"S-"`, `"S^2"` (or lower-case `s`). Example: `[[0.0, 0.0], [1.0, 0.0]]`. Used only by `gcce`; `cce` ignores it (a run prints a warning) and returns the coherence \|v_j⟩⟨v_i\| of `transition = [i, j]` for every pulse sequence. With a thermal central-spin state, `gcce` has the same scale (section 13) with `[j, i]` for `transition = [i, j]`, or, for multiplicity 2 and `transition = [0, 1]`, with `"S+"` in the eigen frame. |
| `density_matrix` | matrix, `"thermal"`, or spin-operator name | none | Initial central-spin state ρ_S for `gcce`. `"thermal"` (requires `conditions.temperature`) is exp(−βH_S)/Z. A name is the matrix of that spin operator. Used only by `gcce` (`cce` ignores it, and a run prints a warning); see section 16 for when it is required, and `drop_unpolarized_density_matrix` for the part that is subtracted. |
| `coherence_transfer_pathways` | array of rows | all pathways | `cce` and `gcce` with a custom pulse sequence only (otherwise an error): the coherence transfer pathways to calculate, with one entry for each pulse, for example `[["+", "0", "-"]]` for a stimulated echo. See section 8, "Selecting pathways". |
| `drop_unpolarized_density_matrix` | bool | `true` | `gcce`, and `cce` with a custom pulse sequence: subtract the unpolarized part of the central-spin state, Tr(ρ_S)/(2S+1)·1. See "The unpolarized part of the density matrix" below. |
| `frame` | `"eigen"` or `"zeeman"` | `"eigen"` | Basis in which the matrices and operator names of `density_matrix` and `detection_operator` are read. `"zeeman"`: index i is \|m_S = S − i⟩. (The names `"S+"`, `"S-"`, `"Sx"`, and `"Sy"` of `detection_operator` keep only their resonant part, see below.) `"eigen"`: eigenbasis of the central-spin Hamiltonian at each orientation, in descending energy (index i is level m−1−i, ground state bottom-right). Level indices (`transition`, `detection_operator = [i, j]`) name energy levels in both frames, and `"thermal"` does not depend on the frame. For an electron whose eigenstates are its Zeeman states, both frames are identical. For averages over orientations, see "`frame` and orientation averages" below. |
| `weight_tolerance` | float in [0, 1) | `1e-9` | Allowed deviation from 1 of the sum of the weights of a `position` distribution or of group-centroid sites; weights within tolerance are renormalized (a message is printed if the change exceeds rounding), otherwise it is an error. |
| `max_spherical_tensor_rank` | non-negative integer | `0` | Highest rank k of the spherical/Stevens tensor terms (section 15) included in the Hamiltonian. Applies to the central spin **and the bath spins**. With the default 0, rank-2/4/6 coefficients are ignored. |

### The unpolarized part of the density matrix

With `drop_unpolarized_density_matrix = true` (default), `gcce` replaces ρ_S by
ρ_S − Tr(ρ_S)/d_S·1, with d_S = 2S + 1. This applies to **every** form of
`density_matrix`: a matrix, an operator name, and `"thermal"`. Without
`density_matrix` (`ensemble = true`), the joint thermal state ρ of the central spin
and the cluster is replaced by ρ − (1/d_S) ⊗ Tr_S ρ. All clusters and the zero-delay
amplitude (section 13) use the same rule.

- An unpolarized central spin gives a signal only through the polarization of the
  bath, which needs two or more π/2 pulses. For a thermal bath this is about 2e-5
  of the signal in a model of three protons at 1.2 T and 50 K. A sampled bath state
  (`ensemble = false`) has fully polarized nuclei, and shows it up to 1e4 times
  larger, as noise.
- With one π/2 pulse and a thermal bath of nuclei, almost nothing changes. For a
  Hahn echo of the test input with a bath radius of 8 Å at 50 K, it is 8e-8 of the
  zero-delay amplitude for S = 1/2, and up to 7e-7 for S = 1 with D = 15 GHz. With
  three electrons in the bath, it was 4e-6.
- A projector such as `[[0.0, 0.0], [0.0, 1.0]]` then stands for its populations
  minus 1/d_S, here −1/2 and 1/2. A multiple of the identity (also `"S^2"`)
  becomes zero, and so does the signal.
- An identity part of `detection_operator` adds no constant to the signal, since the
  trace of the initial state is zero.
- **Use `false`** if the polarization of the bath is not small compared with that of
  the central spin: electrons in the bath (`isotopes = {e = 1.0}` in a group), a
  nucleus as central spin (`identity = "1H"`), hyperpolarized nuclei, or a
  simulation of polarization transfer. With three electrons 28 to 38 Å away, the
  part was 1.1% of the amplitude of a stimulated echo at 50 K.
- A run of `gcce` or `cce` **prints a warning** (once) if the key is `true`, the sequence has two or more
  π/2 pulses, `conditions.temperature` is set, and an active bath spin has a Zeeman
  frequency above 1% of that of the central spin (0.15% for protons and an
  electron). The 1% is a choice, not a derived limit.

`cce` uses the key for the weights of the coherence transfer pathways of a custom pulse
sequence (section 8), whose initial state is the thermal one. For named sequences, `cce`,
`appa`, and `lce` have no central-spin density matrix, so the key does not
change their signals. A run prints a warning if the key is `false` and has no effect, or if
`detection_operator` or `density_matrix` is set, with one of these methods.

### Matrix elements of `detection_operator`

The cluster correlation expansion is a product, and only a single matrix element of
the central spin is a product over independent bath spins. `gcce` therefore writes D
as D = Σ_ij D_ij |v_i⟩⟨v_j| in the energy levels v_i of the bare central spin at each
orientation, makes one expansion for each element with D_ij ≠ 0, and sums the
signals before the average over orientations. This section describes the named pulse
sequences. For custom sequences, `gcce` and `cce` make one expansion for each coherence transfer
pathway, which ends in one element (section 8, "Coherence transfer pathways").

- `[i, j]`, and `"S+"` or `"S-"` with S = 1/2 in the eigen frame, have one element.
  `"Sx"` and `"Sy"` have two, D_ij and D_ji. If `density_matrix` is Hermitian (or
  not set), their signals are complex conjugates, so they need one calculation. A general
  matrix needs up to 3 for S = 1/2 and up to m(m+1)/2 for m levels, and the run
  takes that many times longer. If there is more than one, the run prints their number and
  levels at each orientation.
- An element **without a signal of the central spin alone**, at any time point, is
  left out, since its expansion is undefined (every cluster signal is divided by
  that of the empty cluster). A run prints a warning that names the levels. For example, π/2 on
  `transition = [0, 1]` gives no signal in the element `[2, 1]` of `"S+"` for S = 1.
  If no element is left, the signal is zero.
- Leaving an element out is **exact unless the bath mixes the levels**. Otherwise the signal
  converges to a slightly wrong value. For three protons at 2.8 to 3.8 Å (S = 1, D = 15 GHz, Hahn
  echo, one orientation), the missing part is 1.6e-4 of the zero-delay amplitude at 1.2 T and
  2.7e-4 at 0.34 T for a thermal bath, and up to 4.5e-4 and 8.7e-4 for 24 samples of the
  bath states. For the 1omp test structure at 1.2 T, the signal changed by up to 4e-3 with the nitroxide ¹⁴N (A_zz = 101 MHz), and by up to 7e-4 without it, when CluE
  began to leave these elements out. These two values are differences between two versions
  of CluE, and not errors against an exact signal.
- The warning gives an **estimated size** of the missing part: the largest signal of the left-out
  elements in a cluster of size 1, over all time points, orientations, instances, and
  structures, relative to the zero-delay amplitude of the averaged signal (or, if this is
  zero, to ‖ρ_S − Tr(ρ_S)/d‖·‖D‖). It is for one cluster, and not for the sum over the bath,
  which can be larger. With `max_cluster_size = 0`, there is no estimate.
- An element whose signal of the central spin alone is **very small**, below 1e-3 of
  ‖ρ_S − Tr(ρ_S)/d‖·|D_ij|, is calculated, but the run prints a warning, since its expansion can
  diverge. This can happen for a `density_matrix` with a small coherence. Compare the
  signals of different orders.
- Both warnings are printed once, at the end of the run. They are saved in `clue_manifest.toml`,
  so a run that loads saved signals prints them as well. Outputs of earlier versions
  have no saved warnings.

### `"S+"`, `"S-"`, `"Sx"`, and `"Sy"` in the Zeeman frame

With `frame = "zeeman"`, these names of `detection_operator` stand for what a
**circularly polarized** detector detects after down-conversion: only the **resonant part** for the two
levels of `transition`, u (upper) and l (lower).

- `"S+"` is s·|v_u⟩⟨v_l| for an electron, where s is the larger of |⟨v_u|S₊|v_l⟩| and
  |⟨v_u|S₋|v_l⟩| at each orientation. The other element, |v_l⟩⟨v_u|, turns in the opposite
  sense and is left out, and so are elements with other levels.
- If the central spin precesses in the opposite sense, `"S+"` is s·|v_l⟩⟨v_u|. This is the case if
  the sum of the principal g values, the field, and the sign of the magneton (negative
  for an electron, positive for a nucleus) together give the opposite sign. The choice
  is the same at every orientation. If the principal g values have different signs, the
  sense of precession can change with the orientation, and the sign of their sum is a
  convention. It decides only which of two complex conjugate signals `"S+"` gives.
- A **linearly polarized** resonator at the angle χ about the field has the weight
  |⟨v_u|S₊|v_l⟩ e^{iχ} + ⟨v_u|S₋|v_l⟩ e^{−iχ}|/2 instead of s. Averaged over χ, twice this weight is 1 to
  1.27 times s, depending on the orientation, for S = 1, D = 15 GHz at 0.34 T, and 1 to 1.003
  times s at 1.2 T. Averages over orientations at low field therefore differ from those of
  such a resonator. A single orientation differs only by a factor.
- `"S-"` is the adjoint of `"S+"`, `"Sx"` = (`"S+"` + `"S-"`)/2, and
  `"Sy"` = (`"S+"` − `"S-"`)/(2i).
- The phase of the ideal pulses is chosen so that ⟨v_u|S₊|v_l⟩ or ⟨v_u|S₋|v_l⟩, the larger one,
  is real and positive. This holds in both frames.
- For S = 1/2 and levels that are Zeeman states, nothing is left out.

**Matrices, `"Sz"`, `"S^2"`, and `density_matrix` are used as written.** A matrix equal to S₊, such as
`[[0.0, 1.0], [0.0, 0.0]]`, can therefore give another signal than `"S+"` in the Zeeman frame.

### `frame` and orientation averages

With `method = "gcce"` and `frame = "zeeman"`, an average over orientations can
depend on two **arbitrary choices of the code**: the rotation angle about B₀, which
a field direction in `[orientations]` does not set, and, for matrix elements with a
level that is not in `transition`, the phases of the eigenvectors of the central
spin. Matrices and operator names are fixed in the lab in this frame, so these
choices change their matrix elements between the levels, and the error can be as large as the
signal. This happens if the levels are not Zeeman states. A run prints a warning
if all of these hold:

- `method = "gcce"`, `frame = "zeeman"`, and more than one orientation;
- `detection_operator` is a matrix, `"Sz"`, or `"S^2"`, or `density_matrix` is a
  matrix or an operator name;
- `multiplicity` > 2, or the ratio of the largest to the smallest absolute
  principal value of `g_matrix` is above 1.1. (Below that, averages of the
  zero-delay amplitude change by less than about 6e-4 for S = 1/2.)

Level indices, `"thermal"`, and the detection operators `"S+"`, `"S-"`, `"Sx"`, and
`"Sy"` are not affected: use one of these names, or
`detection_operator = [j, i]` for `transition = [i, j]`, and
`density_matrix = "thermal"`. The names keep how strongly each orientation couples to
the detector, and level indices do not. (A change of up to about 1e-4 of the
amplitude can remain, since the bath mixes the levels; it decreases with the field.)

The default frame, `"eigen"`, is not affected either, since its operators are built
from the same eigenvectors as the pulses. Such an operator has the same matrix
elements between the levels at every orientation, so averages in the eigen frame
**leave out how strongly each orientation couples to the detector**. The same holds
for `detection_operator = [j, i]` in both frames.

### `position` forms

| Value | Meaning |
|-------|---------|
| `[x, y, z]` (three **floats**) | Coordinates in the frame of the structure file, in `units.distance`. |
| `[s1, s2, ...]` (integers) | Centroid of the atoms with these serial numbers (0 ≤ s ≤ 4294967295): those of the file, or the numbers in file order with `structure.serials = "sequential"` (section 4). Every serial must exist. Three integers print a hint, since `[1, 2, 3]` is read as serials, not coordinates. |
| `["group1", ...]` (strings) | Centroid over the atoms selected by these `[[groups]]`. Each group must select at least one atom and must not use `require.distance`. For a structure expanded to P 1 (section 4, "Unit cell and crystal symmetry"), the atoms of all the groups together must be of one symmetry image, or else of one bonded molecule; otherwise it is an error, since the images of a residue or atom name are in general different molecules and the spin would be spread over them. Set `cells = "asymmetric"` in the groups to select only the atoms of the file, or give serials (images have their own serials). A molecule on a special position (e.g. on a 2-fold axis, half of it an image) may combine its images if they are bonded across the symmetry element: by the bonds of the file (CIF bonds with symmetry codes) or by inferred bonds; with the default `structure.infer_bonds.where = "missing"`, a PDB file whose atoms all have `CONECT` records gets no bond between the images, so use `where = "add"`. In a structure whose atoms are all bonded into one network, the check does not distinguish images. |
| `[[x, y, z, w], ...]` (rows of four floats) | Delocalized spin: a weighted distribution of positions (`units.distance`). Weights must sum to 1 within `weight_tolerance`. |
| `[["g1a", ..., w_a], ["g1b", ..., w_b], ...]` (rows of group names and a **float**) | Delocalized spin over group centroids: each row is one site, the centroid of the atoms selected by its `[[groups]]`, with spin density `w` (a float: `1.0`, not `1`). Each group follows the rules of the `["group1", ...]` form, and the atoms of all groups of all rows must be of one symmetry image or of one molecule. Weights must sum to 1 within `weight_tolerance`; negative weights are allowed (spin polarization). A single row `[["g1", "g2", 1.0]]` is the same as `["g1", "g2"]`. Example: `[["nitroxide_N", 0.4], ["nitroxide_O", 0.6]]`, with groups that select the N and the O atom; the 14N is then at a site and needs a hyperfine tensor or `drop_probability = 1.0` in its group (see below). |
| `"file.csv"` | The same distribution read from a csv file with columns x, y, z, w (`units.distance`); an optional first row of non-numeric headers is skipped. |

Elements of one array must all have the same type (the rows of the
group-centroid form are all arrays; within a row, group names are followed
by a float). With a distribution or group-centroid sites, the default
point-dipole hyperfine couplings are averaged over the points (sites) with
their weights: A = Σ_i w_i T_dd(r_i − r_n). The origin, from which
`structure.radius` and `require.distance` are measured, is the weighted
mean Σ_i w_i r_i; with negative weights it can lie outside the points.

A bath nucleus exactly at a point of the position (an atom of a
single-atom site or of `[s]` with one serial, or at a given coordinate)
has no point-dipole coupling (1/r³ at r = 0): the run stops with an error
that names the nucleus, unless its group gives it a `hyperfine` tensor
(section 14, e.g. `14N.hyperfine`) or removes it with
`drop_probability = 1.0`. For a nitroxide N (14N, spin 1, active by
default) this applies whenever a site is on the N atom. The point-dipole
approximation is also poor for nuclei close to (but not at) a point
carrying spin density, such as the atoms bonded to a site; give those a
hyperfine tensor where it matters. For example:

```toml
[central_spin]
position = [["nitroxide_N", 0.4], ["nitroxide_O", 0.6]]

[[groups]]
name = "nitroxide_N"
require.serials = [28]
14N.hyperfine.values = [16.086, 16.086, 103.356]   # units.energy (MHz)
14N.hyperfine.axes.x = [-1.15, -0.47, 0.71]
14N.hyperfine.axes.y = [-1.09, 2.23, -0.49]

[[groups]]
name = "nitroxide_O"
require.serials = [29]
```

(The weights and the tensor illustrate the syntax; they are not
literature values for a particular nitroxide.)

## 6. `[conditions]`

| Key | Type | Default | Meaning |
|-----|------|---------|---------|
| `magnetic_field` | number (`units.magnetic_field`) | **required** | Static field strength B₀. The field points along the lab z axis; its direction relative to the molecule is set by `[orientations]`. |
| `rotating_frame_frequency` | number (`units.energy`), finite, ≥ 0 | the mean of the resonance frequencies of `central_spin.transition` over the orientations, with the weights of the grid | Frequency ν_rotating_frame of the frame in which `"fid"`, `"free_evolution"` and custom sequences are detected, for `cce` and `gcce` (section 8, "Named sequences"); `0` is the lab frame. It is one number for the whole run, so the spread of the resonance frequencies over the orientations (g-anisotropy) stays in the signal; the time steps and the orientation grid must resolve it. The default is computed for the first computed instance, printed, recorded in `clue_manifest.toml`, and used for all structures and instances of the output, also when it is resumed or extended. It does not select orientations: the pulses are ideal. No effect on the named echo sequences (a warning is printed) and on `appa` and `lce`. |
| `temperature` | number, kelvin, finite, > 0 | unset (T = ∞) | Temperature of the bath and of the central spin (for `cce`, for `"thermal"`, and for `gcce` without `density_matrix`). For `cce` it also sets the scale of the signals (section 13). For CCE with `ensemble = true`, the bath state is exp(−βH_C⁰)/Z (without coupling to the central spin); without a temperature it is the identity/d. For `ensemble = false`, it sets the probabilities of the sampled single-spin eigenstates (uniform if unset). Not allowed with `appa` and `lce`. |

## 7. `[orientations]`

The table is optional. **Without it, one orientation is used**: the field
along the z axis of the structure file.

Each orientation is a magnetic-field direction in the frame of the structure
file; the spin Hamiltonian is rotated so that this direction is the lab z
axis, and the signal is the weighted sum of the orientation signals.

| Key | Type | Used by `grid` | Meaning |
|-----|------|----------------|---------|
| `grid` | string | — | **Required if the table is present.** `"lebedev"`, `"random"`, `"file"`, `"vector"`, `"circle"`, or `"vector_grid"`. |
| `number` | non-negative integer | `lebedev`, `random`, `circle` | Number of directions. For `"lebedev"`, one of 6, 14, 26, 38, 50, 74, 86, 110, 146, 170, 194, 230, 266, 302, 350, 434, 590, 770, 974, 1202, 1454, 1730, 2030, 2354, 2702, 3074, 3470, 3890, 4334, 4802, 5294, 5810; only one hemisphere of the Lebedev grid is computed. |
| `vector` | `[x, y, z]` numbers | `vector`, `circle` | `"vector"`: the single field direction (weight 1). `"circle"`: the axis normal to a circle of `number` equally weighted, equally spaced directions. |
| `vector_grid` | array of `[x, y, z, w]` rows | `vector_grid` | Explicit directions with weights. |
| `file` | string | `file` | csv file with rows x, y, z, w (optional non-numeric header row). |
| `weight_tolerance` | float in [0, 1) | `file`, `vector_grid`, `vector`, `circle` | Allowed deviation of the weight sum from 1; weights within it are renormalized, otherwise it is an error. Default `1e-9`. |

`"random"` draws `number` directions from the run's random number generator
(`run.rng_seed`).

## 8. `[pulse_sequence]`

| Key | Type | Default | Meaning |
|-----|------|---------|---------|
| `sequence` | string or array of steps | **required** | The pulse sequence; see below. |
| `number_timepoints` | array of non-negative integers | **required** | Number of points in each segment of the τ axis. |
| `tau_increments` | array of numbers (`units.time`) | **required** | Time step of each segment; same length as `number_timepoints`. |
| `number_timepoints2` | array of non-negative integers | `[1]` | Segments of the second time axis τ₂ (for `"refocused_hahn_echo"` and custom sequences using `tau2`/`delay2`). |
| `tau2_increments` | array of numbers (`units.time`) | `[0.0]` | Time steps of τ₂; same length as `number_timepoints2`. |

The τ axis starts at 0 and advances by `tau_increments[k]` for
`number_timepoints[k]` points, segment after segment. For example
`number_timepoints = [10, 20]`, `tau_increments = [0.01, 0.1]` gives 10
points 0.01 apart, then 20 points 0.1 apart. The time column of the signal
files is τ (the delay of one `tau` step), not the total sequence length; for
`"hahn"` the echo is at 2τ.

### Named sequences (case sensitive)

| Value | Sequence | Supported by |
|-------|----------|--------------|
| `"fid"` (= `"cp-0"`) | π/2 – τ – detect | `cce`, `gcce` |
| `"hahn"` (= `"cp-1"`) | π/2 – τ – π – τ – detect | `cce`, `gcce`, `appa`, `lce` |
| `"cp-N"` (N ≥ 0 integer, lower-case `cp-`) | Carr–Purcell: π/2 – (τ – π – τ)ᴺ – detect | `cce`, `gcce` |
| `"refocused_hahn_echo"` | π/2 – τ – π – τ – τ₂ – π – τ₂ – detect, on the (τ, τ₂) grid | `cce`, `gcce` |
| `"free_evolution"` | free evolution for τ, without pulses | `gcce` only |

The π/2 and π pulses are ideal rotations about y on
`central_spin.transition`.

**Frame of the FID.** `"fid"`, `"free_evolution"` and custom sequences are
detected in the frame that rotates at `conditions.rotating_frame_frequency`
(section 6), and in the lab frame if it is 0. At each orientation the FID has
the phase factor exp(i2π(ν_res − ν_rotating_frame)τ) of the central spin
once, where ν_res is the energy difference of the two levels of
`central_spin.transition`, zero-field splitting included. `cce` multiplies
its cluster signals by this factor, since its m_S blocks hold no central-spin
Zeeman or zero-field term; `gcce` keeps the lab-frame Hamiltonian and
transforms the detection operator. For `cce` with the upper level first in
`transition` (such as `[1, 0]`), the factor is the complex conjugate.
For an isotropic g-matrix and no zero-field splitting, the signals of the
empty cluster (`signal_0`) of `cce` and `gcce` are equal, if `gcce` has
`detection_operator = "S+"` in the eigen frame, `transition = [0, 1]`, a
polarized central-spin state that is diagonal in the eigenbasis (such as the
thermal state), and `mean_fields = false`. The other named sequences are echoes, which refocus this phase and
do not depend on the frame.

### Custom sequences (`cce` and `gcce`)

An array of steps, each an array:

| Step | Meaning |
|------|---------|
| `["pulse", "pi/2"]`, `["pulse", "pi"]` | Ideal π/2 or π pulse on `central_spin.transition`. These are the only pulse names. |
| `["delay", "tau"]` / `["delay", "-tau"]` | Free evolution for τ, or its inverse U(τ)†. |
| `["delay2", "tau2"]` / `["delay2", "-tau2"]` | The same for τ₂. |
| `["delay", n]` | Fixed delay of n time steps of the current τ segment's increment (n < 0: the inverse). |
| `["delay", n, k]` | n steps of `tau_increments[k]` (k ≥ 0). |
| `["delay2", n]`, `["delay2", n, k]` | The same with `tau2_increments`. |
| `["detect"]` | Adds Tr[ρ U† D U] (D = `detection_operator`; for `cce`, \|v_j⟩⟨v_i\| of `transition = [i, j]`) at this point; several `detect` steps add up. |

Unlike the named sequences, a custom sequence has **no implicit initial
π/2 pulse**. The signal is not normalized; section 13 explains how to divide
it by `zero_delay.csv`. A warning is printed after the calculation if a point of
the averaged `gcce` signal is not finite, or larger than 10 times the zero-delay
amplitude (this holds for named sequences as well).
Example (Hahn echo):

```toml
sequence = [
  ["pulse", "pi/2"],
  ["delay", "tau"],
  ["pulse", "pi"],
  ["delay", "tau"],
  ["detect"],
]
```

The pulses and the detection operator are fixed in the frame that rotates at
`conditions.rotating_frame_frequency`: an operator O at the time t since the
start of the sequence (delays added, inverse delays subtracted) is
R(t) O R(t)†, with R(t) = exp(−i2π ν_rotating_frame K t) and
K = (|upper⟩⟨upper| − |lower⟩⟨lower|)/2 for the levels of
`central_spin.transition`. A custom FID then equals `"fid"`. A custom echo
refocuses the phase of the frame, but differs slightly from the named echo,
whose pulses are fixed in the lab frame, through the non-secular terms; with
`rotating_frame_frequency = 0` the two are the same.

**Custom sequences with `cce`** need `conditions.temperature`, since the polarization of the
central spin gives the weights of the pathways below.

- The initial state is the thermal one, and the signal is the coherence of `transition`, as for the
  named sequences. `density_matrix`, `detection_operator`, and `frame` are not used.
- The bath part of each pathway is the product of the bath propagators of its ket and its bra. The
  amplitude of the pathway and the phase of the central spin in the rotating frame are the same for all
  clusters, and multiply the finished expansion.
- A custom FID, Hahn echo, or refocused echo equals the named one.
- `cce` neglects that the bath mixes the levels of the central spin, so no part of the signal is
  dropped, and there is no estimate of a dropped part. For a stimulated echo of three protons at
  1.2 T and S = 1/2, the signals of `cce` and `gcce` differ by about 1e-3 of the zero-delay amplitude.
- **For S > 1/2, the difference can be larger.** `cce` assumes that the levels are states of m_S, and a
  zero-field splitting D that is tilted against the field mixes them. A stimulated echo depends on this much
  more than a Hahn echo. Largest difference between `cce` and `gcce`, relative to the zero-delay amplitude,
  for S = 1 and three protons at 3.4 T:

  | D | Stimulated echo | `"hahn"` |
  |---|---|---|
  | 600 MHz, tilted | 1.4e-2 | 1.4e-5 |
  | 150 MHz, tilted | 3.6e-3 | 3.7e-6 |
  | 600 MHz, along the field | 1.5e-4 | 5.9e-7 |

  Use `gcce` for custom sequences if D is tilted and not small compared with the Zeeman frequency.

#### Coherence transfer pathways

After each pulse, the central spin is in one element |v_k⟩⟨v_b| of its density matrix:
a coherence (k ≠ b) or a population (k = b) of the energy levels. A pathway names this
element after every pulse, and ends at one `detect` step with one matrix element
D_bk |v_b⟩⟨v_k| of `detection_operator`. The cluster correlation expansion is a product,
which holds for one pathway at one time, but not for a sum. `gcce` and `cce` therefore make **one
expansion for each pathway and `detect` step** of a custom sequence, and sum the raw
signals before the average over orientations. In every cluster of `gcce`, the ket and the bra of
the density matrix are propagated separately, and are projected onto the two levels of
the pathway after each pulse.

- **Number of expansions.** π pulses only exchange levels and add no pathways. With S = 1/2 and
  `"S+"`, there are 1, 2, 8, and 32 pathways for one to four π/2 pulses. `"Sx"` has twice as
  many, but a pathway and its mirror image (k and b exchanged) have complex conjugate signals if
  `density_matrix` is Hermitian (or not set), and need one expansion. If there is more than one,
  the run prints the number of expansions and pathways at each orientation, and once, for the first
  orientation, the elements and the zero-delay amplitude of each pathway (only for up to 32
  pathways). The run time grows
  with this number; for a stimulated echo with 8 pathways it was 9 times as long. Each further
  π/2 pulse multiplies the number by about 4. A run **prints a warning** (once) before the
  calculation if there are more than 32 pathways, mirror images included. It is not stopped.
  `central_spin.coherence_transfer_pathways` selects pathways (see below).
- **Pulses without a delay between them.** Each `"pi/2"` pulse adds expansions, also if no delay
  separates it from the pulse before it. The signal is right, but the run takes longer. Write
  `"pi"` instead of two `"pi/2"` in a row: π/2 – τ – π/2 – π/2 – τ – detect needs 8 expansions, and
  the same Hahn echo with `"pi"` needs 1. Leave out a delay of zero before the first pulse, which
  doubles their number.
- If the sequence starts with a delay, the elements of the initial state are separate pathways
  as well, for example the populations of the two levels.
- A pathway **without a signal of the central spin alone** is dropped, since its expansion is
  undefined. This is exact unless the bath mixes the levels of the central spin during a delay.
  This also applies to sequences with one pathway, so a custom Hahn echo can differ slightly from
  `"hahn"` (3e-7 of the zero-delay amplitude or less for three protons at 2.8 to 3.8 Å).
- **Estimated size of the dropped part** (`gcce` only). For each cluster of size 1, the sum of the pathways is
  compared with the signal of the whole sequence. The largest difference, over all time points,
  orientations, instances, and structures, is saved in `clue_manifest.toml`, and a run (also one
  that loads the signals) prints a warning if it exceeds 1e-3 of the zero-delay amplitude of the
  averaged signal, or of ‖ρ_S − Tr(ρ_S)/d‖·‖D‖ if the amplitude is zero. The 1e-3 is a
  choice, not a derived limit. The estimate is for one cluster, and not for the whole bath, for
  which the part can be larger. With `max_cluster_size = 0`, there is no estimate. For a stimulated
  echo with one proton at 2.8 Å, it was 7e-6 at 1.2 T, 2e-5 at 0.34 T, and 1.8e-3 at 0.02 T, and
  1.3e-3 for the 1omp test structure at 1.2 T with the nitroxide ¹⁴N.
- **Several `detect` steps** have one estimate, for the sum of the steps. Missing parts of
  different steps can cancel in this sum. They may cancel less well for the whole bath, and the
  estimate can then be too small. To check the steps separately, run the sequence with one
  `detect` step at a time.
- If the two levels of `transition` have almost the same energy, the bath mixes them strongly, and
  the expansion can **diverge**. An example is S = 1 with D = 15 GHz along the field near 0.535 T.
  The estimate is then large, so the run prints the warning about the dropped part.
- For a stimulated echo of three protons (whole bath in one cluster), the error of order 2 is
  3e-5 of the zero-delay amplitude for a thermal bath and 8e-5 for a sampled one.

#### Selecting pathways

`central_spin.coherence_transfer_pathways` is an array of rows. A row has **one entry for each
pulse**, π pulses included, which names the elements |v_k⟩⟨v_b| of the density matrix that are
allowed after this pulse. The signal is the sum of all pathways that match at least one row.

| Entry | Elements |
|-------|----------|
| `"-"` | The coherence between the levels of `transition` that `"S+"` detects. |
| `"+"` | The other coherence, which `"S-"` detects. |
| `"a"`, `"b"` | The population of the upper (`"a"`) or the lower (`"b"`) level of `transition`, by **energy**. |
| `"0"` | The population of either of these two levels. |
| `[k, b]` | The element \|v_k⟩⟨v_b\|, for any two levels (0 = ground state), for example the population `[2, 2]` of a level outside `transition`. |
| `"*"` | Every element, those with other levels included. |

- **The entries describe the density matrix, and not the detection operator.** For the lower level l
  and the upper level u, `"-"` is |v_l⟩⟨v_u| and `"+"` is |v_u⟩⟨v_l|. For `frame = "zeeman"` and a central
  spin that precesses in the opposite sense to an electron (section 5), they are exchanged. A row
  for `"S+"` therefore ends in `"-"`. `detection_operator = [i, j]` detects the element `[j, i]`, so a row
  for `[1, 0]` ends in `[0, 1]`. In `cce`, which has no `frame`, `"-"` is always |v_l⟩⟨v_u|; a row ends in
  `"-"` for `transition = [0, 1]`, and in `"+"` for `[1, 0]`.
- **Several `detect` steps.** A row applies to every `detect` step with as many pulses before it as the
  row has entries. Each step needs a row; to leave a step out, delete its `["detect"]`. The signals of
  the steps are added, so separate signals need separate runs. A step before the first pulse
  needs an empty row, `[]`. Example, with a primary echo after two pulses and a stimulated echo after three:

  ```toml
  [pulse_sequence]
  sequence = [
    ["pulse", "pi/2"], ["delay", 40],
    ["pulse", "pi/2"], ["delay", 40],
    ["detect"],                     # step 1: 2 pulses before it
    ["delay", "tau"],
    ["pulse", "pi/2"], ["delay", 40],
    ["detect"],                     # step 2: 3 pulses before it
  ]

  [central_spin]
  detection_operator = "S+"         # detects "-"
  coherence_transfer_pathways = [
    ["+", "-"],                     # used for step 1
    ["+", "0", "-"],                # used for step 2
  ]
  ```

  For S = 1/2, this makes 3 expansions, instead of 10 without the key.
- If the sequence **starts with a delay**, the element of the initial state cannot be selected: all
  initial elements that lead to a selected pathway are used.
- A pathway that matches several rows is used once. A **mirror image** (k and b exchanged) is
  included only if a row matches it as well.
- **Run time.** Other pathways are neither listed nor calculated, so one pathway of 30 π/2 pulses is
  as fast as another sequence with 30 pulses. Without the key, or with many `"*"`, the number of
  expansions still grows by about 4 with each π/2 pulse.
- **Zero-delay amplitude.** `zero_delay.csv` has the amplitude of the selected pathways (section 13).
- **Rows without a signal.** A row that the pulses can never complete, such as `["+", "+", "-"]` for
  π/2 – π – π/2, is an error. If a row can be completed, but has no signal of the central spin alone at an
  orientation (for example `["0", "+", "-"]` for a thermal S = 1/2, whose populations are equal after
  a π/2 pulse), it adds nothing there, and the run prints a warning (once).
- **Dropped part.** The estimate of the dropped part is that of the whole sequence, with and
  without the key. With the key, it is compared with the zero-delay amplitude of the **whole** sequence at the
  same orientation (or with ‖ρ_S − Tr(ρ_S)/d‖·‖D‖ if this is zero), and the largest ratio is saved in
  `clue_manifest.toml`. The warning, above 1e-3, shows how strongly the bath mixes the levels. It is not
  the error of the selected signal. One orientation at which the amplitude of the whole sequence is very
  small, but not zero, can cause the warning by itself.

## 9. `[cluster_expansion]`

| Key | Type | Default | Meaning |
|-----|------|---------|---------|
| `method` | string (case insensitive) | **required** | `"cce"`: CCE with the Hamiltonian block-diagonal in the central spin's levels (W. Yang and R.-B. Liu, Phys. Rev. B 78, 085315 (2008); Phys. Rev. B 79, 115320 (2009)). `"gcce"`: generalized CCE with the central spin included in every cluster Hamiltonian; needed for `free_evolution`, other initial states and detection operators, and non-secular central-spin terms. `"appa"`: analytic pair approximation of the Hahn echo (Witzel–Das Sarma pair formula). `"lce"`: second-order 2-spin linked-cluster expansion of the Hahn echo. |
| `max_cluster_size` | positive integer | **required** | Truncation order: the largest number of partition blocks (section 10) in a cluster; also the size of the local clusters of local CCE (section 10). With the default `partitioning = "singles"`, this is the number of bath spins. At most 2 for `appa` and `lce`. |
| `ensemble` | bool | `false` | `true`: ensemble (thermal or T = ∞) bath state in every cluster. `false`: the bath state is a product of single-spin eigenstates sampled once per instance (with `run.number_runs` instances). For `gcce` see section 16. |
| `mean_fields` | bool | `false` | Adds the mean field of the sampled states of the spins outside each cluster. Not implemented with `ensemble = true` (error). |
| `clustering` | table | — | Section 10. |

`appa` and `lce` give signals of 1 for the empty cluster and single spins
and treat only pairs of spin-1/2 bath spins with equal Zeeman frequencies.
They use the infinite-temperature bath (a warning is printed if
`ensemble` is not `true`).

## 10. `[cluster_expansion.clustering]`

| Key | Type | Default | Meaning |
|-----|------|---------|---------|
| `file` | string | unset (clusters are built from the structure) | Read clusters instead of building them. A path ending in `.toml` or `.txt` is a cluster file (as written by `output.clusters = true`, `clusters.toml`). The first list of `clusters` must hold the empty cluster and nothing else (`clusters = [[[]], [[1], [2]], ...]`), or the run stops with an error. Any other path is a directory whose per-orientation subdirectories (`ori_theta_<θ>deg_phi_<φ>deg/`) each contain a `clusters.toml`. The path must exist. Not allowed with several structure files. |
| `partitioning` | string | `"singles"` | How spins are grouped into blocks, the units of `max_cluster_size`: `"singles"` (each spin its own block), `"rotors"` (each methyl or NH₃⁺ rotor, i.e. its three H, is one block; other spins are singles), `"kmeans"`, `"restricted_kmeans"` (k-means on the positions within each connected part of the spin graph; restricted k-means limits each block to at most ⌈n/k⌉ spins). `appa` and `lce` require `"singles"`. |
| `kmeans_size` | integer ≥ 1 | **required for k-means** | Target block size: each connected part of n spins gets max(1, round(n / kmeans_size)) blocks. |
| `kmeans_iter_cap` | integer ≥ 1 | `1000` | Maximum k-means iterations; a warning is printed if not converged. |
| `partition_table` | csv file name or flat integer array | none | Blocks set by hand; other spins are partitioned by `partitioning`. Array form: `[serial0, block0, serial1, block1, ...]` (even length, non-negative). csv form: columns `index` (serial number) and `block`. Serial numbers refer to the primary cell, and are the numbers in file order with `structure.serials = "sequential"` (section 4); block 0 is reserved for the central spin, so bath blocks start at 1; inactive particles are skipped. A csv table is not allowed with several structure files. |
| `max_spins` | non-negative integer | unset (no limit) | Clusters with more bath spins than this are removed (when clusters are built from the structure). Also sizes the spin operators. |
| `connect_rotors` | bool | unset (false) | Connect all members of each fully active rotor (methyl or NH₃⁺) in the spin graph, regardless of `pair_cutoffs`. |
| `local` | bool or table | `false` | Local CCE: `true` or a table uses only local clusters (below); `false` uses every connected cluster. Not allowed with `file`. |
| `pair_cutoffs` | table | — | Section 11. |

### Local CCE: `[cluster_expansion.clustering.local]`

Local cluster correlation expansion (LCCE; G. Jeschke, preprint,
DOI 10.21203/rs.3.rs-11846201/v1) keeps only clusters of blocks that are
close to each other, so that the number of clusters grows linearly with the
number of blocks, apart from the pairs. The number of blocks n in a local
cluster is `max_cluster_size`.

| Key | Type | Default | Meaning |
|-----|------|---------|---------|
| `localizer` | string | `"distance"` | Cost of a pair of spins: `"distance"`, their distance, or `"coupling_xx_yy"`, 1/b with b = \|D_xx + D_yy\| (section 11), evaluated at each orientation. |
| `number` | integer ≥ 1 | `1` | How many of the lowest unique cluster costs are used for each block. |
| `tolerance` | number ≥ 0 | `1e-12` | Relative tolerance: a cluster cost c equals the lowest cost c₀ of its group if c − c₀ ≤ `tolerance`·c. |

The clusters are selected as follows:

1. The cost of two blocks is the lowest cost of a pair of spins, one from
   each block. Only pairs with the same multiplicity and Zeeman frequencies
   within `pair_cutoffs.delta_zeeman` count; blocks without such a pair are
   not neighbors of each other.
2. A local cluster of a block is the block and n − 1 of its neighbors. Its
   cost is the sum of the n − 1 costs between the block and each neighbor.
   Costs between two neighbors are not included. A block with fewer than
   n − 1 neighbors has one local cluster, with all of them.
3. For each block, all local clusters with the `number` lowest unique costs
   are used. For the costs 2, 2, 3, 4, 4, 5, `number = 1` uses both clusters
   of cost 2, `number = 2` also the one of cost 3, and `number = 3` also both
   of cost 4. With `number = 1` and `"distance"`, these are the clusters of
   the paper: each spin and its n − 1 nearest neighbors.
4. The clusters of the calculation are the connected subclusters of all local
   clusters, with the edges of section 11, and every connected pair of
   blocks, each cluster once. Without the pairs, spins that are far apart
   would not contribute; the paper includes those up to 6 Å
   (`pair_cutoffs.distance = 6`). With `max_cluster_size = 2`, the result
   is therefore that of CCE without `local`.

**Lower orders.** In a run with `max_cluster_size = n`, the column
`signal_k` with k < n is the order-k part of the n-LCCE cluster set. It is in
general **not** the k-LCCE signal, since its clusters are the subclusters of
the local clusters of size n. To compare LCCE orders, run CluE once for each
`max_cluster_size`.

**Ties.** The default `tolerance` finds costs that are equal up to rounding.
Neighbors that are equivalent by symmetry, but whose coordinates are rounded
in the structure file, need a larger value (about `1e-3` for PDB files). All
tied clusters are used; a warning is printed if a block has more than 100.
Values near or above 1 make all clusters equal and must be avoided.

```toml
[cluster_expansion]
method = "cce"
max_cluster_size = 5

[cluster_expansion.clustering]
pair_cutoffs.distance = 6            # Å

[cluster_expansion.clustering.local]
localizer = "distance"
number = 1
tolerance = 1e-12
```

## 11. `[cluster_expansion.clustering.pair_cutoffs]`

Two bath spins are neighbors (an edge of the spin graph from which clusters
are built) only if **every** cutoff that is set is passed. Spins of
different multiplicities are never neighbors. The cutoffs are evaluated at
each orientation. A NaN value fails every pair. Notation: A is the hyperfine
tensor (central spin – bath spin), D the bath–bath coupling tensor,
ΔA = |A₀,zz − A₁,zz|, b = |−D_xx − D_yy|.

| Key | Unit of the input | Neighbors if | Default |
|-----|-------------------|--------------|---------|
| `distance` | `units.distance` | r ≤ cutoff | unset |
| `delta_hyperfine_zz` | `units.energy` | ΔA ≥ cutoff | unset |
| `coupling_xx_yy` | `units.energy` | b ≥ cutoff | unset |
| `point_dipole_perpendicular` | `units.energy` | μ₀/(4π)·γ₁γ₂ħ²/r³ (in Hz) ≥ cutoff | unset |
| `hahn_mod_depth` | dimensionless | k = (2bΔA/(ΔA² + b²))² ≥ cutoff | unset |
| `hahn_taylor_4` | (`units.energy`)⁴; multiplied by (2π·unit in Hz)⁴ to give (rad/s)⁴ | k·ω⁴ ≥ cutoff, ω = 2π·√(ΔA² + b²)/8 | unset |
| `delta_zeeman` | **Hz, not converted by `[units]`** | \|ν₁ − ν₀\| (difference of the Zeeman vectors) ≤ cutoff | `1e-12` Hz |

With no cutoff except the default `delta_zeeman`, every pair of spins with
the same Zeeman frequency is connected.

## 12. `[run]`

| Key | Type | Default | Meaning |
|-----|------|---------|---------|
| `rng_seed` | non-negative integer (≤ 2⁶³−1 in TOML) | drawn at random when the run starts, printed, and recorded in the output | Main seed. All randomness (isotopes, dropped particles, sampled states, random orientations and axes, k-means) derives from it, so a fixed seed makes runs reproducible. |
| `number_runs` | positive integer | `1` | Number of instances (independent random draws of isotopes, drops, and bath states) per structure; the signal is averaged over them. |
| `parallel` | bool | `true` | Use rayon multithreading. |
| `cluster_batch_size` | positive integer | `1000` | Number of clusters processed per batch (memory vs. overhead). |

## 13. `[output]`

| Key | Type | Default | Writes |
|-----|------|---------|--------|
| `directory` | string | unset → `CluE-<16 hex digits>` (a hash of the physics settings and seed) | Output directory. `""` saves nothing. An existing directory with the output of a different simulation stops the run; one with the same simulation is resumed or extended. |
| `bath` | bool | `true` | `bath.csv` in each instance directory. |
| `bath_spins` | bool | `false` | `bath_spins.pdb` in each instance directory: the central spin (serial 0) and the active bath particles of the instance (they depend on the drawn isotopes and voids), without `CONECT` records. Serials above 99 999 are written modulo 100 000, and residue numbers above 9 999 modulo 10 000, so that the columns stay in place (`structure.serials`, `structure.residue_numbers`). |
| `central_spin` | bool | `true` | `central_spin.xyzw` in each instance directory. |
| `rotors` | bool | `true` | `rotors.csv` in each instance directory, if the structure has rotors (methyl or NH₃⁺; one line per rotor, first column `rotor`). |
| `tensors` | bool | `false` | `tensors.txt` in each instance directory. |
| `orientation_grid` | bool | `true` | `orientation_grid.xyzw` and `orientation_grid_polar.csv` in each instance directory. |
| `primary_cell` | bool | `true` | `primary_cell.pdb`, once per structure in its structure directory: a `CRYST1` record of the unit cell (if the structure has one), the central spin (`HETATM`, serial 0, residue `CEN`, no `CONECT` record), every particle of the primary cell, active or not, in the frame of the structure file, and `CONECT` records for the bonds of the structure (read and inferred), each listed from both atoms. The `CRYST1` record gives the cell of the input file with space group `P 1` (Z = 1), whatever the space group of the input file, and the file has no `REMARK 290` records, so reading it again gives the particles of the simulation without an expansion (the central spin is skipped by the PDB reader, with a message, since its element `e` is not an atom). For a structure expanded to P 1, the primary cell holds every symmetry image, so the file is the P 1 unit cell; for a structure that was not expanded (only possible with `replicate_unit_cell = false` if its space group is not P 1), it holds the atoms of the input file. With more than 99 999 particles (the five-digit PDB serials), the `CONECT` records are left out and a message is printed; the run goes on. Serials above 99 999 are written modulo 100 000 (particle 100 000 gets serial 0, as the central spin), and residue numbers above 9 999 modulo 10 000, so that the columns stay in place; the file then reads back with `structure.serials = "sequential"` and `structure.residue_numbers = "sequential"`. With 99 999 particles, the file has 100 000 records with unique serials and reads back with `structure.serials = "file"`, with its `CONECT` records. |
| `orientation_signals` | bool | `true` | `signal.csv` and `zero_delay.csv` in each orientation directory `ori_theta_<θ>deg_phi_<φ>deg/`. An orientation is recorded as complete only with these files, so only then does an interrupted instance resume from its finished orientations. The switches below create the orientation directories they write into and do not need `orientation_signals`. |
| `auxiliary_signals` | bool | `false` | `auxiliary_signals/` in each orientation directory: the auxiliary signal of each cluster (its cluster signal divided by the signal of the empty cluster and by the auxiliary signals of its subclusters in the cluster set), one file `cluster_size_<n>_batch_<b>.csv` per batch of `run.cluster_batch_size` clusters. A resumed run reads the saved batches back instead of computing them. |
| `cluster_signals` | bool | `false` | `cluster_signals/` in each orientation directory: the signal of each cluster before the empty-cluster and subcluster signals are divided out, one file per batch, as for `auxiliary_signals`. Not read back. |
| `clusters` | bool | `false` | `clusters.toml` in each orientation directory (readable by `clustering.file`). |
| `partition_table` | bool | `false` | `partition_table.csv` and `partition_table.toml` in each orientation directory, when clusters are built from the structure. |
| `methyl_partitions` | bool | `false` | `methyl_partitions/` in each orientation directory: methyl-partitioned CCE signals (an extra calculation). |
| `sans_spin_signals` | bool | `false` | `sans_spin_signals.csv` in each orientation directory: the signal with each spin removed in turn (an extra calculation). |

The output directory, with the switch that writes each file (the files
marked "always" are written whenever the output is saved):

```text
<output.directory>/
  clue_manifest.toml                 always: the record of the output,
                                     with the rotating frame frequency
                                     (Hz) if the signal depends on it,
                                     and the warnings about matrix 
                                     elements of detection_operator and
                                     coherence transfer pathways
  rng_seed.txt                       always: the main seed
  output_log.txt                     always: the terminal output, appended
  signal.csv                         always: weighted average over structures
  zero_delay.csv                     always: zero-delay amplitude, averaged
                                     like the signal.csv beside it
  structures.csv                     always: index of the structure files
  structure_<n>/                     one per structure, n = 1, 2, ...
    signal.csv                       always: average over the instances
    zero_delay.csv                   always
    primary_cell.pdb                 primary_cell: the P 1 unit cell
                                     with CRYST1, the central spin, and
                                     CONECT records
    run_<k>/                         one per instance, k = 1, ..., number_runs
      signal.csv                     always: average over the orientations
      zero_delay.csv                 always
      bath.csv                       bath
      bath_spins.pdb                 bath_spins
      central_spin.xyzw              central_spin
      rotors.csv                     rotors
      tensors.txt                    tensors
      orientation_grid.xyzw          orientation_grid
      orientation_grid_polar.csv     orientation_grid
      ori_theta_<θ>deg_phi_<φ>deg/   one per orientation, if any switch
                                     below is on
        signal.csv                   orientation_signals
        zero_delay.csv               orientation_signals
        auxiliary_signals/           auxiliary_signals
        cluster_signals/             cluster_signals
        clusters.toml                clusters
        partition_table.csv          partition_table
        partition_table.toml         partition_table
        sans_spin_signals.csv        sans_spin_signals
        methyl_partitions/           methyl_partitions
```

**Scale of the signals and zero-delay amplitude.** `gcce` signals are **raw**:
Tr[ρ U† D U] of the central spin and its bath, not divided by the first point.
With `conditions.temperature`, `cce` signals have the **same scale**: at each
orientation, the signals of all orders, which start at 1, are multiplied by the
zero-delay amplitude a below (for a custom sequence, those of each pathway by the
amplitude and the phase of the pathway). Both are small, about 0.008 at 1.2 T and 50 K for
S = 1/2, and can be negative, for example for an FID. The orientations of an
average therefore count with their polarization, and for `gcce` also with their
matrix element of `detection_operator`. `cce` without a temperature, `appa`, and
`lce` signals start at 1, and their orientations count only with the weights of
the grid.

For `cce`, a is in `signal.csv` and `sans_spin_signals.csv`, but not in
`cluster_signals`, `auxiliary_signals`, and `methyl_partitions`, whose empty
cluster starts at 1. The exception is `methyl_partitions/bath.csv` of a custom sequence,
also of one with a single pathway: it is the sum of the pathways with their amplitudes, and starts
at a, apart from the decay during fixed delays. For `gcce`, the empty cluster holds it in these files.

**Several matrix elements of `detection_operator`** (`gcce`; section 5). If more
than one expansion is made at an orientation, `auxiliary_signals/` and `cluster_signals/`
have one subdirectory `element_<i>_<j>/` for each, with the energy levels i and j, and the
empty cluster holds D_ij. The element (j, i) of a pair that needs one calculation has no
files. `signal.csv` and `sans_spin_signals.csv` are sums over the elements. In
`methyl_partitions/`, the partition with the empty cluster (`bath`) is a sum as well; the
others, which are ratios that start at 1, are averages weighted by the signals of the
empty cluster.

For a custom sequence, the subdirectories are `detect_<n>_pathway_<k>-<b>_<k>-<b>.../`, one for
each coherence transfer pathway (section 8): n is the number of the `detect` step (from 1), and
the pairs are the levels k and b of the element |v_k⟩⟨v_b| after the first pulse and after each
later `"pi/2"` pulse. π pulses only exchange levels and have no pair. If the sequence starts with a
delay, the first pair is the element of the initial state. If the name would be longer than 255
characters, it is `detect_<n>_pathway_<m>/`, with the number m of the pathway in the list (from 1).

**Missing methyl partitions.** The weighted average of a methyl partition does not exist if the sum of
the weights, the signals of the empty cluster, is zero (not above `tolerance` in `zero_delay.csv`) at
one or more time points. This happens if the pathways cancel, as for π/2 – τ – π/2 – detect. The
files of these partitions are then not written, and the run prints a line that says so.
`methyl_partitions/bath.csv` is a sum and is always written.

`zero_delay.csv` holds the reference for normalized signals in one row:

| Column | Meaning |
|--------|---------|
| `re_zero_delay`, `im_zero_delay` | The zero-delay amplitude a = Tr[ρ_S P† D P]: the signal of the bare central spin with all delays set to zero, fixed and inverse delays included. P is the product of the pulses before a `detect` step, and several `detect` steps are summed. With `central_spin.coherence_transfer_pathways`, it is the part of a from the selected pathways. |
| `tolerance` | The amplitude counts as zero if \|a\| is not larger than this: the larger of 1e-6·‖ρ_S − Tr(ρ_S)/d‖·‖D‖ and 1e-14·‖ρ_S‖·‖D‖ (Frobenius norms, d = 2S + 1). With `central_spin.coherence_transfer_pathways`: 1e-6 times the sum of the absolute values of the amplitudes of the selected pathways. |

Both are calculated at each orientation and averaged with the same weights as
the signal in the same directory. One amplitude is used for all orders. **To
normalize a signal of any method, divide it by a = `re_zero_delay` +
i·`im_zero_delay`** of the same directory. The result is 1 at zero delay, also
if the sequence has fixed delays; a signal divided by its first point would
lose the decay during a fixed delay.

If a of the averaged signal counts as zero, the signal is saved as it is and a
warning is printed. Such a signal cannot be normalized. For `gcce`, it is
zero if the central spin has no signal without a bath at any time (section 5, "Matrix elements of
`detection_operator`"). For `cce`
with a temperature and a named sequence, all signals are then zero, for example with
`magnetic_field = 0`, where the two levels of `transition` have equal populations. In a custom
sequence, the pathways can also cancel at zero delay, as for π/2 – τ – π/2 – detect.
Without `conditions.temperature`, `cce` signals start at 1, but the bath is then at
infinite temperature as well.

| `method` | ρ_S | D |
|----------|-----|---|
| `gcce` | `density_matrix`; if it is not set, the thermal state exp(−βH_S)/Z of the bare central spin. Without its unpolarized part if `drop_unpolarized_density_matrix = true` | `detection_operator` |
| `cce` with `conditions.temperature` | exp(−βH_S)/Z (`density_matrix` is not used); for the pathways of a custom sequence, without its unpolarized part if `drop_unpolarized_density_matrix = true` | \|v_j⟩⟨v_i\| for `transition = [i, j]` (`detection_operator` is not used) |
| `cce` without a temperature, `appa`, `lce` | — | — (a = 1) |

For `gcce` with `ensemble = true` and no `density_matrix`, the hyperfine
couplings change the amplitude of a cluster slightly (relative change of the
signal at zero delay about 2e-9 for the test input, at 50 K); a leaves this out.
The difference grows at low temperature: for S = 1/2 with a bath of nuclei within
8 Å, it is 7e-9 at 50 K, 1e-6 at 1 K, and 2e-5 at 0.1 K. For S = 1 with
D = 15 GHz, it is up to 1.5e-7 at 50 K.

`clue_oxide::run` and pyCluE (`run()`, `Config.run()`) return V(0) after the
signal, also with `directory = ""`: the averaged a, which is 1 for `cce` without a
temperature, `appa`, and `lce`, so signal/V(0) is the normalized signal of every method. If V(0) counts as zero,
dividing by it is meaningless.

Outputs of versions before `drop_unpolarized_density_matrix` was added are not
resumed: the run stops with an error that lists the differences, among them
`signal_convention` for `gcce`, and for `cce` with a temperature. This includes `cce`
without a temperature, `appa`, and `lce`, although their signals do not change. An output in which
`zero_delay.csv` is missing or cannot be read is resumed: saved orientation signals are
loaded, and only a is calculated (`--check` reports that a run resumes). Without
saved orientation signals
(`orientation_signals = false`), the instances are computed again.

**Decoherence time.** Each run prints, and so writes to `output_log.txt`,
the decoherence time T_dec = ∫ Re[V(t)/V(0)] dt (Eq. 2 of
DOI 10.21203/rs.3.rs-11846201/v1) of the highest-order signal, in
`units.time`:

```text
Orientation: T_dec = <T_dec> μs; delay_max = <t> μs; |V(delay_max)/V(0)| = <ratio>.
```

- Lines are printed for each `Orientation` (after the line with its field
  direction), the `Orientation average` of each instance, the
  `System instance average` of each structure, and the `Structure average`,
  also for signals that are loaded. An instance that is loaded as a whole has
  no lines for its orientations.
- t is the **total delay time** of the sequence, not the `tau` column: 2τ for
  `"hahn"`, 2Nτ for `"cp-N"` (N ≥ 1), τ for `"fid"` and `"free_evolution"`,
  2τ + 2τ₂ for `"refocused_hahn_echo"`, and the sum of all delays for a custom
  sequence.
- The integral is a trapezoidal sum up to `delay_max`, the last total delay
  time. If the printed ratio is not small, the signal has not decayed, and
  T_dec is truncated.
- V(0) is the amplitude in `zero_delay.csv`.
- T_dec is not calculated, and the reason is printed, with more than one τ₂
  point, with inverse delays, if the first total delay time is not 0 (fixed
  delays), if V(0) counts as zero (`tolerance`) or a value is not finite, or if
  the total delay time does not increase from point to point.

Turning on a switch for an existing output resumes it: a missing
`primary_cell.pdb` is written from the structure alone (the complete 
instances are loaded); the other files are written by computing the 
instances that lack them again.

The output switches, `run.parallel`, `run.cluster_batch_size`,
`run.number_runs`, and the structure file names/weights do not enter the
hash of the default directory name.

## 14. `[[groups]]`

Groups select atoms of the structure and set their isotopes and spin
properties. Each `[[groups]]` entry is a table. Each entry must have its
own `name`; a name given twice is an error. An atom may belong to
at most one group (overlap is a run-time error). Atoms not in any group get
the most abundant isotope of their element (spin-0 isotopes such as ¹²C
and ¹⁶O are inactive) and default couplings.

### Group keys

| Key | Type | Default | Meaning |
|-----|------|---------|---------|
| `name` | string | **required** | Group label, used by `central_spin.position`, tensor axes, and output files. |
| `require` | table | — | Atoms must match all of its attributes (section below). |
| `forbid` | table | — | Atoms must match none of its attributes. |
| `cells` | string | `"all"` | Unit cells the group applies to: `"all"`, `"primary"`, `"extra"` (the periodic copies), or `"asymmetric"`: the asymmetric part of the primary cell, i.e. the atoms of the structure file without the symmetry images of an expansion to P 1 (section 4, "Unit cell and crystal symmetry"); for a structure that was not expanded it is the primary cell. Like `"primary"`, an `"asymmetric"` group is not used for the periodic copies. |
| `drop_probability` | float in [0, 1] | `0.0` | Probability that a cosubstitution set of the group is removed (made inactive) in an instance. |
| `cosubstitute` | string | `"particle"` | Atoms that get the same random isotope and are dropped together: `"particle"` (each atom alone), `"group"` (or `"filter"`; all atoms of the group), `"same_molecule"` (the group's atoms in the same molecule). |
| `isotopes` | table: isotope → number ≥ 0 (float or integer) | none | Isotope abundances, e.g. `isotopes = {1H = 0.9, 2H = 0.1}`: the probability of each isotope for each cosubstitution set. The abundances must sum to 1 (see `abundance_tolerance`). The keys must be exact isotope strings, as for the isotope tables. Without `isotopes`, atoms keep the default isotope. |
| `abundance_tolerance` | float in [0, 1) | `1e-9` | Allowed deviation of the sum of the isotope abundances from 1; within it they are renormalized, otherwise it is an error. |
| `<isotope>` | table | — | Isotope table, e.g. `1H`, `2H`, `13C`, `14N`, `e` (section below). The key must be the exact isotope string (mass number + element symbol, or `e`). |

A group needs a `require` or a `forbid` table, otherwise it selects nothing
and is an error. `require = {}` selects all atoms (of the cells of `cells`;
with `cells = "asymmetric"`, all atoms of the file).

### Selection attributes (`require`, `forbid`, and their `bonded_to`)

Each value is a single value or an array of values; an atom matches an
attribute if its field is one of the listed values.

| Key | Values | Matches |
|-----|--------|---------|
| `elements` | element symbols, case sensitive (`"H"`, `"C"`, `"Fe"`, …); `"D"` and `"T"` are read as hydrogen (a message is printed) | element |
| `names` | strings | atom name |
| `residues` | strings | residue name |
| `residue_numbers` | non-negative integers | residue sequence number: that of the file, or the number in file order with `structure.residue_numbers = "sequential"` (section 4) |
| `chain_ids` | strings | chain ID |
| `serials` | integers 0…4294967295 | atom serial number: that of the file, or the number in file order with `structure.serials = "sequential"` (section 4) |
| `indices` | non-negative integers | the atom's 0-based position in the internal particle list of the structure (prefer `serials`) |
| `bonded_to` | table of the seven attributes above | in `require`: the atom is bonded to at least one atom matching each given attribute; in `forbid`: it is bonded to no such atom |
| `distance` (`require` only) | `[min, max]` numbers (`units.distance`) | min ≤ distance from the central spin ≤ max; min ≤ 0 or max = `inf` leaves that side open |

An atom that lacks a field (e.g. no chain ID) never matches a `require`
list for it and is never excluded by a `forbid` list for it. Bonds are
those written in the structure file (PDB `CONECT` records, CIF bond
tables); `bonded_to` selections, the `*_bonded_to` axis keys, and the
detection of exchange groups depend on them.

### Isotope tables

Keys of a table such as `[groups.1H]` or `1H.active = false` (the
abundances are set by the group key `isotopes`):

| Key | Type | Meaning |
|-----|------|---------|
| `active` | bool | Whether spins of this isotope in this group are included. Spin-0 isotopes and atoms beyond `structure.radius` are inactive regardless. |
| `hyperfine` | tensor (energy) | Hyperfine tensor with the central spin. **Replaces** the default point-dipole tensor. |
| `electric_quadrupole` | tensor (energy) | Quadrupole coupling tensor; used only for I ≥ 1. |
| `zerofield` | tensor (energy) | Zero-field tensor; used only for multiplicity ≥ 3. Spherical/Stevens coefficients allowed. |
| `g_matrix` | tensor (dimensionless) | g-matrix of the bath spin; without it the isotope's isotropic γ is used. |
| `exchange_coupling` | float (energy) | Effective exchange coupling J of the exchange group (methyl or NH₃⁺ rotor) containing this atom. |
| `c3_tunnel_splitting` | float (energy) | C₃ tunnel splitting ν_t; sets J = −(2/3)·ν_t. Mutually exclusive with `exchange_coupling`. |

Exchange groups (a C or N atom with exactly four bonds, three of them to
H: methyl and primary-ammonium rotors) are detected from the structure's
bonds; they have J = 0 unless one of
the last two keys is set.

Example:

```toml
[[groups]]
name = "methyl_H"
require.residues = "R1C"
require.elements = "H"
require.bonded_to.elements = "C"
1H.c3_tunnel_splitting = 86.48e-3        # MHz

[[groups]]
name = "solvent_H"
require.elements = "H"
forbid.residues = "R1C"
drop_probability = 0.0
cosubstitute = "same_molecule"
isotopes = {1H = 0.1, 2H = 0.9}
```

## 15. Shared value forms

### Tensors

Used by `central_spin.g_matrix`, `central_spin.zerofield`, and the
isotope keys `hyperfine`, `electric_quadrupole`, `zerofield`, `g_matrix`.
Values are in `units.energy` (g-matrices are dimensionless). Two forms:

**Array** (floats, in the frame of the structure file):

| Length | Meaning |
|--------|---------|
| 1 | `[a]`: isotropic a·𝟙 |
| 3 | `[xx, yy, zz]`: diagonal |
| 6 | `[xx, xy, xz, yy, yz, zz]`: upper triangle |
| 9 | full 3×3, row-major; only the upper triangle is read |
| 3×3 nested | `[[xx, xy, xz], [yx, yy, yz], [zx, zy, zz]]`; only the upper triangle is read |

**Table** (principal values and axes):

```toml
hyperfine.values = [14.7, 14.7, 101.4]               # three floats, required
hyperfine.axes.x = {from = "r1_n", to = "r1_o"}      # axes: exactly two of x, y, z
hyperfine.axes.y = {from = "r1_c2", to = "r1_c5"}
```

- `values` (three floats) and `axes` are required.
- Exactly two of `axes.x`, `axes.y`, `axes.z` are used (checked at run
  time; if all three are given, `y` is ignored). The second axis is
  orthogonalized against the first, and the third follows from the
  right-handed cross product. The precedence is z, then x, then y.
- Each axis is `[x, y, z]` (three floats), `"random"` (a random direction
  from the run's generator), or a table of group references (below).
- Only for `zerofield` tensors (central spin and bath), the table may also
  have **one** of `spherical_coefficients` or `stevens_coefficients`: an
  array of coefficient columns, one per rank k, each a list of 2k+1 values
  for q = −k … k (floats or `[re, im]`), in `units.energy`, e.g.
  `stevens_coefficients = [[0.0, 0.0, 0.0, 0.0, 0.1]]` for k = 2. They are
  given in the tensor's principal frame and rotated with it. They enter the
  Hamiltonian only up to `central_spin.max_spherical_tensor_rank`
  (default 0, i.e. ignored).

### Axis tables (group references)

An axis table gives the vector from one atom to another. Keys (values are
group names):

| From side | To side | Selects |
|-----------|---------|---------|
| `from` | `to` | the atom(s) of the named group (in the same unit cell) |
| `from_bonded_to` | `to_bonded_to` | atoms of the named group bonded to the current atom |
| `from_same_molecule_as` | `to_same_molecule_as` | atoms of the named group in the current atom's molecule |
| (omitted) | (omitted) | the current atom itself |

The "current atom" is the bath atom the tensor belongs to. Tensors of
`[central_spin]` have no current atom, so their axis tables must give
both sides with `from` and `to`. Each side must
select exactly one atom, or both sides the same two atoms (the vector then
points from the lower to the higher index).

### Matrices (central spin)

`detection_operator` and `density_matrix` matrices are arrays of rows; each
element is a float or `[re, im]` (floats). All rows must have the same
length. Example: `[[0.5, 0.0], [0.0, 0.5]]`, `[[0.0, [0.0, -0.5]], [[0.0,
0.5], 0.0]]`.

## 16. Cross-key requirements

Checked by `Config::check_completeness` (in `--check` and at the start of
a run); all problems are reported together.

- Required keys: see section 2.
- `central_spin.multiplicity` must be ≥ 2.
- `cce` and `gcce`: `central_spin.transition` is required for
  multiplicity > 2, and must name two different levels 0…m−1.
- `gcce`:
  - `central_spin.detection_operator` is required (`[i, j]` must be in
    0…m−1).
  - `ensemble = false` requires `central_spin.density_matrix`.
  - `ensemble = true` without `density_matrix` requires
    `conditions.temperature` (the thermal state of central spin + cluster
    is used). With `density_matrix`, the state is ρ_S ⊗ (bath thermal state,
    or identity/d without a temperature).
  - `density_matrix = "thermal"` requires `conditions.temperature`.
- `central_spin.coherence_transfer_pathways` (section 8, "Selecting pathways"):
  - `sequence` must be a custom sequence.
  - There must be at least one row. Levels in `[k, b]` must be in 0…m−1.
  - Each row must have as many entries as there are pulses before one of the `detect` steps, and
    each `detect` step needs such a row.
  - The pulses must be able to complete each row, for some initial state, to an element
    that `detection_operator` detects, or for `cce`, to the coherence of `transition`. For a matrix or `"Sz"` in the Zeeman frame, whose elements
    depend on the orientation, any last element is accepted.
- `appa` and `lce`: multiplicity must be 2, `conditions.temperature` must
  not be set, `max_cluster_size` ≤ 2, `partitioning` must be `"singles"`;
  only `sequence = "hahn"` (or `"cp-1"`) is supported.
- `cce`: `sequence = "free_evolution"` is not supported; use `gcce`. A custom
  sequence requires `conditions.temperature`.
- `mean_fields = true` with `ensemble = true` is an error.
- `conditions.rotating_frame_frequency` must be finite and ≥ 0.
- `conditions.temperature` must be finite and > 0, for every method. Leave it
  out for an infinite temperature.
- `structure.infer_bonds`: `fudge_factor` must be a positive number,
  `tolerance` and `min_distance` must be finite and ≥ 0, and `metal_radii`
  requires `radii = "covalent"`. Its type and strings (`where`, `radii`,
  `metal_radii`) are checked when the input is parsed.
- `cluster_expansion.clustering.local`: `number` must be ≥ 1, `tolerance`
  must be finite and ≥ 0, and it is not allowed with `clustering.file`. With
  `appa` and `lce` it changes nothing, and a warning is printed.
- `cluster_expansion.clustering.file` and a csv `partition_table` must
  exist, and are not allowed with more than one structure file.

## 17. Removed and moved keys

Old keys are rejected with a hint (`MOVED_TOP_LEVEL_KEYS`, `REMOVED_KEYS`
in `src/config/validate.rs`). The pre-1.0.0 `.clue` token format no longer
runs.

| Old key | Now |
|---------|-----|
| `clash_distance`, `clash_distance_pbc`, `input_structure_file`, `pdb_model_index`, `radius`, `replicate_unit_cell` | `structure.clash_distance`, `structure.clash_distance_pbc`, `structure.file`, `structure.pdb_model_index`, `structure.radius`, `structure.replicate_unit_cell` |
| `magnetic_field`, `temperature` | `conditions.*` |
| `cluster_method`, `ensemble_cce`, `max_cluster_size`, `mean_fields` | `cluster_expansion.method`, `.ensemble`, `.max_cluster_size`, `.mean_fields` |
| `cluster_source`, `connect_exchange_groups`, `kmeans_iter_cap`, `kmeans_size`, `max_spins`, `partition_table`, `partitioning`, `pair_cutoffs` | `cluster_expansion.clustering.file`, `.connect_rotors`, `.kmeans_iter_cap`, `.kmeans_size`, `.max_spins`, `.partition_table`, `.partitioning`, `.pair_cutoffs` |
| `max_spherical_tensor_rank` | `central_spin.max_spherical_tensor_rank` |
| `pulse_sequence` (non-table value), `number_timepoints`, `number_timepoints2`, `tau_increments`, `tau2_increments` | `pulse_sequence.sequence`, `pulse_sequence.*` |
| `rng_seed`, `number_runs`, `run_in_parallel`, `cluster_batch_size` | `run.rng_seed`, `run.number_runs`, `run.parallel`, `run.cluster_batch_size` |
| `output_directory` | `output.directory` |
| `output.structure_pdb` | `output.bath_spins` (`structure_pdb.pdb` is now `bath_spins.pdb`, off by default) |
| `unit_of_distance`, `unit_of_energy`, `unit_of_magnetic_field`, `unit_of_time` | `units.distance`, `units.energy`, `units.magnetic_field`, `units.time` |
| `[[groups]] selection` (and its keys) | `require`, `forbid`, `cells` (`cell_type` → `cells`; `within_distance`/`not_within_distance` → `require.distance`; `bonded_X` → `require.bonded_to.X`; `not_X` → `forbid.X`; `residue_sequence_numbers` → `residue_numbers`; `cell_ids` removed) |
| `[[groups]] include` / `exclude` | `require` / `forbid` |
| `detected_spin` | `central_spin` |
| `output.detected_spin` | `output.central_spin` (`detected_spin.xyzw` is now `central_spin.xyzw`) |
| `cluster_expansion.clustering.partitioning = "exchange_groups"` | `partitioning = "rotors"` (an old value is an error that names the new one) |
| `cluster_expansion.clustering.connect_exchange_groups` | `cluster_expansion.clustering.connect_rotors` |
| `output.exchange_groups` | `output.rotors` (`exchange_groups.csv` is now `rotors.csv`, first column `rotor`) |
| `[[groups]] <isotope>.abundance` (e.g. `1H.abundance = 0.9`) | the group key `isotopes` (e.g. `isotopes = {1H = 0.9, 2H = 0.1}`) |
| Removed: `min_cell_size`, `max_cell_size`, `[[pulses]]`, `central_spin.electric_quadrupole`, `pair_cutoffs.coupling` (use `coupling_xx_yy`), `output.config`, `output.info` (each `[output]` switch has its own default), `run_name`, `populations`, `thermalize_cluster_populations` | see the error message for the reason |
