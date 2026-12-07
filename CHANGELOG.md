# Changelog

All notable changes to `oeio` are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.7.6] - 2026-12-07

### Changed

- **Faster mmCIF reading and writing.** Category lookup no longer copies
  every tag of a block, connection ids are numbered in one pass instead of
  once per connection, `_atom_site` values are parsed without extra string
  copies, and the writer builds tag strings once per column. Output is byte
  for byte the same. On a 99,077-atom ribosome (1VQN) reading the block
  into a Structure drops from 370.0 ms to 192.8 ms and writing it from
  373.4 ms to 270.2 ms; for a small entry (1CRN) reading its block takes
  2.4 ms instead of 7.2 ms.

## [0.7.5] - 2026-12-07

### Fixed

- **Label variants survive an unrelated edit, and literal SEQRES edits
  read again.** When another PDB pair of an OEMol was edited, a label
  variant on a chain of its own came back as its SEQRES (author) name (an
  Amber-style HIS as HIE, a Schrodinger `ALA1` as ALA). It now keeps its
  label id while the chain's SEQRES is unedited; for variants longer than
  three characters this also holds for OEMols written by 0.7.3 and earlier.
  A SEQRES pair edited to write a recorded label id literally (`HIE GLY` to
  `HIE HIS` on a chain where HIS is written as HIE) passed the chain through
  as text in 0.7.4; it is read again as 0.7.3 read it, unless the molecule
  also has a chain shared by several entities (the fallback retries without
  the block's sequences, so such a molecule still passes SEQRES through as
  text).
- **mmCIF written from an OEMol keeps label variants in `_atom_site`.** An
  unedited residue whose sequence entry is a label variant was written with
  its author name as `label_comp_id` (ALA for a Schrodinger `ALA1`, HIE for
  an Amber-style HIS), disagreeing with `_entity_poly_seq`. It now gets the
  variant back, so a molecule built from that file again carries the
  chain's SEQRES pair (a Schrodinger file lost it from the second round trip
  on). A residue renamed in the OEMol keeps its new name, and OEMols written
  by 0.7.3 and earlier are unchanged.

## [0.7.4] - 2026-12-05

### Fixed

- **Label variants keep their sequences through OEMols.** Renaming a
  residue in an OEMol at a position whose sequence entry is a label variant
  (a Schrodinger `ALA1` residue renamed from ALA to VAL) lost every sequence
  on a chain shared by several entities; the sequences are now kept. A
  three-character label variant (an Amber-style HIE whose label id is HIS)
  now keeps its label id in the sequence with no edit: on a chain of its own
  0.7.3 replaced it with the author name (HIE), and on a chain shared by
  several entities it lost the sequences. Sequences now also survive
  repeated mmCIF -> OEMol -> mmCIF round trips (a Schrodinger file lost them
  on the second). The OEMol's MMCIF block records the names its SEQRES
  pairs used (`_oeio_seqres_names`, never written to mmCIF files), and the
  SEQRES is checked against those names. A SEQRES pair edited in the OEMol
  still counts as an edit, also when the residue was renamed the same way
  (previously the edited SEQRES was dropped). OEMols written by 0.7.3 and
  earlier carry no recorded names and keep the earlier behaviour.

## [0.7.3] - 2026-12-05

### Fixed

- **A polymer whose atoms moved to another listed chain keeps only that
  chain.** For an entity with no COMPND tokens and no sequence, listed on
  chains A and C with its atoms on A, moving the atoms to C in the OEMol
  wrote the strand list A,C, so A came out as a chain with no atoms. The
  OEMol's MMCIF block now records which chains held the atoms when it was
  written, and the strand list is rebuilt from it: C. Blocks written by
  0.7.2 and earlier keep the previous behaviour. This applies to molecules
  whose polymer residues all carry label ids; molecules with a polymer
  residue lacking them (for example PDB-origin records) keep the earlier
  behaviour.
- **Sequences on chains without atoms survive an edit.** When another PDB
  pair of an OEMol was edited, a polymer entity with no COMPND tokens whose
  SEQRES chain held no atoms lost its sequence: a new entity took the chain,
  or, next to another polymer, every entity's sequence was dropped. The
  sequence now stays with the entity that listed the chain. This applies to
  molecules whose polymer residues all carry label ids; molecules with a
  polymer residue lacking label ids (for example PDB-origin records) keep the
  earlier behaviour.
- **Schrodinger files keep their sequences through an OEMol.** Reading a
  Schrodinger mmCIF, whose sequences use component variants such as ALA1,
  and writing it back through an OEMol lost `_entity_poly_seq` and wrote
  the SEQRES records as passthrough text, even with no edit. For an
  unedited molecule whose label variants are longer than three characters
  (such as ALA1), and for edits to other PDB pairs, the sequences now come
  back as read.
- **Entities sharing one chain keep their sequences after an edit.** When
  two polymer entities share an author chain (one SEQRES block), editing any
  other PDB pair of an OEMol made the whole SEQRES group pass through as
  text and every entity lost its sequence. An unedited shared SEQRES is now
  split among the entities by their sequences; an edited one still passes
  through.

## [0.7.2] - 2026-12-04

The 0.7.0 and 0.7.1 release builds failed, so neither was published to PyPI;
0.7.2 is the first release of the 0.7 line and carries everything listed
under 0.7.0.

### Fixed

- **Windows and Linux aarch64 wheels build again.** On Windows, a local
  variable in the mmCIF handler was named `small`, which the Windows SDK
  defines as a macro. On Linux aarch64, the `rockylinux:9` build image stopped
  declaring `PATH`, so the build container lost its system directories.
- **Molecule data crosses intact on the Windows wheel.** The Windows wheel
  links OpenEye statically, so its OEChem keyed SD tags, titles and typed
  values with different integers than Python's `openeye.oechem`. SD tags read
  by `oeio.read` were invisible from Python, `to_bytes`, `to_string` and
  `.oeb` writes lost conformer SD tags and a renamed molecule's title, and an
  FCHK file's `Basis` could read back as its total energy. Static builds now
  hand each molecule across as OEB bytes, so every crossing carries the same
  data as on macOS and Linux, and non-UTF-8 bytes in PDB data arrive
  byte-exact. One limit remains on the Windows wheel: a query molecule
  (`OEQMolBase`) read through a `Reader` or written with `Writer.append`
  keeps its atoms, bonds and title but not its SD tags or typed values.

## [0.7.0] - 2026-12-03

### Added

- **Native mmCIF reader and writer** for `.cif`, `.mmcif`, `.cif.gz` and
  `.mmcif.gz`. It reads Schrodinger files and keeps PDB data pairs and the
  OEChem MMCIF block. PDB -> mmCIF -> PDB gives the same records as OEChem's
  PDB -> PDB, for wwPDB files and files from Maestro, MOE, Phenix and docking
  programs, except MASTER and END (regenerated by OEChem's PDB writer),
  ANISOU (dropped by OEChem's PDB reader) and the first `COMPND MOLECULE`
  line, which keeps the source's trailing `;` that OEChem's PDB reader
  drops. Header records come back in wwPDB
  order and free text may wrap differently. Private `_oeio_*` categories
  carry data the standard categories cannot hold and are written only when
  needed: a wwPDB block read and written through `oeio::structure` gains
  none. A block written from a molecule carries the molecule's bonds in
  `_oeio_bond` (so a wwPDB file read and written as molecules gains it),
  plus `_oeio_pdb_record` for PDB records no adapter decoded and the
  `_oeio_structure` flags the reader cannot derive.
  - Each model of each data block is one record; only the first model of a
    block carries the header. A block that fails to convert makes `next()`
    return false, and `try_next` reports a record error and moves on.
  - A model whose atoms all have alternate locations other than ' ', 'A' or
    '1' is skipped, so ligands present only as alt-loc B are dropped by
    default. The ALTLOC input flavor keeps every alternate.
  - A syntax error is a `FormatError` at open, as is a truncated or corrupt
    gzip file; OEChem used to read a shortened file silently.
  - A file with no `_atom_site` item (small-molecule CIF) is read by OEChem's
    CIF reader.
  - Each molecule is written as one data block, a multi-conformer molecule as
    one block with one model per conformer. A molecule whose values CIF cannot
    hold is not written: `append` returns false with a warning and earlier
    blocks stay intact. A write or flush failure warns, and every later
    append returns false. The mmCIF writer raises FormatError for a NaN or
    infinite coordinate, occupancy or B-factor.
  - Blank chain ids, TER records after a chain's trailing HETATM residues,
    and molecule titles the header does not imply survive mmCIF. A PDB record
    the codec cannot re-render exactly (a non-wwPDB HEADER id or date, a
    CRYST1 without Z, HETNAM text in column 16) passes through verbatim, as
    do HET atom counts of alt-loc ligands and the source order of HET
    records. Such a HEADER's classification, date and id are typed in mmCIF
    as well (the id is the first word after the date, so an old 80-column
    HEADER's columns 73-80 stay out of `_entry.id`), and a LINK partner
    element the names do not imply (an absent HEM `FE`) is carried, as are
    REMARK 350 chains without atoms, which `asym_id_list` (label subchains
    only) no longer names.
  - A molecule that carries PDB data or an MMCIF block keeps exactly the
    SSBOND and LINK records of its header; bonds the header does not list
    reach mmCIF only through `_oeio_bond`. A molecule with neither gets
    connections from its inter-residue bonds.
  - Branched entities (glycans in wwPDB mmCIF) keep their own label ids, and
    `_pdbx_branch_scheme` is regenerated from the atoms, so the branched
    categories survive mmCIF -> OEMol -> mmCIF. An unedited glycan keeps its
    rows exactly, including the depositor's numbering a remediated entry
    holds in `auth_*`; an edited one numbers its rows 1..n, and a new row
    takes wwPDB's convention (the residue's author chain, component and
    number in `pdb_*`). A glycan renumbered as a whole keeps its rows, which
    take the new numbers in `pdb_*` and keep the depositor's `auth_*` where
    the source held them apart; a residue added in place of a deleted one,
    or renumbered, while the rest of its glycan is not, to a number no
    source row names (in `pdb_*` or `auth_*`), gets a new row with its own
    author values, so it never inherits another residue's `auth_*`.
    Glycans read from PDB stay non-polymer.
  - PDB -> mmCIF -> PDB keeps the residue order OEChem's PDB writer gives
    the original molecule: label ids oeio derived for a molecule that had
    none are left off the molecule read back, until a residue or label id is
    edited.
  - Data block names are unique ignoring case and valid CIF block codes, and
    naming stays linear in the number of repeated titles. A value longer
    than a CIF line is written as a text field, and a quoted `'?'` or `'.'`
    stays a string rather than a null. A single value line longer than 2048
    characters stays on one text-field line, so such a file exceeds CIF
    1.1's line limit (a known limit).
  - A `.gz` file is checked with zlib before OEChem reads it on the
    explicit-format path, and a `.gz` name without the gzip magic number is a
    `FormatError`.
  - Known limits of mmCIF -> mmCIF: editing an identity field of a row in an
    owned category (a `_struct_conn` partner, say) drops that row's
    unmodelled items, and deleting the first of two identical rows hands its
    unmodelled items to the second. Regenerated keys that collide are not
    handled for `_struct_conn_type` ids that differ only in case, operator
    ids such as `1` and `01` (`_pdbx_struct_oper_list`, `_struct_ncs_oper`),
    and sheet range ids: both rows are written under one key, so one row's
    unmodelled items can overwrite the other's. A COMPND or SOURCE value
    holding `;` followed by a token name (`; EC: `), or a SYNONYM name ending
    in `;`, cannot be delimited in PDB text: it survives while the family's
    PDB records are unedited and splits once they are edited.
    A glycan whose residues all change number at once is read as renumbered
    and pairs its rows in order by component, so a glycan deleted and
    re-added with the same components in order, or a renumber combined with a
    same-component swap, can give a residue another one's depositor numbers
    in `_pdbx_branch_scheme.auth_*`; so can two residues of one component
    that trade numbers while the rest of their glycan keeps its own, since
    each then matches the other's row by name.
  - Known limits of PDB AUTHOR records: a comma inside one mmCIF author
    name cannot reach PDB, so `Smith, J., Jr.` is written in one fixed form,
    `J.JR.SMITH`, which reads back as `SMITH, J.JR.`; a run of more than 69
    spaces inside a name is shortened to 69.
- **`oeio::structure::Structure`**, a format-neutral structure model with
  PDB-record and OEMol bridges. A Structure marked headerless (made from a
  molecule with no title, PDB data or MMCIF block) keeps that flag when header
  fields are edited afterwards; clear `meta.headerless` after adding a header
  by hand.
- **Serialization tokens** `"cif"` and `"mmcif"` (string, any case, optional
  leading dot) use oeio's adapter. The numeric `OEFormat::MMCIF` still uses
  OEChem.
- **Static-build bridge.** On static builds (Windows wheels), PDB data pairs
  and the MMCIF block now cross between C++ and Python on read and write, for
  every output format. A pair the caller did not edit is written with its
  original bytes, even when they are not UTF-8 and another pair was edited
  (unless two such pairs read the same from Python).
- **Third-party notices.** `THIRD_PARTY_NOTICES.txt` and `LICENSES/` cover
  gemmi v0.7.5 (MPL-2.0) and its bundled PEGTL (MIT), and ship in the wheel
  and sdist.
- **`Reader.tell()`** returns the reader's position in the input, or `None`
  for formats that do not track one. For OEChem formats it is
  `oemolistream::tell()`: the offset of the next record in the uncompressed
  input. C++ `MolSource` gains a virtual `position()` that returns
  `std::nullopt` by default; the sources behind `filter` and `transform`
  forward it.
- **Every OEChem extension opens through oeio.** The OEChem handler's
  extension list is built from OEChem's format table (`OEGetFormatExtension`)
  with a `.gz` variant of each, so `.sd`, `.mdl`, `.ism.gz`, `.inchi`,
  `.json`, `.cxsmiles`, the MacroModel extensions, and the rest of OEChem's
  formats now resolve. Formats OEChem adds later resolve without an oeio
  change.
- **`ReaderConfig.conf_test`** groups consecutive records into
  multi-conformer molecules on read, like `oemolistream.SetConfTest`. Set it
  to one of the new constants `CONF_TEST_DEFAULT` (0, every record is its own
  molecule), `CONF_TEST_OMEGA`, `CONF_TEST_ABSOLUTE`, `CONF_TEST_ISOMERIC`, or
  `CONF_TEST_ABS_CANONICAL`. An unknown value raises `FormatError` when the
  reader opens. It applies when reading `OEMol`; `OEGraphMol` reads ignore
  it. Python plugin handlers (e.g. oemaestro) do not receive configs.

### Changed

- `.cif` and `.mmcif` no longer go to OEChem by default; set
  `format = OEFormat::MMCIF` to use OEChem. Writing `.cif` produces mmCIF.
- `conf_test` is ignored for mmCIF.
- Piping records into a writer (`operator|`) warns once, after the writer
  closes, with the number of records it rejected and the file name.
- **Extension lookup is case-insensitive** (`x.SDF` and `x.Sdf.GZ` resolve
  like `x.sdf`), matching `oemolistream`.

### Fixed

- **`oeio.read(path, config)` and `oeio.write(path, config)` now apply the
  config in Python.** The bindings previously opened every reader and writer
  with an empty config, so a `ReaderConfig`/`WriterConfig` format override or
  input/output flavor was accepted and silently ignored. Passing the wrong
  config type (e.g. a `ReaderConfig` to `write`) now raises `TypeError`.
  Python-registered plugin handlers (e.g. oemaestro) are still opened by path
  alone and do not receive the config.
- **Writing or serializing a single-conformer `OEMol` keeps its
  conformer-level data.** Reading an SDF record into an `OEMol` puts its SD
  tags on the conformer; the writer and `to_bytes`/`to_string` used the
  single-record `OEMolBase&` path, which writes only molecule-level data, so
  those tags were dropped (and an OEB round trip also lost the title).
  Single-conformer `OEMol`s now go through the `OEMCMolBase&` path in both
  `oeio.write` and `to_bytes`/`to_string`, which share one dispatch, carrying
  both molecule- and conformer-level data as `OEWriteMolecule` does. The
  molecule title still wins: when it differs from the conformer's (e.g. after
  `SetTitle` in a transform), a retitled copy is written and the caller's
  molecule is left unchanged.
- **Read-only and write-only formats raise `FormatError` in the unsupported
  direction** instead of falling back to SMILES. Writing `.rdf`, `.rd` or
  `.skc` raises rather than writing SMILES into the file, and reading `.mf`,
  `.sln`, `.inchikey` or `.mopac` raises rather than parsing the file as
  SMILES. The check also covers a `ReaderConfig`/`WriterConfig` format
  override, and runs before the writer creates the file.
- **`.mmcif` opens as mmCIF.** OEChem's table has no `.mmcif` (it names mmCIF
  `.cif`), so 0.6.1 parsed `.mmcif` files as SMILES. `.mmcif` and `.mmcif.gz`
  now open with the native mmCIF reader and writer.
- **`writer.append()` (and C++ `Writer::append`) return `True` on success.**
  The OEChem sink compared `OEWriteMolecule`'s return code against zero, but
  zero is `OEWriteMolReturnCode::Success`, so success reported `False`.

## [0.5.0] - 2026-07-22

### Added

- **In-memory single-molecule serialization.** New Python API
  `oeio.to_bytes` / `from_bytes` / `to_string` / `from_string` (plus the
  fill-style `from_bytes_into` / `from_string_into`) converts a single molecule
  to/from `bytes` or `str` for OEChem-native formats — for caching, message
  queues, RPC, and database blobs. OEB `bytes` are the fast path (measured
  several times faster than an `oemolistream` `openstring` round-trip). Backed
  by C++ `oeio::mol_to_bytes` / `mol_from_bytes` / `mol_to_string` /
  `mol_from_string` (in `oeio/serialize.h`), exposed through SWIG with
  binary-safe `bytes` typemaps.
  - `format` accepts a token (`"oeb"`, `".sdf"`, `"smi"`) or an `OEFormat_*`
    int; `flavor` defaults per-format; `gzip` applies only to the `*_bytes`
    functions; `mol_type` selects the returned type (default `OEMol`).
  - Return-style functions raise `oeio.FormatError` on failure; `*_into`
    variants return a bool. Non-OEChem formats (CUBE/FCHK) raise
    `oeio.FormatError`; a multi-record buffer yields only its first record
    (multi-record streaming is out of scope for this release).
  - **Full fidelity across build types.** On shared builds (Linux/macOS wheels)
    oeio's C++ performs the serialization; on the static Windows wheel — where
    oeio and Python link separate OpenEye tag registries — the conversion runs
    directly through the active `oechem`, so all molecule data (including SD
    tags) is preserved on every platform.

### Changed

- **Faster CUBE reads.** The volumetric block is now parsed with a
  line-buffered `strtod` loop instead of `std::istream::operator>>`, measured
  ~6x faster end-to-end on large grids. Output is bit-identical and peak memory
  stays bounded (parsing proceeds line-by-line rather than buffering the whole
  volumetric tail).
- **Lower-memory FCHK reads.** The reader now streams the file with a
  single-line cursor instead of loading every line into memory. For large FCHKs
  dominated by unconsumed arrays (MO coefficients, densities) this cuts peak
  memory from O(file) to O(1) — ~2.4x lower resident memory on a large fixture —
  and runs modestly faster. Parsing behavior and error reporting are unchanged.

### Fixed

- **FCHK typed QM scalars now surface on every platform, including the
  static-linked Windows wheel.** oeio's C++ readers set typed scalars
  (`Total Energy`, `Charge`, `Multiplicity`, `Number of electrons`, `Method`,
  `Basis`) through their own OpenEye tag registry. On a static link that registry
  differs from Python's `oechem`, so the values were on the molecule but not
  resolvable by name from Python. The reader now re-attaches C++-set scalar data
  under Python's registry after each read. This is gated to static builds — on a
  shared link the registries already coincide, so the read hot path is
  unaffected.

## [0.4.0] - 2026-07-06

### Added

- **Gaussian CUBE file support** (`.cube`, `.cub`) — a
  C++-first built-in handler that reads/writes a molecule plus N volumetric
  `OEScalarGrid` datasets (N>1 for multi-orbital "MO cubes").
  - `reader.with_grids()` iterates `(molecule, grids)` records.
  - `reader.read_into(mol, *grids)` fills caller-owned grids (returns N, or
    None at EOF); `reader.read_into(mol)` reads the molecule only.
  - `writer.append(mol, *grids)` writes a CUBE (at least one grid required).
  - New grid overloads on the C++ `MolSource`/`MolSink`/`MolRange`/`Writer`
    interfaces (additive; non-grid formats unchanged).
- `Reader.__next__`, so `next(reader)` returns the next molecule.

### Limitations

- CUBE grids must be axis-aligned with uniform (cubic-voxel) spacing;
  rotated/skewed/anisotropic grids raise `FormatError`. Atom coordinates and
  grid geometry are converted to Ångström on read, Bohr on write.

## [0.3.0] - 2026-07-04

### Changed (Breaking)

- **The default molecule type when reading is now `OEMol` (multi-conformer)
  instead of `OEGraphMol` (single-conformer)**, in both C++ and Python. This
  aligns with OpenEye Orion's default molecule type. Bare iteration now yields
  `OEMol`:

  ```python
  for mol in oeio.read("molecules.oeb"):   # mol is now oechem.OEMol
      ...
  ```
  ```cpp
  for (auto& mol : oeio::read("molecules.oeb")) { /* OEMol */ }
  ```

  `OEMol` is **not** a subclass of `OEGraphMol`, so `isinstance`/`dynamic_cast`
  checks that assumed `OEGraphMol` will behave differently. Multi-conformer
  records (e.g. from `.oeb`) are now assembled into a single `OEMol` rather
  than flattened into one single-conformer molecule per conformer.

  **Migration — to restore the previous single-conformer behavior**, request
  the type explicitly:

  ```python
  with oeio.read("ligands.sdf") as reader:
      for mol in reader.as_type(oechem.OEGraphMol):   # OEGraphMol
          ...
  ```
  ```cpp
  for (auto& mol : oeio::read("ligands.sdf").as<OEChem::OEGraphMol>()) { /* OEGraphMol */ }
  ```

- **The C++ `oeio::transform` callback signature widened from
  `void(OEChem::OEGraphMol&)` to `void(OEChem::OEMolBase&)`.** Existing
  `transform` callbacks typed as `OEGraphMol&` must be updated to `OEMolBase&`
  (`SetTitle`, `GetTitle`, `NumAtoms`, etc. are all available on `OEMolBase`):

  ```cpp
  oeio::transform(range, [](OEChem::OEMolBase& mol) { /* ... */ });
  ```

### Added

- **Typed iteration.** Choose the molecule type for iteration without changing
  the default:
  - C++: `oeio::read(path).as<T>()` returns a `TypedMolRange<T>` yielding `T&`
    (any type convertible to `OEChem::OEMolBase&`, e.g. `OEMol`, `OEGraphMol`,
    `OEQMol`).
  - Python: `reader.as_type(cls)` yields fresh `cls` instances.
- **Zero-copy by-reference reading** via `read_into(mol)` (C++
  `MolRange::read_into(OEChem::OEMolBase&)` and Python `Reader.read_into(mol)`),
  which populates a caller-owned molecule without allocating a new one per
  record. Useful for large files.
- **Python `filter`/`transform` now preserve the input molecule type**
  (they yield `type(mol)(mol)` rather than always producing `OEGraphMol`), so an
  `OEMol` stream stays `OEMol` — and multi-conformer records survive filtering
  and transformation.

### Fixed

- **Multi-conformer conformers are now preserved on the write path.** Writing an
  `OEMol` (e.g. `oeio::read("mc.oeb") | oeio::write(...)`) previously flattened
  it to a single conformer on disk because the write dispatched on the static
  `OEMolBase&` overload. The handler now dispatches on the dynamic type so
  multi-conformer molecules write all their conformers, while single-conformer
  molecules retain molecule-level title/data.
- **Reading into an `OEMol`/`OEQMol` now dispatches to the correct
  `OEReadMolecule` overload** (previously the single-conformer `OEMolBase&`
  overload was always selected, flattening multi-conformer records).
- `Reader.__iter__`, `Reader.as_type`, and `Reader.read_into` raise `ValueError`
  (rather than an internal `AttributeError`) if the reader is closed mid-iteration.

## [0.2.5]

- Prior release. See git history for details.
