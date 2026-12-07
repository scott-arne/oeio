# Design: Native mmCIF Reader/Writer on a Format-Neutral Structure Model

- **Date:** 2026-11-30
- **Status:** Approved in brainstorming (pending spec review)
- **Scope:** Replace OEChem's mmCIF reading and writing for `.cif`/`.mmcif`
  (and `.gz`) with an oeio implementation built on a new format-neutral
  `oeio::Structure` model, using gemmi's header-only CIF tokenizer.
- **Target version:** next minor release (0.7.0); the version bump itself is
  not part of this work.
- **Revised:** 2026-12-02, to match the implementation: the plan's
  corrections and the decisions taken while executing it are folded into the
  sections they change.

## Decisions

- **Lossless scope: structural record set plus an oeio mmCIF writer.** PDB ->
  oeio mmCIF -> PDB must preserve the atom records and the structural header
  records listed in section 3. Rejected: reader-only (OEChem's own mmCIF
  writer drops TITLE, COMPND, SOURCE, HELIX, SHEET and more, so no reader can
  make that round trip lossless); regenerating every REMARK, JRNL and REVDAT
  from real mmCIF categories (a re-implementation of wwPDB's maxit with a
  long tail of edge cases).
- **gemmi is used for its header-only CIF tokenizer only.** FetchContent pins
  gemmi `v0.7.5`; oeio includes `gemmi/cif.hpp` (with its bundled PEGTL) in
  `.cpp` files only. oeio writes its own mmCIF interpretation, PDB-record
  codec and mmCIF writer, following gemmi's behaviour without copying its
  code, so oeio's own sources stay MIT (gemmi is MPL-2.0, file-level
  copyleft). Distributing compiled gemmi headers carries MPL notice and
  source-availability duties, handled in section 8.5. Rejected: linking
  gemmi's compiled library and converting through `gemmi::Structure` (double
  conversion, no COMPND/SOURCE/SEQADV/FORMUL, larger wheels); a hand-written
  tokenizer (CIF lexing edge cases become oeio's to maintain).
- **A typed, format-neutral intermediate model (`oeio::Structure`).** Every
  format converts to and from `Structure`; one bridge converts between
  `Structure` and OEMol. Later formats (an oeio PDB reader/writer, PQR,
  mmJSON, BinaryCIF) add only an adapter. Rejected: building the OEMol
  directly from the CIF document with per-family codecs (smaller, but no
  reusable model); a fingerprint overlay that writes unedited categories back
  verbatim (more bookkeeping; can be added later on top of this design).
- **`.cif` and `.mmcif` are owned by oeio in both directions.** Reading
  classifies the document and hands small-molecule CIF to OEChem; writing
  always produces oeio mmCIF. Rejected: keeping OEChem's writer for `.cif`
  (PDB -> `.cif` -> PDB would stay lossy); opt-in only (every caller would
  have to change).
- **Private `_oeio_pdb_record` category for unmapped PDB records.** PDB
  records no adapter maps (REMARK 3, REMARK 200, JRNL, REVDAT, ...) are
  written verbatim into this category and restored on read, so PDB -> oeio
  mmCIF -> PDB is lossless for every record except the two OEChem's PDB
  writer regenerates (MASTER, END). The private rows hold only records no
  adapter decoded, so every row is restored on read. ANISOU records do not
  take part: OEChem's PDB reader drops them (section 11). Rejected: dropping
  unmapped records (loses data on the round trip oeio controls end to end).
- **Metadata is attached to the OEMol twice.** PDB data pairs
  (`OEAddPDBData`) for PDB writers and seqresolver-style consumers, and the
  non-coordinate categories as the OEChem MMCIF block (`OESetMMCIFData`), as
  OEChem's own mmCIF reader stores them. OEChem's PDB writer uses the pairs
  and its mmCIF consumers use the block, without duplication (verified with
  OEChem 2026.1). Rejected: pairs only (breaks `OECIFData` consumers); block
  only (OEChem regenerates a partial PDB header from it).
- **On write, PDB pairs are authoritative for modelled fields of mapped
  record families.** The MMCIF block is read first; when a molecule carries
  any PDB pairs, they then replace every mapped family's modelled fields, so
  caller edits (for example, seqresolver adding SEQRES) are honoured and
  deletions stay deleted, while unmodelled items and unmapped categories
  from the block survive (section 7.1). A molecule with only an MMCIF block
  uses the block for everything. The pairs replace the block's families only
  when they differ from the PDB view of the block, so an unedited mmCIF ->
  OEMol -> mmCIF keeps the block's rows as they were. Rejected: per-family
  fallback to the block (resurrects deleted data); ignoring the block's mapped
  categories entirely (loses unmodelled items on mmCIF -> OEMol -> mmCIF).
- **Topology reproduces OEChem's PDB-reader pipeline, then overlays file
  templates.** The pipeline in section 5.4 was verified to reproduce OEChem's
  PDB reader exactly (bonds, orders, charges, implicit H, rings, secondary
  structure) on 1CRN and 3HTB. File templates that charge every atom then
  override the residues they cover, and `_struct_conn` disulf and covale
  links add inter-residue bonds. Revised during implementation: charge-less
  templates (wwPDB entries copy them from the chemical component dictionary)
  are data only, and metalc links are not bonds, since either one made wwPDB
  reads diverge from OEChem's PDB reader. A model that records its exact
  chemistry (`_oeio_bond`, section 7.3) skips perception instead (section
  5.4). Rejected: a private "write PDB text, read with OEChem" pass (the
  workaround this work replaces; discards explicit bond orders).
- **Model numbers follow OEChem's PDB reader.** A single-model structure
  from a third-party mmCIF gets model number 0 (OEChem's mmCIF reader sets 1,
  which makes OEChem's PDB writer emit MODEL/ENDMDL the original PDB lacks).
  The oeio writer marks files whose model numbers are explicit so they
  survive the round trip (section 7.1).
- **The writer always emits chemical-component templates.** `_chem_comp`,
  `_chem_comp_atom` and `_chem_comp_bond` are written for every component
  that has a template. Revised during implementation: only non-polymer
  residues get collision-free variant `label_comp_id`s where instances of one
  component differ, each with a charged template built from the molecule
  (section 7.1); polymer and branched residues keep their names, so termini
  and edited residues are not renamed, and their exact chemistry travels in
  `_oeio_bond`. A charge-less template read from a file stays charge-less.
  `auth_comp_id` keeps the standard name.
- **"Lossless" means equal logical records in canonical order, not identical
  bytes.** Free-text records are compared after joining continuations and
  collapsing whitespace, because other writers wrap text differently from
  wwPDB; both sides are put in wwPDB canonical record order before
  comparison, because `Structure` stores records by meaning, not by source
  position. Section 9.2 gives the exact rule.
- **mmCIF -> mmCIF is value-preserving for metadata, not byte-preserving.**
  Unmapped categories keep their names, attribute order, row order and raw
  values; unmodelled items of the section 6.1 metadata carriers survive by
  row key; loop-versus-pair layout, quoting, whitespace and position in the
  file may change. Coordinate and template categories are regenerated from
  the molecule, which is their authority, so their unmodelled columns are
  not kept (section 6.1). Rejected: row-keyed preservation for atom-level
  categories (atoms are added, deleted and reordered by callers, so atom
  rows have no stable key).
- **`conf_test` is not supported by the oeio mmCIF reader.** Each model is
  its own record; a non-default `conf_test` warns once per reader. Grouping
  NMR models into conformers needs compatibility rules this work does not
  need. The `format = OEFormat::MMCIF` escape hatch keeps OEChem's behaviour.
- **Naming follows oeio's existing style.** New code uses lower_snake_case
  methods and free functions and PascalCase types, matching
  `MolSource::next` and `FormatHandler::make_reader`. The user approved this
  over the global PascalCase-method convention during brainstorming.
- **Delivery in four stages within one plan.** Stage order in section 10;
  each stage ends with its own tests passing. A fifth stage, for the final
  review's findings, and a sixth, for the backlog the final review left
  (section 10.1), were added during execution; stages 1-6 are that one
  plan. A seventh, an eighth and a ninth, for the backlogs left after
  merges (sections 10.2, 10.3 and 10.4), are follow-up plans of their own.
- **Static (Windows) builds bridge PDB pairs and the MMCIF block across the
  two OpenEye registries.** Superseded in release 0.7.2 by the OEB molecule
  hand-off (the decision "The static-build bridge is superseded by the OEB
  hand-off" below); kept as the record of what stages 4-7 built. Added during planning: on a static link, data
  set in C++ is invisible to Python's `oechem` and vice versa, so the reader
  would lose its PDB metadata on Windows. The SWIG layer moves PDB pairs and
  the MMCIF block across as strings on every read, write and mmCIF
  serialization, for every format (section 8.6). Rejected: documenting the
  limitation (Windows users would not get the fix this work exists for).
- **A non-wwPDB HEADER is typed in mmCIF while its PDB line stays
  verbatim.** Added in the backlog round (section 10.1). The reader decodes
  whatever the line holds (classification, an id token, a `dd-MMM-yy` or
  ISO date) into the typed fields, and the PDB writer emits the original
  line instead of a regenerated one while those fields are unedited; an id
  that is not a 4-character PDB id becomes `_entry.id` (section 10.1 gives
  the rules). Rejected: classification only (other
  mmCIF tools would still miss the id and date); leaving the header untyped
  (PDB round trips were already lossless, but mmCIF readers saw nothing).
- **A comma inside one mmCIF author name cannot reach PDB.** PDB AUTHOR uses
  the comma as the separator between authors, so a name such as
  `Smith, J., Jr.` read from mmCIF renders in one fixed form in the PDB view
  (the text after the first comma, with commas and spaces removed, before
  the upper-cased surname: `J.JR.SMITH`, which reads back as one author,
  `SMITH, J.JR.`) and is listed as a known limit. Names read from PDB are unaffected.
  Rejected: passing such names through (an mmCIF-origin name has no source
  PDB line to pass through).
- **Non-finite atom values are a write error.** The mmCIF writer raises
  `FormatError` naming the atom when a coordinate, occupancy or B-factor is
  NaN or infinite. Rejected: writing `nan`, which oeio's own reader rejects,
  so a write that succeeded produced an unreadable file.
- **A partially renumbered glycan gets fresh scheme rows.** Added in the
  second backlog round (section 10.2). When only some residues of a glycan
  subchain are renumbered, or residues are also added, removed or
  reordered, a renumbered residue whose new number no source row names (in
  `pdb_*` or `auth_*`) gets a new `_pdbx_branch_scheme` row whose `auth_*`
  are its new author values; the depositor's numbers for it are not kept. A
  residue renumbered to a number that another source row, not already taken
  by a residue, names with the residue's own chain and component takes that
  row, so two residues of one component that trade numbers each keep the
  other's depositor `auth_*` (a known limit, section 7.2). `pdb_*` stay
  correct either way. Rejected: pairing unnamed residues with leftover rows
  by component, which the scheme data cannot tell from a deleted residue
  replaced by a new one of the same component, so a new residue would
  inherit a deleted one's depositor numbers.
- **An unedited COMPND or SOURCE family keeps the block's values on pass
  2.** Added in the second backlog round (section 10.2). PDB text has no
  escape for `; TOKEN:` inside a value, so re-parsing an unedited family can
  split values the block holds whole. Rejected: escaping or rewriting the
  value in the PDB view (no PDB reader would undo it), and dropping the
  family from the PDB view (other tools lose the entity names).
- **A tokenless unsequenced entity's atom chains travel in the OEMol
  block.** Added in the third backlog round (section 10.3). Such an entity
  has no COMPND CHAIN list and no SEQRES, so only the block's
  `pdbx_strand_id` names its atomless strands, and the block omits the
  atoms, so nothing tells an unedited entity from one whose atoms moved
  between two listed chains. `_oeio_entity_atom_chains` records, in the
  OEMol's block only, the chains holding each such entity's atoms when the
  block was written, for every such entity, so a block without it is one
  0.7.2 or older wrote and keeps the earlier rule. Rejected: comparing
  against data the block already holds (no category records atom chains,
  and a residue keeps its label asym id when its author chain changes);
  writing the category only where the lists differ, the usual `_oeio_`
  convention (a 0.7.2 OEB of an entity listed A,C with atoms on A would
  then lose C on its next edit); a fingerprint in `_oeio_structure` (it
  tells that something moved, not which listed strands were atomless).
- **Pass 2 seeds SEQRES ownership from the block's atomless strands.**
  Added in the third backlog round (section 10.3). A tokenless polymer
  entity's strand ids are seeded, before SEQRES is parsed, with its atom
  chains plus the block's listed chains that hold no polymer atoms and still
  have a SEQRES block, so a sequence on an atomless strand finds its entity.
  Rejected: changing `assign_sequences`' new-entity branch (with several
  atomless entities it cannot tell which one a chain belongs to, and it
  does not reach the cases where the whole SEQRES group passes through).
- **The static-build bridge is superseded by the OEB hand-off.** Added in
  the third backlog round. Release 0.7.2 replaced the PDB-pair and MMCIF
  block bridge of the decision "Static (Windows) builds bridge PDB pairs and
  the MMCIF block across the two OpenEye registries" with the molecule
  hand-off of `docs/hyperpowers/specs/2026-12-03-static-link-molecule-handoff-design.md`:
  on a static link every molecule crosses between C++ and Python as OEB
  bytes, which carry the PDB pairs and the MMCIF block byte-exact. Section
  8.6 now points there. Rejected: keeping the bridge description as history
  (it describes functions that no longer exist).
- **An unedited molecule renders SEQRES under author names.** Added in the
  fourth backlog round (section 10.4). `from_oemol` decides whether pass 2
  runs by comparing the molecule's PDB pairs with the records the block
  renders, before residues carry `label_comp_id`; a sequence that uses label
  component variants (Schrodinger's `ALA1`) then rendered no SEQRES and
  forced pass 2 on every unedited molecule. Rendering maps a variant to its
  residues' author name through the entity's sequence and the residues'
  label sequence numbers when `label_comp_id` is not set yet. Rejected:
  setting `label_comp_id` before the pass-2 decision (assign_components
  depends on the block read and pass 2's outcome); ignoring SEQRES in the
  decision (an edited SEQRES would then be lost).
- **Pass 2 splits a shared SEQRES chain only when it is unedited.** Added
  in the fourth backlog round (section 10.4). A chain listed by several
  entities is accepted when its SEQRES equals the owners' block sequences
  concatenated in render order, and each owner keeps its block sequence;
  otherwise the block passes through as text. Rejected: splitting by the
  block's sequence lengths (an edit that moves residues between entities
  would be misassigned without a sign); matching block sequences from both
  ends with one entity taking the rest (ambiguous edits are misattributed,
  and it is more code).
- **The label-id gate checks polymer residues only.** Added in the fourth
  backlog round (section 10.4). The moved-entity rule and the SEQRES seed
  need the entity membership of polymer residues only; an unlabelled ligand
  or water never reaches the chains they read, so it no longer turns them
  off. Rejected: keeping the gate on every residue (a docked ligand without
  an entity id switched both fixes off).
- **SEQRES author names come from the block's scheme, by position.** Added
  in the fifth backlog round (section 10.5); superseded in the same round by
  the next decision, before release. Before residues carry
  `label_comp_id`, `author_names` takes a residue's author name from the
  `_pdbx_poly_seq_scheme` row the block holds for its label position
  (`pdb_mon_id`, written by `to_oemol` together with the SEQRES pairs)
  when that row's `mon_id` is the residue's sequence entry, not from the
  residue's current name, for ids of any length; it falls back
  to the residue inference of section 10.4 where the block has no such
  row. A residue renamed in the OEMol then no longer changes the rendered
  SEQRES, while an edited SEQRES pair still differs from it. Rejected: a new
  private category recording each variant's author name (it duplicates the
  scheme, and only molecules written after the change would carry it);
  recording the SEQRES as written and comparing the pairs with it (it
  duplicates SEQRES state and needs restore logic of its own); learning
  each variant's name from the pairs (a SEQRES edit at a variant that
  occurs once would read as unedited and be lost); a name per id instead
  of per position (the writer maps first match in residue order, so one
  label id with several author names would render differently).
- **The OEChem block records the SEQRES names its pairs used.** Added in
  the fifth backlog round (section 10.5), replacing the previous decision
  after the final review. `to_oemol` writes `_oeio_seqres_names`, one row per
  sequence id giving the name the molecule's SEQRES pairs used for it,
  computed by the same `author_names` call that rendered those pairs;
  `from_oemol` renders SEQRES for residues without `label_comp_id` with
  exactly those names, so an unedited molecule reproduces its pairs by
  construction, a residue renamed in the OEMol changes nothing, and an
  edited SEQRES pair still differs. A block without the category (written
  by 0.7.3 or earlier) keeps the section 10.4 inference. Rejected: the
  block's `_pdbx_poly_seq_scheme` (the previous decision: its `pdb_mon_id`
  is the residue's name, not the name the pairs used; after one OEMol hop
  `label_comp_id` is written as the author name, so a three-character
  variant's pairs say HIS where the scheme says HIE, and a source scheme
  may hold label names such as `ALA1`; both lost sequences 0.7.3 kept);
  recording the SEQRES records themselves (duplicates SEQRES state and
  needs restore logic of its own); learning names from the pairs (an edit
  at a variant that occurs once would read as unedited).
- **Pass 2 keeps a single-entity chain's block sequence when it is
  unedited.** Added in the sixth backlog round (section 10.6). A SEQRES
  chain listed by one entity takes the entity's block sequence when the
  SEQRES equals it under the current names, as Decision 26 does for shared
  chains; otherwise the SEQRES names, as before. Rejected: keeping the
  SEQRES names (an unrelated pair edit then renames label variants to
  author names).
- **An edited SEQRES the recorded names cannot reproduce is read as 0.7.3
  read it.** Added in the sixth backlog round (section 10.6). When pass 2's
  SEQRES group fails its reproduce check under the recorded names but
  passes without them and without the block's sequences (hints), the
  molecule's recorded names are dropped and the group is accepted, its
  entities holding the SEQRES names. Corrected during execution: the first
  version kept the hints, and the section 10.4 inference then took a
  renamed residue's new name, so a residue and its SEQRES pair renamed
  alike split the shared chain and the edit was masked again (Decision
  29's deliberate change). Rejected:
  reconciling the edit position by position so unchanged positions keep
  their label ids (the per-id name map cannot hold a literal next to a
  mapped id at another position, so it needs a model change); keeping the
  pass-through (an edit that 0.7.3 read becomes text).
- **An unedited polymer residue gets its sequence entry back as its label
  id.** Added in the sixth backlog round (section 10.6), refining Decision
  10's "polymer and branched residues keep their names". `assign_components`
  gives a polymer residue whose entity sequence entry at its label position
  differs from its name that entry as `label_comp_id` when the recorded
  SEQRES names map the entry to the residue's current name (it was not
  renamed); an edited residue, and every residue of a molecule without
  recorded names, keeps its name. Written files then agree with
  `_entity_poly_seq` (`ALA1`, `HIS`) and the next OEMol renders SEQRES
  through them. Rejected: inferring a long variant's SEQRES name from the
  residue at its label position when building an OEMol (fixes `ALA1` only,
  and written files stay inconsistent); storing a label id and a SEQRES
  name per sequence position (removes the ambiguity, but changes the model,
  every reader and writer, and equality).
- **Performance work keeps every output byte.** Added in the performance
  round (section 10.7). Each change there reproduces, byte for byte, the
  written mmCIF, the header MMCIF block and PDB pairs `to_oemol` attaches,
  and the atom and bond lists of a fixed corpus captured before the first
  change. OEChem's perception steps, which take about 80% of `to_oemol`, stay
  as section 5.4 orders them. Rejected: skipping or reordering perception
  steps (faster, but the topology would no longer equal OEChem's PDB reader),
  and caching the parsed header between `to_oemol` and `from_oemol` (saves
  about 200 ms on a 99k-atom structure, at the cost of keying a cache on block
  text that the caller can edit).
- **`find_table` matches tags in place.** Added in the performance round.
  It compares each tag's category prefix case-insensitively without copying,
  with the `std::tolower` call `lower()` uses, and lowercases only the tags it
  keeps. Rejected: a category index built once per block (faster in theory,
  but it would be passed to all 68 `find_table` call sites, for a cost the
  in-place match already removes).

## 1. Summary

seqresolver cannot read a Schrodinger-written mmCIF: OEChem 2026.1 returns
zero atoms because `_atom_site` lacks occupancy and B columns, and skips
peptide bonds because `label_comp_id` holds Schrodinger variants such as
`ALA1`. More generally, OEChem's mmCIF reader attaches no PDB data pairs, and
its mmCIF writer drops much of the header, so PDB -> mmCIF -> PDB loses data.

This design adds:

1. `oeio::Structure`, a format-neutral macromolecular model (section 4).
2. An mmCIF adapter: CIF document -> `Structure` and `Structure` -> mmCIF
   text (sections 5 and 7).
3. A PDB-record codec: `Structure` metadata <-> PDB header records
   (section 6).
4. An OEMol bridge: `Structure` <-> OEMol, including PDB data pairs and the
   OEChem MMCIF block (sections 5 and 7).
5. An `MmcifHandler` owning `.cif`/`.mmcif` (section 8).

## 2. Background (verified with OEChem 2026.1)

- OEChem's PDB reader attaches header records as ordered tag/value pairs
  (`OEGetPDBDataPairs`; tag = 6-character record name, value = the rest of
  the line). Per-atom data lives in `OEResidue`, which also has mmCIF-oriented
  fields: `SubChainID`, `EntityID`, `SequenceID`, `ExtChainID`.
- `OEResidue::FragmentNumber` from OEChem's PDB reader is the TER-separated
  segment index (3HTB: protein = 1, all following HETATMs = 2). Writing 3HTB
  to PDB from OEChem's mmCIF read (fragments per `label_asym_id`) produces
  five TER records, more than OEChem's PDB -> PDB output. Assumption:
  OEChem's PDB writer derives TER placement from fragment-number changes,
  validate via the lossless round-trip test on 3HTB and 1L2Y.
- OEChem's PDB reader topology, with the default PDB input flavor
  (0x7f16, which does not read file charges), equals this sequence applied
  to the bare atoms: `OEDetermineConnectivity`, `OEFindRingAtomsAndBonds`,
  `OEPerceiveBondOrders`, `OEAssignImplicitHydrogens`,
  `OEAssignFormalCharges`, `OEAssignAromaticFlags`,
  `OEPerceiveSecondaryStructure`. Other orders differ. CONECT bonds do not
  change the result for 1CRN or 3HTB.
- OEChem's mmCIF reader attaches no PDB pairs. It stores non-coordinate
  categories as one CIF block (`OESetMMCIFData`; `OECIFData`/`OECIFCategory`
  in `oechem/cifdata.h`) and sets model number 1.
- OEChem's PDB writer writes stored PDB pairs verbatim when present. With
  only an MMCIF block it regenerates a partial header and loses COMPND,
  SOURCE, AUTHOR, FORMUL, HETNAM, SITE, ORIGX/SCALE and most REMARKs. With
  both present, the PDB writer uses the pairs and the mmCIF writer uses the
  block.
- OEChem's mmCIF writer, given a PDB-read molecule, emits only atom_site,
  atom_type, cell, chem_comp(+atom/bond), entity, entity_poly(+seq), entry,
  pdbx_entity_nonpoly, pdbx_struct_assembly(+gen, oper_list), struct_asym and
  symmetry.
- OEChem opens `.cif` as small-molecule CIF (`OEFormat::CIF` = 24), detects
  mmCIF content on read, and writes `.cif` as small-molecule CIF.
  `OEFormat::MMCIF` = 26. mmCIF read flavors: `OEIFlavor::MMCIF::{FormalCrg,
  ImplicitH, BondOrder, Rings, Connect, SecStruct, ALTLOC}`, default all but
  `ALTLOC`.
- gemmi's `cif::read_memory(data, size, name, check_level)` throws
  `pegtl::parse_error` for syntax errors, including a loop whose value count
  is not a multiple of its tag count; `check_level` 1 adds document-wide
  missing-value and duplicate checks.
- The motivating Schrodinger file has no `group_PDB`, occupancy, B or model
  columns; `auth_comp_id` holds standard names while `label_comp_id` holds
  variants; six `label_asym_id` segments (entities 1-6) share
  `auth_asym_id` R; it carries `_chem_comp_bond` with orders for every
  component, `_entity_poly_seq`, and one `_struct_conn` disulfide.

## 3. Record set

Every PDB record falls in exactly one class:

- **Mapped** (adapters translate these to and from `Structure`):
  ATOM, HETATM, MODEL, ENDMDL, TER, CONECT (through bonds), HEADER, TITLE,
  COMPND, SOURCE, KEYWDS, EXPDTA, AUTHOR, DBREF, DBREF1, DBREF2, SEQADV,
  SEQRES, MODRES, HET, HETNAM, HETSYN, FORMUL, HELIX, SHEET, SSBOND, LINK,
  CISPEP, SITE, CRYST1, ORIGX1-3, SCALE1-3, MTRIX1-3, REMARK 2, REMARK 350,
  REMARK 465, REMARK 470.
- **Regenerated by OEChem's PDB writer** (neither mapped nor passed through,
  excluded from comparison): MASTER, END.
- **Passthrough:** every other record, standard or not (other REMARKs, JRNL,
  REVDAT, SPRSDE, OBSLTE, SPLIT, CAVEAT, NUMMDL, MDLTYP, non-standard tags),
  via `Structure::extra_pdb_records` and `_oeio_pdb_record`. A mapped record
  the codec cannot re-render exactly passes through the same way (section 6).
- **Not kept:** ANISOU. OEChem's PDB reader drops it, so neither OEChem's
  PDB -> PDB nor the oeio round trip has it (section 11).

Every unmapped mmCIF category passes through via
`Structure::extra_categories`.

## 4. The `Structure` model

Public C++ header `include/oeio/structure/structure.h`; plain structs with no
OpenEye or gemmi types; not wrapped for Python in this change.

- **Hierarchy:** `Structure -> Model -> Chain -> Residue -> Atom`. Atoms keep
  file order within a model; that order becomes OEMol atom order.
  - `Model`: model number (>= 1 as in mmCIF).
  - `Residue`: auth chain id (multi-character), auth seq number, insertion
    code, auth name; `label_asym_id`, `label_seq_id` (optional),
    `label_comp_id`, entity id; HETATM flag; `segment` (1-based TER-segment
    index, the counterpart of `OEResidue::FragmentNumber`).
  - `Atom`: name, element, alt loc, xyz, occupancy, B, formal charge (optional,
    "unknown" distinct from 0), serial.
- **Bonds:** list of (atom ref, atom ref, order, aromatic, source) where source
  is one of component template, `struct_conn`, CONECT, perceived.
- **Components:** id, name, type, formula, synonyms; optional template
  (atoms with element and charge, bonds with order and aromatic flag).
- **Entities:** id, type, polymer type, description, full sequence (with
  microheterogeneity), subchain ids, DBREF entries, SEQADV entries, molecule
  descriptors (COMPND: name, fragment, synonym, EC, engineered, mutation,
  other details) and source descriptors (SOURCE: organism, taxonomy id,
  expression system and the other SOURCE tokens).
- **Metadata:** id code, deposition date, classification, title, keywords,
  experimental methods, authors, resolution; `model_numbers_explicit` flag
  (section 7.1).
- **Crystal:** unit cell, space group (H-M symbol), Z, ORIGX matrix and
  vector, SCALE matrix and vector, NCS operators (MTRIX, with the
  "given" flag).
- **Annotations:** helices (class, length, comment), sheets and strands with
  registration, connections (SSBOND/LINK: partner atoms, symmetry operators,
  distance, type), CISPEP, MODRES, sites (with residues and description),
  assemblies (REMARK 350: details, operators, chains), missing residues
  (REMARK 465), missing atoms (REMARK 470).
- **Passthrough:** `extra_categories` (ordered mmCIF categories: name,
  attribute names, rows of raw values), `extra_items` (unmodelled items of
  owned categories, keyed by category and row key; section 6.1),
  `extra_rows` (owned-category rows the model cannot represent, kept whole),
  and `extra_pdb_records` (tag/value pairs in source order) with
  `extra_pdb_positions` (each record's place among the records of its rank).
  Raw values keep a CIF null apart from every string: a null is a bare `?` or
  `.`, and the literal strings "?" and "." are held quoted (the public "Raw
  values" contract in `structure.h`).
- **Provenance:** values the PDB records held that mmCIF items cannot show
  (HET text and atom counts, FORMUL numbers, COMPND/SOURCE token lists),
  and flags for what the reader would otherwise derive (`headerless`,
  `molecule_title`, `labels_derived`, `pdb_text_upper` and the others of
  section 7.3).
- **Equality (tests):** `structures_equal(a, b)` compares every field, with
  coordinates equal within 0.0005 A and occupancy/B within 0.005 (the
  written precision), `extra_categories` by name, attribute order, row
  order and raw values, and `extra_items` by key and raw value.

Anisotropic displacement (ANISOU, `_atom_site_anisotrop`) is out of scope:
OEChem's PDB reader does not keep it.

## 5. Reading: mmCIF -> Structure -> OEMol

### 5.1 Opening and classification

- Read the file's bytes through `OEPlatform::oeifstream` into memory. Data
  that starts with the gzip magic number is decompressed with zlib, which
  checks every member's CRC-32 and length; a truncated or corrupt gzip file,
  or a `.gz` name without the magic number, is a `FormatError` at open.
  (OEPlatform's gzip stream reads a truncated file as a shorter, valid one.)
  Parse with `gemmi::cif::read_memory(..., check_level = 0)`.
- A syntax error (tokenizer error or loop value-count mismatch) makes the
  document unparseable: `FormatError` at open, carrying gemmi's file name and
  line number.
- The document is mmCIF when **any** block contains `_atom_site.` items;
  otherwise reopen the file with OEChem (`OEFormat::CIF`) and delegate every
  call to it. In an mmCIF document, blocks without `_atom_site.` items yield
  no records and produce one warning naming the skipped blocks.
- Records: one molecule per coordinate-bearing block per model, in file
  order.

### 5.2 Per-block validation

Before converting a block, check: no duplicate item names (compared ignoring
case, as CIF names are); `_atom_site` has
coordinates (`Cartn_x/y/z`) and an atom name (`auth_atom_id` or
`label_atom_id`); every numeric field parses. A failure is a record error for
that block (section 5.6).

### 5.3 `mmcif_read` (CIF block -> `Structure`)

- **Identity:** residue name, number, chain and atom name from `auth_*`,
  falling back to `label_*` only when the author column is absent or null:
  an empty author value (`''`, a blank PDB chain id) is a value of its own.
  Label ids, `label_comp_id` and entity id kept; a null `label_seq_id` stays
  unset. A non-numeric `_atom_site.id` gives the atom its row number as
  serial.
- **Defaults for missing columns:** occupancy 1.0, B 0.0, model 1; HETATM from
  component/entity type when `group_PDB` is absent (water and non-polymer
  entities, and non-standard polymer components, are HETATM; a repeated
  entity or component id is judged by its first row, the one the model
  keeps); element from the atom name when `type_symbol` is absent (a leading
  digit is a hydrogen numbering prefix, and a two-letter element is taken
  only for HETATM names); charge unknown for `?` or `.` or a missing column.
  A null coordinate is a block error.
- **Segments:** walking residues in file order, `segment` starts at 1 and
  increments after the last residue of each polymer `label_asym_id` (that
  is, where wwPDB writes TER), so hetero groups after the last polymer chain
  share one segment, as in OEChem's PDB reader. Which subchains are polymer:
  - When some entity of the block has a type, a residue of a typed entity is
    polymer when that type is `polymer` (a branched entity is not); a
    residue whose entity is missing or untyped takes its `label_asym_id`'s,
    polymer when another residue of that subchain has a polymer entity.
    Being ATOM does not make such a residue polymer.
  - When no entity has a type (no `_entity`; user decision F1), a
    `label_asym_id` is one polymer segment if any of its residues is ATOM, so
    a trailing HETATM cap stays in its chain.

  `_oeio_segment` (section 7.3) then overrides the derived segments of the
  models it lists, for TER layouts the rule cannot give (a Phenix TER after a
  chain's trailing HETATM residues).
- **Alt locs:** every alternate is read into the `Structure`; `to_oemol`
  filters them (section 5.5).
- **Metadata:** each mapped family read from its carrier in section 6.1;
  unmodelled items of owned categories go to `extra_items`, and owned rows
  the model cannot represent (a repeated key, a second source row of an
  entity) go whole to `extra_rows`. Every `_oeio_pdb_record` row fills
  `extra_pdb_records` (the writer emits only records no adapter decoded, so
  none repeats what the categories give). The other private categories and
  `_oeio_structure` flags of section 7.3 set the values they carry; without
  them the reader derives those values the wwPDB way. `_oeio_bond` fills
  `Model::bonds`, skipping rows that name a model or atom the block lacks or
  an `_atom_site.id` repeated within the model. Every other category no
  adapter consumed goes to `extra_categories`.

### 5.4 `to_oemol` (`Structure` -> OEMol): topology

Steps run in this order; a step marked with a flag runs only when that
`OEIFlavor::MMCIF` flag is set (default: all but ALTLOC).

1. Create atoms (element, coordinates, residue data, section 5.5) in
   `Structure` atom order.
2. Add explicit bonds: `_struct_conn` disulf and covale connections, and,
   for each residue whose component has a charged file template (every
   template atom has a charge), the template's bonds between that residue's
   atoms (matched by atom name), with the template's orders. metalc links
   and hydrogen bonds are not bonds: OEChem's PDB reader leaves metals
   unbonded despite LINK records, and bonding the nine Ca links of 2BUK
   neutralized the metal and the coordinating carboxylates. Metal links stay
   in `Structure::connections` and are written as LINK and `_struct_conn`.
3. **Connect:** `OEDetermineConnectivity` (adds distance-based bonds; keeps
   existing ones).
4. **Rings:** `OEFindRingAtomsAndBonds`.
5. **BondOrder:** `OEPerceiveBondOrders`.
6. **ImplicitH:** `OEAssignImplicitHydrogens`.
7. **FormalCrg:** `OEAssignFormalCharges`.
8. **Template overlay** (always, when any residue has a charged file
   template): for each such residue, delete bonds between its atoms that the
   template lacks, set every intra-residue bond's order to the template's,
   and set each atom's formal charge from `pdbx_formal_charge` when the atom
   has one (else from `_chem_comp_atom.charge`). Then re-run
   `OEFindRingAtomsAndBonds` (if Rings) and `OEAssignImplicitHydrogens` (if
   ImplicitH) on the whole molecule.
9. **BondOrder:** `OEAssignAromaticFlags`.
10. **SecStruct:** `OEPerceiveSecondaryStructure`.

Without charged file templates, steps 1-7 and 9-10 are exactly the verified
OEChem PDB-reader sequence (section 2). File charges are applied only to
residues with a charged template, matching OEChem's PDB reader, which
ignores file charges by default. wwPDB entries copy their templates from the
chemical component dictionary without charges, in one fixed protonation
state; such templates are data only, so wwPDB reads match OEChem's PDB
reader (section 9.4). The synthetic Schrodinger fixture confirms that steps
3-7 leave nothing step 8 cannot repair: every template bond order and charge
is present after reading.

**Exact chemistry.** A model with non-empty `Model::bonds` (read from
`_oeio_bond`, or made by `from_oemol`) records its chemistry exactly, so
those bonds are its complete bond list, with their orders and aromatic
flags, and each atom's formal charge is `Atom::charge` (unset means 0).
Connect, BondOrder perception, FormalCrg, the `_struct_conn` bonds and file
templates are all skipped. Rings, ImplicitH, `OEAssignAromaticFlags` (when
BondOrder is set) and SecStruct still run as flagged; without BondOrder, an
atom of an aromatic bond is marked aromatic. Files without `_oeio_bond`
(wwPDB, Schrodinger and other writers) take the pipeline above.

### 5.5 `to_oemol`: residue data, title, metadata

- **Residue fields:** name (names shorter than 3 characters right-justified
  to 3, as OEChem's PDB reader pads `" CA"`), ExtChainID, residue number,
  insertion code, serial, occupancy, B, HETATM flag, alt loc, SubChainID
  (`label_asym_id`), EntityID, SequenceID (`label_seq_id`, or 0 when unset),
  FragmentNumber (`segment`). Atom names padded the PDB way (`' N  '`).
  `OEResidue::SetChainID` is not called: it would truncate a multi-character
  `auth_asym_id` held in ExtChainID. SequenceID, SubChainID and EntityID
  follow the model and so differ from OEChem's PDB reader, which lacks them.
- **Derived label ids (controller decision C1):** when the label ids of the
  model were derived by `from_oemol` from a molecule that had none (a PDB
  read) and still equal that derivation (`Metadata::labels_derived`, a
  fingerprint of the residues and the label ids derived for them, section
  7.1), SubChainID, EntityID and SequenceID are left as OEChem's PDB reader
  leaves them. OEChem's PDB writer orders a chain's residues by fragment,
  EntityID and residue number, so PDB -> mmCIF -> PDB keeps OEChem's residue
  order. `to_oemol` confirms on the finished molecule that `from_oemol` would
  derive the same ids again; any label or residue edit sets them on the
  residues.
- **Alt locs:** without `OEIFlavor::MMCIF::ALTLOC`, only atoms whose
  alternate location is blank, `A` or `1` are kept, as OEChem's PDB reader
  does (observed with a synthetic test; file order and occupancy play no
  part, and an atom present only as `B` or `C` is dropped). With ALTLOC,
  every alternate is kept in file order. A model left with no atoms is
  skipped by the reader and counted in its skipped-block warning.
- **Model number:** when `model_numbers_explicit` is set, the file's
  numbers; otherwise 0 for a block with one model and the file's numbers for
  a block with several.
- **Title:** `Metadata::molecule_title` when set (from
  `_oeio_structure.molecule_title`). Otherwise OEChem's PDB-reader rule
  applied to the generated header: the first COMPND MOLECULE value as
  `to_pdb_records` writes it, else the title (none for a PDB TITLE without
  COMPND MOLECULE), else `_entry.id`. Past those, a record with PDB pairs
  gets no title, as OEChem's PDB reader titles such a record from COMPND
  alone, and any other record gets the block name.
- **Metadata:** PDB pairs from `to_pdb_records(Structure)` (section 6),
  computed without the alternates the flavor drops so HET atom counts agree
  with the molecule. When several `label_asym` segments share an author
  chain, SEQRES for that chain joins their entity sequences in order of first
  appearance. The OEChem MMCIF block is set from all non-coordinate
  categories (mapped and passthrough) via `OESetMMCIFData`. Title, pairs and
  block go to model index 0 only: OEChem's PDB and mmCIF readers give the
  header to the first record of a multi-model entry. A headerless model
  (`Metadata::headerless`) gets no title, pairs or block, so records 2..N of
  a multi-model PDB stay without a header through mmCIF; the flag outranks
  later edits of the `Structure`'s header fields.

### 5.6 Errors

- Syntax error: `FormatError` at open (section 5.1); no records.
- A block failing section 5.2 or conversion: `try_next` returns a record
  error naming the block and resynchronizes at the next block;
  `can_resynchronize()` returns true. `next()` returns false at that block,
  as other oeio readers do on failure.

## 6. PDB-record codec (`pdb_records`)

- `std::vector<std::pair<std::string, std::string>> to_pdb_records(const
  Structure&)`: header records in canonical order (below), tag =
  6-character record name, value = columns 7-80 with the spacing OEChem's PDB
  reader produces for that record.
- `void from_pdb_records(const std::vector<...>&, Structure&)`: parse mapped
  families into `Structure` metadata; append every other record (section 3)
  to `extra_pdb_records` in source order.
- **Canonical order** (wwPDB format guide v3.3): HEADER, OBSLTE, TITLE,
  SPLIT, CAVEAT, COMPND, SOURCE, KEYWDS, EXPDTA, NUMMDL, MDLTYP, AUTHOR,
  REVDAT, SPRSDE, JRNL, REMARK (ascending remark number), DBREF, DBREF1,
  DBREF2, SEQADV, SEQRES, MODRES, HET, HETNAM, HETSYN, FORMUL, HELIX, SHEET,
  SSBOND, LINK, CISPEP, SITE, CRYST1, ORIGX1-3, SCALE1-3, MTRIX1-3, then
  non-standard tags. Records of one rank (one REMARK number, one tag) keep
  their relative order. MTRIX1-3 share one rank, so a multi-operator file
  keeps wwPDB's per-serial interleaving, and DBREF, DBREF1 and DBREF2 share
  one, so DBREF1/DBREF2 pairs stay adjacent. `to_pdb_records` merges mapped
  and passthrough records into this order; a passthrough record goes back to
  its source position among the records of its rank
  (`Structure::extra_pdb_positions`), else after them.
- Formatting follows the wwPDB format guide v3.3: fixed columns,
  continuation numbering, free-text wrapping at wwPDB widths.
- **Re-render rule:** a mapped record is decoded only when the writer
  reproduces its source line; otherwise its group (the record family, or one
  REMARK number) passes through verbatim and no decoded twin is written. Files
  from non-wwPDB writers (Maestro, MOE, Phenix, docking output) that wrap,
  pad or date their records differently therefore pass those families
  through whole: lossless, but untyped in mmCIF.
- **HET family:** HET, HETNAM, HETSYN and FORMUL are partly derived from the
  atoms of models[0] (which residues get a HET line, atom counts, FORMUL
  counts), and atom-derived values win; a record the writer would not
  regenerate passes through. HET groups are listed in order of first
  appearance; FORMUL numbers follow wwPDB (each polymer chain one component,
  then HETATM residues in first-appearance order, water last), and a number a
  file gave otherwise is kept (`_oeio_formul`).
- **REMARK 350 (user decision F2):** the `APPLY THE FOLLOWING TO CHAINS:` /
  `AND CHAINS:` list wraps at fixed 29-character steps of the comma-joined
  list, which reproduces the real wwPDB entries 1AON, 1PMA and 1JJ2 (lines of
  10, 9, 10, ... single-letter chains); a list wrapped otherwise passes
  through under the re-render rule. Assemblies whose BIOMT serials restart
  per biomolecule keep the file's serial (`_oeio_oper_serial`).
- For any record list `r` in canonical order, `to_pdb_records` after
  `from_pdb_records(r)` equals `r` under the section 9.2 rule.

### 6.1 Family-to-category mapping

Each mapped family has one mmCIF carrier, read by `mmcif_read` and written by
`mmcif_write`. "Owned" categories are consumed by an adapter and therefore
never appear in `extra_categories`; "patched" categories stay in
`extra_categories` and the writer sets only the listed items.

| PDB family | mmCIF carrier (row key) | Class |
|------------|-------------------------|-------|
| HEADER classification | `_struct_keywords.pdbx_keywords` (entry_id) | owned |
| HEADER deposition date | `_pdbx_database_status.recvd_initial_deposition_date` (entry_id) | patched |
| HEADER id code | `_entry.id`, used only when it is a 4-character PDB id; a non-wwPDB HEADER's id token is `Metadata::entry_id` (section 10.1) | owned |
| TITLE | `_struct.title` (entry_id) | owned |
| KEYWDS | `_struct_keywords.text` (entry_id) | owned |
| EXPDTA | `_exptl.method` (entry_id, method) | owned |
| AUTHOR | `_audit_author.name` (pdbx_ordinal) | owned |
| COMPND | `_entity` (id), `_entity_name_com` (entity_id), `_entity_poly.pdbx_strand_id` (entity_id) | owned |
| SOURCE | `_entity_src_gen`, `_entity_src_nat`, `_pdbx_entity_src_syn` (entity_id, pdbx_src_id) | owned |
| DBREF, DBREF1/2 | `_struct_ref` (id), `_struct_ref_seq` (align_id) | owned |
| SEQADV | `_struct_ref_seq_dif` (pdbx_ordinal) | owned |
| SEQRES | `_entity_poly_seq` (entity_id, num, mon_id), `_pdbx_poly_seq_scheme` (asym_id, seq_id, mon_id) | owned |
| MODRES | `_pdbx_struct_mod_residue` (id) | owned |
| HET, HETNAM, HETSYN, FORMUL | atoms plus `_chem_comp` (id: name, pdbx_synonyms, formula) | owned |
| HELIX | `_struct_conf` (id), `_struct_conf_type` (id) | owned |
| SHEET | `_struct_sheet` (id), `_struct_sheet_order`, `_struct_sheet_range`, `_pdbx_struct_sheet_hbond` (sheet_id, range ids) | owned |
| SSBOND, LINK | `_struct_conn` (id), `_struct_conn_type` (id) | owned |
| CISPEP | `_struct_mon_prot_cis` (pdbx_id) | owned |
| SITE | `_struct_site` (id), `_struct_site_gen` (id) | owned |
| CRYST1 | `_cell` (entry_id), `_symmetry.space_group_name_H-M` (entry_id) | owned |
| ORIGX1-3 | `_database_PDB_matrix` (entry_id) | owned |
| SCALE1-3 | `_atom_sites.fract_transf_*` (entry_id) | owned |
| MTRIX1-3 | `_struct_ncs_oper` (id) | owned |
| REMARK 2 | `_refine.ls_d_res_high` (first row), else `_reflns.d_resolution_high`, else `_em_3d_reconstruction.resolution` | patched |
| REMARK 350 | `_pdbx_struct_assembly` (id), `_pdbx_struct_assembly_gen`, `_pdbx_struct_assembly_prop`, `_pdbx_struct_oper_list` (id) | owned |
| REMARK 465 | `_pdbx_unobs_or_zero_occ_residues` (id) with `polymer_flag` Y | owned |
| REMARK 470 | `_pdbx_unobs_or_zero_occ_atoms` (id) | owned |

Rules:

- **Unmodelled items of owned categories survive.** For each owned category
  `Structure::extra_items[category][row key][item]` keeps every item the
  adapter does not model (for example `_entity.formula_weight`); the writer
  emits them for rows whose key still exists and drops them for deleted
  rows. A row key is `compose_key` of the row's key literals: the values
  joined with `|`, each `\`, `|` and `#` escaped with `\`. Categories whose
  ids are positional (`_struct_conn`, `_struct_conf`, `_audit_author`,
  `_struct_ref_seq`, `_struct_ref_seq_dif`, `_pdbx_struct_mod_residue`,
  `_pdbx_unobs_or_zero_occ_*`, `_struct_site_gen`, `_struct_mon_prot_cis`)
  are keyed by the element's content identity instead, with `#n` appended to
  the n-th repeat; the writer regenerates their ids by position and files a
  differing source id as an extra item. An extra item wins over the value
  the writer derives from the model, except a filed null over a non-empty
  derived value.
- **Owned rows the model cannot represent** (a repeated key, a second source
  row of an entity, colliding regenerated keys) are kept whole in
  `Structure::extra_rows` and appended to their category on write.
  An entity's `_entity_name_com` rows past the first stay there too, but
  the PDB view's COMPND SYNONYM lists them after the modelled first name,
  joined with ", " as wwPDB does; decoding a SYNONYM that ends with them
  keeps them as rows (taking the view's letter case), and one that does not
  replaces them.
- **Known limits (user decision):** editing an identity field of an
  owned-category row drops that row's extra items, and deleting the first of
  two identical elements hands its extra items to the second. Both need
  per-row provenance in the model and neither affects PDB -> mmCIF -> PDB.
  Ids that matched their position are renumbered after a deletion.
  Also known (deferred): regenerated keys that collide are not handled for
  `_struct_conn_type` ids that differ only in case, operator ids such as `1`
  and `01` (`_pdbx_struct_oper_list`, `_struct_ncs_oper`), and sheet range
  ids: the writer emits both rows under one key, so one row's extra items
  can overwrite the other's.
- **Patched categories:** the writer sets the listed item in the first row of
  the passthrough category, creating a minimal category (key items plus the
  mapped item) when none exists. For REMARK 2 the writer patches `_refine`
  when present, else `_reflns`, else creates `_refine`. When the model has
  no value for a patched family (for example, HEADER or REMARK 2 was deleted
  from the PDB pairs), the writer sets the mapped item to `?` in every
  carrier that holds it (all three REMARK 2 carriers), keeping the other
  items and rows, and creates nothing; `?` reads back as absent.
- **Coordinate and template categories are regenerated, not preserved.**
  `_atom_site`, `_atom_type`, `_chem_comp_atom`, `_chem_comp_bond`,
  `_struct_asym` and `_pdbx_nonpoly_scheme` are rebuilt from the molecule on every write; their
  items outside section 7.2's column set (for example `_atom_site.U_iso_or_equiv`
  or `_chem_comp_bond.pdbx_ordinal`) are not kept.
- **Dates:** PDB `DD-MON-YY` <-> mmCIF `YYYY-MM-DD`; two-digit years 70-99
  map to 19YY and 00-69 to 20YY, the wwPDB convention.
- **Author names:** mmCIF `Last, I.N.` <-> PDB `I.N.LAST` (upper case), the
  wwPDB conversion; a PDB name without initials maps to `LAST` both ways.

## 7. Writing: OEMol -> Structure -> mmCIF

### 7.1 `from_oemol` (OEMol -> `Structure`)

- Atoms, residues and bonds always come from the molecule, in atom order.
  `segment` = `OEResidue::FragmentNumber`. Every bond goes into
  `Model::bonds` and every atom's formal charge into `Atom::charge`, so the
  molecule's exact chemistry survives mmCIF (`_oeio_bond`, section 5.4).
  Residues are keyed by fragment as well, so same-key residues in separate
  TER segments stay separate.
- Label ids come from `OEResidue` when EntityID and SubChainID are both
  non-blank (OEChem's PDB reader sets SubChainID to the chain and leaves
  EntityID blank; user decision F3 keeps trusting both when set). Otherwise
  derived: a new `label_asym_id` starts at each change of author chain, of
  segment, of polymer/non-polymer status, and, among non-polymer residues,
  at each residue (one subchain per ligand) except that waters of one author
  chain share a subchain; polymer entities from the header's chain lists,
  else by sequence identity, non-polymers by component name, waters
  together; `label_seq_id` aligned to SEQRES when present, else sequential
  within the subchain. When the molecule alone (its residues, bonds and PDB
  pairs, without its MMCIF block's entities) gives the derived ids, their
  fingerprint is kept in `Metadata::labels_derived` (section 5.5). A
  molecule whose block carries a `labels_derived` that the molecule still
  derives gets those label ids back, and the block is read again against
  them, so pass 2 below decides as it would on the molecule `to_oemol` was
  given; one it no longer derives (residues edited after `to_oemol`) gets a
  fresh derivation.
- **Branched entities (user decision F4):** a residue of an entity of type
  `branched` (a glycan in a wwPDB block) is modelled as a unit with its own
  label asym and entity ids, and keeps its auth name as `label_comp_id`.
  Branched entities get no `strand_ids`, because a chain listed by two
  entities makes SEQRES decoding fail. The writer regenerates
  `_pdbx_branch_scheme` and the branched `_struct_asym` rows from the atoms
  (section 7.2); `_pdbx_entity_branch*` (entity level) pass through. Glycans
  read from PDB have no entity type and stay non-polymer.
- Metadata, in two passes:
  1. If the molecule has an MMCIF block, read it with the section 5.3
     metadata rules: modelled fields, `extra_items`, and every unmapped or
     patched category into `extra_categories`.
  2. If the molecule has PDB pairs that differ from `to_pdb_records` of the
     pass-1 `Structure` under section 9.2 (always, when there is no block),
     `from_pdb_records` replaces the modelled fields of every mapped family:
     a family's rows from pass 1 are discarded and rebuilt from the pairs, so
     a family without pairs ends up empty. `extra_items` stay attached to
     rows whose key survives and are dropped for the rest;
     `extra_categories` are untouched. Unmapped pairs go to
     `extra_pdb_records`. OEChem's PDB reader drops the `;` after the first
     COMPND MOLECULE line; `from_oemol` restores it first
     (`repair_oechem_compnd`).
  So pairs win for everything the model represents, and the block still
  supplies what only mmCIF can hold. An unedited mmCIF -> OEMol -> mmCIF
  skips pass 2 and keeps the block's letter case, row ids and extra items.
- **Connections ("pairs win", user decision):** when the molecule carries PDB
  pairs or an MMCIF block, its connections are exactly the header's;
  bond-derived connections are not added to SSBOND/LINK, so a bond the file
  did not list (a disulfide without SSBOND, a cap bonded through CONECT)
  stays a bond of the model, which `_oeio_bond` carries, and the file gains
  no record for it. A molecule with neither gets one connection per
  inter-residue bond that is not a polymer link (`_struct_conn`: disulf
  between two SG atoms, metalc when one partner is a metal, covale
  otherwise).
- **Model numbers:** a residue model number `m` is written as
  `max(m, 1)`. A multi-conformer OEMol with two or more conformers becomes
  one data block with one model per conformer, numbered 1..n; a
  single-conformer one keeps the residue model number. `model_numbers_explicit`
  is set when any residue model number is non-zero and is written as
  `_oeio_structure.model_numbers_explicit yes`, so a molecule read from a
  PDB file with `MODEL 1` keeps its MODEL records after the round trip.
- **Headerless records and titles:** a molecule with no title, no PDB pairs
  and no MMCIF block is headerless (`Metadata::headerless`, section 5.5).
  Any other molecule's title goes into `Metadata::molecule_title`; the
  writer records it only when the reader would not derive it.
- **Data blocks:** one per molecule, named from the title with characters
  outside `[A-Za-z0-9_-]` replaced by `_`; an empty result becomes
  `molecule`; a name already used in the file, compared ignoring case as CIF
  block codes are, gets `_2`, `_3`, ... until unique (a counter per base
  name keeps repeated titles linear). The base is shortened so the name fits
  CIF 1.1's 75 characters. A record that is not written frees its name.
- **Component variants (only non-polymer residues):** residues of polymer
  and branched entities keep their auth name as `label_comp_id`, so termini
  and edited residues are not renamed, and keep whatever template the header
  supplied; so does a non-polymer residue whose name such a residue also
  uses (a free GLU next to protein GLU). Other non-polymer residue instances
  are grouped by auth name and template signature (atom names with elements
  and charges, bonds with orders), in order of first appearance. The first
  signature of a name keeps the name as `label_comp_id`. Each later
  signature gets the name plus the smallest integer `k >= 1` such that the
  result is neither the auth name of any residue in the structure, nor
  already allocated, nor the id of a header component holding another
  template. Their charged templates replace the header's, since the
  molecule is their authority. `auth_comp_id` always keeps the name.

### 7.2 `mmcif_write` (`Structure` -> text)

- Category order: entry, audit_conform, then the owned categories of
  section 6.1 in table order (with `_entity_poly`, `_struct_asym`,
  `_chem_comp_atom`, `_chem_comp_bond` and `_pdbx_nonpoly_scheme` beside
  their related owned categories), then `_atom_type`, `_atom_site`, then
  `extra_categories` in original order (including patched categories, created
  ones last), then the private categories of section 7.3 in its order.
  `extra_rows` are appended to their categories, with the union of the
  columns.
- **Block name:** the name printed after `data_` is a valid CIF 1.1 block
  code: a byte that is not printable ASCII becomes `_`, the name is cut at
  75 characters, and an empty name is `molecule`. It is also the block name
  the reader sees, so the title check of section 7.3 uses it.
- **Regenerated branch scheme:** `_pdbx_branch_scheme` has one row per
  residue of a branched entity in models[0], in atom order. wwPDB puts a
  residue's `_atom_site` author chain, component and number in
  `pdb_asym_id`/`pdb_mon_id`/`pdb_seq_num`; `auth_*` hold the depositor's
  own numbering, which a remediated entry keeps apart (1A14: pdb A MAN 4,
  auth N MAN 200). Each residue looks for an unused source row in three
  passes: one whose `pdb_*` name its author chain, component and number;
  else one whose `auth_*` do; else, only for a subchain renumbered as a
  whole, a row of its subchain and component. The two name passes run in
  the order section 10.2 gives (the convention that names more residues
  first, then the one whose matching keeps more rows in source order,
  `pdb_*` on a full tie), so a source that keeps the coordinates in
  `auth_*` is not matched through label-style `pdb_*`. The component pass
  applies when none of the subchain's residues or source rows matched by
  name and its residues in atom order have its rows' components in source
  order; the residues and rows then pair in order. Subchain and component
  alone cannot tell a renumbered residue from a deleted residue replaced by
  another of the same component, so in a subchain where some residue or
  row matched by name, a residue found by neither name gets a new row and
  never takes another residue's `auth_*`. A residue renumbered, while the
  rest of its subchain is not, to a number no source row names (by `pdb_*`
  or `auth_*`) is such a residue: it gets a fresh row whose `auth_*` are
  its new author values (Decisions). A matched row keeps every value the
  model does not hold, and the residue sets its subchain, entity and
  component.
  - A row matched by `pdb_*` keeps its `auth_*`, the depositor's.
  - A row matched by `auth_*` takes the residue's author values in
    `auth_*` (the values it matched on) and keeps its `pdb_*`.
  - A row matched by subchain and component takes the residue's author
    chain, component and number in `pdb_*`. It keeps its source `auth_*`
    when they differed from its source `pdb_*` (a remediated row, as in
    1A14); otherwise the residue sets `auth_*` too, so a row whose `auth_*`
    equalled its `pdb_*` keeps them equal.
  - A residue without a row gets wwPDB's values: its author chain,
    component and number in both `pdb_*` and `auth_*`, hetero `n`.
  - An unedited subchain (section 10.1) keeps its source rows exactly,
    `num` included; an edited one numbers its rows' `num` 1..n in atom
    order.
  - Rows of deleted residues go, and so does a category left without rows.
  - Known limit: a subchain read as renumbered as a whole pairs its
    residues and rows in order by component, so a glycan deleted and
    re-added with the same components in order, or a renumber combined
    with a same-component swap, can put a depositor's `auth_*` on the wrong
    residue; so can two residues of one component that trade numbers while
    the rest of their subchain keeps its own, since each matches the other's
    row by name. `pdb_*` stay correct.
- **Value quoting (CIF 1.1):**
  - empty string -> `''`; the unknown and inapplicable markers are written
    as bare `?` and `.` only when the model value is unset (a raw value
    that is a null marker); the literal strings "?" and "." are quoted;
  - a value in which any line after the first begins with `;` (where `\n`,
    `\r\n` and a lone `\r` all end a line), or that ends with `\r`, cannot
    be represented in CIF 1.1: `FormatError` naming the item;
  - otherwise a value containing a newline, or containing both `'` and `"`
    -> semicolon text field (its first line follows the opening `;`
    directly, so a first line beginning with `;` is safe);
  - otherwise bare when every byte is printable ASCII (`!`..`~`, so no
    whitespace, control or non-ASCII byte), it does not start with `_`, `#`,
    `$`, `'`, `"`, `[`, `]` or `;`, and is not (case-insensitively)
    `data_*`, `save_*`, `loop_`, `global_`, `stop_`, `?` or `.`;
  - a token longer than CIF 1.1's 2048-character line (quotes included) ->
    text field; a single value line longer than 2048 characters stays on one
    text-field line, so such a file exceeds CIF 1.1's line limit (known
    limit: a text field cannot be folded without changing the value);
  - otherwise single-quoted, or double-quoted when it contains `'`.
- `_atom_site` columns: group_PDB, id, type_symbol, label_atom_id,
  label_alt_id, label_comp_id, label_asym_id, label_entity_id, label_seq_id,
  pdbx_PDB_ins_code, Cartn_x, Cartn_y, Cartn_z, occupancy, B_iso_or_equiv,
  pdbx_formal_charge, auth_seq_id, auth_comp_id, auth_asym_id, auth_atom_id,
  pdbx_PDB_model_num. Coordinates `%.3f`, occupancy and B `%.2f`.
- `_oeio_pdb_record` columns: ordinal, tag, value (value always quoted or a
  text field so trailing spaces survive), and `rank_position` when any
  record has a source position among the records of its rank.

### 7.3 Private `_oeio_` categories

Each private item is written only when the model differs from what the
reader derives from the standard categories, so a `Structure` read from a
wwPDB block writes none (the six fixtures are checked); the reader sets the
value each one carries and otherwise derives it. `_oeio_bond` and
`_oeio_segment` need `_atom_site` and are written only with the atoms (not
into the OEChem MMCIF block). `_oeio_entity_atom_chains` is the reverse: it is
written only into the OEChem MMCIF block, never with the atoms, and for every
entity it covers rather than only where the model differs (section 10.3). A `Structure` made by `from_oemol` carries
`_oeio_bond` whenever the molecule has bonds. Written in this order:

`_oeio_structure` (one row; each item present only when written):

| Item | Written when |
|------|--------------|
| `model_numbers_explicit yes` | any residue model number is non-zero (section 7.1) |
| `pdb_text_verbatim yes` | free text came verbatim from PDB records (`Metadata::pdb_text_upper` false); without it the reader upper-cases free text for the PDB view |
| `compnd_absent yes` | some entity is a polymer but no entity has COMPND tokens; the reader would derive a CHAIN token from `pdbx_strand_id` |
| `headerless yes` | the record is headerless (section 7.1) |
| `pdb_title_without_molecule yes` | the title came from a PDB TITLE without COMPND MOLECULE, so the molecule gets no title |
| `het_absent <fingerprint>` | the PDB records decoded no HET record although models[0] has non-water HETATM residues (docking output); the writer derives no HET record while those residues give the same fingerprint and no HET text is set |
| `water_formul_absent <fingerprint>` | the PDB records had no water FORMUL record; no water FORMUL is derived while the water residues give the same fingerprint |
| `labels_derived <fingerprint>` | the label ids were derived by `from_oemol` and still match (section 5.5) |
| `molecule_title <text>` | the record is not headerless and its molecule title is not the one the reader derives (section 5.5) from the written `_struct.title`, `_entry.id` and block name |
| `resolution_not_applicable yes/no` | REMARK 2 NOT APPLICABLE disagrees with what `_exptl.method` implies |
| `cell_absent yes` | SCALE is present without CRYST1; the reader would derive a unit cell from `_atom_sites` |
| `origx_absent yes` | SCALE is present without ORIGX; the reader would derive identity ORIGX |
| `cell_z_absent yes` | CRYST1 has no Z; a null `Z_PDB` reads as 1 |
| `header_verbatim <fingerprint>` | the HEADER passed through (its re-render differed) and the typed classification, deposition date and effective id still give this fingerprint (section 10.1) |

Other private categories:

| Category (columns) | Written when |
|--------------------|--------------|
| `_oeio_formul` (comp_id, number) | a component's FORMUL number is set and differs from the wwPDB numbering the reader derives (section 6) |
| `_oeio_entity_token` (entity_id, record, ordinal, token, value) | an entity's COMPND or SOURCE token list differs from the one the reader derives from the carriers: a token order or token wwPDB does not use, a missing CHAIN. One row per token, in order; a single row with null token and value says the entity has none; a null value stands for the carrier item's value, so an edit of the item reaches the token |
| `_oeio_het_text` (auth_asym_id, auth_seq_id, pdbx_PDB_ins_code, auth_comp_id, text) | a HETATM residue of models[0] has non-empty HET text (columns 31-70), which no mmCIF item holds |
| `_oeio_het_count` (auth_asym_id, auth_seq_id, pdbx_PDB_ins_code, auth_comp_id, count, atoms) | a HET record gave another atom count than the residue's atoms (alternate conformers counted), while the residue still has the atoms it had when read |
| `_oeio_oper_serial` (oper_id, serial) | an operator's BIOMT serial differs from its id (serials restarting per biomolecule) |
| `_oeio_assembly_chains` (assembly_id, oper_expression, asym_id_list, auth_asym_id_list) | a generator's REMARK 350 author chains differ from the ones the reader derives from its written `asym_id_list`, which names label subchains only and leaves out chains without atoms (1AON); the first three columns are the generator row's key items as written, so an edited or removed row takes no carrier |
| `_oeio_conn_element` (conn_id, partner, element) | a LINK partner's element differs from the one the reader derives for it (section 10.1); `conn_id` is the written `_struct_conn.id`, `partner` is `1` or `2`, one row per such partner, in connection order |
| `_oeio_pdb_record` (ordinal, tag, value, rank_position) | `extra_pdb_records` is not empty: one row per record no adapter decoded (section 7.2) |
| `_oeio_segment` (model_num, residue_ordinal, segment) | with atoms only: a model's segments differ from the ones the reader derives (section 5.3); one row per written residue that starts a segment |
| `_oeio_bond` (model_num, atom_id_1, atom_id_2, value_order, pdbx_aromatic_flag) | with atoms only: a model has `Model::bonds`; one row per bond, atoms named by their written `_atom_site.id`, order `sing`/`doub`/`trip`/`quad`, aromatic flag `Y`/`N` |
| `_oeio_entity_atom_chains` (entity_id, auth_asym_ids) | block only (without atoms): one row for every polymer entity with no COMPND tokens and no sequence; `auth_asym_ids` lists the author chains of models[0] holding its residues, in atom order, comma-separated as `pdbx_strand_id` is, and is null when none does (section 10.3) |

## 8. Integration

### 8.1 Handler

`MmcifHandler` (`src/mmcif_handler.cpp`, `include/oeio/mmcif_handler.h`)
registers `.cif`, `.mmcif`, `.cif.gz`, `.mmcif.gz`, read and write, not
threaded, with a force-link function referenced from the SWIG module and
tests. `oechem_extensions()` no longer emits these four (so registration
order cannot decide the owner), and the `.mmcif` alias code in
`oechem_handler.cpp` moves to the new handler's OEChem delegation path.

### 8.2 Configuration

The handler accepts `oechem::ReaderConfig`/`WriterConfig`; unknown config
types warn and use defaults, as `OEChemHandler` does.

| Field | oeio mmCIF path |
|-------|-----------------|
| `format != 0` | Delegate to OEChem's reader/writer for that format (escape hatch); a `.gz` file is first checked with the zlib decoder of section 5.1, since OEPlatform's gzip stream does not detect truncation |
| `iflavor` | `OEIFlavor::MMCIF` flags (section 5.4); 0 = OEChem's default |
| `iflavor_format` | Must be 0 or `OEFormat::MMCIF`; any other value warns and is ignored |
| `conf_test` | Non-default warns once and is ignored |
| `num_threads` (read/write) | Ignored, as `OEChemHandler` ignores it |
| `oflavor`, `oflavor_format` | Non-zero warns once and is ignored |

### 8.3 Serialization

`mol_to_string`/`mol_from_string`/`mol_to_bytes`/`mol_from_bytes` with
string tokens `cif`/`mmcif` (with or without a dot, any case) use the oeio
adapter; numeric OEFormat codes stay with OEChem. gzip bytes are written
through OpenEye's gzip stream and read with the zlib decoder of section 5.1,
because OEPlatform's gzip input stream reads truncated data as a shorter,
valid text. A failed read returns false with a warning and clears the
molecule; a write of a value CIF cannot hold raises `FormatError`.

### 8.4 Build

`FetchContent_Declare(gemmi GIT_TAG v0.7.5)` populated without
`add_subdirectory`; its `include/` added as a PRIVATE include directory of
`oeio`. Assumption: `gemmi/cif.hpp` compiles without gemmi's compiled
library on every wheel platform (Linux x86_64/aarch64, macOS universal2,
Windows x64), validate via the first build task locally and the existing
wheel CI. Sandbox builds pass `FETCHCONTENT_SOURCE_DIR_GEMMI`.

### 8.5 Third-party notices (MPL-2.0 executable distribution)

- Add `THIRD_PARTY_NOTICES.txt` naming every third-party header compiled into
  liboeio (gemmi v0.7.5, MPL-2.0; PEGTL as bundled by gemmi, MIT; any other
  bundled header the build pulls in, such as fast_float), each with its
  license and the URL and tag where its source is available, as MPL-2.0
  section 3.2 requires.
- Ship the license texts in `LICENSES/` (`gemmi-MPL-2.0.txt`,
  `PEGTL-MIT.txt`, ...) and list them, with the notice file, in
  `pyproject.toml` `license-files`, so wheels and the sdist carry them.
- The package's own license stays MIT.
- A test asserts the notice and license files are present in the installed
  package metadata.

### 8.6 Static builds

On a static OpenEye link (the Windows wheel), `_oeio` carries its own OEChem
beside Python's, and the two key generic data, PDB pairs and the MMCIF block
included, by different integer tags. Since 0.7.2 every molecule crosses
between them as OEB bytes, which carry the pairs and the block byte-exact,
non-UTF-8 bytes included, so the mmCIF handler and the `cif`/`mmcif`
serialization tokens need nothing of their own on static builds.
`docs/hyperpowers/specs/2026-12-03-static-link-molecule-handoff-design.md`
specifies the hand-off; it replaced the PDB-pair and MMCIF block bridge this
section used to describe (Decisions).

### 8.7 Python and docs

No new Python API; `oeio.formats()` lists the handler. README format table
and CHANGELOG updated.

## 9. Testing

### 9.1 Fixtures (`tests/data/mmcif/`, gzipped)

wwPDB `.pdb`/`.cif` pairs (public domain): 1CRN (SSBOND, HELIX/SHEET), 3HTB
(ligands, SEQADV, SITE, CISPEP, HET), 1L2Y (multi-model NMR), 1BNA (DNA), plus
one small entry with alternate locations and one with REMARK 465 and MTRIX,
each chosen during planning as the smallest file that has the feature. A
synthetic Schrodinger-style mmCIF reproduces the motivating case (no
occupancy/B/model columns, `ALA1`-style label components, `_chem_comp_bond`
for every component, several `label_asym` segments on one author chain, a
disulfide `_struct_conn`); the user's project file is not committed. A
synthetic PDB file with interleaved non-standard records and a single
`MODEL 1` covers ordering and explicit model numbers. A trimmed copy of
the wwPDB 1AON file (the full header plus the ATOM/HETATM records of every
residue its LINK, SSBOND and SITE records name; section 10.1) covers the
REMARK 350 chain wrapping (section 6): its test reads the file unfiltered and
asserts the whole text is lossless, LINK, SSBOND and SITE lines included,
along with the 3-line AND CHAINS wrap. Small PDB texts in
the style of Maestro, MOE, Phenix and docking output, written inline in the
tests, cover files from non-wwPDB writers.

### 9.2 Logical-record equality

Two PDB texts are equal when, after removing MASTER and END and stably
sorting each side's header records into canonical order (section 6, atom
and coordinate-section records keep file order), record by record:

- fixed-column records (HEADER, ATOM, HETATM, TER, CONECT, MODEL, ENDMDL,
  SEQRES, HELIX, SHEET, SSBOND, LINK, CISPEP, CRYST1, DBREF, DBREF1, DBREF2,
  SEQADV, MODRES, HET, FORMUL, SITE, ORIGX1-3, SCALE1-3, MTRIX1-3,
  REMARK 2/350/465/470) match after trimming trailing whitespace;
- free-text records (TITLE, COMPND, SOURCE, KEYWDS, EXPDTA, AUTHOR, HETNAM,
  HETSYN) match after joining continuation lines per logical record (HETNAM
  and HETSYN per het id) and collapsing runs of whitespace; AUTHOR also drops
  the spaces after commas, since wwPDB wraps it there without one (KEYWDS
  lines join with a space, so a comma space there is text);
- passthrough records match byte for byte.

### 9.3 Unit tests (gtest)

- Each `mmcif_read` rule, including every missing-column default and the
  segment rule.
- Each mapped family: records -> `Structure` -> records equal; canonical
  merge of mapped and passthrough records.
- Each section 6.1 carrier: `Structure` -> mmCIF -> `Structure` equal,
  including `extra_items` survival and removal for deleted rows, patched
  category creation and patching, date conversion (both centuries) and
  author-name conversion.
- `mmcif_write` quoting table, each case re-parsed with gemmi to the same
  value, including a multi-line value whose first line begins with `;`; a
  value with a later line beginning with `;` raises a write error.
- Bridge metadata passes: an OEMol carrying both PDB pairs and an MMCIF block
  with extra items in an owned category (`_entity.formula_weight`), extra
  items in each patched category, and an unmapped category writes all of
  them back; an edited SEQRES pair replaces `_entity_poly_seq` rows; a
  removed family removes its rows and their extra items; removing HEADER
  sets the deposition date to `?`, and removing REMARK 2 sets the resolution
  item to `?` in `_refine`, `_reflns` and `_em_3d_reconstruction`, each
  keeping its other items, and the value does not reappear on re-read.
- Component variant allocator, including a pre-existing `ALA1` beside a
  second `ALA` variant.
- Bridge field mapping in both directions, including FragmentNumber and
  model numbers.
- Topology: each `OEIFlavor::MMCIF` flag off in turn changes only its step.
- Errors: syntax error at open, missing coordinate columns, duplicate items,
  a bad block followed by a good block (resynchronization), a metadata-only
  first block followed by a coordinate block.

### 9.4 Differential tests against OEChem (per wwPDB pair)

1. **Reader parity:** oeio reading `.cif` vs OEChem reading `.pdb`: atom
   count and order, names, coordinates, residue fields (including fragment
   and model numbers), bonds and orders, charges, title, mapped PDB pairs
   (section 9.2 rule).
2. **Lossless round trip:** OEChem reads `.pdb` -> oeio writes `.cif` -> oeio
   reads -> OEChem writes `.pdb`, compared with OEChem `.pdb` -> `.pdb` under
   section 9.2, including passthrough records. Multi-model entries compare
   every record of the stream.
3. **mmCIF -> mmCIF:** oeio reads `.cif` -> oeio writes -> oeio reads;
   `structures_equal` holds between the two reads. In addition, the source
   file and the written file are both parsed with gemmi and compared
   directly: every unmapped category, and every unmodelled item of a
   section 6.1 carrier, has the same raw values in both, which catches loss
   on the first read.

### 9.5 Behaviour tests

- A SEQRES pair added after reading appears in the written
  `_entity_poly_seq`; a deleted family is absent.
- Small-molecule CIF still reads through OEChem.
- oeio `.cif` output reads in OEChem's mmCIF reader with the same atom count.
- The synthetic Schrodinger file yields every residue on chain R, template
  bond orders and charges, and one SEQRES chain R joining all segments.
- Explicit `format = OEFormat::MMCIF` uses OEChem.

### 9.6 Python tests

`oeio.read`/`oeio.write` on `.cif` (PDB pairs present after read),
`to_string`/`from_string` with `"cif"`, `to_bytes(..., gzip=True)`, and the
third-party notice files in the installed distribution. The read, write and
serialization tests also run against a local `-DOPENEYE_USE_SHARED=OFF`
build to exercise the static-build path of section 8.6 (since 0.7.2 the
OEB molecule hand-off, run by `scripts/test_static.sh`), including a PDB read whose pairs
must be visible from Python and a Python-side SEQRES edit that must reach
the written file.

## 10. Delivery stages

The original plan has four stages in dependency order, a fifth added after
the final review and a sixth for its backlog; the seventh to the twelfth are
follow-up plans of their own, for the backlogs left after merges and for
performance.
Each stage ends with its tests green and leaves the library
releasable (the new handler is registered only in stage 4).

1. **Model and PDB-record codec:** `structure.h`, `structures_equal`,
   `pdb_records` (both directions, canonical order), section 9.3 codec tests.
2. **mmCIF reader and OEMol bridge (read side):** gemmi FetchContent,
   `mmcif_read`, `to_oemol` with the topology pipeline, reader-parity tests
   and the synthetic Schrodinger test, driven through internal functions.
3. **Writer:** `from_oemol`, `mmcif_write`, `_oeio_structure` and
   `_oeio_pdb_record`, lossless and mmCIF -> mmCIF tests.
4. **Integration:** `MmcifHandler`, OEChem handler changes, configuration,
   serialization, the static-build bridge (replaced in 0.7.2 by the OEB
   hand-off, section 8.6), third-party notices, Python tests, README and CHANGELOG.
5. **Final-review fixes** (added during execution): lossless round trips of
   files from non-wwPDB writers (blank chains, TER placement, titles, the
   re-render rule, HET counts and order), pairs win over bond-derived
   connections, branched entities, label-id provenance, writer edge cases
   (block names, long tokens, keyed rows) and integration fixes.
6. **Backlog round** (added before merge): the items the final review left
   open, section 10.1.
7. **Second backlog round** (added after merge): the entries stage 6 left
   in `BACKLOG.md`, and repository-relative paths in the planning
   documents, section 10.2.
8. **Third backlog round** (added after the 0.7.2 release): the entries
   left in `BACKLOG.md`, the two SEQRES defects found while investigating
   them, and section 8.6, section 10.3.
9. **Fourth backlog round** (added after the third): the entries left in
   `BACKLOG.md` and the Schrodinger SEQRES loss found while investigating
   them, section 10.4.
10. **Fifth backlog round** (added after the 0.7.3 release): the entry the
    fourth round deferred to `BACKLOG.md`, section 10.5.
11. **Sixth backlog round** (added after the 0.7.4 release): the three
    entries the fifth round deferred to `BACKLOG.md`, section 10.6.
12. **Performance round** (added after the 0.7.5 release): four
    output-preserving speedups found by profiling, section 10.7.

### 10.1 Backlog round

Every entry of the branch's `BACKLOG.md` is resolved in this stage. Each
entry is removed in the commit that resolves it, and the file is deleted
once it is empty; an entry a verification turns into a question for the
user stays until the user answers it.

- **Codec edge cases.**
  - A HEADER whose re-render differs (Maestro `P1PK0`, MOE ids, ISO dates)
    stays a passthrough record and is also decoded, field by field:
    - classification: columns 11-50, trimmed (`Metadata::classification`);
    - deposition date: columns 51-59 when they hold a valid `dd-MMM-yy`,
      otherwise the first valid ISO `YYYY-MM-DD` token in columns 51-80,
      stored as ISO (`Metadata::deposition_date`); an impossible date is
      left empty;
    - id: the first whitespace-delimited token after the date field
      (columns 60-80, or after the ISO token), so the idCode and line
      number an old 80-column HEADER repeats in columns 73-80 are not part
      of it. A 4-character PDB id goes to `Metadata::id_code`; any other
      non-empty token goes to `Metadata::entry_id`, so it is written as
      `_entry.id`.
  - The decode sets `Metadata::header_verbatim` to a fingerprint of three
    values: the classification, the deposition date and the effective id
    (`id_code` when it is set, else `entry_id`). The effective id is the same
    whether the Structure came from the PDB line (id in `id_code` only) or
    back from mmCIF (`_entry.id` sets both), so a PDB -> mmCIF -> PDB round
    trip of a non-re-renderable HEADER with a 4-character id keeps the
    verbatim line; a test covers that case and the non-PDB id case. While
    the values still give the fingerprint,
    `to_pdb_records` emits the passthrough line and renders no HEADER from
    the fields; once any of them is edited, the passthrough HEADER is dropped
    and the fields render a regenerated one. A regenerated HEADER holds
    `id_code` in columns 63-66, as for every HEADER; a non-PDB `entry_id`
    has no HEADER column, so after such an edit it stays in `_entry.id` and
    the PDB view's HEADER has no id, exactly as for an mmCIF-origin entry
    whose `_entry.id` is not a PDB id. The fingerprint travels as
    `_oeio_structure.header_verbatim` (section 7.3), next to the line in
    `_oeio_pdb_record`; neither is written for a HEADER that re-renders, so
    the wwPDB fixtures still write no `_oeio_` items. `structures_equal`
    compares the field.
  - AUTHOR wrapping never emits an all-space continuation line, whatever
    the name's spacing; long names without an early space wrap within 80
    columns and read back exactly. A comma inside one mmCIF-origin name
    renders as the Decisions item gives and is a CHANGELOG known limit.
  - A LINK partner's element is held in `ConnPartner::element` already. When
    it differs from what the mmCIF reader derives for that partner (the
    partner atom is absent from `_atom_site` and the name rules guess
    another element, e.g. HEM `FE`), the writer adds an `_oeio_conn_element`
    row (section 7.3) and the reader sets the element from it after building
    the connections. No row is written when the derived element matches.
- **COMPND SYNONYM and the writer.**
  - The SYNONYM decoder compares names with whitespace runs collapsed and
    ends trimmed, so a row whose spacing COMPND normalizes keeps its own row
    on pass 2.
  - A name COMPND cannot carry (it contains `;` followed by a COMPND token)
    is left out of SYNONYM; its row survives through mmCIF.
  - Row indices of `_entity_name_com` are tracked per raw category.
  - Non-finite atom values raise `FormatError` (Decisions).
- **Label ids and entities.**
  - `assign_label_ids` seeds its by-name map from the Structure's described
    non-polymer entities, so a kept ligand keeps its entity id and
    description.
  - An unlabelled molecule's label ids stay off the OEMol whenever
    `from_oemol` reproduces them from the molecule plus its MMCIF block.
  - The re-derive path parses the MMCIF block once; the pass-2 comparison
    reuses records already built. Acceptance: on the same machine in one
    session, the median of five runs of `from_oemol` on 1JJ2 read through
    `oeio` (and of the write-then-read round trip
    `from_string(to_string(mol, "mmcif"), "mmcif")`) is at most 10% above
    the median before the change; both medians are recorded in the task
    report.
  - `derives_label_ids` moves to a private header shared by
    `oemol_from.cpp` and `oemol_to.cpp`, together with the label-index
    decision of `to_oemol`, which becomes a named, unit-tested function.
- **Tests and tidy-up.** A cross test holds the writer's `has_pairs` and
  the reader's equivalent to the same answer; the quiet-open test checks the
  specific OEChem warning; one `has_gz_suffix` and one test `count_of`
  replace the duplicates. The AND CHAINS test has one fixture,
  `1aon_header.pdb.gz` (1PMA and 1JJ2 verified the wrap rule but were never
  committed). It is replaced by a trimmed copy of the wwPDB 1AON file: the
  full header plus the ATOM/HETATM records of every residue its LINK,
  SSBOND and SITE records name, under 100 KB gzipped. The test reads the
  file unfiltered (no stand-in residues) and asserts the whole text is
  lossless, LINK and SSBOND lines included, along with the 3-line AND
  CHAINS wrap.
- **Verifications.**
  - The `_pdbx_branch_scheme` rows the writer adds follow the convention of
    a real wwPDB glycoprotein entry. A subchain is edited when its residues
    in atom order no longer match its source rows one to one in order (a
    residue added, deleted, renumbered or moved). An unedited subchain keeps
    its source rows exactly, duplicate or gapped `num` values included. An
    edited subchain's rows follow its residues in atom order with `num`
    renumbered 1..n. Rows are matched by name (`pdb_*` and `auth_*`, in
    the order section 10.2 gives), then by
    subchain and component, the last only for a subchain renumbered as a
    whole (no residue or row of it matched by name, the same components in
    the same order), so, outside a subchain renumbered as a whole, a
    residue deleted and another added never share a
    row; a matched source row keeps every other value it
    holds, except as section 7.2 lists: a row matched by `pdb_*` keeps the
    depositor's `auth_*`, and a row matched by subchain and component (a
    renumbered residue) takes the residue's author values in `pdb_*` and
    keeps its `auth_*` only when they differed from its source `pdb_*`. A
    new row takes the verified convention, the residue's author values in
    both `pdb_*` and `auth_*`.
    Assumption: wwPDB fills `pdb_asym_id`/`pdb_mon_id`/`pdb_seq_num` with
    the PDB-format (author) chain, component and residue number, validate
    via a downloaded N-glycosylated entry of under 5,000 atoms, which joins
    the fixtures.
  - The README's source-build commands are run as written in a throwaway
    uv virtual environment (never a shared environment), corrected where
    they fail, and re-run until the corrected commands succeed.

### 10.2 Second backlog round

Every entry of `BACKLOG.md` left by stage 6 is resolved in this stage, under
the rules of section 10.1 (each entry removed in the commit that resolves
it, the file deleted once it is empty). The planning documents lose the
author's home-directory paths in the same stage.

- **COMPND and SOURCE values PDB text cannot delimit.** A value that holds
  `;` followed by a COMPND token (`; EC: `), or a SYNONYM ending in `;`,
  splits when the family is parsed back. When pass 2 of `from_oemol` runs
  (section 7.1) and the molecule's COMPND records equal, as logical
  records, the COMPND records `to_pdb_records` renders from the Structure
  read from the molecule's MMCIF block, the family is unedited: every value
  COMPND carries keeps the block's value (entity descriptions, the
  `_entity_name_com` rows, the other COMPND tokens and the entities' chain
  lists), whatever else pass 2 changes. SOURCE follows the same rule with
  its own values. An edited family is parsed as before; a value it cannot
  delimit then splits, which is a CHANGELOG known limit. Tests, each in a
  from_oemol call where an added pair of another family forces pass 2: an
  entity whose description holds `; EC: 1.1.1.1`, whose first name holds
  `; EC: 2.2.2.2` and whose last name ends in `;` keeps all three; an
  entity whose SOURCE-mapped value (an `_entity_src_gen` or
  `_entity_src_nat` item the reader maps to a SOURCE token) holds
  `; EXPRESSION_SYSTEM: X` keeps it.
- **HEADER id after an edit.** The re-rendered HEADER branch of
  `read_free_text` applies the loose branch's id rule: a decoded
  4-character idCode clears `Metadata::entry_id`, so an edited idCode pair
  of an mmCIF-origin molecule writes the new `_entry.id`. A HEADER with no
  idCode leaves the held entry id alone. Test: an mmCIF-origin molecule
  whose HEADER pair is edited to another idCode writes that id as
  `_entry.id`.
- **Branch-scheme matching order.** Before any row is taken,
  `regenerate_branch_scheme` scores each name convention by running its
  name pass alone (the greedy pass the writer has, over all residues of
  branched entities, in atom order) on scratch state. A score is two
  numbers: the residues matched, and the residues matched in order, a
  residue being in order when its row is the k-th source row of its
  subchain and the residue is the k-th residue of that subchain in atom
  order. The convention with more residues matched runs first; equal
  counts go to the one with more residues in order; a full tie keeps
  `pdb_*` first, so wwPDB data (whose `pdb_*` hold the coordinates' author
  values) matches as before. A source written in the other convention
  (`auth_*` hold the coordinates, `pdb_*` hold label values) therefore
  matches by `auth_*` first, and an unedited rewrite keeps its rows
  exactly. Tests: (a) such a source, with a label asym equal to the author
  chain and author numbers offset from `num` so that a `pdb_*` triple of
  one row equals another residue's author values, rewrites unedited with
  identical rows; (b) such a source whose same-component residues have
  author numbers that permute their `num` values, so both conventions
  match every residue and only the in-order count tells them apart,
  rewrites unedited with identical rows.
- **LINK partner elements across models.** The writer's
  `_oeio_conn_element` check and the reader's partner lookup use one shared
  index of partner-atom elements, declared in `mmcif_carriers.h`: residue
  key plus `Atom::name` mapped to the element of the first such atom in
  model order (models[0] first), and residue key plus label atom name
  mapped to `Atom::name`, built exactly as `ModelIndex` builds them today.
  The writer builds it once per write instead of scanning the models for
  each partner. Test: a two-model structure whose LINK partner atom exists
  only in the second model, with an element the name rules would not
  derive, round-trips the element through mmCIF.
- **Branch-scheme wording and partial renumbering.** CHANGELOG.md and the
  writer's comment say a residue never takes another residue's `auth_*`.
  That holds only for subchains not read as renumbered as a whole; the
  wording is scoped to them, as sections 7.2 and 10.1 now are, and the
  remaining case (a glycan deleted and re-added with the same components
  in order, or a renumber combined with a same-component swap, where
  depositor `auth_*` can land on the wrong residue while `pdb_*` stay
  correct) is a known limit in section 7.2 and CHANGELOG.md. A partial
  renumber writes fresh rows for the renumbered residues whose new numbers
  no source row names (by `pdb_*` or `auth_*`), replacing their depositor
  `auth_*` with the new author values (Decisions; section 7.2), and a test
  on the 1A14 fixture pins it: renumbering one residue of a glycan subchain
  writes that residue's new author values in both `pdb_*` and `auth_*`,
  while the subchain's other residues keep their depositor `auth_*`. Two
  residues of one component that trade numbers each match the other's row
  by `pdb_*` and keep its depositor `auth_*`, a known limit in section 7.2
  and CHANGELOG.md that a synthetic-glycan test pins.
- **Repository-relative paths in the planning documents.** No tracked file
  holds the author's home-directory path. A path inside this repository
  becomes repository-relative. A path outside it cannot, so it becomes a
  neutral stand-in: a sibling repository `../<name>`, the OpenEye toolkits
  `<openeye-root>`, the Gaussian install `<gaussian-root>`, the dependency
  cache `<deps-cache>`, a session scratch directory `<scratch>`, a Python
  interpreter `python` and the ruff binary `ruff`. Acceptance: `git grep`
  for the home-directory prefix finds nothing.

### 10.3 Third backlog round

Every entry of `BACKLOG.md` is resolved in this stage, under the rules of
section 10.1 (each entry removed in the commit that resolves it, the file
deleted once it is empty), together with two defects the backlog
investigation found and section 8.6, which still described the removed
static-build bridge. Terms used below, for a polymer entity with no COMPND
tokens (a tokenless entity): L is the block's strand list
(`_entity_poly.pdbx_strand_id`), R the chains `_oeio_entity_atom_chains`
recorded for it, and N the author chains of models[0] holding its residues
now (`atom_chains`), each in the order it is written or found.

- **Tokenless unsequenced entities and moved atoms.** Verified on 0.7.2: an
  entity with no sequence listed on A,C whose atoms the caller moves from A
  to C is written with strand ids A,C, A then being an atomless strand,
  whether or not another PDB pair is edited (pass 1 lets the block win;
  pass 2's `agrees` check accepts C as a subset of A,C).
  - The writer adds `_oeio_entity_atom_chains` to the OEChem MMCIF block
    (`write_mmcif_block` with `include_atoms` false), one row for every
    tokenless polymer entity with no sequence, R being its N at write time
    (null when it has no atoms). mmCIF files never carry the category
    (section 7.3). `ParsedMetadata` gains an accessor returning the rows by
    entity id.
  - When the block has a row for such an entity, its strand ids become:
    each chain of L that is not in R or is in N, in L's order, followed by
    each chain of N that is in neither L nor R (a chain that newly holds
    atoms), in atom order. An unedited entity (N equal to R) keeps L;
    listed A,C and moved from A to C gives C; listed A,C,D with D atomless
    and moved from A to C gives C,D. The rule runs in pass 1, right after
    the block is read, and in pass 2 in place of `restore_family`'s
    `agrees` check for these entities, so the result does not depend on
    whether another pair was edited, unless pass 2 re-parses an edited
    COMPND family (the entity then keeps the strand ids pass 2 seeded).
  - A block without the category (written by 0.7.2 or older) and an entity
    without a row keep the earlier behaviour. A molecule with any polymer
    residue lacking label ids (derived label ids, section 5.5) keeps it too,
    since the entity membership N depends on is not known for every polymer
    residue until the label ids are derived again (narrowed from any residue
    in section 10.4). Entities with COMPND tokens (their CHAIN list vouches
    for the strands) and entities with a sequence after pass 2 (the SEQRES
    pairs name their strands; next item; section 10.4) are not covered.
  - Tests (gtest, the pattern of `tests/cpp` round-2 restore tests, pass 2
    forced by an added pair of another family where stated): the move A to
    C with a forced pass 2 and without one, each writing strand ids C; the
    A,C,D case writing C,D; an unedited round trip keeping A,C; a block
    with the category removed (as 0.7.2 wrote it) keeping the earlier
    result A,C; a written mmCIF file holding no `_oeio_entity_atom_chains`.
- **SEQRES chains of tokenless entities without atoms.** Verified on 0.7.2:
  before pass 2 parses SEQRES it sets each polymer entity's strand ids to
  N (`from_oemol`), so a SEQRES chain that holds no atoms has no owner
  among the tokenless entities. With no other entity holding strand ids,
  `assign_sequences` creates a new entity for it, and the block's entity
  later gets the same chain back from `restore_family`, so two entities
  claim one chain and the block's entity loses its sequence; with another
  entity holding strand ids, the whole SEQRES group passes through as text
  and every entity loses its sequence. Both happen for an atomless
  sequenced entity and for one listed A,C with atoms only on A.
  - Before SEQRES is parsed, a tokenless polymer entity's strand ids are
    seeded with N followed by each chain of L that holds no polymer atoms
    of any entity and still has a SEQRES block in the molecule's PDB pairs
    (the chain identifier of a SEQRES record), in L's order. Entities with
    COMPND tokens keep N, as now. A chain the caller dropped from SEQRES is
    not seeded, so `PassthroughCompndDroppedSeqresChainStaysDropped` holds.
    As for the previous item, a molecule with a polymer residue lacking
    label ids keeps the earlier seed, since the chains holding an entity's
    atoms are not known until its label ids are derived again.
    `restore_family`'s check for sequenced entities then restores L as
    before; a sequenced entity whose atoms moved from A to C while SEQRES
    still names A and C keeps A,C, A being an atomless strand with a
    sequence, as the unedited SEQRES pairs say.
  - Tests (gtest, pass 2 forced by an added pair of another family): an
    atomless tokenless entity with a SEQRES-only chain keeps its sequence
    and no new entity appears; the same next to a polymer entity holding
    atoms keeps both sequences; an entity listed A,C with atoms only on A
    keeps its sequence and strand ids A,C.
- **The `restore_family` summary.** Its doc comment lists the polymer
  strand ids among the values always restored; it says instead that they
  come back for a tokenless entity only under the conditions the inline
  comment gives (and, after this round, the rule above for unsequenced
  entities with a recorded row).
- **Section 8.6.** Rewritten to point at the OEB hand-off that replaced the
  static-build bridge in 0.7.2 (Decisions).
- **CHANGELOG.md.** An `[Unreleased]` Fixed entry names the two behaviour
  fixes; no release is part of this stage.

### 10.4 Fourth backlog round

Every entry of `BACKLOG.md` is resolved in this stage, under the rules of
section 10.1, together with the Schrodinger SEQRES loss the investigation
found. Terms are those of section 10.3.

- **Schrodinger sequences on an unedited round trip.** Verified on 0.7.2
  and on the third round's head: `tests/data/mmcif/schrodinger_style.cif`
  read and written through an OEMol with no edits loses `_entity_poly_seq`,
  and its SEQRES becomes a passthrough record. When `from_oemol` renders the
  block's records to decide whether pass 2 runs, the residues carry no
  `label_comp_id` yet (`assign_components` sets it later), so
  `author_names` (`src/structure/pdb_records_seq.cpp`) cannot map the
  variants `ALA1` and `SER1` back to `ALA` and `SER`, the names are too long
  for SEQRES, chain R renders no SEQRES, and pass 2 runs.
  - `author_names` gains a fallback: a residue of models[0] with no
    `label_comp_id`, an entity id and a label sequence number within its
    entity's sequence maps that sequence entry to the residue's name, when
    the entry differs from the name and is longer than three characters (a
    label variant SEQRES cannot hold): an unrestricted mapping would take a
    residue the caller renamed in the OEMol for a variant, and pass 2's
    re-render would then pass the SEQRES group through. Known limit, lifted
    in section 10.5: a three-character label variant (an Amber-style HIE
    labelled HIS) is not mapped, so such a molecule still runs pass 2, as in
    0.7.2. Residues
    with `label_comp_id` keep today's mapping, so files read from mmCIF or
    PDB render as now.
  - An unedited Schrodinger molecule then renders the SEQRES its pairs hold,
    pass 2 does not run, and the block's sequences, row ids and variant ids
    are kept. Removing the SEQRES pair from such a molecule now counts as an
    edit (today the block renders no SEQRES either, so it went unnoticed).
    Known limit, lifted in section 10.5: renaming a residue at a
    label-variant position (ALA1 renamed ALA to VAL in the OEMol) still
    loses the shared chain's sequences, because the fallback takes the
    renamed residue's name for the variant.
  - Tests (gtest): `schrodinger_style.cif` through to_oemol and from_oemol,
    unedited, writes the fixture's `_entity_poly_seq` rows exactly (entity
    ids, `num` values and mon_ids, `ALA1` and `SER1` included) and no SEQRES
    `_oeio_pdb_record`; the same molecule with its SEQRES pairs removed is
    treated as edited: pass 2 runs, so the written sequences are no longer
    the block's rows with their variant ids (Assumption: without SEQRES,
    pass 2 leaves chain R's entities without the block's `ALA1`/`SER1`
    sequences, validate via this test before writing its assertion), and a
    residue renamed in the OEMol keeps the block's sequence and SEQRES.
- **SEQRES chains shared by several entities.** Verified on 0.7.2: when pass
  2 runs, a SEQRES chain listed by two entities (the Schrodinger chain R,
  with atoms and COMPND tokens; or two atomless tokenless entities after the
  section 10.3 seed) makes `assign_sequences` reject the whole SEQRES group,
  which passes through as text, and every entity loses its sequence.
  - Before pass 2 clears them, `from_oemol` captures each entity's block
    sequence and gives them to the SEQRES parser as hints (`from_pdb_records`
    and `read_seq` without hints, as when reading a PDB file, behave as
    now).
  - With hints, a chain listed by several entities is accepted when its
    SEQRES residue names equal the owners' hinted sequences concatenated in
    the order `seqres_chain_order` renders them, each name mapped to its
    author name as above; each owner then gets its hinted sequence, variant
    ids included. A chain listed by one entity is decided as now. A shared
    chain whose SEQRES does not match (the caller edited it) leaves the group
    to pass through, as today.
  - Tests (gtest, pass 2 forced by an added pair of another family):
    `schrodinger_style.cif` keeps both entities' sequences; two atomless
    tokenless entities sharing chain A, each with its own sequence, keep
    both; the same with an edited shared SEQRES passes the group through and
    splits nothing.
- **The label-id gate.** The moved-entity rule and the pass-2 seed of
  section 10.3 run when every polymer-kind residue of models[0] carries
  label ids (`classify` decides the kind before entity ids are assigned;
  vacuously true with no polymer residues). An unlabelled non-polymer or
  water residue no longer turns them off. A residue merged in without
  residue data is classified polymer and still does. Tests: the move from A
  to C with an unlabelled HETATM ligand present writes C; the seed with an
  unlabelled HETATM ligand keeps the atomless entity's sequence. The existing
  tests that unlabel a polymer residue keep their results.
- **One definition of "the rule ran".** `restore_family` applies the
  section 10.3 rule to a tokenless entity that has no sequence after pass 2
  (instead of no sequence in the block), and `from_oemol` keeps the set of
  entities the rule ran for (added in pass 1, cleared when pass 2 resets
  strand ids, added again by `restore_family`); the snapshot around
  `assign_label_ids` covers exactly that set. Test: an entity listed on A,
  with its atoms on unlisted chain B and its atom chains recorded, to which
  the caller adds a SEQRES record for B, is written with strand ids B and
  that SEQRES.
- **CHANGELOG.md.** The `[Unreleased]` Fixed entries say "polymer residues
  lacking label ids" where they now say any residue, and gain entries for
  the Schrodinger sequences and the shared SEQRES chains.

### 10.5 Fifth backlog round

The one `BACKLOG.md` entry the fourth round deferred ("Renaming a residue at
a label-variant position loses the shared chain's sequences") is resolved
here, under the rules of section 10.1; with it goes the three-character
known limit of section 10.4. Terms are those of sections 10.3 and 10.4.

- **The defect.** Verified on 0.7.3: in `schrodinger_style.cif` through an
  OEMol, renaming the residue at the `ALA1` position from ALA to VAL makes
  the section 10.4 fallback map `ALA1` to VAL, so the block renders SEQRES
  with VAL where the pairs say ALA, pass 2 runs, `split_shared_chain`
  rejects chain R, and every `_entity_poly_seq` on it is lost (the SEQRES
  passes through as text). A rename at a three-character position keeps the
  sequence, because the fallback skips such entries. The pass-2 decision
  cannot tell this rename apart from an edited SEQRES pair from the residues
  and pairs alone: in both, the residue and the pair disagree.
- **Why not the block's scheme.** The OEMol block carries
  `_pdbx_poly_seq_scheme`, whose `pdb_mon_id` names each position's residue;
  the first design of this round (Decision 28) read SEQRES names from it.
  The final review showed it is not the name the SEQRES pairs used: after
  one OEMol hop the written `label_comp_id` is the author name (Decision
  10), so for a three-character variant (label `HIS`, author HIE) the next
  `to_oemol` writes the pairs with HIS while the scheme says HIE, and pass 2
  then loses the sequence; and a source file's scheme may hold label names
  (`pdb_mon_id` `ALA1`), which the reader keeps. Both lost sequences 0.7.3
  kept. Decision 29 replaces it.
- **Recorded SEQRES names.** `to_oemol` writes, in the OEChem MMCIF block
  only (beside `_oeio_entity_atom_chains`, never to an mmCIF file), the
  category `_oeio_seqres_names` with items `label_comp_id` and
  `auth_comp_id`: one row per distinct id in the entities' sequences, giving
  the name the molecule's SEQRES pairs used for it (the id itself when it
  maps to nothing). The names come from the same `author_names` call
  `render_seqres` makes for those pairs, so they equal the pairs' names by
  construction. `from_oemol` reads the category in pass 1 through a
  `ParsedMetadata` accessor (rows with an empty or null item, or a
  `label_comp_id` already seen, skipped) into a new `Metadata` field: no
  file reader sets it and no file writer stores it, so files read from
  mmCIF or PDB are as now. `clear_mapped_families` carries it over
  explicitly, as it does `entry_id`, so pass 2 sees it; `structures_equal`
  does not compare it (a comment there says why). The scheme-based table
  and accessor of the first design are removed.
- **`author_names` with recorded names.** Residues with `label_comp_id`
  map as now. When the recorded table is non-empty, its entries whose name
  differs from the id are added (a mapping from a labelled residue wins on
  a conflict) and no other inference runs, so residues without
  `label_comp_id` take exactly the recorded names. When it is empty (a
  block written by 0.7.3 or earlier, or a molecule without a block), the
  section 10.4 inference applies as in 0.7.3. `author_names` gains the
  table as a parameter; `write_seq` hands `s.meta`'s table to
  `render_seqres`, and `read_seq` hands it to `assign_sequences` and
  `split_shared_chain` (the decode callback) and to `render_seqres` (the
  render callback `map_or_pass` uses to check the parsed SEQRES).
- **Behaviour** (Schrodinger fixture unless stated):
  - the residue at the `ALA1` position renamed to VAL, pairs untouched: no
    pass 2; `_entity_poly_seq` keeps the fixture's rows (`ALA1` and `SER1`
    included) and no SEQRES `_oeio_pdb_record` is written;
  - the same with another family's pair edited (pass 2 forced): chain R
    splits and both entities keep their sequences;
  - a SEQRES pair edited at a variant position, residues untouched: still an
    edit; chain R passes through as text, as now;
  - the residue and the SEQRES pair renamed alike (the same mutation in
    both): read as a pair edit, so chain R passes through as text. 0.7.3
    let the residue's name mask the pair edit and kept the block's
    sequence, dropping the edited SEQRES; the change is deliberate;
  - a three-character label variant (label `HIS`, author HIE), unedited: on
    a chain shared by two entities both sequences are kept, and on a chain
    of its own the sequence keeps the label id `HIS` (0.7.3 ran pass 2 and
    wrote the author name HIE);
  - the same files through two and three OEMol hops (mmCIF to OEMol to
    mmCIF, repeated): the sequences are kept on every hop;
  - the Schrodinger fixture, unedited, through a second hop: the sequences
    are kept (0.7.3 lost them). Assumption: the recorded names cover this
    case, validate via its test; if it fails for another cause, report it
    rather than widen the fix;
  - a source file whose `_pdbx_poly_seq_scheme` holds the label id in
    `pdb_mon_id` (`A 1 1 ALA1 45 ALA1 R`), unedited: the sequences are kept;
  - a residue renamed at an ordinary position: as now, sequence kept;
  - a block without `_oeio_seqres_names` (written by 0.7.3 or earlier),
    residue at the `ALA1` position renamed: as 0.7.3, chain R passes
    through as text.
  - Known limit, lifted in section 10.6: after an OEMol hop the written
    `_atom_site.label_comp_id`
    of a three-character variant is the author name (HIE) while
    `_entity_poly_seq` keeps the label id (HIS), as Decision 10 already does
    for `ALA1`; 0.7.3 wrote HIE in both, because pass 2 replaced the
    sequence.
- **Tests (gtest).** One per behaviour case above through `to_oemol` and
  `from_oemol` (the block edited where a case needs it, a three-character
  variant fixture built in the test, multi-hop cases through the mmCIF
  writer and reader), a `ParsedMetadata` test for the category (skipped
  rows included), a writer test that the OEChem block carries the category
  and an mmCIF file does not, and a test that pass 2 keeps the table which
  also asserts that pass 2 ran. The existing round-trip tests keep their
  results.
- **Docs.** Section 10.4's two known limits point here; `CHANGELOG.md`
  gains a Fixed entry under `[Unreleased]`; the `BACKLOG.md` entry is
  removed and the empty file deleted (section 10.1 rules).

### 10.6 Sixth backlog round

The three `BACKLOG.md` entries the fifth round deferred are resolved here,
under the rules of section 10.1. Terms are those of sections 10.3 to 10.5;
"recorded names" are `Metadata::seqres_names`, read from
`_oeio_seqres_names` (Decision 29).

- **Single-entity chains in pass 2** (entry "Pass 2 replaces a
  single-owner chain's label variants with author names"). Verified on
  0.7.4: an HIS-labelled, HIE-authored residue on a chain of its own,
  through an OEMol with only an added `REMARK 99` pair, is written with
  `_entity_poly_seq` HIE; 0.7.3 behaved the same.
  - In `assign_sequences`, a SEQRES block whose chain one existing entity
    lists, read for the first time, takes that entity's hinted sequence
    when the block's names equal the hint mapped through `author_names`
    over the entities with their hints (the names `split_shared_chain`
    uses); otherwise the block's names, as now. The relaxed branch (the
    owner already holds a sequence from a shared chain) and the branches
    for entities created from SEQRES are unchanged; without hints (a PDB
    file read) nothing changes.
  - With recorded names the HIS hint maps to HIE and is kept. Without them
    (a block written by 0.7.3 or earlier) the section 10.4 inference maps a
    hint `ALA1` to the residue's name, so a single-entity `ALA1` chain keeps
    `ALA1` too; a three-character hint is not mapped there, so HIS against
    HIE still takes the SEQRES names, as before. Known limit: in such an old
    OEMol, a residue at an `ALA1` position and its SEQRES pair renamed alike
    (to VAL) keep `ALA1`, because the inference takes the residue's new name
    (0.7.4 read VAL); old OEMols already show the same masking on chains shared
    by several entities (section 10.5).
- **Edits the recorded names cannot reproduce** (entry "A SEQRES edit that
  writes a recorded label id literally passes the chain through").
  Verified on 0.7.4: `HIE GLY` edited to `HIE HIS` on a chain whose
  recorded names map HIS to HIE passes the SEQRES through as text.
  - In `read_seq`, when the SEQRES group, decoded and rendered with the
    recorded names, does not reproduce its records and the recorded names
    are non-empty, the group is decoded and rendered again with an empty
    table and no hints, as the SEQRES records alone say. If that
    reproduces, `s.meta.seqres_names` is cleared and the second decode is
    the result; otherwise the group passes through as text, as now. The
    hints stay out because the section 10.4 inference would map a hinted
    variant to a renamed residue's new name and mask a pair edit made the
    same way (section 10.5's deliberate change). Clearing makes every later render of this Structure, and
    `assign_components`, behave as without recorded names, so the result is
    the 0.7.3 reading of the group (edited entities hold the SEQRES names).
  - The fallback runs only when the first attempt fails, so every case that
    reproduces under the recorded names (round 5's tests among them) is
    unchanged. A molecule whose other chains need the recorded names or
    the block's sequences to reproduce (a variant, a shared chain) still
    passes the group through, as today.
- **Label ids after an OEMol hop** (entry "Schrodinger OEMols carry no
  SEQRES pairs for chain R after the second hop", and section 10.5's known
  limit). Verified on 0.7.4: the Schrodinger fixture through an OEMol is
  written with `_atom_site.label_comp_id` ALA and SER where
  `_entity_poly_seq` says `ALA1` and `SER1`; the next `to_oemol` writes no
  SEQRES pair for chain R.
  - In `assign_components`, for a polymer residue that keeps its name today
    (`keeps_auth_name`), with an entity id and a label sequence number
    within its entity's sequence, whose sequence entry differs from its
    name: when the recorded names map that entry to the residue's name,
    `label_comp_id` is the entry and its component is found or added under
    that id (`find_or_add_component`); otherwise the name, as now. Recorded
    names are absent for molecules written by 0.7.3 and earlier, for OEChem
    PDB-origin molecules, and after the fallback above: all keep today's
    label ids.
  - Assumption: the block carries the variant's `_chem_comp` row (the
    Schrodinger fixture's `ALA1` template), so the written file names a
    component for the restored id; validate via the written-file test
    below.
- **Behaviour** (0.7.4 result in brackets):
  - HIS/HIE on a chain of its own, an unrelated pair edited: HIS kept [HIE];
  - an `ALA1` variant on a chain of its own, pass 2 forced: `ALA1` kept
    [ALA]; the same with `_oeio_seqres_names` stripped from the block (a
    0.7.3 OEMol): `ALA1` kept [ALA];
  - `HIE GLY` edited to `HIE HIS`: `_entity_poly_seq` HIE, HIS and no
    SEQRES passthrough [passthrough];
  - an edit that reproduces neither way: passthrough [passthrough];
  - the Schrodinger fixture through an OEMol: `_atom_site.label_comp_id`
    `ALA1` and `SER1` on the variant residues, `_chem_comp` rows for both
    [ALA, SER]; through a second hop: the OEMol carries chain R's SEQRES
    pair, and the sequences are kept [no pair];
  - HIS/HIE through an OEMol: `label_comp_id` HIS [HIE];
  - the residue at the `ALA1` position renamed to VAL: `label_comp_id` VAL
    and the sequences kept [the same];
  - every other molecule without recorded names (the single-entity chain
    rule above is the one intended change for them), and files read and
    written without an OEMol: as 0.7.4.
- **Tests (gtest).** One per behaviour case through `to_oemol`,
  `from_oemol` and the writer (the HIS/HIE and single-entity `ALA1`
  fixtures built in the test, multi-hop cases through the mmCIF writer and
  reader); the existing tests keep their results, except a test that pins
  section 10.5's known limit, which is updated to the new label ids.
- **Docs.** Section 10.5's known limit points here; `CHANGELOG.md` gains a
  Fixed entry under `[Unreleased]`; the three `BACKLOG.md` entries are
  removed and the empty file deleted (section 10.1 rules).

### 10.7 Performance round

Four speedups in oeio's own code, found by profiling a release build with
symbols (macOS `sample`). None changes behaviour; Decision 33 sets the bar
(byte-identical output on a fixed corpus) and section 5.4's perception order
stays. Baseline (2026-12-07, 0.7.5, Apple silicon), 1VQN (99,077 atoms,
4,238 `_struct_conn` rows): gemmi parse 35 ms, `read_block` 361 ms,
`to_oemol` 1,300 ms (OEChem perception about 80%, the header MMCIF block
about 15%), `from_oemol` 301 ms, `write_mmcif_block` 372 ms. 1CRN reads in
10.9 ms end to end, 1L2Y (38 models) in 76 ms.

- **Category lookup** (`find_table`, `cif_table.cpp`). Today every call
  copies and lowercases every tag of the block; on 1CRN that is 52% of
  `read_block`, and the four loops over a block's categories call it once
  per category. The function keeps its signature and its scan of the
  block's items. A tag matches when it is at least as long as the prefix
  (`lower(category) + "."`) and each of the prefix's characters equals
  `std::tolower` of the tag's character at that position (the transform
  `lower()` applies); only a matching tag is lowercased and its item name
  stored. A tag equal to the prefix (`_struct.`) still matches with an empty
  item name, as today. The columns, row counts and `category` of every
  table are unchanged (Decision 34).
- **Connection ids** (`conn_id`, `mmcif_carriers.cpp`). `conn_id(c, i)` counts
  the connections of `c[i]`'s type up to `i`, so building every id is
  quadratic; it runs in the reader, the header block, `from_oemol` and the
  writer, about 150 ms per cycle on 1VQN. A new
  `std::vector<std::string> conn_ids(const std::vector<Connection>&)` returns
  every id in one pass with a per-type counter; `conn_rows` uses it. The
  reader (`read_connections`), which names each connection as it appends
  it, keeps a per-type counter in its loop. `conn_id` stays for other
  callers, and each id equals what `conn_id` returns.
- **Table cells** (`Table`, `cif_table.h/.cpp`; the `_atom_site` loop of
  `mmcif_read.cpp`).
  - Inside `num`, `integer` and `str`: a cell that is not a null marker and
    does not start with `'`, `"` or `;` is used as the text directly (gemmi's
    `as_string` returns it unchanged); any other non-null cell goes through
    `as_string` once. The `raw`/`raw_literal` round trip `num` and `integer`
    take today is dropped, since `raw_literal(literal_raw(t))` is `t` for
    every `t`. Parsing (`strtod`, `strtol`), the range and finiteness checks
    and the error messages are unchanged.
  - A column handle: `Table::column(item)` returns a `Table::Column` (the
    resolved item and column, or none for a missing column), and `raw`,
    `str`, `num` and `integer` gain overloads taking it, with the same results
    as the item-name forms. The `_atom_site` loop (and `required_coordinate`,
    `auth_or_label`) resolves its columns once before the row loop; no other
    caller changes. The error messages' item names stay the names the
    loop passes today.
- **Writer allocations** (`mmcif_write.cpp`).
  - `build_table` builds each column's full tag (`category + "." + item`)
    once, not once per cell, and its first pass reuses the spelling cache its
    second pass already keeps instead of lowercasing every item of every row.
  - `write_atom_site` builds its `_atom_site.*` item names once per call,
    outside the atom loop, for `name_token` and `cif_quote`.
  - `written_ids` finds a repeated serial by sorting a copy and comparing
    neighbours instead of building a `std::set`.
  - Numbers keep `snprintf` and its formats, and the block is still
    assembled in full before it is written.
- **Byte-identical corpus.** The check lives outside the repository in a
  cache directory, `<perf-dir>` (it reads files that are not in the
  repository and only serves this round):
  - `capture.cpp`, built with the build tree's include flags against its
    `liboeio.a`, takes an output directory and the corpus paths. For each
    file it writes into `<out>/<file name>/`: `structure.cif` (`read_text_file`,
    `MmcifDocument`, `read_block(0)`, `write_mmcif_block`); for model 0,
    `mmcif_block.cif` (the text `OEGetMMCIFData` returns after `to_oemol`),
    `title.txt`, `pdb_pairs.txt` (every pair, tag and value, in order),
    `atoms.txt` (per atom in order: name, element, formal charge, residue
    name, chain, residue number, insertion code, SubChainID, EntityID,
    SequenceID and coordinates printed with `%.17g`) and `bonds.txt` (begin
    and end atom index and order, in bond order); and `roundtrip.cif`
    (`from_oemol` of that molecule, then `write_mmcif_block`). A file that
    throws writes `error.txt` with the exception's message instead.
  - The corpus: the eight mmCIF fixtures of `tests/data/mmcif` (`1a14`,
    `1aho`, `1bna`, `1crn`, `1l2y`, `2buk`, `3htb` `.cif.gz` and
    `schrodinger_style.cif`) and four large structures outside the
    repository: `../ChimeraX/testdata/1vqn.cif`, `<pub-data>/5fqd.cif`,
    `<pub-data>/6xk9.cif` and `../oeselect/tests/assets/9Q03.cif`, where
    `<pub-data>` is a local data directory the controller names.
  - The baseline is captured once, from 0.7.5 (`aa16ce5`) before the first
    change, into `<perf-dir>/baseline/`. After each change the same tool,
    rebuilt against the changed library, writes `<perf-dir>/after/`, and
    `diff -r <perf-dir>/baseline <perf-dir>/after` must print nothing.
  - The four changes are the four bullets above, each its own task, in the
    order given. Assumption: the four large files stay at their paths,
    validate via a check that each exists before the baseline is captured.
- **Behaviour.** Every input reads and writes exactly as in 0.7.5. The
  error messages the changed code can raise stay word for word: `not a
  number` and `not an integer` (Table), `coordinate is null`
  (`required_coordinate`) and `non-finite` (the writer). The duplicate-item
  check (`oeio: duplicate item <tag> in block <name>`) is not touched.
- **Tests (gtest).** `find_table` on a block with mixed-case tags, a
  category that is a prefix of another (`_struct` and `_struct_conn`) and a
  tag with no item (`_struct.`, kept as an empty item name);
  `num`/`integer`/`str` on bare, single- and double-quoted, text-field and
  quoted-`?` cells, with the error message of each failing case; the column-handle overloads against the item-name
  forms, including a missing column and a row past a short column;
  `conn_ids` on interleaved types against `conn_id`; `written_ids` with
  and without repeated serials. Existing tests are not changed.
- **Measurement.** `<perf-dir>/driver.cpp` (the profiling driver, built
  like `capture.cpp` from a release build with `-O3 -g`) prints each
  phase's time for a file (read_text, parse, read_block, to_oemol,
  from_oemol, write_block). The baseline is measured at `aa16ce5`, with the
  baseline capture: `phases` run three times on 1VQN, 1CRN and 1L2Y, and the
  median of each phase per file recorded in this section. After the last
  task the same procedure runs on the changed library and its medians are
  recorded beside the baseline. A phase more than 10% slower than its
  baseline median is a finding for the final review. (The figures at the top
  of this section are the profiling run's and are not the comparison
  baseline.)
- **Baseline medians** (`aa16ce5`, three runs, ms):

  | File | read_text | parse | read_block | to_oemol | from_oemol | write_block |
  |---|---|---|---|---|---|---|
  | 1VQN | 3.0 | 43.0 | 370.0 | 1336.0 | 304.5 | 373.4 |
  | 1CRN | 0.1 | 0.2 | 7.2 | 2.8 | 6.6 | 2.1 |
  | 1L2Y | 0.9 | 3.2 | 22.5 | 2.7 | 4.9 | 1.5 |
- **After the round** (three runs, ms):

  | File | read_text | parse | read_block | to_oemol | from_oemol | write_block |
  |---|---|---|---|---|---|---|
  | 1VQN | 3.2 | 46.9 | 192.8 | 1278.7 | 254.5 | 270.2 |
  | 1CRN | 0.1 | 0.3 | 2.4 | 2.6 | 2.5 | 1.9 |
  | 1L2Y | 1.0 | 3.4 | 5.9 | 2.6 | 1.8 | 1.4 |
- **Phases over the threshold.** Two phases are more than 10% over their
  baseline medians: 1CRN parse (0.2 -> 0.3 ms) and 1L2Y read_text (0.9 ->
  1.0 ms). Both differ by one 0.1 ms rounding step of the driver, in code
  this round does not change (`read_text_file` and the gemmi parse in
  `MmcifDocument`'s constructor), and 1VQN parse moved +9% in the same run;
  the final review ruled them run-to-run noise, not regressions.
- **Suites.** After each task the full C++ suite (ctest) passes and the
  corpus check prints nothing. After the last task the full ctest and
  pytest suites both pass on the merged result.
- **Docs.** `CHANGELOG.md` gains a Changed entry under `[Unreleased]`
  naming the faster reading and writing of mmCIF.

## 11. Out of scope

- An oeio PDB reader/writer (the codec is the first piece of one).
- Regenerating REMARK 3/200/290/500, JRNL or REVDAT from real mmCIF
  categories (they round-trip via passthrough instead).
- Byte-level preservation of mmCIF layout (section 6.1 gives the
  value-level guarantee for metadata).
- Preserving columns of coordinate and template categories outside the
  written column set.
- Grouping models into conformers (`conf_test`).
- Anisotropic displacement parameters.
- Exposing `Structure` to Python.
- mmJSON and BinaryCIF.
