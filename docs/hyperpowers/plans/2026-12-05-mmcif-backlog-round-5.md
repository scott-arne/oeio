# mmCIF Fifth Backlog Round Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. A correction added during execution that alters one of the spec's decisions names it: `Correction (<date>), decision <N> (<title>):`.

**Spec:** docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md (section 10.5 and Decision 28, "SEQRES author names come from the block's scheme, by position")

**Goal:** A residue renamed in an OEMol at a label-variant position, and a three-character label variant, keep their sequences through `from_oemol`, because SEQRES author names come from the `_pdbx_poly_seq_scheme` rows the OEMol's MMCIF block already holds.

**Architecture:** Task 1 records the block's scheme rows as a position-keyed table on a new `Metadata` field that only `from_oemol` fills and that survives pass 2. Task 2 makes `author_names` take the recorded residue name at each unlabelled residue's label position (when the row's `mon_id` is the residue's sequence entry) before falling back to today's inference, threads the table to every caller, and adds the behaviour tests and docs.

**Tech Stack:** C++17, OpenEye OEChem, gemmi (CIF parsing), GoogleTest, CMake.

## Global Constraints

- Recorded table (spec 10.5): `from_oemol` reads the block's `_pdbx_poly_seq_scheme` rows into a table keyed by (`asym_id`, `seq_id`) giving the row's `mon_id` and `pdb_mon_id`; rows with an empty `asym_id`, a non-numeric or non-positive `seq_id`, an empty or null `mon_id` or `pdb_mon_id`, or a key already seen are skipped. It lives on a new `Metadata` field that only `from_oemol` fills: no reader sets it and no writer stores it. `clear_mapped_families` carries it over explicitly. `structures_equal` does not compare it, with a comment saying why.
- `author_names` (spec 10.5): a residue with `label_comp_id` maps as now. For a residue without one, with an entity id and a label sequence number within its entity's sequence, the author name is the recorded `pdb_mon_id` at its (`label_asym_id`, `label_seq_id`) when the table has a row there whose `mon_id` equals the residue's sequence entry, for entries of any length; the entry maps to it when the two differ. Without a usable row, the section 10.4 inference applies (entries longer than three characters, the residue's own name). Residues are visited in model order, first match per id (`std::map::emplace`) as now.
- Unchanged behaviour: files read from mmCIF or PDB, blocks and files written, the unedited round trip, and every existing test keep their results.
- C++ naming: classes and structs `PascalCase`, free functions `lower_snake_case`, constants `CAPITAL_SNAKE_CASE`, variables and fields `lower_snake_case`; doc comments in the file's existing `///` style; comments explain why.
- No tracked file may contain an absolute home-directory path. Build commands use the environment variables the controller supplies: `OPENEYE_ROOT`, `PYTHON`, `CMAKE_ARGS`. Never write their values into a file.
- Never stage `examples/01-Introduction.ipynb`. Never run `git add -A` or `git add .`; stage named paths only.
- Before every commit, run `git diff --cached | python3 ~/.claude/scripts/realval-scan.py` and expect `hits: 0`. Commit messages are plain conventional-commit lines with no trailers (no `Co-Authored-By`, no attribution).
- Build and test from the repository root. `build-mmcif` is configured; if `build-mmcif/CMakeCache.txt` is missing, configure once with `cmake -S . -B build-mmcif -DCMAKE_BUILD_TYPE=Release -DOPENEYE_ROOT="$OPENEYE_ROOT" -DPython3_EXECUTABLE="$PYTHON" -DOEIO_BUILD_TESTS=ON $CMAKE_ARGS`.
  - build: `cmake --build build-mmcif -j` (if test discovery times out and deletes `oeio_tests` on a build, rebuild once);
  - focused tests: `build-mmcif/tests/cpp/oeio_tests --gtest_filter='<pattern>'`;
  - C++ suite: `ctest --test-dir build-mmcif --output-on-failure`.
- Builds take minutes: use a 600000 ms tool timeout.
- **Merge-expected files:** `tests/cpp/structure/test_roundtrip.cpp`

## Grounding

- Naming and `Metadata` field docs: `include/oeio/structure/structure.h:213-275` (fields with `///` blocks saying who sets them and why, e.g. `labels_derived` at 257-267).
- `ParsedMetadata` accessor for an OEChem-block category: `src/structure/mmcif_carriers.h:421-425` (declaration and doc) and `src/structure/mmcif_read_meta.cpp:1740-1749` (`entity_atom_chains()`: `find_table`, `rows.str(row, item, "")`, which returns the default for a missing column or a null value, `src/structure/cif_table.h:42-47`).
- Integer parsing in the reader: `src/structure/mmcif_read_meta.cpp:666-704` (`read_scheme` uses `parse_int(seq_id, pos)` and rejects `pos < 1`).
- Metadata reset in pass 2: `src/structure/oemol_from.cpp:335-340` (`clear_mapped_families` keeps `entry_id` and `model_numbers_explicit` across `s.meta = Metadata()`).
- Equality: `src/structure/structure.cpp:346-352` (`eq(..., const Metadata&, ...)` lists compared fields with `OEIO_CMP`).
- Pass-2 decision: `src/structure/oemol_from.cpp:1196-1215` (`rederived`, then `block_records = to_pdb_records(s)`; `rederive_label_ids` can replace `s` wholesale, `oemol_from.cpp:854-871`).
- SEQRES name mapping: `src/structure/pdb_records_seq.cpp:269-300` (`author_names`), 359-397 (`split_shared_chain`), 404-466 (`assign_sequences`), 472-486 (`render_seqres`), 490-499 (`write_seq`), 501-537 (`read_seq` with its decode and render callbacks). All except `write_seq`/`read_seq` sit in the file's anonymous namespace.
- Accessor test shape: `tests/cpp/structure/test_mmcif_read_meta.cpp:1557-1563` (`TEST(MmcifMeta, EntityAtomChainsByEntity)`).
- Equality test shape: `tests/cpp/structure/test_structure.cpp:13-31` (`one_atom()`, `TEST(StructureEqual, ...)`).
- Round-trip test shape: `tests/cpp/structure/test_roundtrip.cpp:3953-3965` (`SchrodingerUneditedKeepsItsSequences`: fixture, `to_oemol`, `write_blocks({record_of(mol)})`, `poly_seq_rows`), 3970-3986 (renaming residues in an OEMol), 3990-4009 (rewriting PDB pairs), 668-673 (`written_after_pairs_pass`), and the fixture `variant_entity_sharing_chain_a_listed_first()` (built from a CIF literal, `PASSTHROUGH_COMPND` and `atom_site_with`).
- Error handling: none new. Every new path is a lookup that falls back to existing behaviour; no exceptions are added.


## Corrections

Correction (2026-12-05), decision 28 (SEQRES author names come from the block's scheme, by position): the final whole-branch review showed the scheme's `pdb_mon_id` is not the name the SEQRES pairs used (after one OEMol hop `label_comp_id` is written as the author name, so a three-character variant's pairs say HIS where the scheme says HIE; a source scheme may hold label names such as `ALA1`), and both cases lost sequences 0.7.3 kept. The user chose to replace it with decision 29 (The OEChem block records the SEQRES names its pairs used): `to_oemol` writes `_oeio_seqres_names` and `from_oemol` renders with exactly those names; spec section 10.5 is rewritten accordingly. Tasks 1 and 2 stand as executed; the final-review fix wave replaces the scheme table with the recorded names.

---

### Task 1: Record the block's scheme names

**Risk tier:** standard — multi-file data plumbing (public header, reader, equality, from_oemol) with no behaviour change on its own

**Depends on:** none

**Files:**
- Modify: `include/oeio/structure/structure.h` (new `SchemeName`, `SchemeNames` before `struct Metadata` at ~213; new field at the end of `Metadata`, after `molecule_title`)
- Modify: `src/structure/mmcif_carriers.h:421-425` (declare `scheme_names()` after `entity_atom_chains()`)
- Modify: `src/structure/mmcif_read_meta.cpp:1740-1749` (define `scheme_names()` after `entity_atom_chains()`)
- Modify: `src/structure/structure.cpp:346-352` (comment)
- Modify: `src/structure/oemol_from.cpp:335-340` (`clear_mapped_families`) and `~1210` (fill before `block_records`)
- Test: `tests/cpp/structure/test_mmcif_read_meta.cpp`, `tests/cpp/structure/test_structure.cpp`, `tests/cpp/structure/test_roundtrip.cpp`

**Interfaces:**
- Produces (Task 2 relies on these exact names):
  - `struct SchemeName { std::string mon_id; std::string pdb_mon_id; };` with `bool operator==(const SchemeName&, const SchemeName&)`, in namespace `oeio::structure`, header `oeio/structure/structure.h`;
  - `using SchemeNames = std::map<std::pair<std::string, int>, SchemeName>;` keyed by (`asym_id`, `seq_id`);
  - `SchemeNames Metadata::scheme_names;`
  - `SchemeNames ParsedMetadata::scheme_names() const;`

**Mirror:** `src/structure/mmcif_read_meta.cpp:1740-1749` for the accessor; `tests/cpp/structure/test_mmcif_read_meta.cpp:1557-1563` for its test.

- [ ] **Step 1: Write the failing tests**

In `tests/cpp/structure/test_mmcif_read_meta.cpp`, after `TEST(MmcifMeta, EntityAtomChainsByEntity)`:

```cpp
/// Rows the accessor skips: a null pdb_mon_id, a non-numeric or non-positive
/// seq_id, a null asym_id, a null or empty mon_id, and a repeated key (the
/// first row wins).
TEST(MmcifMeta, SchemeNamesByPosition) {
    const std::string text =
        "data_t\nloop_\n_pdbx_poly_seq_scheme.asym_id\n_pdbx_poly_seq_scheme.seq_id\n"
        "_pdbx_poly_seq_scheme.mon_id\n_pdbx_poly_seq_scheme.pdb_mon_id\n"
        "A 1 ALA1 ALA\nA 2 GLY GLY\nA 3 SER1 ?\nA x CYS CYS\nA 0 CYS CYS\n. 4 CYS CYS\n"
        "A 5 ? CYS\nA 6 '' CYS\nA 1 ALA1 VAL\nB 1 HIS HIE\n";
    EXPECT_EQ(ParsedMetadata(text).scheme_names(),
              (SchemeNames{{{"A", 1}, SchemeName{"ALA1", "ALA"}},
                           {{"A", 2}, SchemeName{"GLY", "GLY"}},
                           {{"B", 1}, SchemeName{"HIS", "HIE"}}}));
    EXPECT_TRUE(ParsedMetadata("data_t\n_entry.id x\n").scheme_names().empty());
}
```

In `tests/cpp/structure/test_structure.cpp`, after `TEST(StructureEqual, CoordinatesWithinWrittenPrecisionAreEqual)`:

```cpp
/// No serialization carries the scheme names, so comparing them would make
/// a Structure differ from its own round trip (spec 10.5).
TEST(StructureEqual, SchemeNamesAreNotCompared) {
    Structure b = one_atom();
    b.meta.scheme_names[{"A", 1}] = SchemeName{"ALA1", "ALA"};
    EXPECT_TRUE(structures_equal(one_atom(), b));
}
```

In `tests/cpp/structure/test_roundtrip.cpp`, after `TEST(Roundtrip, SchrodingerSeqresRemovalIsAnEdit)`:

```cpp
/// from_oemol keeps the block's scheme names: the residue names the SEQRES
/// pairs were written with, by label position (spec 10.5).
TEST(Roundtrip, FromOemolRecordsSchemeNames) {
    const Structure s = MmcifDocument(
        oeio::structure::read_text_file(oeio::test::fixture_path("schrodinger_style.cif")), "s").read_block(0);
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    const SchemeNames names = from_oemol(mol).meta.scheme_names;
    ASSERT_EQ(names.count({"A", 1}), 1u);
    EXPECT_EQ(names.at({"A", 1}), (SchemeName{"ALA1", "ALA"}));
    ASSERT_EQ(names.count({"B", 3}), 1u);
    EXPECT_EQ(names.at({"B", 3}), (SchemeName{"SER1", "SER"}));
}

/// Pass 2 resets the metadata, but the scheme names survive it, so SEQRES
/// read there still renders under them (spec 10.5).
TEST(Roundtrip, PairsPassKeepsSchemeNames) {
    const Structure s = MmcifDocument(
        oeio::structure::read_text_file(oeio::test::fixture_path("schrodinger_style.cif")), "s").read_block(0);
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    OEChem::OEAddPDBData(mol, "REMARK", "  99 FORCES THE PAIRS PASS");
    const SchemeNames names = from_oemol(mol).meta.scheme_names;
    ASSERT_EQ(names.count({"A", 1}), 1u);
    EXPECT_EQ(names.at({"A", 1}), (SchemeName{"ALA1", "ALA"}));
}
```

- [ ] **Step 2: Run them to see them fail**

Run: `cmake --build build-mmcif -j`
Expected: compile errors naming `SchemeNames`, `SchemeName`, `scheme_names`.

- [ ] **Step 3: Add the types and the field**

In `include/oeio/structure/structure.h`, immediately before `struct Metadata {` (add `#include <map>` and `#include <utility>` to the includes if they are not there):

```cpp
/// One `_pdbx_poly_seq_scheme` row of an OEChem MMCIF block (spec 10.5).
struct SchemeName {
    std::string mon_id;      ///< the sequence entry at the row's label position
    std::string pdb_mon_id;  ///< the residue's name when the block was written
};

inline bool operator==(const SchemeName& a, const SchemeName& b) {
    return a.mon_id == b.mon_id && a.pdb_mon_id == b.pdb_mon_id;
}

/// (asym_id, seq_id) -> the scheme row at that label position.
using SchemeNames = std::map<std::pair<std::string, int>, SchemeName>;
```

At the end of `struct Metadata`, after `molecule_title`:

```cpp
    /// Set by from_oemol from the MMCIF block's `_pdbx_poly_seq_scheme`
    /// (ParsedMetadata::scheme_names): the residue names the block and the
    /// SEQRES pairs were written with, by label position. SEQRES rendering
    /// uses them for residues without label_comp_id, so a residue renamed in
    /// the OEMol does not change the SEQRES the block renders (spec 10.5).
    /// No reader sets it and no writer stores it; structures_equal ignores it.
    SchemeNames scheme_names;
```

- [ ] **Step 4: Add the accessor**

In `src/structure/mmcif_carriers.h`, after the `entity_atom_chains()` declaration:

```cpp
    /// \brief (asym_id, seq_id) -> mon_id and pdb_mon_id of the block's
    /// `_pdbx_poly_seq_scheme` rows (spec 10.5). Rows with an empty asym_id,
    /// a seq_id that is not a positive integer, an empty or null mon_id or
    /// pdb_mon_id, or a key already seen are left out. Empty for a block
    /// without the category.
    SchemeNames scheme_names() const;
```

In `src/structure/mmcif_read_meta.cpp`, after `ParsedMetadata::entity_atom_chains()`:

```cpp
SchemeNames ParsedMetadata::scheme_names() const {
    if (impl_->doc.blocks.empty()) return {};
    const Table rows = find_table(impl_->doc.blocks[0], "_pdbx_poly_seq_scheme");
    SchemeNames out;
    for (std::size_t row = 0; row < rows.rows(); ++row) {
        const std::string asym_id = rows.str(row, "asym_id", "");
        const std::string mon_id = rows.str(row, "mon_id", "");
        const std::string pdb_mon_id = rows.str(row, "pdb_mon_id", "");
        int seq_id = 0;
        if (asym_id.empty() || mon_id.empty() || pdb_mon_id.empty() ||
            !parse_int(rows.str(row, "seq_id", ""), seq_id) || seq_id < 1)
            continue;
        out.emplace(std::make_pair(asym_id, seq_id), SchemeName{mon_id, pdb_mon_id});
    }
    return out;
}
```

If `parse_int` is not visible at that point of the file (it is used by `read_scheme` at ~684), use the same helper `read_scheme` uses; do not add a second integer parser.

- [ ] **Step 5: Exclude the field from equality**

In `src/structure/structure.cpp`, inside `eq(const std::string& path, const Metadata& a, const Metadata& b, std::string* why)`, after the `OEIO_CMP` lines and before `return true;`:

```cpp
    // scheme_names is not compared: no serialization carries it, so a
    // Structure would differ from its own round trip (spec 10.5).
```

- [ ] **Step 6: Fill it in from_oemol and keep it through pass 2**

In `src/structure/oemol_from.cpp`, `clear_mapped_families`:

```cpp
    const std::string entry_id = s.meta.entry_id;
    const bool explicit_models = s.meta.model_numbers_explicit;
    // SEQRES read in pass 2 still renders under the names the block
    // recorded (spec 10.5).
    SchemeNames scheme_names = std::move(s.meta.scheme_names);
    s.meta = Metadata();
    s.meta.entry_id = entry_id;
    s.meta.model_numbers_explicit = explicit_models;
    s.meta.scheme_names = std::move(scheme_names);
```

In `from_oemol`, immediately before `std::vector<PdbRecord> block_records;`:

```cpp
    // The names the block's scheme recorded, for SEQRES rendering from here
    // on (spec 10.5). Set after rederive_label_ids, which can replace s.
    if (parsed) s.meta.scheme_names = parsed->scheme_names();
```

- [ ] **Step 7: Run the new tests**

Run: `cmake --build build-mmcif -j && build-mmcif/tests/cpp/oeio_tests --gtest_filter='MmcifMeta.SchemeNamesByPosition:StructureEqual.SchemeNamesAreNotCompared:Roundtrip.FromOemolRecordsSchemeNames:Roundtrip.PairsPassKeepsSchemeNames'`
Expected: 4 tests PASS. Check that `PairsPassKeepsSchemeNames` fails with the two `clear_mapped_families` lines that carry the table removed (restore them afterwards and confirm `git diff` shows only your intended changes); report the result.

- [ ] **Step 8: Run the C++ suite**

Run: `ctest --test-dir build-mmcif --output-on-failure`
Expected: all pass (one timing test may be skipped).

- [ ] **Step 9: Commit**

```bash
git add include/oeio/structure/structure.h src/structure/mmcif_carriers.h src/structure/mmcif_read_meta.cpp src/structure/structure.cpp src/structure/oemol_from.cpp tests/cpp/structure/test_mmcif_read_meta.cpp tests/cpp/structure/test_structure.cpp tests/cpp/structure/test_roundtrip.cpp
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "feat: record the OEMol block's scheme names in from_oemol"
```

---

### Task 2: Render SEQRES under the recorded names

**Risk tier:** high — changes which SEQRES the pass-2 decision sees and which sequences `from_oemol` keeps or passes through as text; a wrong rule silently drops or rewrites sequences in written files

**Depends on:** Task 1

**Files:**
- Modify: `src/structure/pdb_records_seq.cpp:269-300` (`author_names`), 359-397 (`split_shared_chain`), 404-466 (`assign_sequences`), 472-486 (`render_seqres`), 490-499 (`write_seq`), 501-537 (`read_seq`)
- Modify: `CHANGELOG.md` (new `[Unreleased]` section above `## [0.7.3] - 2026-12-05`)
- Delete: `BACKLOG.md` (its one entry is resolved; spec 10.1 rules)
- Test: `tests/cpp/structure/test_roundtrip.cpp`

**Interfaces:**
- Consumes: `SchemeName`, `SchemeNames`, `Metadata::scheme_names` from Task 1.
- Produces (file-internal, anonymous namespace):
  - `std::map<std::string, std::string> author_names(const std::vector<Model>& models, const std::vector<Entity>& entities, const SchemeNames& recorded);`
  - `bool split_shared_chain(const SeqresBlock& b, const std::vector<std::size_t>& owners, const std::vector<Model>& models, const SequenceHints& hints, const SchemeNames& recorded, std::vector<Entity>& entities, std::vector<bool>& assigned);`
  - `bool assign_sequences(const std::vector<SeqresBlock>& blocks, const std::vector<Model>& models, std::vector<Entity>& entities, const SequenceHints& hints, const SchemeNames& recorded);`
  - `void render_seqres(const std::vector<Entity>& entities, const std::vector<Model>& models, const SchemeNames& recorded, std::vector<PdbRecord>& out);`

**Mirror:** `tests/cpp/structure/test_roundtrip.cpp:3970-3986` (renaming residues in an OEMol) and 3990-4009 (rewriting PDB pairs).

Assumption (spec 10.5): residues of a molecule written by `to_oemol` carry `label_asym_id` and `label_seq_id` at the pass-2 decision. Validated by `SchrodingerRenamedVariantResidueKeepsSequences` in Step 4: if it still fails after Step 3 because the lookup misses (a residue without `label_asym_id`), STOP and report BLOCKED with what the residues carry; do not key the table differently on your own.

- [ ] **Step 1: Write the tests**

In `tests/cpp/structure/test_roundtrip.cpp`, after `TEST(Roundtrip, PairsPassKeepsSchemeNames)` (Task 1):

```cpp
/// The Schrodinger fixture as read, and the same through to_oemol.
Structure schrodinger_structure() {
    return MmcifDocument(oeio::structure::read_text_file(oeio::test::fixture_path("schrodinger_style.cif")),
                         "s").read_block(0);
}

/// Renames every residue of \p mol called \p from to \p to.
void rename_residues(OEChem::OEMolBase& mol, const std::string& from, const std::string& to) {
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue r = OEChem::OEAtomGetResidue(atom);
        if (std::string(r.GetName()) != from) continue;
        r.SetName(to);
        OEChem::OEAtomSetResidue(atom, r);
    }
}

/// Replaces \p from with \p to in every SEQRES pair of \p mol.
void edit_seqres(OEChem::OEMolBase& mol, const std::string& from, const std::string& to) {
    std::vector<std::pair<std::string, std::string>> pairs;
    for (OESystem::OEIter<OEChem::OEPDBDataPair> p = OEChem::OEGetPDBDataPairs(mol); p; ++p) {
        std::string value = p->GetValue();
        if (std::string(p->GetTag()) == "SEQRES") {
            for (std::size_t at = value.find(from); at != std::string::npos; at = value.find(from, at + to.size()))
                value.replace(at, from.size(), to);
        }
        pairs.emplace_back(p->GetTag(), value);
    }
    OEChem::OEClearPDBData(mol);
    for (const auto& [tag, value] : pairs) OEChem::OEAddPDBData(mol, tag, value);
}

/// \p block without its `_pdbx_poly_seq_scheme` loop (it ends at the next
/// `#` line the writer prints after every table).
std::string without_scheme(std::string block) {
    const std::size_t start = block.find("loop_\n_pdbx_poly_seq_scheme.");
    if (start == std::string::npos) return block;
    const std::size_t end = block.find("\n#\n", start);
    block.erase(start, end == std::string::npos ? std::string::npos : end + 3 - start);
    return block;
}

/// The backlog case: the residue at the ALA1 position renamed in the OEMol
/// (ALA to VAL), pairs untouched. The block's scheme still names ALA there,
/// so the block renders the pairs' SEQRES, pass 2 does not run, and the
/// sequences come back as read (spec 10.5).
TEST(Roundtrip, SchrodingerRenamedVariantResidueKeepsSequences) {
    const std::string source = oeio::structure::read_text_file(oeio::test::fixture_path("schrodinger_style.cif"));
    OEChem::OEGraphMol mol;
    to_oemol(schrodinger_structure(), 0, mol);
    rename_residues(mol, "ALA", "VAL");
    const std::string text = write_blocks({record_of(mol)});
    EXPECT_EQ(poly_seq_rows(text), poly_seq_rows(source)) << text;
    EXPECT_EQ(text.find("SEQRES"), std::string::npos) << text;
}

/// The same rename with pass 2 forced: chain R splits and both entities keep
/// their sequences.
TEST(Roundtrip, SchrodingerRenamedVariantResidueKeepsSequencesInPass2) {
    const Structure s = schrodinger_structure();
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    rename_residues(mol, "ALA", "VAL");
    OEChem::OEAddPDBData(mol, "REMARK", "  99 FORCES THE PAIRS PASS");
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_EQ(sequences_of(back), sequences_of(s)) << text;
}

/// A SEQRES pair edited at a variant position is still an edit: the shared
/// chain cannot be split, so it passes through as text.
TEST(Roundtrip, SchrodingerEditedVariantSeqresIsAnEdit) {
    OEChem::OEGraphMol mol;
    to_oemol(schrodinger_structure(), 0, mol);
    edit_seqres(mol, "ALA", "VAL");
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_TRUE(sequences_of(back).empty()) << text;
    EXPECT_NE(text.find("SEQRES"), std::string::npos) << text;
}

/// The residue and its SEQRES pair renamed alike read as a pair edit (0.7.3
/// kept the block's sequence and dropped the edited SEQRES; spec 10.5 makes
/// this change on purpose).
TEST(Roundtrip, SchrodingerResidueAndSeqresRenamedAlikeIsAnEdit) {
    OEChem::OEGraphMol mol;
    to_oemol(schrodinger_structure(), 0, mol);
    rename_residues(mol, "ALA", "VAL");
    edit_seqres(mol, "ALA", "VAL");
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_TRUE(sequences_of(back).empty()) << text;
    EXPECT_NE(text.find("SEQRES"), std::string::npos) << text;
}

/// A block without the scheme keeps the section 10.4 inference, so the
/// rename loses the shared chain's sequences, as in 0.7.3.
TEST(Roundtrip, BlockWithoutSchemeKeepsTheResidueInference) {
    OEChem::OEGraphMol mol;
    to_oemol(schrodinger_structure(), 0, mol);
    const std::string block = without_scheme(OEChem::OEGetMMCIFData(mol));
    ASSERT_EQ(block.find("_pdbx_poly_seq_scheme"), std::string::npos) << block;
    OEChem::OESetMMCIFData(mol, block);
    rename_residues(mol, "ALA", "VAL");
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_TRUE(sequences_of(back).empty()) << text;
    EXPECT_NE(text.find("SEQRES"), std::string::npos) << text;
}

/// A scheme row whose mon_id is not the sequence entry at its position
/// (a stale or foreign scheme) is not used: with the residue renamed, the
/// molecule behaves as 0.7.3.
TEST(Roundtrip, MismatchedSchemeRowIsNotUsed) {
    OEChem::OEGraphMol mol;
    to_oemol(schrodinger_structure(), 0, mol);
    std::string block = OEChem::OEGetMMCIFData(mol);
    const std::size_t at = block.find("A 1 1 ALA1 ");
    ASSERT_NE(at, std::string::npos) << block;
    block.replace(at, 11, "A 1 1 ALA2 ");
    OEChem::OESetMMCIFData(mol, block);
    rename_residues(mol, "ALA", "VAL");
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_TRUE(sequences_of(back).empty()) << text;
    EXPECT_NE(text.find("SEQRES"), std::string::npos) << text;
}

/// Entity 1 (sequence HIS, its residue named HIE, Amber style) and entity 2
/// (GLY) share author chain A, so one SEQRES block holds both.
std::string three_character_variant_sharing_chain_a() {
    return std::string(R"(data_t
loop_
_entity.id
_entity.type
_entity.pdbx_description
1 polymer 'FIRST'
2 polymer 'SECOND'
loop_
_entity_poly.entity_id
_entity_poly.type
_entity_poly.pdbx_strand_id
1 'polypeptide(L)' A
2 'polypeptide(L)' A
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 HIS
2 1 GLY
)") + PASSTHROUGH_COMPND +
           atom_site_with("ATOM   1 N N  . HIS A 1 1 ? 0.000 0.000 0.000 1.00 10.00 ? 1 HIE A N  1\n"
                          "ATOM   2 C CA . HIS A 1 1 ? 1.458 0.000 0.000 1.00 10.00 ? 1 HIE A CA 1\n"
                          "ATOM   3 N N  . GLY B 2 1 ? 5.000 0.000 0.000 1.00 10.00 ? 2 GLY A N  1\n"
                          "ATOM   4 C CA . GLY B 2 1 ? 6.458 0.000 0.000 1.00 10.00 ? 2 GLY A CA 1\n");
}

/// A three-character label variant (HIS labelled, HIE author) on a shared
/// chain, unedited: the scheme maps it, pass 2 does not run, and both
/// sequences are kept (section 10.4's known limit, lifted in 10.5).
TEST(Roundtrip, ThreeCharacterVariantOnSharedChainKeepsSequences) {
    const Structure s = MmcifDocument(three_character_variant_sharing_chain_a(), "t").read_block(0);
    const std::map<std::string, std::vector<std::string>> before = sequences_of(s);
    ASSERT_EQ(before, (std::map<std::string, std::vector<std::string>>{{"1", {"HIS"}}, {"2", {"GLY"}}}));
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_EQ(sequences_of(back), before) << text;
    EXPECT_EQ(text.find("SEQRES"), std::string::npos) << text;
}
```

`PASSTHROUGH_COMPND`, `atom_site_with`, `poly_seq_rows`, `sequences_of`, `record_of` and `write_blocks` already exist in this file; if one of them is declared below your insertion point, move your block below its definition rather than duplicating it.

- [ ] **Step 2: Run them to see which fail**

Run: `cmake --build build-mmcif -j && build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.SchrodingerRenamedVariant*:Roundtrip.SchrodingerEditedVariantSeqresIsAnEdit:Roundtrip.SchrodingerResidueAndSeqresRenamedAlikeIsAnEdit:Roundtrip.BlockWithoutSchemeKeepsTheResidueInference:Roundtrip.MismatchedSchemeRowIsNotUsed:Roundtrip.ThreeCharacterVariantOnSharedChainKeepsSequences'`
Expected before the fix: FAIL `SchrodingerRenamedVariantResidueKeepsSequences`, `SchrodingerRenamedVariantResidueKeepsSequencesInPass2`, `SchrodingerResidueAndSeqresRenamedAlikeIsAnEdit`, `ThreeCharacterVariantOnSharedChainKeepsSequences`; PASS (pins of unchanged behaviour) `SchrodingerEditedVariantSeqresIsAnEdit`, `BlockWithoutSchemeKeepsTheResidueInference`, `MismatchedSchemeRowIsNotUsed`. If the split differs, STOP and report what each test printed before changing production code.

- [ ] **Step 3: Use the recorded names in author_names and thread them through**

In `src/structure/pdb_records_seq.cpp`, replace `author_names` and its doc comment:

```cpp
/// SEQRES names a residue by its author name, so a label component variant
/// (Schrodinger's "ALA1") maps to the author name its residues in models[0]
/// carry; any other id is written as is. from_oemol renders the block's
/// records to decide whether pass 2 runs before residues carry
/// label_comp_id, so a residue without one takes the name \p recorded (the
/// block's `_pdbx_poly_seq_scheme`) gives its label position, when that row
/// names the same sequence entry: those are the names the SEQRES pairs were
/// written with, which a residue renamed in the OEMol does not change (spec
/// 10.5). Without such a row, an entry longer than three characters, which
/// SEQRES cannot hold, maps to the residue's own name, so a residue renamed
/// after reading still reads as an edit (spec 10.4).
std::map<std::string, std::string> author_names(const std::vector<Model>& models,
                                                const std::vector<Entity>& entities,
                                                const SchemeNames& recorded) {
    std::map<std::string, std::string> names;
    if (models.empty()) return names;
    std::map<std::string, const Entity*> by_id;
    for (const Entity& e : entities) by_id.emplace(e.id, &e);
    for (const Chain& c : models[0].chains) {
        for (const Residue& r : c.residues) {
            if (!r.label_comp_id.empty()) {
                if (r.label_comp_id != r.name) names.emplace(r.label_comp_id, r.name);
                continue;
            }
            if (r.entity_id.empty() || !r.label_seq_id) continue;
            const auto e = by_id.find(r.entity_id);
            if (e == by_id.end()) continue;
            const std::vector<std::string>& sequence = e->second->sequence;
            const int n = *r.label_seq_id;
            if (n < 1 || n > static_cast<int>(sequence.size())) continue;
            const std::string& id = sequence[static_cast<std::size_t>(n - 1)];
            const auto row = recorded.find({r.label_asym_id, n});
            if (row != recorded.end() && row->second.mon_id == id) {
                if (row->second.pdb_mon_id != id) names.emplace(id, row->second.pdb_mon_id);
                continue;
            }
            if (id.size() > 3 && id != r.name) names.emplace(id, r.name);
        }
    }
    return names;
}
```

`split_shared_chain`: add the parameter after `hints` and pass it on:

```cpp
bool split_shared_chain(const SeqresBlock& b, const std::vector<std::size_t>& owners,
                        const std::vector<Model>& models, const SequenceHints& hints,
                        const SchemeNames& recorded, std::vector<Entity>& entities,
                        std::vector<bool>& assigned) {
```

and inside it `const std::map<std::string, std::string> names = author_names(models, hinted, recorded);`.

`assign_sequences`: add the parameter last:

```cpp
bool assign_sequences(const std::vector<SeqresBlock>& blocks, const std::vector<Model>& models,
                      std::vector<Entity>& entities, const SequenceHints& hints,
                      const SchemeNames& recorded) {
```

and inside it `if (!split_shared_chain(b, owners, models, hints, recorded, entities, assigned)) return false;` and `if (mapped_names(entities[owner].sequence, author_names(models, entities, recorded)) != b.names)`.

`render_seqres`:

```cpp
void render_seqres(const std::vector<Entity>& entities, const std::vector<Model>& models,
                   const SchemeNames& recorded, std::vector<PdbRecord>& out) {
    const std::map<std::string, std::string> names = author_names(models, entities, recorded);
```

(the rest of the body unchanged). `write_seq`: `render_seqres(s.entities, s.models, s.meta.scheme_names, out);`. `read_seq`'s callbacks:

```cpp
        const auto decode = [&s, &hints](const std::vector<PdbRecord>& group) {
            std::optional<std::vector<Entity>> entities(s.entities);
            const std::optional<std::vector<SeqresBlock>> blocks = parse_seqres(group);
            if (!blocks || !assign_sequences(*blocks, s.models, *entities, hints, s.meta.scheme_names))
                entities.reset();
            return entities;
        };
        const auto render = [&s](const std::vector<Entity>& entities, std::vector<PdbRecord>& out) {
            render_seqres(entities, s.models, s.meta.scheme_names, out);
        };
```

Update the doc comment of `split_shared_chain` where it says "each mapped to its author name" only if it no longer reads true; no other comment changes.

- [ ] **Step 4: Run the new tests**

Run: `cmake --build build-mmcif -j && build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.SchrodingerRenamedVariant*:Roundtrip.SchrodingerEditedVariantSeqresIsAnEdit:Roundtrip.SchrodingerResidueAndSeqresRenamedAlikeIsAnEdit:Roundtrip.BlockWithoutSchemeKeepsTheResidueInference:Roundtrip.MismatchedSchemeRowIsNotUsed:Roundtrip.ThreeCharacterVariantOnSharedChainKeepsSequences'`
Expected: 7 tests PASS. (This validates the plan's Assumption; see the BLOCKED rule above.)

- [ ] **Step 5: Run the focused and full C++ suites**

Run: `build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.*:PdbSeq.*:MmcifMeta.*:StructureEqual.*'`, then `ctest --test-dir build-mmcif --output-on-failure`
Expected: all pass (one timing test may be skipped). `RenamedResidueIsNotTakenForAVariant` and the round-4 Schrodinger and shared-chain tests must pass unchanged.

- [ ] **Step 6: CHANGELOG and BACKLOG**

In `CHANGELOG.md`, insert above `## [0.7.3] - 2026-12-05`:

```markdown
## [Unreleased]

### Fixed

- **Label variants keep their sequences when a residue is renamed in an
  OEMol.** Renaming a residue at a position whose sequence entry is a label
  variant (a Schrodinger `ALA1` residue renamed from ALA to VAL) lost every
  sequence on a chain shared by several entities, and a three-character
  label variant (an Amber-style HIE whose label id is HIS) lost them on a
  shared chain even with no edit. SEQRES names now come from the
  `_pdbx_poly_seq_scheme` rows of the OEMol's MMCIF block, which molecules
  written by 0.7.3 and earlier carry too, so the sequences come back as
  read. A SEQRES pair edited in the OEMol still counts as an edit, also when
  the residue was renamed the same way (previously the edited SEQRES was
  dropped).

```

Delete `BACKLOG.md` (`git rm BACKLOG.md`): its one entry, "Renaming a residue at a label-variant position loses the shared chain's sequences", is resolved, and an empty backlog file is deleted (spec 10.1).

- [ ] **Step 7: Commit**

```bash
git add src/structure/pdb_records_seq.cpp tests/cpp/structure/test_roundtrip.cpp CHANGELOG.md
git rm -q BACKLOG.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "fix: render SEQRES under the scheme names an OEMol block recorded"
```
