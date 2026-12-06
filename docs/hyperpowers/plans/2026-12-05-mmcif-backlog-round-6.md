# mmCIF Sixth Backlog Round Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. A correction added during execution that alters one of the spec's decisions names it: `Correction (<date>), decision <N> (<title>):`.

**Spec:** docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md (section 10.6 and Decisions 30-32)

**Goal:** Resolve the three `BACKLOG.md` entries: pass 2 keeps a single-entity chain's label variants, an edited SEQRES the recorded names cannot reproduce is read as 0.7.3 read it, and an unedited polymer residue gets its label variant back as `label_comp_id`.

**Architecture:** Task 1 changes SEQRES reading in pass 2 (`src/structure/pdb_records_seq.cpp`): the single-owner branch of `assign_sequences` takes the entity's hint on an exact unedited match, and `read_seq` retries a SEQRES group without the recorded names when it does not reproduce with them. Task 2 changes `assign_components` (`src/structure/oemol_from.cpp`) so an unedited polymer residue's `label_comp_id` is its sequence entry, checked against the recorded names.

**Tech Stack:** C++17, OpenEye OEChem, gemmi (CIF parsing), GoogleTest, CMake.

## Global Constraints

- Single-entity chains (spec 10.6): in `assign_sequences`, a SEQRES block whose chain one existing entity lists, read for the first time, takes that entity's hinted sequence when the block's names equal the hint mapped through `author_names` over the entities with their hints; otherwise the block's names, as now. The relaxed branch (owner already assigned) and the branches for entities created from SEQRES are unchanged; without hints nothing changes.
- Fallback (spec 10.6): in `read_seq`, when the SEQRES group, decoded and rendered with the recorded names, does not reproduce its records and the recorded names are non-empty, the group is decoded and rendered again with an empty table and no hints; if that reproduces, `s.meta.seqres_names` is cleared and the second decode is the result; otherwise the group passes through as text, as now. The fallback runs only when the first attempt fails.
- Label ids (spec 10.6, Decision 32): in `assign_components`, a polymer residue that keeps its name today (`keeps_auth_name`), with an entity id and a label sequence number within its entity's sequence, whose sequence entry differs from its name, gets the entry as `label_comp_id` (component found or added under it) when the recorded names map the entry to the residue's name; otherwise its name, as now. Molecules without recorded names keep today's label ids.
- Unchanged: files read and written without an OEMol, every round-4 and round-5 test (spec 10.4 and 10.5 behaviour lists), and every other molecule without recorded names except the single-entity chain rule.
- Each `BACKLOG.md` entry is removed in the commit that resolves it, and the file is deleted once it is empty (spec 10.1 rules).
- C++ naming: classes and structs `PascalCase`, free functions `lower_snake_case`, constants `CAPITAL_SNAKE_CASE`, variables and fields `lower_snake_case`; doc comments in the file's existing `///` style; comments explain why.
- No tracked file may contain an absolute home-directory path. Build commands use the environment variables the controller supplies: `OPENEYE_ROOT`, `PYTHON`, `CMAKE_ARGS`. Never write their values into a file.
- Never stage `examples/01-Introduction.ipynb`. Never run `git add -A` or `git add .`; stage named paths only.
- Before every commit, run `git diff --cached | python3 ~/.claude/scripts/realval-scan.py` and expect `hits: 0`. Commit messages are plain conventional-commit lines with no trailers (no `Co-Authored-By`, no attribution).
- Build and test from the repository root; `build-mmcif` is configured (if `build-mmcif/CMakeCache.txt` is missing: `cmake -S . -B build-mmcif -DCMAKE_BUILD_TYPE=Release -DOPENEYE_ROOT="$OPENEYE_ROOT" -DPython3_EXECUTABLE="$PYTHON" -DOEIO_BUILD_TESTS=ON $CMAKE_ARGS`).
  - build: `cmake --build build-mmcif -j` (if test discovery times out and deletes `oeio_tests`, rebuild once);
  - focused tests: `build-mmcif/tests/cpp/oeio_tests --gtest_filter='<pattern>'`;
  - C++ suite: `ctest --test-dir build-mmcif --output-on-failure`.
- Builds take minutes: use a 600000 ms tool timeout.
- An existing test whose expectation changes is reported by name with the reason; only a test that pins behaviour spec 10.6 changes (the 0.7.4 column of its Behaviour list, or section 10.5's known limit) may be updated, in the task that changes it.
- **Merge-expected files:** `tests/cpp/structure/test_roundtrip.cpp`, `CHANGELOG.md`, `BACKLOG.md`

## Grounding

- SEQRES assignment: `src/structure/pdb_records_seq.cpp:375-413` (`split_shared_chain`: hinted copy of the entities, `author_names(models, hinted, recorded)`, `mapped_names`), 416-482 (`assign_sequences`, single-owner branch at ~428-438), 526-560 (`read_seq`: decode and render lambdas passed to `map_or_pass`).
- Reproduce check: `src/structure/pdb_records_internal.h:40-58` (`map_or_pass` decodes, renders, accepts on `reproduces(group, rendered)`, else appends the group to `s.extra_pdb_records`).
- Label ids: `src/structure/oemol_from.cpp:976-990` (`keeps_auth_name`, `find_or_add_component`), 1041-1070 (`assign_components`, polymer branch `if (polymer_names.count(r.name) != 0)`), 1306-1311 (`assign_label_ids` then `assign_components`, `s.meta.seqres_names` still set).
- Recorded names: `include/oeio/structure/structure.h` `Metadata::seqres_names` (label id -> SEQRES name); `src/structure/pdb_records_seq.cpp:283-311` (`author_names` with `recorded`).
- Round-trip test shape and helpers in `tests/cpp/structure/test_roundtrip.cpp`: `written_after_pairs_pass` (668), `record_lines` (326), `poly_seq_rows` (3934), `rename_residues` (3969), `schrodinger_structure` (4045), `edit_seqres` (4051), `without_seqres_names` (4067), `three_character_variant_on_own_chain` (4200), `oemol_hops` (4240), fixture builders using `PASSTHROUGH_COMPND` and `atom_site_with`, `EditedSharedSeqresPassesThrough` (round 4, an edit that reproduces neither way).
- Error handling: none new; every new path falls back to existing behaviour.


## Corrections

Correction (2026-12-06), decision 31 (An edited SEQRES the recorded names cannot reproduce is read as 0.7.3 read it): Task 1's implementer found that the fallback, retried with the block's sequences as hints, lets the section 10.4 inference map a hinted variant to a renamed residue's new name, so `SchrodingerResidueAndSeqresRenamedAlikeIsAnEdit` (round 5) failed: a residue and pair renamed alike were masked again. The user chose to retry without hints as well: the fallback reads the group as the SEQRES records alone say. Spec 10.6 and Decision 31 are corrected; Task 1 Step 4's code below carries the hints as a parameter.

---

### Task 1: Pass 2 keeps unedited single-entity sequences and reads unreproducible edits as 0.7.3

**Risk tier:** high — changes which sequences pass 2 writes and when a SEQRES group passes through as text; a wrong rule silently rewrites sequences in written files

**Depends on:** none

**Files:**
- Modify: `src/structure/pdb_records_seq.cpp` (`assign_sequences` single-owner branch, a new helper beside `split_shared_chain`, `read_seq`'s SEQRES handling)
- Modify: `CHANGELOG.md` (new `[Unreleased]` section above `## [0.7.4] - 2026-12-05`)
- Modify: `BACKLOG.md` (remove the entries "A SEQRES edit that writes a recorded label id literally passes the chain through" and "Pass 2 replaces a single-owner chain's label variants with author names")
- Test: `tests/cpp/structure/test_roundtrip.cpp`

**Interfaces:**
- Consumes: `Metadata::seqres_names`, `author_names(models, entities, recorded)`, `mapped_names`, `SeqresBlock`, `SequenceHints`, `parse_seqres`, `render_seqres(entities, models, recorded, out)`, `reproduces(group, rendered)` (all existing).
- Produces (file-internal): `std::optional<std::vector<std::string>> unedited_hint(const SeqresBlock& b, std::size_t owner, const std::vector<Model>& models, const SequenceHints& hints, const std::map<std::string, std::string>& recorded, const std::vector<Entity>& entities);`

**Mirror:** `src/structure/pdb_records_seq.cpp:375-413` (`split_shared_chain`) for the hint match; `tests/cpp/structure/test_roundtrip.cpp` `ThreeCharacterVariantOnOwnChainKeepsTheLabelId` for test shape.

- [ ] **Step 1: Write the tests**

In `tests/cpp/structure/test_roundtrip.cpp`, after `TEST(Roundtrip, SourceSchemeHoldingLabelIdsKeepsSequences)`:

```cpp
/// Entity 1 (sequence ALA1 GLY, Schrodinger style) on a chain of its own.
std::string variant_on_own_chain() {
    return std::string(R"(data_t
loop_
_entity.id
_entity.type
_entity.pdbx_description
1 polymer 'FIRST'
loop_
_entity_poly.entity_id
_entity_poly.type
_entity_poly.pdbx_strand_id
1 'polypeptide(L)' A
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 ALA1
1 2 GLY
)") + PASSTHROUGH_COMPND +
           atom_site_with("ATOM   1 N N  . ALA1 A 1 1 ? 0.000 0.000 0.000 1.00 10.00 ? 1 ALA A N  1\n"
                          "ATOM   2 C CA . ALA1 A 1 1 ? 1.458 0.000 0.000 1.00 10.00 ? 1 ALA A CA 1\n"
                          "ATOM   3 N N  . GLY  A 1 2 ? 5.000 0.000 0.000 1.00 10.00 ? 2 GLY A N  1\n"
                          "ATOM   4 C CA . GLY  A 1 2 ? 6.458 0.000 0.000 1.00 10.00 ? 2 GLY A CA 1\n");
}

/// An unrelated pair edit forces pass 2; the chain's SEQRES is unedited, so
/// the three-character variant keeps its label id HIS (0.7.4 wrote HIE).
TEST(Roundtrip, ThreeCharacterVariantOnOwnChainKeepsTheLabelIdInPass2) {
    const Structure s = MmcifDocument(three_character_variant_on_own_chain(), "t").read_block(0);
    const std::string text = written_after_pairs_pass(s);
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_EQ(sequences_of(back), (std::map<std::string, std::vector<std::string>>{{"1", {"HIS", "GLY"}}})) << text;
}

/// The same for a variant SEQRES cannot hold (ALA1; 0.7.4 wrote ALA).
TEST(Roundtrip, VariantOnOwnChainKeepsTheLabelIdInPass2) {
    const Structure s = MmcifDocument(variant_on_own_chain(), "t").read_block(0);
    ASSERT_EQ(sequences_of(s), (std::map<std::string, std::vector<std::string>>{{"1", {"ALA1", "GLY"}}}));
    const std::string text = written_after_pairs_pass(s);
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_EQ(sequences_of(back), sequences_of(s)) << text;
}

/// Without recorded names (a block written by 0.7.3 or earlier) the 10.4
/// inference maps the hint ALA1 to ALA, so the variant is kept there too.
TEST(Roundtrip, VariantOnOwnChainKeepsTheLabelIdInPass2WithoutRecordedNames) {
    const Structure s = MmcifDocument(variant_on_own_chain(), "t").read_block(0);
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    const std::string block = without_seqres_names(OEChem::OEGetMMCIFData(mol));
    ASSERT_EQ(block.find("_oeio_seqres_names"), std::string::npos) << block;
    OEChem::OESetMMCIFData(mol, block);
    OEChem::OEAddPDBData(mol, "REMARK", "  99 FORCES THE PAIRS PASS");
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_EQ(sequences_of(back), sequences_of(s)) << text;
}

/// A SEQRES edit that writes the recorded label id literally (HIS, recorded
/// as HIE) cannot be reproduced under the recorded names; it is read as
/// 0.7.3 read it, with the SEQRES names, instead of passing through.
TEST(Roundtrip, LiteralLabelIdSeqresEditIsReadAsBefore) {
    OEChem::OEGraphMol mol;
    to_oemol(MmcifDocument(three_character_variant_on_own_chain(), "t").read_block(0), 0, mol);
    edit_seqres(mol, "HIE GLY", "HIE HIS");
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_EQ(sequences_of(back), (std::map<std::string, std::vector<std::string>>{{"1", {"HIE", "HIS"}}})) << text;
    EXPECT_EQ(text.find("SEQRES"), std::string::npos) << text;
}
```

`EditedSharedSeqresPassesThrough` (round 4) already pins an edit that reproduces neither way; it must keep passing unchanged.

- [ ] **Step 2: Run them to see them fail**

Run: `cmake --build build-mmcif -j && build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.*OwnChainKeepsTheLabelIdInPass2*:Roundtrip.LiteralLabelIdSeqresEditIsReadAsBefore:Roundtrip.EditedSharedSeqresPassesThrough'`
Expected before the fix: the four new tests FAIL (HIE, ALA, ALA, passthrough respectively); `EditedSharedSeqresPassesThrough` PASSES. If the split differs, STOP and report what each printed before changing production code.

- [ ] **Step 3: Keep the hint on an unedited single-entity chain**

In `src/structure/pdb_records_seq.cpp`, after `split_shared_chain`:

```cpp
/// The hinted sequence of \p owner, the one entity listing \p b's chain,
/// when \p b's names equal it under the names split_shared_chain uses: the
/// chain's SEQRES is unedited, so the entity keeps its label ids (spec 10.6).
/// Nothing otherwise, and the block's names are taken as before.
std::optional<std::vector<std::string>> unedited_hint(const SeqresBlock& b, std::size_t owner,
                                                      const std::vector<Model>& models,
                                                      const SequenceHints& hints,
                                                      const std::map<std::string, std::string>& recorded,
                                                      const std::vector<Entity>& entities) {
    const auto h = hints.find(entities[owner].id);
    if (h == hints.end() || h->second.empty()) return std::nullopt;
    std::vector<Entity> hinted = entities;
    hinted[owner].sequence = h->second;
    if (mapped_names(h->second, author_names(models, hinted, recorded)) != b.names) return std::nullopt;
    return h->second;
}
```

In `assign_sequences`, the single-owner branch's `else` becomes:

```cpp
            } else {
                entities[owner].sequence =
                    unedited_hint(b, owner, models, hints, recorded, entities).value_or(b.names);
            }
```

(Add `#include <optional>` if the file lacks it.)

- [ ] **Step 4: Retry an unreproducible SEQRES group without the recorded names**

In `read_seq`, replace the SEQRES block (the `decode`/`render` lambdas and their `map_or_pass` call) with:

```cpp
    if (!seqres.empty()) {
        // One decode and reproduce check under the given names, without
        // touching s: map_or_pass would record a pass-through on failure.
        const auto attempt = [&s, &seqres](const std::map<std::string, std::string>& names,
                                           const SequenceHints& with_hints)
            -> std::optional<std::vector<Entity>> {
            std::vector<Entity> entities = s.entities;
            const std::optional<std::vector<SeqresBlock>> blocks = parse_seqres(seqres);
            if (!blocks || !assign_sequences(*blocks, s.models, entities, with_hints, names)) return std::nullopt;
            std::vector<PdbRecord> rendered;
            render_seqres(entities, s.models, names, rendered);
            if (!reproduces(seqres, rendered)) return std::nullopt;
            return entities;
        };
        std::optional<std::vector<Entity>> decoded = attempt(s.meta.seqres_names, hints);
        if (!decoded && !s.meta.seqres_names.empty()) {
            // An edit the recorded names cannot reproduce (a recorded label id
            // written literally): read the group as its records alone say,
            // without the block's sequences either, since the 10.4 inference
            // would map a hinted variant to a renamed residue and mask a pair
            // edit made alike; drop the names so later renders agree (spec 10.6).
            decoded = attempt({}, SequenceHints{});
            if (decoded) s.meta.seqres_names.clear();
        }
        if (decoded) {
            s.entities = std::move(*decoded);
        } else {
            s.extra_pdb_records.insert(s.extra_pdb_records.end(), seqres.begin(), seqres.end());
        }
    }
```

Check `map_or_pass` (`src/structure/pdb_records_internal.h:40-58`) before replacing it: the replacement must accept and pass through exactly as it did for the first attempt (same `reproduces` call, same append to `s.extra_pdb_records`). If `reproduces` is not visible in this file, use the declaration `map_or_pass` uses.

- [ ] **Step 5: Run the new tests and the suites**

Run: `cmake --build build-mmcif -j && build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.*OwnChainKeepsTheLabelIdInPass2*:Roundtrip.LiteralLabelIdSeqresEditIsReadAsBefore:Roundtrip.EditedSharedSeqresPassesThrough'`
Expected: 5 PASS.
Run: `build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.*:PdbSeq.*:MmcifMeta.*:StructureEqual.*:ToOEMol.*'` then `ctest --test-dir build-mmcif --output-on-failure`
Expected: all pass (one timing test may be skipped). Report any existing test whose expectation changed (Global Constraints).

- [ ] **Step 6: CHANGELOG and BACKLOG**

In `CHANGELOG.md`, insert above `## [0.7.4] - 2026-12-05`:

```markdown
## [Unreleased]

### Fixed

- **Label variants survive an unrelated edit, and literal SEQRES edits
  read again.** When another PDB pair of an OEMol was edited, a label
  variant on a chain of its own came back as its SEQRES (author) name (an
  Amber-style HIS as HIE, a Schrodinger `ALA1` as ALA). It now keeps its
  label id while the chain's SEQRES is unedited; for variants longer than
  three characters this also holds for OEMols written by 0.7.3 and earlier.
  A SEQRES pair edited to write a recorded label id literally (`HIE GLY` to
  `HIE HIS` on a chain where HIS is written as HIE) passed the chain through
  as text in 0.7.4; it is read again as 0.7.3 read it.

```

In `BACKLOG.md`, delete the two entries this task resolves (each from its `# 2026-12-05:` heading through its `Source:` line and the blank line after it): "A SEQRES edit that writes a recorded label id literally passes the chain through" and "Pass 2 replaces a single-owner chain's label variants with author names". Leave the entry "Schrodinger OEMols carry no SEQRES pairs for chain R after the second hop" unchanged.

- [ ] **Step 7: Commit**

```bash
git add src/structure/pdb_records_seq.cpp tests/cpp/structure/test_roundtrip.cpp CHANGELOG.md BACKLOG.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "fix: keep unedited single-entity sequences in pass 2 and read unreproducible SEQRES edits as before"
```

---

### Task 2: Restore label ids on unedited polymer residues

**Risk tier:** high — changes `label_comp_id` in every mmCIF written from an OEMol with label variants, and the components the writer emits

**Depends on:** Task 1

**Files:**
- Modify: `src/structure/oemol_from.cpp` (a helper beside `keeps_auth_name`; `assign_components`' polymer branch and its doc comment)
- Modify: `CHANGELOG.md` (a second bullet under the `[Unreleased]` Fixed section Task 1 added)
- Delete: `BACKLOG.md` (its last entry is resolved)
- Test: `tests/cpp/structure/test_roundtrip.cpp`

**Interfaces:**
- Consumes: `Metadata::seqres_names`; `keeps_auth_name`, `find_or_add_component` (existing); Task 1's tests and fixtures (`variant_on_own_chain` is not needed here).
- Produces (file-internal): `std::string restored_label_id(const Structure& s, const Residue& r);`

**Mirror:** `src/structure/oemol_from.cpp:976-990` for a small helper over `s.entities`; the round-5 multi-hop tests (`oemol_hops`) for test shape.

Assumption (spec 10.6): the block carries the variant's `_chem_comp` row (the Schrodinger fixture's `ALA1` template), so the written file names a component for the restored id. Validated by `SchrodingerHopRestoresVariantLabelIds` in Step 4: if the restored id has no component in the written file, STOP and report BLOCKED with the written text's `_chem_comp` rows; do not synthesise templates.

- [ ] **Step 1: Write the tests**

In `tests/cpp/structure/test_roundtrip.cpp`, after Task 1's tests:

```cpp
/// The label_comp_id of every residue of models[0] named \p name.
std::set<std::string> label_ids_of(const Structure& s, const std::string& name) {
    std::set<std::string> out;
    for (const Chain& c : s.models[0].chains) {
        for (const Residue& r : c.residues) {
            if (r.name == name) out.insert(r.label_comp_id);
        }
    }
    return out;
}

bool has_component(const Structure& s, const std::string& id) {
    return std::any_of(s.components.begin(), s.components.end(), [&id](const Component& c) { return c.id == id; });
}

/// An unedited variant residue gets its label id back after an OEMol hop
/// (0.7.4 wrote ALA and SER), with a component for it (spec 10.6).
TEST(Roundtrip, SchrodingerHopRestoresVariantLabelIds) {
    const std::string source = oeio::structure::read_text_file(oeio::test::fixture_path("schrodinger_style.cif"));
    const std::string text = oemol_hops(source, 1).front();
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_EQ(label_ids_of(back, "ALA"), (std::set<std::string>{"ALA1"})) << text;
    EXPECT_EQ(label_ids_of(back, "SER"), (std::set<std::string>{"SER1"})) << text;
    EXPECT_TRUE(has_component(back, "ALA1")) << text;
    EXPECT_TRUE(has_component(back, "SER1")) << text;
    EXPECT_EQ(poly_seq_rows(text), poly_seq_rows(source)) << text;
}

/// The molecule built from that file carries chain R's SEQRES pair again
/// (0.7.4 had none from the second hop on).
TEST(Roundtrip, SchrodingerSecondHopMoleculeCarriesChainRSeqres) {
    const std::string source = oeio::structure::read_text_file(oeio::test::fixture_path("schrodinger_style.cif"));
    const std::string text = oemol_hops(source, 1).front();
    OEChem::OEGraphMol mol;
    to_oemol(MmcifDocument(text, "w").read_block(0), 0, mol);
    bool found = false;
    for (OESystem::OEIter<OEChem::OEPDBDataPair> p = OEChem::OEGetPDBDataPairs(mol); p; ++p) {
        if (std::string(p->GetTag()) == "SEQRES" &&
            std::string(p->GetValue()).find("ALA GLY CYS CYS GLY SER") != std::string::npos)
            found = true;
    }
    EXPECT_TRUE(found) << text;
}

/// A three-character variant gets its label id back too (0.7.4 wrote HIE;
/// section 10.5's known limit, lifted in 10.6).
TEST(Roundtrip, ThreeCharacterVariantHopRestoresTheLabelId) {
    const std::string text = oemol_hops(three_character_variant_on_own_chain(), 1).front();
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_EQ(label_ids_of(back, "HIE"), (std::set<std::string>{"HIS"})) << text;
}

/// A residue renamed in the OEMol keeps its new name as its label id, and
/// the sequences are kept (round 5).
TEST(Roundtrip, RenamedVariantResidueKeepsItsNameAsLabelId) {
    const std::string source = oeio::structure::read_text_file(oeio::test::fixture_path("schrodinger_style.cif"));
    OEChem::OEGraphMol mol;
    to_oemol(schrodinger_structure(), 0, mol);
    rename_residues(mol, "ALA", "VAL");
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_EQ(label_ids_of(back, "VAL"), (std::set<std::string>{"VAL"})) << text;
    EXPECT_EQ(poly_seq_rows(text), poly_seq_rows(source)) << text;
}
```

Add `#include <set>` and `#include <algorithm>` if the file lacks them.

- [ ] **Step 2: Run them to see which fail**

Run: `cmake --build build-mmcif -j && build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.SchrodingerHopRestoresVariantLabelIds:Roundtrip.SchrodingerSecondHopMoleculeCarriesChainRSeqres:Roundtrip.ThreeCharacterVariantHopRestoresTheLabelId:Roundtrip.RenamedVariantResidueKeepsItsNameAsLabelId'`
Expected before the fix: the first three FAIL (ALA/SER labels, no pair, HIE label); `RenamedVariantResidueKeepsItsNameAsLabelId` PASSES. If the split differs, STOP and report before changing production code.

- [ ] **Step 3: Restore the label id in assign_components**

In `src/structure/oemol_from.cpp`, after `find_or_add_component`:

```cpp
/// The label id a polymer residue \p r keeps: the sequence entry at its label
/// position when the recorded SEQRES names map that entry to \p r's name, so
/// the residue was not renamed since the molecule was written and takes its
/// label variant back (ALA1, HIS; spec 10.6, Decision 32); \p r's name
/// otherwise, as Decision 10 has it (edited residues, molecules without
/// recorded names).
std::string restored_label_id(const Structure& s, const Residue& r) {
    if (s.meta.seqres_names.empty() || r.entity_id.empty() || !r.label_seq_id) return r.name;
    const auto e = std::find_if(s.entities.begin(), s.entities.end(),
                                [&r](const Entity& x) { return x.id == r.entity_id; });
    if (e == s.entities.end()) return r.name;
    const int n = *r.label_seq_id;
    if (n < 1 || n > static_cast<int>(e->sequence.size())) return r.name;
    const std::string& entry = e->sequence[static_cast<std::size_t>(n - 1)];
    if (entry == r.name) return r.name;
    const auto recorded = s.meta.seqres_names.find(entry);
    return recorded != s.meta.seqres_names.end() && recorded->second == r.name ? entry : r.name;
}
```

In `assign_components`, the polymer branch becomes:

```cpp
            if (polymer_names.count(r.name) != 0) {
                // Only a residue that itself keeps its name can take a label
                // variant back; one admitted by sharing a polymer's name keeps
                // the name (spec 10.6).
                r.label_comp_id =
                    keeps_auth_name(s, r, b.kind[ci][ri]) ? restored_label_id(s, r) : r.name;
                find_or_add_component(s, r.label_comp_id);
                continue;
            }
```

Update the doc comment above `assign_components` (`src/structure/oemol_from.cpp` ~1025-1040), which says polymer and branched residues use their name as `label_comp_id`, to add the exception: an unedited polymer residue takes its sequence entry back when the recorded SEQRES names vouch for it (`restored_label_id`). In `tests/cpp/structure/test_roundtrip.cpp`, update the comment above `ThreeCharacterVariantKeepsSequencesOverThreeHops` (it says a three-character variant's written `label_comp_id` is its author name, HIE, after one hop) to say the written label id is now the variant (HIS) and the test guards the sequences on every hop. Leave the rest of `assign_components` unchanged.

- [ ] **Step 4: Run the new tests and the suites**

Run: `cmake --build build-mmcif -j && build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.SchrodingerHopRestoresVariantLabelIds:Roundtrip.SchrodingerSecondHopMoleculeCarriesChainRSeqres:Roundtrip.ThreeCharacterVariantHopRestoresTheLabelId:Roundtrip.RenamedVariantResidueKeepsItsNameAsLabelId'`
Expected: 4 PASS (validates the plan's Assumption; see the BLOCKED rule above).
Run: `build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.*:PdbSeq.*:MmcifMeta.*:StructureEqual.*:ToOEMol.*:FromOEMol*:OemolFrom*'` (keep the suite names that exist), then `ctest --test-dir build-mmcif --output-on-failure`, then `cmake --build build-mmcif --target oeio_python -j && PYTHONPATH="$PWD/python" "$PYTHON" -m pytest tests/python -q`.
Expected: all pass (one timing test may be skipped). Report any existing test whose expectation changed (Global Constraints).

- [ ] **Step 5: CHANGELOG and BACKLOG**

In `CHANGELOG.md`, append to the `[Unreleased]` Fixed list Task 1 created:

```markdown
- **mmCIF written from an OEMol keeps label variants in `_atom_site`.** An
  unedited residue whose sequence entry is a label variant was written with
  its author name as `label_comp_id` (ALA for a Schrodinger `ALA1`, HIE for
  an Amber-style HIS), disagreeing with `_entity_poly_seq`. It now gets the
  variant back, so a molecule built from that file again carries the
  chain's SEQRES pair (a Schrodinger file lost it from the second round trip
  on). A residue renamed in the OEMol keeps its new name, and OEMols written
  by 0.7.3 and earlier are unchanged.
```

Delete `BACKLOG.md` (`git rm -q BACKLOG.md`): its last entry, "Schrodinger OEMols carry no SEQRES pairs for chain R after the second hop", is resolved and an empty backlog file is deleted (spec 10.1).

- [ ] **Step 6: Commit**

```bash
git add src/structure/oemol_from.cpp tests/cpp/structure/test_roundtrip.cpp CHANGELOG.md
git rm -q BACKLOG.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "fix: give unedited polymer residues their label variants back"
```
