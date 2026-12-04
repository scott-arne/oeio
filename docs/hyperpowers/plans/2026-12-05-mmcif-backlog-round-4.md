# mmCIF Fourth Backlog Round Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. A correction added during execution that alters one of the spec's decisions names it: `Correction (<date>), decision <N> (<title>):`.

**Spec:** docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md

**Goal:** Resolve every `BACKLOG.md` entry and the Schrodinger SEQRES loss (spec section 10.4): an unedited Schrodinger molecule keeps its sequences, a SEQRES chain shared by several entities is split when unedited, the label-id gate checks polymer residues only, and `restore_family` and the strand snapshot agree on when the strand rule ran.

**Architecture:** `author_names` (pdb_records_seq.cpp) gains a fallback for residues that do not carry `label_comp_id` yet, so the block renders the SEQRES its pairs hold. `from_oemol` hands the block's entity sequences to the SEQRES parser as hints, and `assign_sequences` accepts a shared chain when its SEQRES equals the owners' hinted sequences in render order. In `from_oemol`, the gate becomes "every polymer-kind residue labelled", `restore_family` keys the rule on the entity's sequence after pass 2, and a `ruled` set feeds the snapshot around `assign_label_ids`.

**Tech Stack:** C++17, OpenEye OEChem C++ SDK 2026.1, GoogleTest, CMake (Unix Makefiles).

## Global Constraints

- `author_names` fallback (spec 10.4): a residue of models[0] with no `label_comp_id`, an entity id and a label sequence number within its entity's sequence maps that sequence entry to the residue's name, when the entry differs from the name. Narrowing for safety (added at plan time): the fallback maps only entries longer than three characters (label component variants such as `ALA1`, which SEQRES cannot hold), so a residue renamed in the OEMol after reading (a standard name differing from the block's) is not taken for a variant and still reads as an edit. Residues with `label_comp_id` keep today's mapping. Why the narrowing is needed: during pass 2 the entity sequences come from SEQRES (standard names), and `read_seq`'s re-render check uses `author_names` too; an unrestricted fallback would map a residue the caller renamed in the OEMol (GLY to ALA at one position) as GLY -> ALA everywhere, the re-rendered SEQRES would no longer reproduce the pairs, and the whole group would pass through, losing every sequence. Known limit that follows: a three-character label variant (an Amber-style HIE whose label id is HIS) is not mapped, so such a molecule still runs pass 2 as in 0.7.2 (no regression; Task 1 records it in spec 10.4).
- Shared SEQRES chains (spec 10.4): with hints, a chain listed by several entities is accepted when its SEQRES residue names equal the owners' hinted sequences concatenated in the order `seqres_chain_order` renders them, each name mapped through `author_names`; each owner then gets its hinted sequence, variant ids included. A chain listed by one entity is decided as now. A shared chain whose SEQRES does not match leaves the group to pass through. `from_pdb_records`/`read_seq` without hints behave exactly as now.
- Label-id gate (spec 10.4): the section 10.3 rule and seed run when every polymer-kind residue of models[0] (`Built::kind == Kind::POLYMER`) carries label ids (`Built::labelled`); vacuously true with no polymer residues.
- "The rule ran" (spec 10.4): `restore_family` applies the rule to a tokenless entity with no sequence after pass 2 (`e.sequence.empty()`, not `b.sequence.empty()`); `from_oemol` keeps `std::set<std::string> ruled` (added in pass 1, cleared when pass 2 resets strand ids, added again by `restore_family`); the snapshot around `assign_label_ids` covers exactly `ruled`.
- Each `BACKLOG.md` entry is removed in the commit that resolves it, and the file is deleted once it is empty (spec 10.1 rules).
- C++ naming: classes and methods `PascalCase`, free functions `lower_snake_case`, constants `CAPITAL_SNAKE_CASE`; doc comments in the file's existing `///` style; comments explain why.
- No tracked file may contain an absolute home-directory path. Build commands use the environment variables the controller supplies: `OPENEYE_ROOT`, `PYTHON`, `CMAKE_ARGS`. Never write their values into a file.
- Never stage `examples/01-Introduction.ipynb`. Never run `git add -A` or `git add .`; stage named paths only.
- Before every commit, run `git diff --cached | python3 ~/.claude/scripts/realval-scan.py` and expect `hits: 0`. Commit messages are plain conventional-commit lines with no trailers (no `Co-Authored-By`, no attribution).
- Build and test (from the repository root; configure once if `build-mmcif/CMakeCache.txt` does not exist: `cmake -S . -B build-mmcif -DCMAKE_BUILD_TYPE=Release -DOPENEYE_ROOT="$OPENEYE_ROOT" -DPython3_EXECUTABLE="$PYTHON" -DOEIO_BUILD_TESTS=ON $CMAKE_ARGS`):
  - build: `cmake --build build-mmcif -j` (if test discovery times out and deletes `oeio_tests` on a first build, rebuild once);
  - focused tests: `build-mmcif/tests/cpp/oeio_tests --gtest_filter='<pattern>'`;
  - C++ suite: `ctest --test-dir build-mmcif --output-on-failure`;
  - Python suite: `cmake --build build-mmcif --target oeio_python -j` then `PYTHONPATH="$PWD/python" "$PYTHON" -m pytest tests/python -q`.
- Builds take minutes: use a 600000 ms tool timeout.

- **Merge-expected files:** `BACKLOG.md`, `CHANGELOG.md`, `tests/cpp/structure/test_roundtrip.cpp`, `docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md`

## Grounding

- `src/structure/pdb_records_seq.cpp:269-283`: `author_names(models)`, the map from label variants to author names; `:393-409`: `render_seqres`, its only caller.
- `src/structure/pdb_records_seq.cpp:208-267`: `seqres_chain_order`, the writer's chain and entity order (entity order, then stable by first residue).
- `src/structure/pdb_records_seq.cpp:330-387`: `assign_sequences`, with the two-owner rejection at 346 and the final order check.
- `src/structure/pdb_records_seq.cpp:424-460`: `read_seq`, which clears every sequence and runs `map_or_pass` over the SEQRES group.
- `src/structure/pdb_records_internal.h:44-56`: `map_or_pass` (decode, re-render, pass through when not reproduced); `:93-95`: `write_seq`/`read_seq` declarations.
- `src/structure/pdb_records.cpp:592-615`: `from_pdb_records`, calling `read_seq` per family; `include/oeio/structure/pdb_records.h:33-39`: its public declaration.
- `src/structure/oemol_from.cpp:57-65`: `Built` (`labelled`, `kind`); `:207-223`: `classify`; `:893-904`: `any_labelled`/`all_labelled`; `:440-505`: `restore_family` (rule branch at 496); `:1165-1185`: pass 1 and the gate (1172); `:1220-1263`: pass 2 seed and `restore_family` calls; `:1265-1283`: the snapshot around `assign_label_ids`.
- `tests/cpp/structure/test_roundtrip.cpp`: round-3 tests and helpers `passthrough_compnd_unsequenced`, `passthrough_compnd_with_seqres`, `atom_site_with`, `PASSTHROUGH_COMPND`, `written_after_pairs_pass`, `record_of`, `write_blocks`, `record_lines`, `Strands`, `strands_after_moving_a_to_c`, and `TokenlessUnsequencedUnlistedAtomChainKeepsTheListedChains` (the listed-A / atoms-on-B fixture).
- `tests/cpp/structure/test_mmcif_read_meta.cpp:156`: reading `schrodinger_style.cif` with `MmcifDocument(read_text_file(oeio::test::fixture_path("schrodinger_style.cif")), "s").read_block(0)`.

---

### Task 1: Unedited Schrodinger molecules keep their sequences

**Risk tier:** high — changes the SEQRES writer's name mapping (`render_seqres`), whose output decides whether pass 2 runs and what PDB view a molecule gets.

**Depends on:** none

**Files:**
- Modify: `src/structure/pdb_records_seq.cpp` (`author_names`, `render_seqres`)
- Modify: `docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md` (section 10.4, the fallback's three-character narrowing)
- Modify: `CHANGELOG.md` (`[Unreleased]` / `### Fixed`)
- Test: `tests/cpp/structure/test_roundtrip.cpp`

**Interfaces:**
- Produces: `std::map<std::string, std::string> author_names(const std::vector<Model>& models, const std::vector<Entity>& entities);` (anonymous namespace in pdb_records_seq.cpp; replaces the one-argument form). Task 2 calls it.

**Mirror:** `tests/cpp/structure/test_mmcif_read_meta.cpp:156` (reading the Schrodinger fixture).

- [ ] **Step 1: Write the failing tests**

In `tests/cpp/structure/test_roundtrip.cpp`, at the end of the anonymous namespace's tests, add:

```cpp
/// The `_entity_poly_seq` rows of \p text as (entity_id, num, mon_id).
std::vector<std::vector<std::string>> poly_seq_rows(const std::string& text) {
    const gemmi::cif::Document doc = gemmi::cif::read_memory(text.data(), text.size(), "rows");
    gemmi::cif::Block block = doc.blocks.at(0);
    std::vector<std::vector<std::string>> rows;
    for (const auto& row : block.find("_entity_poly_seq.", {"entity_id", "num", "mon_id"})) {
        rows.push_back({row[0], row[1], row[2]});
    }
    return rows;
}

/// Entity id -> sequence, for comparing sequences across a round trip.
std::map<std::string, std::vector<std::string>> sequences_of(const Structure& s) {
    std::map<std::string, std::vector<std::string>> out;
    for (const Entity& e : s.entities) {
        if (!e.sequence.empty()) out[e.id] = e.sequence;
    }
    return out;
}

/// A Schrodinger file's sequences use label variants (ALA1, SER1). An
/// unedited molecule must render the SEQRES its pairs hold, so pass 2 does
/// not run and the block's sequences come back exactly (spec 10.4).
TEST(Roundtrip, SchrodingerUneditedKeepsItsSequences) {
    const std::string source = read_text_file(oeio::test::fixture_path("schrodinger_style.cif"));
    const Structure s = MmcifDocument(source, "s").read_block(0);
    ASSERT_FALSE(poly_seq_rows(source).empty());
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    const std::string text = write_blocks({record_of(mol)});
    // The exact rows: entity ids, num values and mon_ids, ALA1 and SER1 included.
    EXPECT_EQ(poly_seq_rows(text), poly_seq_rows(source)) << text;
    EXPECT_EQ(text.find("SEQRES"), std::string::npos) << text;
}

/// A residue the caller renames in the OEMol (GLY to ALA) must not be taken
/// for a label variant: the block's sequence and SEQRES stay as they were,
/// and nothing passes through (the fallback maps only ids SEQRES cannot hold).
TEST(Roundtrip, RenamedResidueIsNotTakenForAVariant) {
    const Structure s = MmcifDocument(passthrough_compnd_with_seqres("A"), "t").read_block(0);
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue r = OEChem::OEAtomGetResidue(atom);
        if (std::string(r.GetName()) != "GLY") continue;
        r.SetName("ALA");
        OEChem::OEAtomSetResidue(atom, r);
    }
    OEChem::OEAddPDBData(mol, "REMARK", "  99 FORCES THE PAIRS PASS");
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    ASSERT_FALSE(back.entities.empty()) << text;
    EXPECT_EQ(back.entities[0].sequence, (std::vector<std::string>{"GLY"})) << text;
    EXPECT_EQ(record_lines(back, "SEQRES"), (std::vector<std::string>{"SEQRES   1 A    1  GLY"})) << text;
}
```

Unknown: what pass 2 writes for the Schrodinger molecule once its SEQRES pairs are removed; validate via the probe in Step 2 below, before Step 6 of this task. Add this second test now with a placeholder-free assertion you fill in after the probe:

```cpp
/// Removing the SEQRES pairs is an edit: pass 2 runs, so the written
/// sequences are not the block's rows with their variant ids (spec 10.4).
TEST(Roundtrip, SchrodingerSeqresRemovalIsAnEdit) {
    const Structure s =
        MmcifDocument(read_text_file(oeio::test::fixture_path("schrodinger_style.cif")), "s").read_block(0);
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    std::vector<std::pair<std::string, std::string>> pairs;
    for (OESystem::OEIter<OEChem::OEPDBDataPair> p = OEChem::OEGetPDBDataPairs(mol); p; ++p) {
        if (std::string(p->GetTag()) != "SEQRES") pairs.emplace_back(p->GetTag(), p->GetValue());
    }
    OEChem::OEClearPDBData(mol);
    for (const auto& [tag, value] : pairs) OEChem::OEAddPDBData(mol, tag, value);
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_NE(sequences_of(back), sequences_of(s)) << text;
}
```

- [ ] **Step 2: Run them to see them fail, and validate the Unknown**

Run: `cmake --build build-mmcif -j` then `build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.Schrodinger*:Roundtrip.RenamedResidue*'`
Expected: `SchrodingerUneditedKeepsItsSequences` fails (no sequences written, SEQRES in the text). `RenamedResidueIsNotTakenForAVariant` should pass both before and after the change (it guards the narrowing); if it fails before the change, report the output: the expectation then needs revisiting, not weakening. `SchrodingerSeqresRemovalIsAnEdit` passes today only because the sequences are lost on every path; record what `back`'s sequences are in your report. After Step 4, run it again: if the written sequences then equal the block's (pass 2 not running, or keeping them), the spec's assumption fails — stop and report it as a plan conflict instead of changing the assertion.

- [ ] **Step 3: Add the fallback**

In `src/structure/pdb_records_seq.cpp`, replace `author_names` and its doc comment with:

```cpp
/// SEQRES names a residue by its author name, so a label component variant
/// (Schrodinger's "ALA1") maps to the author name its residues in models[0]
/// carry; any other id is written as is. from_oemol renders the block's
/// records to decide whether pass 2 runs before residues carry
/// label_comp_id, so a residue without one maps the entry of its entity's
/// sequence at its label position instead; only entries longer than three
/// characters, which SEQRES cannot hold, are mapped that way, so a residue
/// renamed after reading still reads as an edit (spec 10.4).
std::map<std::string, std::string> author_names(const std::vector<Model>& models,
                                                const std::vector<Entity>& entities) {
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
            if (id.size() > 3 && id != r.name) names.emplace(id, r.name);
        }
    }
    return names;
}
```

In `render_seqres`, change `author_names(models)` to `author_names(models, entities)`.

- [ ] **Step 4: Run the tests**

Run: `cmake --build build-mmcif -j` then `build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.*:PdbSeq.*'`
Expected: all pass, `SchrodingerUneditedKeepsItsSequences` included; check `SchrodingerSeqresRemovalIsAnEdit` per Step 2.

Run: `ctest --test-dir build-mmcif --output-on-failure`
Expected: all pass.

- [ ] **Step 5: Spec and CHANGELOG**

In `docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md` section 10.4, in the bullet starting "`author_names` gains a fallback", change "maps that sequence entry to the residue's name, when the entry differs from the name." to "maps that sequence entry to the residue's name, when the entry differs from the name and is longer than three characters (a label variant SEQRES cannot hold): an unrestricted mapping would take a residue the caller renamed in the OEMol for a variant, and pass 2's re-render would then pass the SEQRES group through. Known limit: a three-character label variant (an Amber-style HIE labelled HIS) is not mapped, so such a molecule still runs pass 2, as in 0.7.2." In the Tests sub-bullet of that item, add: "and a residue renamed in the OEMol keeps the block's sequence and SEQRES"."

In `CHANGELOG.md`, under `## [Unreleased]` / `### Fixed`, add after the existing bullets:

```markdown
- **Schrodinger files keep their sequences through an OEMol.** Reading a
  Schrodinger mmCIF, whose sequences use component variants such as ALA1,
  and writing it back through an OEMol lost `_entity_poly_seq` and wrote
  the SEQRES records as passthrough text, even with no edit. The sequences
  now come back as read.
```

- [ ] **Step 6: Commit**

```bash
git add src/structure/pdb_records_seq.cpp tests/cpp/structure/test_roundtrip.cpp docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md CHANGELOG.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "fix: keep Schrodinger sequences through an unedited OEMol round trip"
```

---

### Task 2: Split a shared SEQRES chain when it is unedited

**Risk tier:** standard — changes how pass 2 assigns SEQRES chains listed by several entities.

**Depends on:** Task 1

**Files:**
- Modify: `src/structure/pdb_records_internal.h` (`SequenceHints`, hinted `read_seq` and `from_pdb_records`)
- Modify: `src/structure/pdb_records_seq.cpp` (`assign_sequences`, `read_seq`)
- Modify: `src/structure/pdb_records.cpp` (`from_pdb_records` overload)
- Modify: `src/structure/oemol_from.cpp` (capture hints before pass 2 and pass them)
- Modify: `BACKLOG.md` (remove the entry "Atomless tokenless entities sharing one author chain lose their sequences")
- Modify: `CHANGELOG.md`
- Test: `tests/cpp/structure/test_roundtrip.cpp`

**Interfaces:**
- Consumes: `author_names(models, entities)` (Task 1).
- Produces (pdb_records_internal.h, namespace `oeio::structure`): `using SequenceHints = std::map<std::string, std::vector<std::string>>;` (entity id -> the sequence the entity held before the records were parsed); `void read_seq(const std::vector<PdbRecord>& records, Structure& s, const SequenceHints& hints);`; `void from_pdb_records(const std::vector<PdbRecord>& records, Structure& s, const SequenceHints& hints);`. The existing two-argument forms call these with empty hints.

**Mirror:** `tests/cpp/structure/test_roundtrip.cpp`, the round-3 tests that build two-entity fixtures with `atom_site_with` and force pass 2 with `written_after_pairs_pass`.

- [ ] **Step 1: Write the failing tests**

In `tests/cpp/structure/test_roundtrip.cpp`, after the Task 1 tests, add:

```cpp
/// The same with pass 2 forced: the chain R that two entities share keeps
/// both sequences (spec 10.4).
TEST(Roundtrip, SchrodingerPass2KeepsSharedChainSequences) {
    const Structure s =
        MmcifDocument(read_text_file(oeio::test::fixture_path("schrodinger_style.cif")), "s").read_block(0);
    const std::string text = written_after_pairs_pass(s);
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_EQ(sequences_of(back), sequences_of(s)) << text;
}

/// Two tokenless entities without atoms that share chain A, each with its own
/// sequence.
std::string two_atomless_entities_sharing_a() {
    return std::string(R"(data_t
loop_
_entity.id
_entity.type
_entity.pdbx_description
1 polymer 'FIRST'
2 polymer 'SECOND'
3 water WATER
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
1 1 GLY
1 2 SER
2 1 ALA
)") + PASSTHROUGH_COMPND +
           atom_site_with("HETATM 1 O O  . HOH B 3 . ? 5.000 0.000 0.000 0.50 20.00 ? 101 HOH A O 1\n");
}

/// An entity with a variant sequence (ALA1) that owns a chain of its own (C,
/// listed first because it holds the atoms) and also shares chain A with
/// another entity: the single-owner block C stores author names first, and the
/// unedited shared block A must still be accepted (order-independent check).
std::string variant_entity_on_own_and_shared_chain() {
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
1 'polypeptide(L)' C,A
2 'polypeptide(L)' A
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 ALA1
2 1 GLY
)") + PASSTHROUGH_COMPND +
           atom_site_with("ATOM   1 N N  . ALA1 C 1 1 ? 0.000 0.000 0.000 1.00 10.00 ? 1 ALA C N  1\n"
                          "ATOM   2 C CA . ALA1 C 1 1 ? 1.458 0.000 0.000 1.00 10.00 ? 1 ALA C CA 1\n");
}

TEST(Roundtrip, SharedChainSplitDoesNotDependOnChainOrder) {
    const Structure s = MmcifDocument(variant_entity_on_own_and_shared_chain(), "t").read_block(0);
    const std::map<std::string, std::vector<std::string>> before = sequences_of(s);
    ASSERT_EQ(before, (std::map<std::string, std::vector<std::string>>{{"1", {"ALA1"}}, {"2", {"GLY"}}}));
    ASSERT_EQ(record_lines(s, "SEQRES"),
              (std::vector<std::string>{"SEQRES   1 C    1  ALA", "SEQRES   1 A    2  ALA GLY"}));
    const std::string text = written_after_pairs_pass(s);
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_EQ(sequences_of(back), before) << text;
}

TEST(Roundtrip, AtomlessEntitiesSharingAChainKeepBothSequences) {
    const Structure s = MmcifDocument(two_atomless_entities_sharing_a(), "t").read_block(0);
    ASSERT_EQ(record_lines(s, "SEQRES"), (std::vector<std::string>{"SEQRES   1 A    3  GLY SER ALA"}));
    const std::string text = written_after_pairs_pass(s);
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_EQ(sequences_of(back),
              (std::map<std::string, std::vector<std::string>>{{"1", {"GLY", "SER"}}, {"2", {"ALA"}}}))
        << text;
}

/// An edited shared SEQRES cannot be split without guessing, so it passes
/// through as before.
TEST(Roundtrip, EditedSharedSeqresPassesThrough) {
    const Structure s = MmcifDocument(two_atomless_entities_sharing_a(), "t").read_block(0);
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    std::vector<std::pair<std::string, std::string>> pairs;
    bool edited = false;
    for (OESystem::OEIter<OEChem::OEPDBDataPair> p = OEChem::OEGetPDBDataPairs(mol); p; ++p) {
        std::string value = p->GetValue();
        if (std::string(p->GetTag()) == "SEQRES" && value.find("GLY SER ALA") != std::string::npos) {
            value.replace(value.find("GLY SER ALA"), 11, "GLY THR ALA");
            edited = true;
        }
        pairs.emplace_back(p->GetTag(), value);
    }
    ASSERT_TRUE(edited);
    OEChem::OEClearPDBData(mol);
    for (const auto& [tag, value] : pairs) OEChem::OEAddPDBData(mol, tag, value);
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_TRUE(sequences_of(back).empty()) << text;
    EXPECT_NE(text.find("GLY THR ALA"), std::string::npos) << text;
}
```

- [ ] **Step 2: Run them to see them fail**

Run: `cmake --build build-mmcif -j` then `build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.SchrodingerPass2*:Roundtrip.AtomlessEntitiesSharing*:Roundtrip.EditedSharedSeqres*:Roundtrip.SharedChainSplit*'`
Expected: `SchrodingerPass2KeepsSharedChainSequences`, `AtomlessEntitiesSharingAChainKeepBothSequences` and `SharedChainSplitDoesNotDependOnChainOrder` fail (sequences lost); `EditedSharedSeqresPassesThrough` passes (the behaviour it pins is today's). If the reader rejects the `variant_entity_on_own_and_shared_chain` fixture or its ASSERTs on the read Structure do not hold (for example it needs a `_chem_comp` row for ALA1, or SEQRES renders in another order), adjust the fixture so it still has an entity with a variant sequence owning one chain alone that SEQRES lists before a chain it shares, and say what you changed in your report.

- [ ] **Step 3: Thread the hints**

In `src/structure/pdb_records_internal.h`, before the `read_seq` declaration, add:

```cpp
/// \brief Entity id -> the sequence the entity held before the records were
/// parsed (the OEMol block's sequences in from_oemol's pass 2). SEQRES uses
/// them only to split a chain several entities list (spec 10.4).
using SequenceHints = std::map<std::string, std::vector<std::string>>;
```

and change the `read_seq` declaration to:

```cpp
void read_seq(const std::vector<PdbRecord>& records, Structure& s, const SequenceHints& hints = {});
void from_pdb_records(const std::vector<PdbRecord>& records, Structure& s, const SequenceHints& hints);
```

(Add `#include <map>` if the header lacks it.) In `src/structure/pdb_records.cpp`, turn the body of `from_pdb_records(records, s)` into the three-argument overload, passing `hints` to its `read_seq` call, and keep the public two-argument form as `void from_pdb_records(const std::vector<PdbRecord>& records, Structure& s) { from_pdb_records(records, s, {}); }`.

In `src/structure/pdb_records_seq.cpp`, give `read_seq` the `const SequenceHints& hints` parameter (definition without the default), capture it in the SEQRES `decode` lambda, and pass it to `assign_sequences`.

- [ ] **Step 4: Accept an unedited shared chain**

In `src/structure/pdb_records_seq.cpp`, add before `assign_sequences`:

```cpp
/// \p ids under their SEQRES (author) names.
std::vector<std::string> mapped_names(const std::vector<std::string>& ids,
                                      const std::map<std::string, std::string>& names) {
    std::vector<std::string> out;
    out.reserve(ids.size());
    for (const std::string& id : ids) {
        const auto it = names.find(id);
        out.push_back(it == names.end() ? id : it->second);
    }
    return out;
}

/// A SEQRES chain several entities list (\p owners, indexes of entities that
/// existed before SEQRES) is accepted when its names equal the owners' hinted
/// sequences concatenated in the order the writer renders them, each mapped
/// to its author name; each owner then takes its hinted sequence, variant ids
/// included. Anything else is an edit nothing can split without guessing.
bool split_shared_chain(const SeqresBlock& b, const std::vector<std::size_t>& owners,
                        const std::vector<Model>& models, const SequenceHints& hints,
                        std::vector<Entity>& entities, std::vector<bool>& assigned) {
    std::vector<Entity> hinted = entities;
    for (const std::size_t i : owners) {
        if (i >= assigned.size()) return false;
        const auto h = hints.find(entities[i].id);
        if (h == hints.end() || h->second.empty()) return false;
        hinted[i].sequence = h->second;
    }
    const std::map<std::string, std::string> names = author_names(models, hinted);
    // An owner an earlier single-owner chain already gave a sequence (its
    // author names) must name the same residues as its hint, whichever chain
    // SEQRES listed first.
    for (const std::size_t i : owners) {
        if (assigned[i] && entities[i].sequence != hinted[i].sequence &&
            entities[i].sequence != mapped_names(hinted[i].sequence, names))
            return false;
    }
    std::vector<std::string> expected;
    for (const ChainSequence& c : seqres_chain_order(hinted, models)) {
        if (c.chain != b.chain) continue;
        for (const Entity* e : c.entities) {
            const std::vector<std::string> part = mapped_names(e->sequence, names);
            expected.insert(expected.end(), part.begin(), part.end());
        }
    }
    if (expected != b.names) return false;
    for (const std::size_t i : owners) {
        entities[i].sequence = hints.at(entities[i].id);
        assigned[i] = true;
    }
    return true;
}
```

Change `assign_sequences`'s signature to take `const SequenceHints& hints` last, and replace its owner search:

```cpp
        std::size_t owner = entities.size();
        for (std::size_t i = 0; i < entities.size(); ++i) {
            const auto& chains = entities[i].strand_ids;
            if (std::find(chains.begin(), chains.end(), b.chain) == chains.end()) continue;
            if (owner != entities.size()) return false;  // chain listed by two entities
            owner = i;
        }
```

with:

```cpp
        std::vector<std::size_t> owners;
        for (std::size_t i = 0; i < entities.size(); ++i) {
            const auto& chains = entities[i].strand_ids;
            if (std::find(chains.begin(), chains.end(), b.chain) != chains.end()) owners.push_back(i);
        }
        if (owners.size() > 1) {
            // A chain several entities list: only an unedited SEQRES can be split.
            if (!split_shared_chain(b, owners, models, hints, entities, assigned)) return false;
            continue;
        }
        const std::size_t owner = owners.empty() ? entities.size() : owners.front();
```

and, in the single-owner branch, keep a sequence a split already gave the owner when this block names the same residues:

```cpp
        if (owner < existing) {
            if (assigned[owner] && entities[owner].sequence != b.names) {
                // The owner's sequence came from a shared chain with its
                // variant ids; this chain must name the same residues.
                if (mapped_names(entities[owner].sequence, author_names(models, entities)) != b.names)
                    return false;
            } else {
                entities[owner].sequence = b.names;
            }
            assigned[owner] = true;
        }
```

(The rest of the loop body, the `else if (owner != entities.size())` and later branches, stays as it is.) In `render_seqres`, replace the inner name-mapping loop with `mapped_names(e->sequence, names)` so all three places share one mapping.

- [ ] **Step 5: Pass the block's sequences from from_oemol**

In `src/structure/oemol_from.cpp`, in the pass-2 block, immediately before `clear_mapped_families(s);`, add:

```cpp
        // The block's sequences, which clear_mapped_families drops, let SEQRES
        // split a chain several entities list when it is unedited (spec 10.4).
        SequenceHints hints;
        for (const Entity& e : s.entities) {
            if (!e.sequence.empty()) hints.emplace(e.id, e.sequence);
        }
```

and change `from_pdb_records(pairs, s);` in that block to `from_pdb_records(pairs, s, hints);`.

- [ ] **Step 6: Run the tests**

Run: `cmake --build build-mmcif -j` then `build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.*:PdbSeq.*'`
Expected: all pass, the three new tests included.

Run: `ctest --test-dir build-mmcif --output-on-failure`
Expected: all pass.

- [ ] **Step 7: BACKLOG.md and CHANGELOG.md**

In `BACKLOG.md`, delete the entry headed `# 2026-12-04: Atomless tokenless entities sharing one author chain lose their sequences` with the blank line before it.

In `CHANGELOG.md`, under `## [Unreleased]` / `### Fixed`, add after the Task 1 bullet:

```markdown
- **Entities sharing one chain keep their sequences after an edit.** When
  two polymer entities share an author chain (one SEQRES block), editing any
  other PDB pair of an OEMol made the whole SEQRES group pass through as
  text and every entity lost its sequence. An unedited shared SEQRES is now
  split among the entities by their sequences; an edited one still passes
  through.
```

- [ ] **Step 8: Commit**

```bash
git add src/structure/pdb_records_internal.h src/structure/pdb_records_seq.cpp src/structure/pdb_records.cpp src/structure/oemol_from.cpp tests/cpp/structure/test_roundtrip.cpp BACKLOG.md CHANGELOG.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "fix: split an unedited SEQRES chain shared by several entities"
```

---

### Task 3: Polymer-only label gate and one definition of "the rule ran"

**Risk tier:** high — changes when the strand rule and seed run in from_oemol, and deletes a tracked file (`git rm BACKLOG.md`).

**Depends on:** Task 2

**Files:**
- Modify: `src/structure/oemol_from.cpp` (gate helper and use; `restore_family` signature and rule condition; `ruled` set; snapshot)
- Modify: `docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md` (only if a sentence of 10.3/10.4 no longer matches the code after this task; report any change)
- Modify: `CHANGELOG.md` (narrow the two round-3 caveats)
- Delete: `BACKLOG.md` (after its last two entries are resolved)
- Test: `tests/cpp/structure/test_roundtrip.cpp`

**Interfaces:**
- Consumes: Task 2's `hints` block in from_oemol (leave it as is).
- Produces (oemol_from.cpp, anonymous namespace): `bool polymer_labelled(const Built& b);` (replaces `all_labelled`); `restore_family(Structure& s, const Structure& block, bool is_compnd, const EntityChains& listed, const EntityChains& recorded, std::set<std::string>& ruled)`.

**Mirror:** `tests/cpp/structure/test_roundtrip.cpp` `TokenlessUnsequencedUnlistedAtomChainKeepsTheListedChains` and `strands_after_moving_a_to_c` (round-3 fixtures).

- [ ] **Step 1: Write the failing tests**

In `tests/cpp/structure/test_roundtrip.cpp`, after the Task 2 tests, add:

```cpp
/// Adds a HETATM ligand atom without label ids (no EntityID, no SubChainID),
/// as a docking program would.
void add_unlabelled_ligand(OEChem::OEGraphMol& mol) {
    OEChem::OEAtomBase* atom = mol.NewAtom(8);
    const float xyz[3] = {9.0f, 9.0f, 9.0f};
    mol.SetCoords(atom, xyz);
    OEChem::OEResidue r;
    r.SetName("LIG");
    r.SetChainID('L');
    r.SetResidueNumber(1);
    r.SetHetAtom(true);
    OEChem::OEAtomSetResidue(atom, r);
}

/// An unlabelled ligand does not hide which polymer entity a residue belongs
/// to, so the moved-entity rule still applies (spec 10.4).
TEST(Roundtrip, MovedEntityRuleIgnoresAnUnlabelledLigand) {
    const Structure s = MmcifDocument(passthrough_compnd_unsequenced("A,C"), "t").read_block(0);
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue r = OEChem::OEAtomGetResidue(atom);
        if (std::string(r.GetName()) != "GLY") continue;
        r.SetChainID('C');
        OEChem::OEAtomSetResidue(atom, r);
    }
    add_unlabelled_ligand(mol);
    OEChem::OEAddPDBData(mol, "REMARK", "  99 FORCES THE PAIRS PASS");
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    ASSERT_FALSE(back.entities.empty()) << text;
    EXPECT_EQ(back.entities[0].strand_ids, (Strands{"C"})) << text;
}

/// The same holds for the pass-2 seed: an atomless entity keeps its sequence.
TEST(Roundtrip, SeqresSeedIgnoresAnUnlabelledLigand) {
    const std::string cif = std::string(R"(data_t
loop_
_entity.id
_entity.type
_entity.pdbx_description
1 polymer 'TEST PROTEIN'
2 water WATER
_entity_poly.entity_id 1
_entity_poly.type 'polypeptide(L)'
_entity_poly.pdbx_strand_id A
_entity_poly_seq.entity_id 1
_entity_poly_seq.num 1
_entity_poly_seq.mon_id GLY
)") + PASSTHROUGH_COMPND +
                            atom_site_with("HETATM 1 O O  . HOH B 2 . ? 5.000 0.000 0.000 0.50 20.00 ? 101 HOH A O 1\n");
    const Structure s = MmcifDocument(cif, "t").read_block(0);
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    add_unlabelled_ligand(mol);
    OEChem::OEAddPDBData(mol, "REMARK", "  99 FORCES THE PAIRS PASS");
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    ASSERT_FALSE(back.entities.empty()) << text;
    EXPECT_EQ(back.entities[0].sequence, (std::vector<std::string>{"GLY"})) << text;
    EXPECT_EQ(back.entities[0].strand_ids, (Strands{"A"})) << text;
}

/// A SEQRES the caller adds names the entity's strand: an entity listed on A
/// with its atoms on unlisted chain B, given a SEQRES for B, is written on B
/// with that SEQRES (spec 10.4).
TEST(Roundtrip, AddedSeqresNamesTheStrandOfARecordedEntity) {
    std::string cif = passthrough_compnd_unsequenced("A");
    // Atoms on author chain B, as in TokenlessUnsequencedUnlistedAtomChainKeepsTheListedChains.
    for (const std::string row : {"? 5 GLY A N  1", "? 5 GLY A CA 1"}) {
        const std::size_t at = cif.find(row);
        ASSERT_NE(at, std::string::npos);
        cif[at + 8] = 'B';
    }
    const Structure s = MmcifDocument(cif, "t").read_block(0);
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    OEChem::OEAddPDBData(mol, "SEQRES", "   1 B    1  GLY");
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    ASSERT_FALSE(back.entities.empty()) << text;
    EXPECT_EQ(back.entities[0].strand_ids, (Strands{"B"})) << text;
    EXPECT_EQ(back.entities[0].sequence, (std::vector<std::string>{"GLY"})) << text;
    EXPECT_EQ(record_lines(back, "SEQRES"), (std::vector<std::string>{"SEQRES   1 B    1  GLY"})) << text;
}
```

If the existing round-3 test builds its atoms-on-B fixture differently, reuse that construction instead of the column edit above and say so in your report.

- [ ] **Step 2: Run them to see them fail**

Run: `cmake --build build-mmcif -j` then `build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.MovedEntityRuleIgnores*:Roundtrip.SeqresSeedIgnores*:Roundtrip.AddedSeqresNames*'`
Expected: all three fail (A,C written; sequence lost; strand ids A,B written).

- [ ] **Step 3: The polymer-only gate**

In `src/structure/oemol_from.cpp`, replace `all_labelled` and its doc comment with:

```cpp
/// True when no polymer residue lacks label ids. The strand rule and the
/// pass-2 seed need to know which polymer entity each polymer residue belongs
/// to; an unlabelled ligand or water never reaches the chains they read
/// (spec 10.4). classify decides each residue's kind before entity ids exist.
/// Vacuously true with no polymer residues.
bool polymer_labelled(const Built& b) {
    for (std::size_t ci = 0; ci < b.kind.size(); ++ci) {
        for (std::size_t ri = 0; ri < b.kind[ci].size(); ++ri) {
            if (b.kind[ci][ri] == Kind::POLYMER && !b.labelled[ci][ri]) return false;
        }
    }
    return true;
}
```

and change `const bool fully_labelled = all_labelled(built);` to `const bool fully_labelled = polymer_labelled(built);`, updating the comment above it to say polymer residues. Check that `b.labelled` and `b.kind` have the same shape (both indexed by chain and residue of models[0]); if `labelled` is filled for fewer residues than `kind`, stop and report.

- [ ] **Step 4: One set for "the rule ran"**

In `from_oemol`, declare `std::set<std::string> ruled;` next to `listed` and `recorded`, and in the pass-1 loop add `ruled.insert(e.id);` where `strands_after_move` is applied. In the pass-2 block, at the start of the seed loop where strand ids are reset, add `ruled.clear();` before the loop (the strand ids pass 1 ruled are replaced there).

Change `restore_family`'s signature to take `std::set<std::string>& ruled` last; update both call sites to pass `ruled`. In its rule branch, replace `b.sequence.empty()` with `e.sequence.empty()` (the entity's sequence after pass 2: a SEQRES the caller added names its strands), and add `ruled.insert(e.id);` where the rule is applied. Update the comment there to say so.

Replace the snapshot's selection:

```cpp
        if (is_polymer_entity(e) && e.compnd.empty() && e.sequence.empty() && recorded.count(e.id) != 0)
            decided[e.id] = e.strand_ids;
```

with:

```cpp
        if (ruled.count(e.id) != 0) decided[e.id] = e.strand_ids;
```

(keep `decided`'s `EntityChains` type), and update its comment: the snapshot covers exactly the entities the rule ran for.

- [ ] **Step 5: Run the tests**

Run: `cmake --build build-mmcif -j` then `build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.*'`
Expected: all pass, the three new tests and every round-3 test included (in particular `TokenlessUnsequencedPartlyUnlabelledMoleculeKeepsOneEntity` and `PartlyUnlabelledMoleculeKeepsTheEarlierSeqresSeed`, which unlabel a polymer residue).

Run: `ctest --test-dir build-mmcif --output-on-failure` and the Python suite (Global Constraints).
Expected: all pass.

- [ ] **Step 6: CHANGELOG, spec check and BACKLOG**

In `CHANGELOG.md` `[Unreleased]` / `### Fixed`, in the two round-3 bullets ("A polymer whose atoms moved..." and "Sequences on chains without atoms..."), change the caveat about molecules with a residue lacking label ids so it says polymer residues: "molecules with a polymer residue lacking label ids (for example PDB-origin records) keep the earlier behaviour". Keep the rest of the wording.

Check spec section 10.3 and 10.4 against the code you wrote (they were updated for this round in commit 0fd5283); if a sentence no longer matches, fix it and list it in your report.

Precondition before deleting: `grep -c '^# ' BACKLOG.md` prints `2`, and the headings are `# 2026-12-04: Label-id gate turns the strand fixes off for any unlabelled residue` and `# 2026-12-04: Strand snapshot and restore_family disagree on "unsequenced"`. If anything else is present, stop and report instead. Then `git rm -q BACKLOG.md`.

- [ ] **Step 7: Commit**

```bash
git add src/structure/oemol_from.cpp tests/cpp/structure/test_roundtrip.cpp CHANGELOG.md docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "fix: gate the strand rule on polymer residues and track where it ran"
```

(`git rm` has already staged the deletion of `BACKLOG.md`.)
