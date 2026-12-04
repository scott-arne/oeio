# mmCIF Third Backlog Round Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. A correction added during execution that alters one of the spec's decisions names it: `Correction (<date>), decision <N> (<title>):`.

**Spec:** docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md

**Goal:** Resolve every `BACKLOG.md` entry (spec section 10.3; its section 8.6 rewrite is already committed on this branch and Task 3 verifies it): a tokenless unsequenced entity whose atoms moved between listed chains gets the right strand ids, SEQRES chains of tokenless entities without atoms keep their sequences, and the `restore_family` summary comment matches the code.

**Architecture:** The OEMol's MMCIF block gains a private category, `_oeio_entity_atom_chains`, that records each tokenless unsequenced polymer entity's atom chains when the block is written. `from_oemol` uses it, in pass 1 and pass 2, to rebuild such an entity's strand ids from the block's list, the recorded chains and the current chains. Separately, pass 2 seeds tokenless entities' strand ids with the block's atomless listed chains that still have a SEQRES block, so SEQRES finds the right owner.

**Tech Stack:** C++17, OpenEye OEChem C++ SDK 2026.1, gemmi CIF tokenizer, GoogleTest, CMake (Unix Makefiles).

## Global Constraints

- Spec terms (section 10.3), for a polymer entity with no COMPND tokens (a tokenless entity): L is the block's strand list (`_entity_poly.pdbx_strand_id`), R the chains `_oeio_entity_atom_chains` recorded for it, and N the author chains of models[0] holding its residues now (`atom_chains`), each in the order it is written or found.
- `_oeio_entity_atom_chains` (entity_id, auth_asym_ids) is written only into the OEChem MMCIF block (`write_mmcif_block` with `include_atoms` false), never into mmCIF files. It has one row for every polymer entity with no COMPND tokens and no sequence. `auth_asym_ids` lists N at write time, comma-separated as `pdbx_strand_id` is, and is null (`?`) when the entity has no atoms.
- The strand-id rule for a tokenless unsequenced entity with a recorded row: each chain of L that is not in R or is in N, in L's order, followed by each chain of N that is not in L, in atom order. It runs in pass 1 right after the block is read, and in pass 2 in place of `restore_family`'s `agrees` check for these entities. A block without the category, or an entity without a row, keeps the earlier behaviour.
- Pass-2 seeding: before SEQRES is parsed, a tokenless polymer entity's strand ids are N followed by each chain of L that holds no polymer atoms of any entity and still has a SEQRES block in the molecule's PDB pairs, in L's order. Entities with COMPND tokens keep N, as now.
- Each `BACKLOG.md` entry is removed in the commit that resolves it, and the file is deleted once it is empty (spec section 10.1 rules).
- C++ naming: classes and methods `PascalCase`, free functions `lower_snake_case`, constants `CAPITAL_SNAKE_CASE`; doc comments in the file's existing `///` style; comments explain why.
- No tracked file may contain an absolute home-directory path. Build commands use the environment variables the controller supplies: `OPENEYE_ROOT`, `PYTHON`, `CMAKE_ARGS`. Never write their values into a file.
- Never stage `examples/01-Introduction.ipynb`. Never run `git add -A` or `git add .`; stage named paths only.
- Before every commit, run `git diff --cached | python3 ~/.claude/scripts/realval-scan.py` and expect `hits: 0`. Commit messages are plain conventional-commit lines with no trailers (no `Co-Authored-By`, no attribution).
- Build and test (from the repository root; configure once if `build-mmcif/CMakeCache.txt` does not exist: `cmake -S . -B build-mmcif -DCMAKE_BUILD_TYPE=Release -DOPENEYE_ROOT="$OPENEYE_ROOT" -DPython3_EXECUTABLE="$PYTHON" -DOEIO_BUILD_TESTS=ON $CMAKE_ARGS`):
  - build: `cmake --build build-mmcif -j` (if test discovery times out and deletes `oeio_tests` on a first build, rebuild once; that is a known macOS first-exec stall);
  - focused tests: `build-mmcif/tests/cpp/oeio_tests --gtest_filter='<pattern>'`;
  - C++ suite: `ctest --test-dir build-mmcif --output-on-failure`;
  - Python suite: `PYTHONPATH="$PWD/python" "$PYTHON" -m pytest tests/python -q`.
- Builds take minutes: use a 600000 ms tool timeout.

- **Merge-expected files:** `BACKLOG.md`, `CHANGELOG.md`, `tests/cpp/structure/test_roundtrip.cpp`

## Grounding

- `src/structure/mmcif_read_meta.cpp:1706-1734`: `ParsedMetadata::nonpoly_components`, the accessor shape the new `entity_atom_chains` follows (`find_table`, `Table::str`, an empty map for no block).
- `src/structure/mmcif_read_meta.cpp:50`: `split_list(text, sep)`, used for `pdbx_strand_id` at line 752.
- `src/structure/mmcif_read_meta.cpp:394`: `_oeio_` categories are private, so a read never files `_oeio_entity_atom_chains` as an extra category.
- `src/structure/mmcif_carriers.h:396-424`: the `ParsedMetadata` class the accessor is declared in.
- `src/structure/mmcif_write_meta.cpp:136-150`: `atom_strands(s, id)`, the writer's N; `:196`: `is_polymer(e)`; `:104`: `join`.
- `src/structure/mmcif_write_internal.h:48-97`: `OutTable` and the declared table builders (`plain_table`) the new `entity_atom_chains_table` joins.
- `src/structure/mmcif_write.cpp:1240-1270`: `write_mmcif_block`'s tail, where `include_atoms` gates atom-only output; `:245`: `print_table` prints nothing for an empty table; `:964-975`: a private `OutTable` built with `cif_quote`.
- `src/structure/oemol_from.cpp:372-382`: `atom_chains(s, id)` (N); `:395-452`: `restore_family` and its doc comment; `:1068-1150`: `from_oemol` pass 1 and pass 2.
- `src/structure/oemol_from.cpp:329`: `is_polymer_entity(e)`.
- `tests/cpp/structure/test_roundtrip.cpp:860-994`: the round-2 tests (`passthrough_compnd_with_seqres`, the moved and dropped SEQRES chain tests), the test shape to copy: fixture text, `MmcifDocument(...).read_block(0)`, `to_oemol`, edit the molecule, `write_blocks({record_of(mol)})`, read back.
- `tests/cpp/structure/test_roundtrip.cpp:668-673`: `written_after_pairs_pass(s)`, which forces pass 2 with an added REMARK pair.
- `tests/cpp/structure/test_mmcif_read_meta.cpp:1541-1555`: `ParsedMetadata` accessor test shape.
- `tests/cpp/structure/test_oemol_to.cpp:66-76`: a test on `OEGetMMCIFData(mol)` contents.
- `tests/cpp/support/fixtures.cpp:93-117`: `oeio::test::MINIMAL_ATOMS` (GLY entity 1 on chain A, a water on chain A).

---

### Task 1: Record tokenless unsequenced entities' atom chains in the OEMol block

**Risk tier:** high — adds a persistent private category to the MMCIF block stored on OEMols (and in saved OEB files), a durable record later reads depend on.

**Depends on:** none

**Files:**
- Modify: `src/structure/mmcif_write_internal.h` (declare `entity_atom_chains_table`)
- Modify: `src/structure/mmcif_write_meta.cpp` (define it, outside the anonymous namespace)
- Modify: `src/structure/mmcif_write.cpp` (print it when `include_atoms` is false)
- Modify: `src/structure/mmcif_carriers.h`, `src/structure/mmcif_read_meta.cpp` (`ParsedMetadata::entity_atom_chains`)
- Test: `tests/cpp/structure/test_oemol_to.cpp`, `tests/cpp/structure/test_mmcif_read_meta.cpp`

**Interfaces:**
- Produces: `OutTable entity_atom_chains_table(const Structure& s);` in namespace `oeio::structure` (mmcif_write_internal.h); `std::map<std::string, std::vector<std::string>> ParsedMetadata::entity_atom_chains() const;` returning entity id -> recorded chains (an empty vector for a null `auth_asym_ids`), an empty map when the block has no rows. Task 2 calls `entity_atom_chains()`.

**Mirror:** `src/structure/mmcif_read_meta.cpp:1706-1734` (accessor), `tests/cpp/structure/test_mmcif_read_meta.cpp:1541-1555` (accessor test).

- [ ] **Step 1: Write the failing tests**

In `tests/cpp/structure/test_oemol_to.cpp`, add after `TEST(ToOEMol, PdbPairsAndMmcifBlockAttached)`:

```cpp
/// A tokenless unsequenced entity listed on A,C with atoms on A (spec 10.3).
std::string tokenless_unsequenced(const std::string& strands) {
    return std::string(R"(data_t
_entity.id 1
_entity.type polymer
_entity.pdbx_description 'TEST PROTEIN'
_entity_poly.entity_id 1
_entity_poly.type 'polypeptide(L)'
_entity_poly.pdbx_strand_id )") + strands + R"(
_oeio_structure.compnd_absent yes
loop_
_oeio_pdb_record.ordinal
_oeio_pdb_record.tag
_oeio_pdb_record.value
1 COMPND '    LYSOZYME FROM AN OLDER PROGRAM'
)" + oeio::test::MINIMAL_ATOMS;
}

TEST(ToOEMol, BlockRecordsAtomChainsOfTokenlessUnsequencedEntities) {
    const Structure s = MmcifDocument(tokenless_unsequenced("A,C"), "t").read_block(0);
    ASSERT_FALSE(s.entities.empty());
    ASSERT_TRUE(s.entities[0].compnd.empty());
    ASSERT_TRUE(s.entities[0].sequence.empty());
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    const std::string block = OEChem::OEGetMMCIFData(mol);
    EXPECT_EQ(ParsedMetadata(block).entity_atom_chains(),
              (std::map<std::string, std::vector<std::string>>{{"1", {"A"}}}))
        << block;
    // mmCIF files never carry it.
    std::ostringstream file;
    write_mmcif_block(s, file);
    EXPECT_EQ(file.str().find("_oeio_entity_atom_chains"), std::string::npos) << file.str();
}

TEST(ToOEMol, BlockRecordsNoAtomChainsForSequencedEntities) {
    // The same tokenless entity with a sequence: SEQRES names its strands.
    std::string cif = tokenless_unsequenced("A,C");
    const std::string poly = "_entity_poly.pdbx_strand_id A,C\n";
    cif.replace(cif.find(poly), poly.size(),
                poly + "_entity_poly_seq.entity_id 1\n_entity_poly_seq.num 1\n_entity_poly_seq.mon_id GLY\n");
    const Structure s = MmcifDocument(cif, "t").read_block(0);
    ASSERT_FALSE(s.entities.empty());
    ASSERT_EQ(s.entities[0].sequence, (std::vector<std::string>{"GLY"}));
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    EXPECT_EQ(OEChem::OEGetMMCIFData(mol).find("_oeio_entity_atom_chains"), std::string::npos);
}
```

In `tests/cpp/structure/test_mmcif_read_meta.cpp`, add after `TEST(MmcifMeta, NonpolyComponentsFromEitherCategory)`:

```cpp
TEST(MmcifMeta, EntityAtomChainsByEntity) {
    using Map = std::map<std::string, std::vector<std::string>>;
    const std::string text = "data_t\nloop_\n_oeio_entity_atom_chains.entity_id\n"
                             "_oeio_entity_atom_chains.auth_asym_ids\n1 A,C\n2 ?\n";
    EXPECT_EQ(ParsedMetadata(text).entity_atom_chains(), (Map{{"1", {"A", "C"}}, {"2", {}}}));
    EXPECT_EQ(ParsedMetadata("data_t\n_entry.id x\n").entity_atom_chains(), Map{});
}
```

- [ ] **Step 2: Run them to see them fail**

Run: `cmake --build build-mmcif -j`
Expected: compile error, `entity_atom_chains` is not a member of `ParsedMetadata`.

- [ ] **Step 3: Add the reader accessor**

In `src/structure/mmcif_carriers.h`, inside `class ParsedMetadata`, after the `nonpoly_components()` declaration:

```cpp
    /// \brief Entity id -> the author chains `_oeio_entity_atom_chains`
    /// recorded as holding the entity's atoms when the OEChem block was
    /// written (spec 10.3); an empty list for a null value. Empty for a block
    /// without the category, which 0.7.2 and older wrote.
    std::map<std::string, std::vector<std::string>> entity_atom_chains() const;
```

In `src/structure/mmcif_read_meta.cpp`, after `ParsedMetadata::nonpoly_components`:

```cpp
std::map<std::string, std::vector<std::string>> ParsedMetadata::entity_atom_chains() const {
    if (impl_->doc.blocks.empty()) return {};
    const Table rows = find_table(impl_->doc.blocks[0], "_oeio_entity_atom_chains");
    std::map<std::string, std::vector<std::string>> out;
    for (std::size_t row = 0; row < rows.rows(); ++row) {
        const std::string entity = rows.str(row, "entity_id", "");
        if (entity.empty()) continue;
        out[entity] = split_list(rows.str(row, "auth_asym_ids", ""), ',');
    }
    return out;
}
```

`split_list` drops empty items, so a null (`?`, read as `""`) gives an empty list.

- [ ] **Step 4: Add the writer**

In `src/structure/mmcif_write_internal.h`, after the `plain_table` declaration:

```cpp
/// \brief `_oeio_entity_atom_chains` for the OEChem MMCIF block (spec 10.3):
/// one row for every polymer entity with no COMPND tokens and no sequence,
/// listing the author chains of models[0] holding its residues. Nothing but
/// the block names such an entity's atomless strands, and the block omits
/// the atoms, so from_oemol needs this to tell an unedited strand list from
/// one whose atoms moved.
OutTable entity_atom_chains_table(const Structure& s);
```

In `src/structure/mmcif_write_meta.cpp`, add `#include "oeio/structure/mmcif_write.h"` beside its other includes (it declares `cif_quote`, which this file does not otherwise see), then, outside the anonymous namespace (after line 931's closing `}  // namespace`, next to the other non-static table builders), add:

```cpp
OutTable entity_atom_chains_table(const Structure& s) {
    OutTable t{"_oeio_entity_atom_chains", {"entity_id", "auth_asym_ids"}, {}};
    for (const Entity& e : s.entities) {
        if (!is_polymer(e) || !e.compnd.empty() || !e.sequence.empty()) continue;
        const std::vector<std::string> chains = atom_strands(s, e.id);
        t.rows.push_back({cif_quote(e.id, "_oeio_entity_atom_chains.entity_id"),
                          chains.empty() ? "?"
                                         : cif_quote(join(chains, ","), "_oeio_entity_atom_chains.auth_asym_ids")});
    }
    return t;
}
```

If `is_polymer`, `atom_strands` or `join` sit inside the anonymous namespace that ends at line 931, this function, placed after it in the same file, still sees them.

In `src/structure/mmcif_write.cpp`, in `write_mmcif_block`'s tail, change:

```cpp
    write_private(s, header, conn_ids, assembly_gens, text);
    if (include_atoms) {
        write_segments(s, text);
        write_bonds(s, text);
    }
```

to:

```cpp
    write_private(s, header, conn_ids, assembly_gens, text);
    if (include_atoms) {
        write_segments(s, text);
        write_bonds(s, text);
    } else {
        print_table(text, entity_atom_chains_table(s));
    }
```

- [ ] **Step 5: Run the tests**

Run: `cmake --build build-mmcif -j` then `build-mmcif/tests/cpp/oeio_tests --gtest_filter='ToOEMol.BlockRecords*:MmcifMeta.EntityAtomChains*'`
Expected: 3 tests pass.

Run: `ctest --test-dir build-mmcif --output-on-failure`
Expected: all pass. A test that compared an OEMol block's exact text for a tokenless unsequenced entity now sees the extra category: report it (with its name and the diff) rather than changing it silently.

- [ ] **Step 6: Commit**

```bash
git add src/structure/mmcif_write_internal.h src/structure/mmcif_write_meta.cpp src/structure/mmcif_write.cpp src/structure/mmcif_carriers.h src/structure/mmcif_read_meta.cpp tests/cpp/structure/test_oemol_to.cpp tests/cpp/structure/test_mmcif_read_meta.cpp
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "feat: record tokenless entities' atom chains in the OEMol block"
```

---

### Task 2: Strand ids of a moved tokenless unsequenced entity

Correction (2026-12-04), decision 22 (**A tokenless unsequenced entity's atom chains travel in the OEMol block.**): the rule's tail clause is "each chain of N that is in neither L nor R" (a chain that newly holds atoms), not "each chain of N that is not in L". As first written, an unedited entity whose atoms sit on a chain the block does not list (`pdbx_strand_id A`, atoms on auth chain B, so R = N = B) gained B on every round trip, contradicting the spec's promise that an unedited entity keeps L. The user chose this fix after the Task 2 review; `strands_after_move` skips chains of N already in R, a test pins the A/B case, and spec section 10.3 states the corrected clause.

**Risk tier:** standard — changes `from_oemol`'s pass 1 and pass 2 behaviour for one class of entity.

**Depends on:** Task 1

**Files:**
- Modify: `src/structure/oemol_from.cpp` (helpers near `atom_chains`; `restore_family` and its doc comment; `from_oemol` pass 1 and pass 2)
- Modify: `BACKLOG.md` (remove the entries "Tokenless entity moved between two listed chains gets both back" and "restore_family summary comment overstates the strand-id restore")
- Modify: `CHANGELOG.md` (new `[Unreleased]` section)
- Test: `tests/cpp/structure/test_roundtrip.cpp`

**Interfaces:**
- Consumes: `ParsedMetadata::entity_atom_chains()` (Task 1).
- Produces (oemol_from.cpp, anonymous namespace): `using EntityChains = std::map<std::string, std::vector<std::string>>;`, `std::vector<std::string> strands_after_move(const std::vector<std::string>& listed, const std::vector<std::string>& recorded, const std::vector<std::string>& now);`, and `restore_family(Structure& s, const Structure& block, bool is_compnd, const EntityChains& listed, const EntityChains& recorded)`. Task 3 extends the same `from_oemol` block and reuses `EntityChains` and the `listed` map.

**Mirror:** `tests/cpp/structure/test_roundtrip.cpp:894-934` (move a chain in the molecule, write, read back).

- [ ] **Step 1: Write the failing tests**

In `tests/cpp/structure/test_roundtrip.cpp`, after `TEST(Roundtrip, PassthroughCompndDroppedSeqresChainStaysDropped)`, add:

```cpp
/// A passthrough-only COMPND block whose unsequenced polymer entity 1 has the
/// strand ids \p strands, with atoms on chain A only (spec 10.3).
std::string passthrough_compnd_unsequenced(const std::string& strands) {
    return std::string(R"(data_t
_entity.id 1
_entity.type polymer
_entity.pdbx_description 'TEST PROTEIN'
_entity_poly.entity_id 1
_entity_poly.type 'polypeptide(L)'
_entity_poly.pdbx_strand_id )") + strands + R"(
_oeio_structure.compnd_absent yes
loop_
_oeio_pdb_record.ordinal
_oeio_pdb_record.tag
_oeio_pdb_record.value
1 COMPND '    LYSOZYME FROM AN OLDER PROGRAM'
)" + oeio::test::MINIMAL_ATOMS;
}

/// The strand ids written after entity 1's GLY atoms move from chain A to
/// chain C in the molecule, with pass 2 forced by an added pair when
/// \p force_pass2, and with the block's `_oeio_entity_atom_chains` removed
/// first when \p strip_record (a block 0.7.2 wrote).
std::vector<std::string> strands_after_moving_a_to_c(const std::string& strands, bool force_pass2,
                                                     bool strip_record = false) {
    const Structure s = MmcifDocument(passthrough_compnd_unsequenced(strands), "t").read_block(0);
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue r = OEChem::OEAtomGetResidue(atom);
        if (std::string(r.GetName()) != "GLY") continue;
        r.SetChainID('C');
        OEChem::OEAtomSetResidue(atom, r);
    }
    if (strip_record) {
        std::istringstream in(OEChem::OEGetMMCIFData(mol));
        std::string kept, line;
        while (std::getline(in, line)) {
            if (line.find("_oeio_entity_atom_chains") == std::string::npos) kept += line + "\n";
        }
        OEChem::OESetMMCIFData(mol, kept);
    }
    if (force_pass2) OEChem::OEAddPDBData(mol, "REMARK", "  99 FORCES THE PAIRS PASS");
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_FALSE(back.entities.empty()) << text;
    return back.entities.empty() ? std::vector<std::string>{} : back.entities[0].strand_ids;
}

using Strands = std::vector<std::string>;

/// Nothing but the block names a tokenless unsequenced entity's atomless
/// strands, so the recorded atom chains tell a move from an unedited list:
/// atoms moved from A to C leave C alone, with or without another edit.
TEST(Roundtrip, TokenlessUnsequencedMovedBetweenListedChainsKeepsTheNewChain) {
    EXPECT_EQ(strands_after_moving_a_to_c("A,C", /*force_pass2=*/true), (Strands{"C"}));
    EXPECT_EQ(strands_after_moving_a_to_c("A,C", /*force_pass2=*/false), (Strands{"C"}));
}

/// A strand that was atomless when the block was written stays listed.
TEST(Roundtrip, TokenlessUnsequencedMoveKeepsAtomlessStrands) {
    EXPECT_EQ(strands_after_moving_a_to_c("A,C,D", /*force_pass2=*/true), (Strands{"C", "D"}));
    EXPECT_EQ(strands_after_moving_a_to_c("A,C,D", /*force_pass2=*/false), (Strands{"C", "D"}));
}

/// An unedited entity keeps the block's list, atomless strand included.
TEST(Roundtrip, TokenlessUnsequencedUneditedKeepsTheListedChains) {
    const Structure s = MmcifDocument(passthrough_compnd_unsequenced("A,C"), "t").read_block(0);
    const std::string text = written_after_pairs_pass(s);
    const Structure back = MmcifDocument(text, "w").read_block(0);
    ASSERT_FALSE(back.entities.empty()) << text;
    EXPECT_EQ(back.entities[0].strand_ids, (Strands{"A", "C"})) << text;
}

/// A block without the record, as 0.7.2 wrote it, keeps the earlier result.
TEST(Roundtrip, TokenlessUnsequencedWithoutRecordKeepsEarlierBehaviour) {
    EXPECT_EQ(strands_after_moving_a_to_c("A,C", /*force_pass2=*/true, /*strip_record=*/true),
              (Strands{"A", "C"}));
}
```

- [ ] **Step 2: Run them to see them fail**

Run: `cmake --build build-mmcif -j` then `build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.TokenlessUnsequenced*'`
Expected: `MovedBetweenListedChainsKeepsTheNewChain` and `MoveKeepsAtomlessStrands` fail (A,C and A,C,D written); the unedited and without-record tests pass.

- [ ] **Step 3: Add the rule helper**

In `src/structure/oemol_from.cpp`, after `atom_chains` (line 372-382), add:

```cpp
/// Entity id -> author chains.
using EntityChains = std::map<std::string, std::vector<std::string>>;

/// The strand ids of a tokenless unsequenced polymer entity whose atom chains
/// the block recorded (spec 10.3): each chain of \p listed (the block's
/// pdbx_strand_id) that held no atoms when the block was written (not in
/// \p recorded) or still holds them (in \p now), in listed order, then each
/// chain of \p now the block did not list. A chain whose atoms moved away is
/// dropped; an atomless strand stays.
std::vector<std::string> strands_after_move(const std::vector<std::string>& listed,
                                            const std::vector<std::string>& recorded,
                                            const std::vector<std::string>& now) {
    const auto has = [](const std::vector<std::string>& v, const std::string& c) {
        return std::find(v.begin(), v.end(), c) != v.end();
    };
    std::vector<std::string> out;
    for (const std::string& c : listed) {
        if (!has(recorded, c) || has(now, c)) out.push_back(c);
    }
    for (const std::string& c : now) {
        if (!has(listed, c)) out.push_back(c);
    }
    return out;
}

/// Whether \p e is a polymer entity with no COMPND tokens and no sequence,
/// the entities `_oeio_entity_atom_chains` covers.
bool tokenless_unsequenced(const Entity& e) {
    return is_polymer_entity(e) && e.compnd.empty() && e.sequence.empty();
}
```

- [ ] **Step 4: Apply it in pass 1**

In `from_oemol`, replace:

```cpp
    if (parsed) parsed->read_into(s);
```

with:

```cpp
    if (parsed) parsed->read_into(s);
    // The block's strand lists of tokenless polymer entities, before anything
    // below changes them, and the atom chains the block recorded for the
    // unsequenced ones (spec 10.3). A recorded entity gets its strand ids from
    // the rule now, so the result does not depend on whether pass 2 runs.
    EntityChains listed;
    EntityChains recorded;
    if (parsed) recorded = parsed->entity_atom_chains();
    for (Entity& e : s.entities) {
        if (!is_polymer_entity(e) || !e.compnd.empty()) continue;
        listed[e.id] = e.strand_ids;
        const auto row = recorded.find(e.id);
        if (e.sequence.empty() && row != recorded.end())
            e.strand_ids = strands_after_move(e.strand_ids, row->second, atom_chains(s, e.id));
    }
```

- [ ] **Step 5: Apply it in pass 2 and correct the summary comment**

Change `restore_family`'s signature and call sites to pass `listed` and `recorded`:

```cpp
void restore_family(Structure& s, const Structure& block, bool is_compnd, const EntityChains& listed,
                    const EntityChains& recorded) {
```

and, in `from_oemol`:

```cpp
        if (keep_compnd && restorable(true)) restore_family(s, block, true, listed, recorded);
        if (keep_source && restorable(false)) restore_family(s, block, false, listed, recorded);
```

Inside `restore_family`, replace:

```cpp
        if (!b.compnd.empty() || agrees) e.strand_ids = b.strand_ids;
```

with:

```cpp
        // A tokenless unsequenced entity the block recorded takes the rule
        // instead, from the block's own list (spec 10.3).
        const auto row = recorded.find(e.id);
        const auto list = listed.find(e.id);
        if (b.compnd.empty() && b.sequence.empty() && row != recorded.end() && list != listed.end()) {
            e.strand_ids = strands_after_move(list->second, row->second, atom_chains(s, e.id));
        } else if (!b.compnd.empty() || agrees) {
            e.strand_ids = b.strand_ids;
        }
```

In `restore_family`'s doc comment, replace:

```cpp
/// `_entity_name_com` rows), plus the polymer descriptions and strand ids
/// pass 2 cleared because MOLECULE and CHAIN carry them, plus the family's
/// passthrough records.
```

with:

```cpp
/// `_entity_name_com` rows), plus the polymer descriptions pass 2 cleared
/// because MOLECULE carries them, plus the family's passthrough records.
/// Strand ids come back for an entity with COMPND tokens; for a tokenless
/// entity only under the conditions the comment in the body gives, or by
/// strands_after_move when the block recorded its atom chains.
```

Leave `restore_family`'s other `b.strand_ids` uses as they are: `b` is the block copy taken after pass 1, so for a recorded entity `listed` (taken before pass 1 changed it) is what the rule reads.

- [ ] **Step 6: Run the tests**

Run: `cmake --build build-mmcif -j` then `build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.*'`
Expected: all pass, the four new tests included.

Run: `ctest --test-dir build-mmcif --output-on-failure`
Expected: all pass.

- [ ] **Step 7: Update BACKLOG.md and CHANGELOG.md**

In `BACKLOG.md`, delete the entry headed `# 2026-12-03: Tokenless entity moved between two listed chains gets both back` (heading, paragraph and Source line) and the entry headed `# 2026-12-03: restore_family summary comment overstates the strand-id restore`, with the blank line before each. Leave the third entry.

In `CHANGELOG.md`, insert above `## [0.7.2] - 2026-12-04`:

```markdown
## [Unreleased]

### Fixed

- **A polymer whose atoms moved to another listed chain keeps only that
  chain.** For an entity with no COMPND tokens and no sequence, listed on
  chains A and C with its atoms on A, moving the atoms to C in the OEMol
  wrote the strand list A,C, so A came out as a chain with no atoms. The
  OEMol's MMCIF block now records which chains held the atoms when it was
  written, and the strand list is rebuilt from it: C. Blocks written by
  0.7.2 and earlier keep the previous behaviour.

```

- [ ] **Step 8: Commit**

```bash
git add src/structure/oemol_from.cpp tests/cpp/structure/test_roundtrip.cpp BACKLOG.md CHANGELOG.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "fix: rebuild a moved tokenless polymer's strand ids from the recorded atom chains"
```

---

### Task 3: SEQRES chains of tokenless entities without atoms keep their sequences

**Risk tier:** high — changes how pass 2 assigns SEQRES chains to entities and deletes a tracked file (`git rm BACKLOG.md`), which the rubric counts as a destructive git operation.

**Depends on:** Task 2

**Files:**
- Modify: `src/structure/oemol_from.cpp` (helpers; the pass-2 strand-id seed in `from_oemol`)
- Modify: `BACKLOG.md` (remove the last entry; delete the file, now empty)
- Modify: `CHANGELOG.md` (second bullet under `[Unreleased]` / `### Fixed`)
- Test: `tests/cpp/structure/test_roundtrip.cpp`

**Interfaces:**
- Consumes: `EntityChains`, the `listed` map built in pass 1 (Task 2), `atom_chains`, `is_polymer_entity`, and `pairs` (the molecule's PDB pairs, already a local in `from_oemol`).
- Produces (oemol_from.cpp, anonymous namespace): `std::set<std::string> seqres_chains(const std::vector<PdbRecord>& pairs);` and `std::set<std::string> polymer_atom_chains(const Structure& s);`.

**Mirror:** `tests/cpp/structure/test_roundtrip.cpp:936-967` (`PassthroughCompndDroppedSeqresChainStaysDropped`).

- [ ] **Step 1: Write the failing tests**

In `tests/cpp/structure/test_roundtrip.cpp`, after the Task 2 tests, add:

```cpp
/// The atom_site loop of MINIMAL_ATOMS, with the rows \p rows.
std::string atom_site_with(const std::string& rows) {
    return R"(loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.pdbx_formal_charge
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
)" + rows;
}

const char* const PASSTHROUGH_COMPND = R"(_oeio_structure.compnd_absent yes
loop_
_oeio_pdb_record.ordinal
_oeio_pdb_record.tag
_oeio_pdb_record.value
1 COMPND '    LYSOZYME FROM AN OLDER PROGRAM'
)";

/// A sequenced tokenless entity with no atoms: SEQRES must still find it on
/// pass 2, so it keeps its sequence and no new entity takes its chain.
TEST(Roundtrip, AtomlessTokenlessEntityKeepsItsSequence) {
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
    ASSERT_EQ(record_lines(s, "SEQRES"), (std::vector<std::string>{"SEQRES   1 A    1  GLY"}));
    const std::string text = written_after_pairs_pass(s);
    const Structure back = MmcifDocument(text, "w").read_block(0);
    const auto polymers = std::count_if(back.entities.begin(), back.entities.end(),
                                        [](const Entity& e) { return e.type == "polymer"; });
    EXPECT_EQ(polymers, 1) << text;
    ASSERT_FALSE(back.entities.empty()) << text;
    EXPECT_EQ(back.entities[0].id, "1") << text;
    EXPECT_EQ(back.entities[0].sequence, (std::vector<std::string>{"GLY"})) << text;
    EXPECT_EQ(back.entities[0].strand_ids, (Strands{"A"})) << text;
}

/// The same entity next to a polymer that holds atoms: SEQRES used to pass
/// through as text, and both entities lost their sequences.
TEST(Roundtrip, AtomlessTokenlessEntityBesidePolymerKeepsBothSequences) {
    const std::string cif = std::string(R"(data_t
loop_
_entity.id
_entity.type
_entity.pdbx_description
1 polymer 'TEST PROTEIN'
2 water WATER
3 polymer OTHER
loop_
_entity_poly.entity_id
_entity_poly.type
_entity_poly.pdbx_strand_id
1 'polypeptide(L)' A
3 'polypeptide(L)' B
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 GLY
3 1 ALA
)") + PASSTHROUGH_COMPND +
                            atom_site_with("ATOM   2 N N  . ALA C 3 1 ? 0.000 0.000 0.000 1.00 10.00 ? 1 ALA B N  1\n"
                                           "HETATM 1 O O  . HOH B 2 . ? 5.000 0.000 0.000 0.50 20.00 ? 101 HOH A O 1\n");
    const Structure s = MmcifDocument(cif, "t").read_block(0);
    const std::string text = written_after_pairs_pass(s);
    const Structure back = MmcifDocument(text, "w").read_block(0);
    std::map<std::string, std::vector<std::string>> sequences;
    for (const Entity& e : back.entities) {
        if (e.type == "polymer") sequences[e.id] = e.sequence;
    }
    EXPECT_EQ(sequences, (std::map<std::string, std::vector<std::string>>{{"1", {"GLY"}}, {"3", {"ALA"}}})) << text;
}

/// An entity listed A,C with atoms only on A keeps its sequence and both
/// chains through pass 2.
TEST(Roundtrip, TokenlessEntityWithAtomlessSeqresStrandKeepsItsSequence) {
    const Structure s = MmcifDocument(passthrough_compnd_with_seqres("A,C"), "t").read_block(0);
    ASSERT_EQ(record_lines(s, "SEQRES"),
              (std::vector<std::string>{"SEQRES   1 A    1  GLY", "SEQRES   1 C    1  GLY"}));
    const std::string text = written_after_pairs_pass(s);
    const Structure back = MmcifDocument(text, "w").read_block(0);
    ASSERT_FALSE(back.entities.empty()) << text;
    EXPECT_EQ(back.entities[0].sequence, (std::vector<std::string>{"GLY"})) << text;
    EXPECT_EQ(back.entities[0].strand_ids, (Strands{"A", "C"})) << text;
    EXPECT_EQ(record_lines(back, "SEQRES"), record_lines(s, "SEQRES")) << text;
}
```

If `Entity::type` holds the type in another case than `"polymer"` in these fixtures, compare with the file's existing lower-casing helper or `is_polymer_entity`'s rule (`lower(e.type) == "polymer"`).

- [ ] **Step 2: Run them to see them fail**

Run: `cmake --build build-mmcif -j` then `build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.AtomlessTokenless*:Roundtrip.TokenlessEntityWithAtomless*'`
Expected: all three fail (a second polymer entity in the first; empty sequences in the second and third).

- [ ] **Step 3: Add the helpers**

In `src/structure/oemol_from.cpp`, after `tokenless_unsequenced` (Task 2), add:

```cpp
/// Chain identifiers of the SEQRES records in \p pairs (PDB column 12; the
/// pair's value starts at column 7).
std::set<std::string> seqres_chains(const std::vector<PdbRecord>& pairs) {
    std::set<std::string> out;
    for (const PdbRecord& p : pairs) {
        if (trim_tag(p.first) != "SEQRES" || p.second.size() < 6) continue;
        out.insert(std::string(1, p.second[5]));
    }
    return out;
}

/// Author chains of models[0] holding a residue of any polymer entity.
std::set<std::string> polymer_atom_chains(const Structure& s) {
    std::set<std::string> polymers;
    for (const Entity& e : s.entities) {
        if (is_polymer_entity(e)) polymers.insert(e.id);
    }
    std::set<std::string> out;
    for (const Chain& c : s.models[0].chains) {
        for (const Residue& r : c.residues) {
            if (polymers.count(r.entity_id) != 0) out.insert(c.auth_id);
        }
    }
    return out;
}
```

- [ ] **Step 4: Seed SEQRES ownership in pass 2**

In `from_oemol`'s pass-2 block, replace:

```cpp
        // Without COMPND CHAIN lists, SEQRES finds its entity through the
        // chains whose atoms belong to it.
        for (Entity& e : s.entities) {
            if (is_polymer_entity(e)) e.strand_ids = atom_chains(s, e.id);
        }
```

with:

```cpp
        // Without COMPND CHAIN lists, SEQRES finds its entity through the
        // chains whose atoms belong to it, and, for a tokenless entity,
        // through the chains the block listed for it that hold no polymer
        // atoms but still have a SEQRES block: without them a sequence on an
        // atomless strand would find no entity (spec 10.3). A chain dropped
        // from SEQRES is not seeded, so it stays dropped.
        const std::set<std::string> sequenced = seqres_chains(pairs);
        const std::set<std::string> occupied = polymer_atom_chains(s);
        for (Entity& e : s.entities) {
            if (!is_polymer_entity(e)) continue;
            std::vector<std::string> seed = atom_chains(s, e.id);
            const auto list = listed.find(e.id);
            if (list != listed.end()) {
                for (const std::string& c : list->second) {
                    if (occupied.count(c) == 0 && sequenced.count(c) != 0 &&
                        std::find(seed.begin(), seed.end(), c) == seed.end())
                        seed.push_back(c);
                }
            }
            e.strand_ids = seed;
        }
```

`listed` holds tokenless polymer entities only (Task 2's pass-1 loop), so entities with COMPND tokens keep their atom chains, as the spec requires. This block runs after `clear_mapped_families(s)`, which clears strand ids and descriptions but not `Entity::type`, so `polymer_atom_chains` still sees every polymer.

- [ ] **Step 5: Run the tests**

Run: `cmake --build build-mmcif -j` then `build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.*'`
Expected: all pass, including the three new tests, `PassthroughCompndDroppedSeqresChainStaysDropped` and `PassthroughCompndPolymerMovedToAnotherChainKeepsOnlyTheNewChain`.

Run: `ctest --test-dir build-mmcif --output-on-failure`
Expected: all pass.

Run: `cmake --build build-mmcif --target oeio_python -j` then `PYTHONPATH="$PWD/python" "$PYTHON" -m pytest tests/python -q`
Expected: all pass.

- [ ] **Step 6: Update BACKLOG.md and CHANGELOG.md**

`BACKLOG.md` now holds only the entry headed `# 2026-12-03: Atomless tokenless polymer entity could share a chain after pass 2`; this task resolves it, so delete the file: `git rm -q BACKLOG.md`.

Before deleting it, confirm the precondition: `grep -c '^# ' BACKLOG.md` prints `1` and that heading is the one above. If any other entry is present, stop and report it instead of deleting the file.

Spec section 10.3 also requires section 8.6 to point at the OEB hand-off; that edit is already on this branch (commits 5004596 and e9a6e70). Confirm it: `grep -n "^### 8.6 Static builds" docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md` prints one line, and `grep -c "_bridge_" docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md` prints `0`. Report both outputs; a mismatch is a finding to report, not something to edit here.

In `CHANGELOG.md`, under `## [Unreleased]` / `### Fixed`, add after the Task 2 bullet:

```markdown
- **Sequences on chains without atoms survive an edit.** When another PDB
  pair of an OEMol was edited, a polymer entity with no COMPND tokens whose
  SEQRES chain held no atoms lost its sequence: a new entity took the chain,
  or, next to another polymer, every entity's sequence was dropped. The
  sequence now stays with the entity that listed the chain.
```

- [ ] **Step 7: Commit**

```bash
git add src/structure/oemol_from.cpp tests/cpp/structure/test_roundtrip.cpp CHANGELOG.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "fix: keep SEQRES on atomless chains with their tokenless entity"
```

(`git rm` has already staged the deletion of `BACKLOG.md`, so it is part of this commit.)
