# mmCIF Second Backlog Round Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. A correction added during execution that alters one of the spec's decisions names it: `Correction (<date>), decision <N> (<title>):`.

**Spec:** `docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md`

**Goal:** Resolve every entry of `BACKLOG.md` (spec section 10.2, delivery stage 7), delete the file, and replace the author's home-directory paths in the planning documents with repository-relative paths or neutral stand-ins.

**Architecture:** Fixes inside the existing native mmCIF stack: the OEMol bridge's pass 2 (`src/structure/oemol_from.cpp`), the HEADER codec (`src/structure/pdb_records.cpp`), the branch-scheme writer and the connection-element carrier (`src/structure/mmcif_write.cpp`, `src/structure/mmcif_read_meta.cpp`, `src/structure/mmcif_carriers.{h,cpp}`), documentation of the branch-scheme rule (spec 7.2 and 10.1, `CHANGELOG.md`), and a mechanical path cleanup in `docs/`.

**Tech Stack:** C++17, OpenEye Toolkits 2026.1 (OEChem), gemmi v0.7.5 CIF tokenizer, GoogleTest, SWIG, Python 3.11+, pytest.

## Global Constraints

- gemmi is pinned to tag `v0.7.5`, used for `gemmi/cif.hpp` only, and included only from `src/structure/*.cpp`; no oeio public header includes a gemmi header.
- New code follows oeio's existing style: PascalCase types, lower_snake_case functions and methods, `CAPITAL_SNAKE_CASE` constants, Doxygen `///` comments with `\brief`/`\param`. Comments explain why, not what.
- New C++ code lives in namespace `oeio::structure`.
- Each private `_oeio_` item is written only when the model differs from what the reader derives; a `Structure` read from a wwPDB block writes none (`MmcifWrite.WwpdbFixturesWriteNoPrivateItems` stays green).
- Every existing test stays green; every behaviour change gets a test that fails before it.
- `BACKLOG.md`: each task removes the entry it resolves, in its own commit; the last task to remove an entry deletes the file when it is empty. An item that turns into a question for the user stays and is reported as NEEDS_CONTEXT.
- No tracked file may hold the author's home-directory path (the absolute path of the user's home directory). Write repository-relative paths in every file, this plan's commits included.
- Every commit passes the leak scan: `git diff --cached | python3 ~/.claude/scripts/realval-scan.py` prints `hits: 0`. Stage files by explicit path; never `git add -A` or `git add .`; never stage `examples/01-Introduction.ipynb`.
- Commit messages carry no attribution lines.
- Commands that reach the network use the proxy variables the session already provides; never prefix a command with `HTTP_PROXY=`/`HTTPS_PROXY=`. Never install packages into a shared micromamba environment.
- **Merge-expected files:** `BACKLOG.md`, `CHANGELOG.md`, `tests/cpp/structure/test_roundtrip.cpp`

### Build and test commands (used by every task)

The build directory `build-mmcif` is already configured (shared OpenEye build). From the repository root:

```bash
cmake --build build-mmcif -j 8
build-mmcif/tests/cpp/oeio_tests --gtest_filter='<filter>'
ctest --test-dir build-mmcif --output-on-failure
PYTHONPATH=python python -m pytest tests/python -q
```

`python` here is an interpreter with the OpenEye toolkits installed; the task brief names the one to use. If a build fails with `gtest_discover_tests` timing out, rebuild once (known macOS flake).

## Grounding

- Pass 2 of `from_oemol`: `src/structure/oemol_from.cpp:1009-1023` (the `pass2` decision, `clear_mapped_families`, `from_pdb_records`); `clear_mapped_families` at `src/structure/oemol_from.cpp:334`.
- COMPND/SOURCE codec: `src/structure/pdb_records_entity.cpp:29-40` (`token_end`), `:62-110` (`parse_blocks`), `:129-139` (`compnd_safe`), `:290-300` (emit and split by family).
- Pass-2 test shape: `tests/cpp/structure/test_roundtrip.cpp:607-640` (`CompndSynonymRowsSurviveThePairsPass`), `:645-669` (`two_name_rows`, `written_after_pairs_pass`), `:692-720` (`CompndUnsafeSynonymStaysOutOfCompnd`).
- HEADER decode: `src/structure/pdb_records.cpp:425-455` (`read_free_text`, the `map_or_pass` branch and the loose branch); loose id rule `src/structure/pdb_records.cpp:365-380`.
- HEADER id test shape: `tests/cpp/structure/test_roundtrip.cpp:2592-2620` (`LooseHeaderIdReplacesStaleEntryId`); `tests/cpp/structure/test_oemol_from.cpp:1074` (`LooseHeaderIdReplacesTheBlockEntryId`).
- Branch scheme writer: `src/structure/mmcif_write.cpp:379-569` (`regenerate_branch_scheme`; the two name passes at `:459-460`).
- Branch scheme tests: `tests/cpp/structure/test_roundtrip.cpp:2202-2342` (`GlycoproteinBranchScheme*` on the 1A14 fixture, `row_maps`, `glycoprotein_scheme_after_replacing_man4`).
- Partner element: writer `src/structure/mmcif_write.cpp:694-711` (`partner_atom_element`), `:942-953` (`_oeio_conn_element`); reader `src/structure/mmcif_read_meta.cpp:464-543` (`ModelIndex`), `:1266-1287` (partner atom resolution); `derived_conn_element` `src/structure/mmcif_carriers.h:350-357`, `src/structure/mmcif_carriers.cpp:783`.
- Connection-element test shape: `tests/cpp/structure/test_mmcif_write.cpp:1020-1046` (`ConnElementKeyedByTheWrittenStructConnId`).
- Branch-scheme wording (already amended in the spec, the model for the CHANGELOG text): spec section 7.2 `docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md:733-772`; `CHANGELOG.md:57-68`; CHANGELOG known limits `CHANGELOG.md:82-93`.
- none: no existing pattern for path stand-ins in the docs (Task 6 defines them from spec 10.2).

---

### Task 1: An unedited COMPND or SOURCE family keeps the block's values on pass 2

**Risk tier:** standard — changes how pass 2 merges two metadata sources.

**Depends on:** none

**Files:**
- Modify: `src/structure/oemol_from.cpp` (pass 2, around `:1009-1023`)
- Modify: `CHANGELOG.md` (known limit)
- Modify: `BACKLOG.md` (remove the entry "COMPND values containing "; TOKEN:"")
- Test: `tests/cpp/structure/test_roundtrip.cpp`

**Interfaces:**
- Consumes: `to_pdb_records(const Structure&)`, `logical_pdb_records(...)`, `molecule_pairs(mol)`, `clear_mapped_families(Structure&)`, `from_pdb_records(pairs, Structure&)`, all existing.
- Produces: no new public names. A file-local helper in `oemol_from.cpp` is fine.

**Behaviour (spec 10.2, first bullet):** When pass 2 runs and the block exists, compare the molecule's COMPND records with the COMPND records `to_pdb_records(s)` renders from the Structure read from the block (`s` before `clear_mapped_families`), as logical records (`logical_pdb_records` on the COMPND-tagged records of each side). Equal means the family is unedited: after `from_pdb_records`, every Structure value COMPND carries is restored from the block's copy: each entity's `description`, its COMPND spec tokens, its `strand_ids` (CHAIN), and the `_entity_name_com` rows in `Structure::extra_rows`. Do the same for SOURCE with the values SOURCE carries. Find the exact set of fields by reading what `read_compnd_source` in `src/structure/pdb_records_entity.cpp` writes; restore exactly those, no more. An edited family keeps today's behaviour.

- [ ] **Step 1: Write the failing tests.** Add next to `CompndUnsafeSynonymStaysOutOfCompnd` in `tests/cpp/structure/test_roundtrip.cpp`:

```cpp
/// A value PDB text cannot delimit ("; EC: " inside MOLECULE or the first
/// name, a last name ending in ';') splits when COMPND is parsed back. An
/// unedited COMPND keeps the block's values even when another edit forces
/// the bridge's second pass.
TEST(Roundtrip, UneditedCompndKeepsUndelimitableValues) {
    const std::string source = std::string(R"(data_t
_entity.id 1
_entity.type polymer
_entity.pdbx_description 'TEST PROTEIN; EC: 1.1.1.1'
loop_
_entity_name_com.entity_id
_entity_name_com.name
1 'FIRST; EC: 2.2.2.2'
1 'SECOND NAME;'
_entity_poly.entity_id 1
_entity_poly.type 'polypeptide(L)'
_entity_poly.pdbx_strand_id A
)") + oeio::test::MINIMAL_ATOMS;
    const Structure s = MmcifDocument(source, "t").read_block(0);
    const std::string text = written_after_pairs_pass(s);
    const Structure back = MmcifDocument(text, "w").read_block(0);
    ASSERT_FALSE(back.entities.empty()) << text;
    EXPECT_EQ(back.entities[0].description, "TEST PROTEIN; EC: 1.1.1.1") << text;
    EXPECT_EQ(written_name_rows(text), (std::vector<std::string>{"'FIRST; EC: 2.2.2.2'", "'SECOND NAME;'"}))
        << text;
}
```

`written_name_rows` returns raw gemmi values, quotes included, as the neighbouring tests show. Also give the source entity an `_entity.pdbx_ec` value (a COMPND `EC` token; check the item name against `EntityCompndAndGenSource` in `tests/cpp/structure/test_mmcif_read_meta.cpp:260`) and assert that `back` has the same COMPND spec tokens for entity 1 and the same `strand_ids` as `s`, so a restore that skips the tokens or the CHAIN list fails. Add a second test, `Roundtrip.UneditedSourceKeepsUndelimitableValues`, with the same shape for SOURCE: an `_entity_src_gen` item the reader maps to a SOURCE token (read `EntityCompndAndGenSource` in `tests/cpp/structure/test_mmcif_read_meta.cpp:260` for the items and the tokens they map to; `pdbx_gene_src_scientific_name` -> `ORGANISM_SCIENTIFIC` is one) whose value holds `; EXPRESSION_SYSTEM: X` (e.g. `'HOMO SAPIENS; EXPRESSION_SYSTEM: X'`). After `written_after_pairs_pass`, reading the written block back gives the same value for that item (compare raw values with a gemmi lookup as `written_name_rows` does), and the read-back entity's full SOURCE token list equals the source Structure's.

- [ ] **Step 2: Run the tests to verify they fail.** `cmake --build build-mmcif -j 8 && build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.UneditedCompnd*:Roundtrip.UneditedSource*'`. Expected: FAIL, the description comes back cut at `; EC:`.

- [ ] **Step 3: Implement the restore** in `from_oemol` as described above.

- [ ] **Step 4: Run the tests to verify they pass**, then the COMPND and pass-2 neighbours: `build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.*Compnd*:Roundtrip.*Source*:FromOEMol.*:PdbEntity.*'`, then `ctest --test-dir build-mmcif --output-on-failure`.

- [ ] **Step 5: CHANGELOG known limit.** Add to the "Known limits of mmCIF -> mmCIF" bullet in `CHANGELOG.md` (around `:82`): "A COMPND or SOURCE value holding `;` followed by a token name (`; EC: `), or a SYNONYM name ending in `;`, cannot be delimited in PDB text: it survives while the family's PDB records are unedited and splits once they are edited."

- [ ] **Step 6: Remove the entry** "2026-12-03: COMPND values containing "; TOKEN:"" from `BACKLOG.md`.

- [ ] **Step 7: Commit.**

```bash
git add src/structure/oemol_from.cpp tests/cpp/structure/test_roundtrip.cpp CHANGELOG.md BACKLOG.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "fix: keep block values of an unedited COMPND or SOURCE family on pass 2"
```

---

### Task 2: A re-rendered HEADER's idCode replaces the held entry id

**Risk tier:** standard — behaviour change reached through the OEMol bridge; tested at the codec and through `from_oemol`.

**Depends on:** none

**Files:**
- Modify: `src/structure/pdb_records.cpp` (`read_free_text`, the `map_or_pass` branch)
- Modify: `BACKLOG.md` (remove "Stale entry id after a re-rendered HEADER edit")
- Test: `tests/cpp/structure/test_roundtrip.cpp`, `tests/cpp/structure/test_oemol_from.cpp`

**Interfaces:**
- Consumes: `header_with_id(classification, iso_date, id)` and `pdb_headers(...)` test helpers, `from_pdb_records`, `write_mmcif_block`, `read_metadata_text` (all used by `LooseHeaderIdReplacesStaleEntryId`).
- Produces: nothing new.

- [ ] **Step 1: Write the failing test** after `LooseHeaderIdReplacesStaleEntryId`:

```cpp
/// A HEADER that re-renders as wwPDB's (the mapped branch) follows the loose
/// branch's id rule: its idCode replaces an entry id held from the MMCIF
/// block, so an edited idCode reaches _entry.id. Without an idCode the held
/// id stays.
TEST(Roundtrip, RenderedHeaderIdReplacesStaleEntryId) {
    Structure s;
    s.meta.entry_id = "OLD1";
    from_pdb_records({{"HEADER", "    TRANSFERASE                             20-AUG-07   1ABC"}}, s);
    EXPECT_EQ(s.meta.id_code, "1ABC");
    EXPECT_TRUE(s.meta.header_verbatim.empty());
    EXPECT_TRUE(s.meta.entry_id.empty());
    std::ostringstream written;
    write_mmcif_block(s, written);
    EXPECT_EQ(written.str().find("OLD1"), std::string::npos) << written.str();
    Structure back;
    read_metadata_text(written.str(), back);
    EXPECT_EQ(back.meta.entry_id, "1ABC");

    Structure kept;
    kept.meta.entry_id = "OLD1";
    from_pdb_records({{"HEADER", "    TRANSFERASE                             20-AUG-07"}}, kept);
    EXPECT_EQ(kept.meta.entry_id, "OLD1");
}
```

Then the path where the defect shows, in `tests/cpp/structure/test_oemol_from.cpp` after `LooseHeaderIdReplacesTheBlockEntryId` (which it mirrors): an mmCIF-origin molecule whose HEADER pair is edited to another idCode.

```cpp
/// An mmCIF-origin molecule (block with _entry.id 1ABC) whose HEADER pair is
/// edited to idCode 2XYZ, in the form that re-renders as wwPDB's: the
/// written _entry.id follows the edit, not the block.
TEST(FromOEMol, RenderedHeaderIdReplacesTheBlockEntryId) {
    OEChem::OEGraphMol mol;
    add_atom(mol, "N", OEChem::OEElemNo::N, "GLY", 1, 0.0);
    add_atom(mol, "CA", OEChem::OEElemNo::C, "GLY", 1, 1.458);
    add_atom(mol, "C", OEChem::OEElemNo::C, "GLY", 1, 2.009);
    add_atom(mol, "O", OEChem::OEElemNo::O, "GLY", 1, 3.0);
    OEChem::OEAddPDBData(mol, "HEADER", "    TRANSFERASE                             20-AUG-07   2XYZ");
    OEChem::OESetMMCIFData(mol, "data_1ABC\n_entry.id 1ABC\n");
    const Structure s = from_oemol(mol);
    std::ostringstream written;
    write_mmcif_block(s, written);
    EXPECT_NE(written.str().find("_entry.id 2XYZ\n"), std::string::npos) << written.str();
    EXPECT_EQ(written.str().find("_entry.id 1ABC"), std::string::npos) << written.str();
}
```

Better still, if it fits in a few lines: read a real mmCIF block (e.g. `oeio::test::MINIMAL_ATOMS` with `_entry.id 1ABC` and a `_struct_keywords`/`_pdbx_database_status` pair that renders a wwPDB HEADER), `to_oemol` it, replace its HEADER pair's idCode, and write through `from_oemol`; keep the hand-built molecule above either way.

If the first `from_pdb_records` call does not take the mapped branch (check `s.meta.header_verbatim` is empty; the line must re-render exactly), adjust the spacing of the HEADER value until `render_header` reproduces it: classification in columns 11-50, date in 51-59, three spaces, idCode in 63-66.

- [ ] **Step 2: Run it to verify it fails.** `cmake --build build-mmcif -j 8 && build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.RenderedHeaderIdReplacesStaleEntryId:FromOEMol.RenderedHeaderIdReplacesTheBlockEntryId'`. Expected: both FAIL on the old entry id.

- [ ] **Step 3: Implement.** In `read_free_text` (`src/structure/pdb_records.cpp`), the mapped branch becomes:

```cpp
        if (map_or_pass({headers.front()}, decode, render_header, h, s)) {
            m.classification = h.classification;
            m.deposition_date = h.date;
            m.id_code = h.id_code;
            // As in the loose branch: a decoded idCode drops an entry id held
            // from elsewhere (from_oemol keeps its MMCIF block's), which
            // _entry.id would otherwise prefer.
            if (!h.id_code.empty()) m.entry_id.clear();
        } else {
```

- [ ] **Step 4: Run the test and the HEADER neighbours.** `build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.*Header*:PdbRecords.*Header*:FromOEMol.*Header*:MmcifWrite.*EntryId*:MmcifMeta.*'`, then `ctest --test-dir build-mmcif --output-on-failure`. A wwPDB block whose `_entry.id` equals its HEADER idCode must still write the same `_entry.id`.

- [ ] **Step 5: Remove the entry** "2026-12-03: Stale entry id after a re-rendered HEADER edit" from `BACKLOG.md`.

- [ ] **Step 6: Commit.**

```bash
git add src/structure/pdb_records.cpp tests/cpp/structure/test_roundtrip.cpp tests/cpp/structure/test_oemol_from.cpp BACKLOG.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "fix: let a re-rendered HEADER idCode replace the held entry id"
```

---

### Task 3: Branch-scheme matching starts with the convention that names more residues

**Risk tier:** high — changes row selection in a writer of durable `_pdbx_branch_scheme` records.

**Depends on:** none

**Files:**
- Modify: `src/structure/mmcif_write.cpp` (`regenerate_branch_scheme`, the two `pass(...)` calls at `:459-460` and the function's doc comment)
- Modify: `BACKLOG.md` (remove "Branch-scheme pdb_* matching in auth-convention sources")
- Test: `tests/cpp/structure/test_roundtrip.cpp`

**Interfaces:**
- Consumes: the existing `pass`, `names` lambdas and `Found` enum inside `regenerate_branch_scheme`.
- Produces: nothing new outside the function.

**Behaviour (spec 10.2, third bullet):** Before any row is taken, score each name convention by running its name pass alone, exactly as `pass` does (greedy, residues in atom order, first unused row), on scratch `used`/`match` copies. A score is (residues matched, residues matched in order): a residue is in order when its row is the k-th row of its subchain in `source_order` (the per-`asym_id` row lists the function already builds; move that block above the scoring) and the residue is the k-th residue of its `label_asym_id` in atom order. Compare scores lexicographically; run `pass(Found::BY_AUTH, ...)` first only when the `auth_*` score is greater, otherwise `pass(Found::BY_PDB, ...)` first, as today. Everything after the two passes is unchanged: `Found::BY_PDB` still means "keeps the depositor's auth_*", and `Found::BY_AUTH` still means the residue sets `auth_*` and the row keeps its `pdb_*`.

- [ ] **Step 1: Write the failing tests.** 1A14 cannot provide the alternate convention (its glycan has label asym `D` on author chain `A`), so build a synthetic block. Add a helper in `tests/cpp/structure/test_roundtrip.cpp`:

```cpp
/// An mmCIF block whose only chain is a glycan in the convention some
/// non-wwPDB writers use: label asym B on author chain B, `_atom_site` author
/// numbers \p author (one per residue, in order), and a branch scheme whose
/// auth_* hold those author values while pdb_* hold label values (chain B,
/// the component, num). Residues are NAG NAG BMA MAN MAN MAN, one C1 atom each.
std::string auth_convention_glycan(const std::vector<int>& author);
```

  The block: `data_t`; `_entity` one row, id `1`, type `branched`; `_pdbx_entity_branch` row for entity 1 (type `oligosaccharide`), if the reader needs one to treat the entity as branched (read `MmcifToMmcif_Branched` at `tests/cpp/structure/test_roundtrip.cpp:1936` for a minimal branched block the reader accepts and copy its shape); `_struct_asym` row B / entity 1; an `_atom_site` loop with one HETATM per residue (`label_asym_id` B, `auth_asym_id` B, `label_entity_id` 1, `label_comp_id` = `auth_comp_id` = the component, `label_seq_id` `.`, `auth_seq_id` = `author[k]`, atom `C1`, element C, distinct coordinates); and a `_pdbx_branch_scheme` loop with columns `asym_id entity_id mon_id num pdb_asym_id pdb_mon_id pdb_seq_num auth_asym_id auth_mon_id auth_seq_num hetero`, row k = `B 1 <comp> <k> B <comp> <k> B <comp> <author[k-1]> n`.

  Each test first reads the block and asserts the premise: every residue's `label_asym_id` equals its chain's `auth_id` (`B`), and the scheme rows read back as written. Then:

  (a) `auth_convention_glycan({2, 3, 4, 5, 6, 7})`, author numbers offset from `num` by one. Assert the collision exists: the `pdb_*` triple of row 2 (`B NAG 2`) equals the author values of residue 1. Write the block with `write_mmcif_block` and assert the written `_pdbx_branch_scheme` rows equal the source rows exactly (`row_maps` on both).

  (b) The tie-break: `auth_convention_glycan({1, 2, 3, 4, 6, 5})`, MAN 5 and MAN 6 swapping author numbers. Assert that both conventions name all six residues (each residue's author triple appears among the rows' `pdb_*` triples and among their `auth_*` triples), so only the in-order count tells them apart, then that the written rows equal the source rows exactly.

- [ ] **Step 2: Run it to verify it fails.** `cmake --build build-mmcif -j 8 && build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.*BranchScheme*'`. Expected: both new tests FAIL (rows swapped or renumbered); every other branch-scheme test passes.

- [ ] **Step 3: Implement** the count and the order choice in `regenerate_branch_scheme`. Update the doc comment above the function (it says rows are found by `pdb_*` or `auth_*`) with one sentence: the convention that names more residues is tried first, then the one keeping more rows in source order, `pdb_*` on a full tie, so a source that keeps the coordinates in `auth_*` is not matched through its label-style `pdb_*`.

- [ ] **Step 4: Run the branch-scheme tests and the full suite.** `build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.*BranchScheme*:Roundtrip.*Branched*:Roundtrip.*Glyco*:MmcifWrite.*'`, then `ctest --test-dir build-mmcif --output-on-failure`.

- [ ] **Step 5: Remove the entry** "2026-12-03: Branch-scheme pdb_* matching in auth-convention sources" from `BACKLOG.md`.

- [ ] **Step 6: Commit.**

```bash
git add src/structure/mmcif_write.cpp tests/cpp/structure/test_roundtrip.cpp BACKLOG.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "fix: match branch-scheme rows by the convention that names more residues first"
```

---

### Task 4: One partner-atom element index for the writer and the reader

**Risk tier:** high — changes how the writer decides which durable `_oeio_conn_element` rows to write, and moves reader lookup code.

**Depends on:** Task 3

**Files:**
- Modify: `src/structure/mmcif_carriers.h`, `src/structure/mmcif_carriers.cpp` (declare and define the shared index)
- Modify: `src/structure/mmcif_read_meta.cpp` (`ModelIndex` uses it)
- Modify: `src/structure/mmcif_write.cpp` (`partner_atom_element` replaced by the index, built once per write)
- Modify: `BACKLOG.md` (remove "LINK partner element for atoms only a later model has")
- Test: `tests/cpp/structure/test_mmcif_write.cpp`

**Interfaces:**
- Consumes: `ConnPartner` (`include/oeio/structure/structure.h`), `derived_conn_element(const ConnPartner&, const std::string*)`.
- Produces, in `mmcif_carriers.h` (namespace `oeio::structure`; add `#include <unordered_map>` and `#include <string>` to the header if they are not included directly):

```cpp
/// \brief Elements and author names of the atoms connection partners name,
/// as the mmCIF reader resolves them: models[0] decides, and an atom only a
/// later model has comes from the first model that has it.
struct PartnerAtoms {
    /// residue key + Atom::name -> element
    std::unordered_map<std::string, std::string> element;
    /// residue key + label atom name -> Atom::name
    std::unordered_map<std::string, std::string> label_name;

    explicit PartnerAtoms(const Structure& s);
    /// Key of an atom: chain, number, insertion code and component, then the atom name.
    static std::string atom_key(const std::string& chain, int seq, char icode, const std::string& name,
                                const std::string& atom);
    /// Element of the atom \p p names (by Atom::name), else nullptr.
    const std::string* element_of(const ConnPartner& p) const;
};
```

  `ModelIndex::atom_element`/`label_atom_name` and `ModelIndex::atom_key`/`residue_key` are replaced by a `PartnerAtoms` member (built only when `partner_atoms` is true, e.g. `std::optional<PartnerAtoms>`), and every reader use goes through it. The construction loop moves verbatim from `ModelIndex` (`src/structure/mmcif_read_meta.cpp:518-541`), including its reserve calls and the `mi == 0 || added` rule, so reader behaviour does not change.

- [ ] **Step 1: Write the failing test** in `tests/cpp/structure/test_mmcif_write.cpp`, after `ConnElementKeyedByTheWrittenStructConnId`. A two-model structure: take the Structure from that test's text, copy `s.models[0]` to a second model (set both models' numbers so the writer writes two models; read how multi-model tests in that file set `Model` numbers), add to the second model only a residue `HEM 201` in chain A with one atom named `FE`, element `FE`, and keep the connection whose partner 2 is `A HEM 201 FE` with `element = "FE"`. Assert that the written block has no `_oeio_conn_element` (the writer finds the atom and derives `FE`), and that reading the block back gives `connections[0].p2.element == "FE"`. Then add a unit test of `PartnerAtoms` directly: an atom present in both models with different elements takes models[0]'s; an atom only model 2 has takes model 2's; `element_of` returns nullptr for an absent atom.

- [ ] **Step 2: Run to verify.** `cmake --build build-mmcif -j 8 && build-mmcif/tests/cpp/oeio_tests --gtest_filter='MmcifWrite.ConnElement*:PartnerAtoms.*'`. Expected: FAIL to compile (`PartnerAtoms` undeclared). If the round-trip test alone already passes on the old code, keep it (it pins the behaviour the backlog entry said was untested) and record that in the report.

- [ ] **Step 3: Implement** `PartnerAtoms` in `mmcif_carriers.{h,cpp}`, switch `ModelIndex` to it, and in the writer replace `partner_atom_element(s, *p)` by `partners.element_of(*p)` where `const PartnerAtoms partners(s);` is built once before the `_oeio_conn_element` loop, only when `s.connections` is non-empty. Delete `partner_atom_element`.

- [ ] **Step 4: Run the tests and the suite.** `build-mmcif/tests/cpp/oeio_tests --gtest_filter='MmcifWrite.*:MmcifMeta.*:PartnerAtoms.*:Roundtrip.*Link*'`, then `ctest --test-dir build-mmcif --output-on-failure`.

- [ ] **Step 5: Timing guard.** The reader change must not slow reading: run `build-mmcif/tests/cpp/oeio_tests --gtest_filter='Timing.*'` before and after if `OEIO_TIMING_PDB` is set in the brief; otherwise state in the report that the construction loop moved unchanged.

- [ ] **Step 6: Remove the entry** "2026-12-03: LINK partner element for atoms only a later model has" from `BACKLOG.md`.

- [ ] **Step 7: Commit.**

```bash
git add src/structure/mmcif_carriers.h src/structure/mmcif_carriers.cpp src/structure/mmcif_read_meta.cpp src/structure/mmcif_write.cpp tests/cpp/structure/test_mmcif_write.cpp BACKLOG.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "refactor: share one partner-atom element index between the mmCIF reader and writer"
```

---

### Task 5: Scope the branch-scheme "never inherits" wording and pin partial renumbering

**Risk tier:** standard — documentation of a matching rule plus a pinning test; the wording must match the code exactly. Sections 7.2 and 10.1 of the spec were already amended with the spec; this task brings the CHANGELOG and the code comment in line.

**Depends on:** Task 1, Task 2, Task 3, Task 4

**Files:**
- Modify: `CHANGELOG.md` (`:57-68` branched-entity bullet; known limits)
- Modify: `src/structure/mmcif_write.cpp` (the doc comment of `regenerate_branch_scheme` only, if it states the unscoped rule)
- Modify: `BACKLOG.md` (remove the last two entries; delete the file if it is then empty)
- Test: `tests/cpp/structure/test_roundtrip.cpp`

**Interfaces:**
- Consumes: `row_maps`, `fixture_path("1a14.cif.gz")`, `MmcifDocument`, `write_mmcif_block` (as in `GlycoproteinBranchSchemeFollowsRenumberedGlycan`).
- Produces: nothing new.

- [ ] **Step 1: Write the pinning test** after `GlycoproteinBranchSchemeDeletePlusAddGetsNewRow_A14`:

```cpp
/// A partial renumber (Decisions: a partially renumbered glycan gets fresh
/// scheme rows): renumbering only MAN 4 of 1A14's glycan subchain D gives it
/// a new row with its new author values in pdb_* and auth_*; the depositor's
/// N MAN 200 is not kept for it. The other residues keep theirs, and the
/// edited subchain numbers num 1..n.
TEST(Roundtrip, GlycoproteinBranchSchemePartialRenumberGetsFreshRow_A14) {
    Structure s = MmcifDocument(read_text_file(fixture_path("1a14.cif.gz")), "1a14").read_block(0);
    int renumbered = 0;
    for (Chain& chain : s.models[0].chains) {
        for (Residue& r : chain.residues) {
            if (r.label_asym_id != "D" || r.name != "MAN" || r.seq_num != 4) continue;
            r.seq_num = 104;
            ++renumbered;
        }
    }
    ASSERT_EQ(renumbered, 1);
    std::ostringstream out;
    write_mmcif_block(s, out);
    const auto rows = row_maps(MmcifDocument(out.str(), "w").raw_categories(0), "_pdbx_branch_scheme");
    ASSERT_EQ(rows.size(), 6u);
    std::size_t fresh = rows.size();
    for (std::size_t i = 0; i < rows.size(); ++i) {
        EXPECT_EQ(rows[i].at("num"), std::to_string(i + 1)) << i;
        if (rows[i].at("pdb_seq_num") == "104") {
            fresh = i;
            continue;
        }
        EXPECT_EQ(rows[i].at("auth_asym_id"), "N") << i;
        EXPECT_EQ(rows[i].at("auth_seq_num"), "200") << i;
    }
    ASSERT_LT(fresh, rows.size());
    EXPECT_EQ(rows[fresh].at("pdb_asym_id"), "A");
    EXPECT_EQ(rows[fresh].at("pdb_mon_id"), "MAN");
    EXPECT_EQ(rows[fresh].at("auth_asym_id"), "A");
    EXPECT_EQ(rows[fresh].at("auth_mon_id"), "MAN");
    EXPECT_EQ(rows[fresh].at("auth_seq_num"), "104");
}
```

- [ ] **Step 2: Run it.** `cmake --build build-mmcif -j 8 && build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.GlycoproteinBranchScheme*'`. Expected: PASS (it pins current behaviour, which the spec's Decisions item adopts). If it fails, stop and report the actual rows: the code and the decision disagree, which is a question for the user.

- [ ] **Step 3: CHANGELOG.** In the branched-entity bullet (`CHANGELOG.md:57-68`), replace "a residue added in place of a deleted one gets a new row and never inherits the deleted residue's `auth_*`" with "a residue added in place of a deleted one, or renumbered while the rest of its glycan is not, gets a new row with its own author values, so it never inherits another residue's `auth_*`". Add to the "Known limits of mmCIF -> mmCIF" bullet: "A glycan whose residues all change number at once is read as renumbered and pairs its rows in order by component, so a glycan deleted and re-added with the same components in order, or a renumber combined with a same-component swap, can give a residue another one's depositor numbers in `_pdbx_branch_scheme.auth_*`."

- [ ] **Step 4: Code comment.** If the doc comment above `regenerate_branch_scheme` says a new residue is "never heir to a deleted residue's row" without the scope, scope it the same way (one clause). No code change.

- [ ] **Step 5: Remove the entries** "2026-12-03: Branch-scheme "never inherits" wording overstates the rule" and "2026-12-03: Partial glycan renumbering drops depositor auth_*" from `BACKLOG.md`. Tasks 1-4 have removed the other four entries by then, so `BACKLOG.md` is empty: delete it (`git rm BACKLOG.md`). If any entry remains, stop and report it rather than deleting the file.

- [ ] **Step 6: Run the suite** `ctest --test-dir build-mmcif --output-on-failure`, then commit:

```bash
git add tests/cpp/structure/test_roundtrip.cpp CHANGELOG.md src/structure/mmcif_write.cpp
git add BACKLOG.md   # or: git rm BACKLOG.md when it is empty
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "docs: scope the branch-scheme inheritance rule and pin partial renumbering"
```

---

### Task 6: Repository-relative paths in the planning documents

**Risk tier:** low — mechanical doc-reference fixes under a fixed substitution table; no code.

**Depends on:** none

**Files:**
- Modify: every tracked file that holds the author's home-directory path. At plan time: `docs/hyperpowers/plans/2026-07-03-molecule-type-selection.md`, `docs/hyperpowers/plans/2026-07-05-cube-file-support.md`, `docs/hyperpowers/plans/2026-07-08-fchk-reader.md`, `docs/hyperpowers/plans/2026-07-21-bytes-string-mol-io.md`, `docs/hyperpowers/plans/2026-11-30-mmcif-structure-io.md`, `docs/hyperpowers/plans/2026-12-03-mmcif-backlog-round.md`, `docs/hyperpowers/specs/2026-07-08-fchk-reader-design.md`, `docs/superpowers/plans/2026-04-26-windows-native-swig.md`. Find the current list with `git grep -l "$HOME/"` run outside the sandbox or with the literal prefix the brief gives.

**Interfaces:** none.

**Substitution table (spec 10.2, last bullet).** `<home>` stands for the home-directory prefix the brief gives.

| Path kind | Becomes |
|---|---|
| `<home>/Development/cpp/oeio/<rest>` | `<rest>` (repository-relative); a bare `<home>/Development/cpp/oeio` (a `cd` target, a `-C` argument) becomes "the repository root" in prose or `.` in a command |
| `<home>/Development/cpp/<name>/...` for another project | `../<name>/...` |
| `<home>/Development/cookiecutter/<name>/...` | `../../cookiecutter/<name>/...` |
| `<home>/Applications/micromamba/envs/<env>/bin/python` or `<home>/Applications/miniforge3/envs/<env>/bin/python` | `python` |
| any other path under those env roots | `<python-env>/<rest after envs/<env>/>` |
| `<home>/.local/bin/ruff` | `ruff` |
| `<home>/Support/openeye/lib/openeye/toolkits/<version>/<platform>` | `<openeye-root>` (the version and platform are dropped; where the text's point is the toolkit version, keep it in prose: "the 2026.1.0 toolkits at `<openeye-root>`") |
| `<home>/Support/gaussian/<rest>` | `<gaussian-root>/<rest>` |
| `<home>/.cache/oeio-deps/<rest>` | `<deps-cache>/<rest>` |
| `<home>/.cache/hyperpowers/<dir>/<rest>` | `<scratch>/<rest>` |
| anything else under `<home>` | stop and report it as NEEDS_CONTEXT with the line |

- [ ] **Step 1: List the occurrences.** `git grep -n '<home>/'` (literal prefix from the brief). Record the count per file in the report.
- [ ] **Step 2: Apply the table** file by file. Change only the path text; do not reflow paragraphs or edit anything else. Where a substitution leaves a sentence wrong (e.g. "cd <home>/Development/cpp/oeio && ..." in a command block), make the smallest edit that keeps the command correct when run from the repository root.
- [ ] **Step 3: Verify.** `git grep -n '<home>'` prints nothing; `git diff --stat` touches only `docs/`; spot-check five changed lines per file with `git diff`.
- [ ] **Step 4: Commit.**

```bash
git add docs/hyperpowers/plans/2026-07-03-molecule-type-selection.md docs/hyperpowers/plans/2026-07-05-cube-file-support.md docs/hyperpowers/plans/2026-07-08-fchk-reader.md docs/hyperpowers/plans/2026-07-21-bytes-string-mol-io.md docs/hyperpowers/plans/2026-11-30-mmcif-structure-io.md docs/hyperpowers/plans/2026-12-03-mmcif-backlog-round.md docs/hyperpowers/specs/2026-07-08-fchk-reader-design.md docs/superpowers/plans/2026-04-26-windows-native-swig.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "docs: use repository-relative paths in the planning documents"
```
