# mmCIF Backlog Round Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. A correction added during execution that alters one of the spec's decisions names it: `Correction (<date>), decision <N> (<title>):`.

**Spec:** `docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md`

**Goal:** Resolve every entry of `BACKLOG.md` on `feat/mmcif-structure-io` (spec section 10.1, delivery stage 6) before the branch merges.

**Architecture:** Fixes inside the existing native mmCIF stack: the PDB-record codec (`src/structure/pdb_records*.cpp`), the mmCIF reader and writer (`mmcif_read*.cpp`, `mmcif_write*.cpp`), the OEMol bridge (`oemol_from.cpp`, `oemol_to.cpp`) and the tests. Two new private items (`_oeio_structure.header_verbatim`, `_oeio_conn_element`) follow the existing write-only-when-needed carrier pattern. This plan is stage 6 of the work whose stages 1-5 are in `docs/hyperpowers/plans/2026-11-30-mmcif-structure-io.md` (complete).

**Tech Stack:** C++17, OpenEye Toolkits 2026.1 (OEChem), gemmi v0.7.5 CIF tokenizer, GoogleTest, SWIG, Python 3.11+, pytest.

## Global Constraints

- gemmi is pinned to tag `v0.7.5`, used for `gemmi/cif.hpp` only, and included only from `src/structure/*.cpp`; no oeio public header includes a gemmi header.
- New code follows oeio's existing style: PascalCase types, lower_snake_case functions and methods, `CAPITAL_SNAKE_CASE` constants, Doxygen `///` comments with `\brief`/`\param`. Comments explain why, not what.
- New C++ code lives in namespace `oeio::structure`.
- Errors: `oeio::FormatError` / `oeio::FileError` (`include/oeio/exceptions.h`); writer messages start `oeio: mmCIF: `.
- Coordinates are written `%.3f`, occupancy and B `%.2f`.
- Each private `_oeio_` item is written only when the model differs from what the reader derives; a `Structure` read from a wwPDB block writes none (`MmcifWrite.WwpdbFixturesWriteNoPrivateItems` stays green).
- Every existing test stays green; every behaviour change gets a test that fails before it.
- Fixtures: gzipped files in `tests/data/mmcif/`; the user's private project files are never committed.
- `BACKLOG.md`: each task removes the entries (or the sentences of an entry) it resolves, in its own commit; the last task deletes the file when it is empty. An item that turns into a question for the user stays and is reported as NEEDS_CONTEXT.
- Every commit passes the leak scan: `git diff --cached | python3 ~/.claude/scripts/realval-scan.py` prints `hits: 0`. Stage files by explicit path; never `git add -A` or `git add .`; never stage `examples/01-Introduction.ipynb`.
- Commit messages carry no attribution lines.
- Commands that reach the network use the proxy variables the session already provides; never prefix a command with `HTTP_PROXY=`/`HTTPS_PROXY=`. Never install packages into a shared micromamba environment; Python packages for verification go into a throwaway `uv venv` in a scratch directory.
- **Merge-expected files:** `BACKLOG.md`, `CHANGELOG.md`, `tests/cpp/CMakeLists.txt`

### Build and test commands (used by every task)

The build directory `build-mmcif` is already configured (shared OpenEye build). From the repository root:

```bash
cmake --build build-mmcif -j 8
build-mmcif/tests/cpp/oeio_tests --gtest_filter='<filter>'
ctest --test-dir build-mmcif --output-on-failure
PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python -q
```

Baseline at plan time (head fbfa6b5 plus the spec commits): ctest 721/721; pytest 157 passed, 11 skipped. If a build fails with `gtest_discover_tests` timing out, rebuild once (known macOS flake).

## Grounding

- Codec passthrough rule: `src/structure/pdb_records_internal.h:30-55` (`map_or_pass`).
- HEADER decode and render: `src/structure/pdb_records.cpp:300-308` (`HeaderFields`, `render_header`), `:336-339` (`write_free_text`), `:359-373` (decode in `read_free_text`).
- AUTHOR codec: `src/structure/pdb_records.cpp:117-152` (`wrap_at_commas`), `:328-332` (`render_authors`); `src/structure/pdb_format.cpp:154-169` (`author_to_pdb`, `author_from_pdb`).
- Fingerprint flag pattern (write-only-when-needed, compared in equality): `Metadata::het_absent` in `include/oeio/structure/structure.h` (Metadata struct), written at `src/structure/mmcif_write.cpp:635-637`, read at `src/structure/mmcif_read_meta.cpp:559`, used at `src/structure/pdb_records_het.cpp:303-313`, set at `:511`, compared at `src/structure/structure.cpp:350`.
- Private keyed category pattern: `_oeio_het_count` writer `src/structure/mmcif_write.cpp:766-785`, reader `src/structure/mmcif_read_meta.cpp:573` onward.
- Connection model and written ids: `include/oeio/structure/structure.h` (`ConnPartner`, `Connection`); `conn_id` `src/structure/mmcif_carriers.cpp:300`; `_struct_conn` write `src/structure/mmcif_write_meta.cpp:612`; read `src/structure/mmcif_read_meta.cpp:1243-1267`; partner element derivation `src/structure/mmcif_read_meta.cpp:1215-1226`; LINK alignment `src/structure/pdb_format.cpp:202-215`.
- COMPND SYNONYM rows: `src/structure/pdb_records_entity.cpp:29-40` (`token_end`, the COMPND token grammar), `:116-133` (`for_each_extra_name`), `:153-176` (`set_extra_names`), `:182` (`emit_block`), `:253` onward (`read_compnd_source`), `:278-300` (suffix match).
- Writer errors: `src/structure/mmcif_write.cpp:63-75` (`check_representable`, `FormatError`); `_atom_site` numbers `src/structure/mmcif_write.cpp:555-559`.
- Label ids: `assign_label_ids` `src/structure/oemol_from.cpp:485-580` (`by_name` at :551, non-polymer branch :576-579); `from_oemol` `:882-958` (pass 1 :894-895, re-derive :903-917, pass 2 :920-932, fingerprint :955); `derives_label_ids` defined `:869`, declared `src/structure/mmcif_carriers.h:319-324`, called `src/structure/oemol_to.cpp:479`; label index decision `src/structure/oemol_to.cpp:140-146`; `read_metadata_text` `src/structure/mmcif_read_meta.cpp:1636-1650`.
- Branch scheme writer: `src/structure/mmcif_write.cpp:378-496` (`regenerate_branch_scheme`, new rows :468-476, `last_num` :454-463).
- `has_pairs` lambda: `src/structure/mmcif_write.cpp:650-664`; reader side `src/structure/oemol_to.cpp:462-463`.
- Duplicates: `has_gz_suffix` `src/mmcif_handler.cpp:27-33`; inline check `src/structure/mmcif_read.cpp:437`; `occurrences` `tests/cpp/test_pipeline.cpp:307-311`; `count_of` `tests/cpp/test_mmcif_handler.cpp:84-88`.
- Quiet-open test: `tests/cpp/test_oechem_handler.cpp:439-462` (`ExplicitFormatDoesNotSilenceOEChemOpenWarnings`).
- Test shapes: lossless PDB text `tests/cpp/structure/test_roundtrip.cpp:152` (`expect_lossless_text`), `:167` (`lines_starting`), `:2182` (`glycine_pdb`), `:2193` (`header_with_id`), `:2198-2215` (`Lossless_MaestroHeader` and neighbours), `:2280-2307` (`Lossless_AndChainsOver12`, `Lossless_LinkToAbsentIon`), `:1923` (`BranchSchemeFollowsDeletedGlycan`); private-item check `tests/cpp/structure/test_mmcif_write.cpp:599` (`WwpdbFixturesWriteNoPrivateItems`); internal-helper tests `tests/cpp/structure/test_mmcif_write.cpp:107-141` (`FormatReal.*`); label-id tests `tests/cpp/structure/test_oemol_to.cpp:921-1160`; fixture helpers `tests/cpp/support/fixtures.h:28` (`fixture_path`).
- README source build: `README.md:132-155`; build requirements `pyproject.toml:1-3`.
- none: no existing timing harness in this repository (Task 3 adds a scratch script outside the repository).

## File Structure

```
src/structure/pdb_records.cpp           Task 1  HEADER typed decode + header_verbatim; AUTHOR wrapping
src/structure/pdb_format.cpp            Task 1  author_to_pdb comma rule
include/oeio/structure/structure.h      Task 1  Metadata::header_verbatim
src/structure/structure.cpp             Task 1  structures_equal compares header_verbatim
src/structure/mmcif_carriers.{h,cpp}    Task 1  derived_conn_element (shared reader/writer rule)
src/structure/mmcif_read_meta.cpp       Task 1  read header_verbatim, _oeio_conn_element; Task 3 parse-once entry
src/structure/mmcif_write.cpp           Task 1  write header_verbatim, _oeio_conn_element; Task 2 non-finite check; Task 4 has_pairs function; Task 5 branch scheme
src/structure/pdb_records_entity.cpp    Task 2  SYNONYM normalization, unsafe names, per-category indices
src/structure/oemol_from.cpp            Task 3  by_name seeding, block-aware fingerprint, single parse
src/structure/oemol_internal.h (new)    Task 3  derives_label_ids; Task 4 needs_label_index
src/structure/oemol_to.cpp              Task 3/4 callers
src/gz_suffix.h (new, private)          Task 4  has_gz_suffix shared by mmcif_handler.cpp and mmcif_read.cpp
tests/cpp/support/fixtures.{h,cpp}      Task 4  count_of
tests/data/mmcif/1aon_trim.pdb.gz (new) Task 4  replaces 1aon_header.pdb.gz
tests/data/mmcif/<glyco>.cif.gz/.pdb.gz Task 5  glycoprotein fixture
README.md                               Task 5  corrected source-build commands
BACKLOG.md                              every task removes what it resolves; Task 5 deletes it
CHANGELOG.md                            Task 1/2 known limits and behaviour notes
```

---

## Stage 6: Backlog round

### Task 1: Codec edge cases: non-wwPDB HEADER, AUTHOR wrapping, LINK partner element

**Risk tier:** high — the lossless PDB codec and a new private carrier written into durable files.

**Depends on:** none

**Files:**
- Modify: `include/oeio/structure/structure.h` (Metadata), `src/structure/structure.cpp`, `src/structure/pdb_records.cpp`, `src/structure/pdb_format.cpp`, `src/structure/mmcif_carriers.h`, `src/structure/mmcif_carriers.cpp`, `src/structure/mmcif_read_meta.cpp`, `src/structure/mmcif_write.cpp`, `CHANGELOG.md`, `BACKLOG.md`
- Test: `tests/cpp/structure/test_roundtrip.cpp`, `tests/cpp/structure/test_pdb_records_core.cpp`, `tests/cpp/structure/test_mmcif_write.cpp`

**Interfaces:**
- Produces: `std::string Metadata::header_verbatim;` (fingerprint, empty when unused); `std::string header_fingerprint(const Metadata& m);`, `bool header_verbatim_stale(const Metadata& m);` and `std::size_t stale_header_index(const Structure& s);` (declared in `src/structure/pdb_records_internal.h`, defined in `pdb_records.cpp`); `std::string derived_conn_element(const ConnPartner& p, const std::string* atom_element);` in `mmcif_carriers.h`; private items `_oeio_structure.header_verbatim` and `_oeio_conn_element (conn_id, partner, element)`.

**Mirror:** `Metadata::het_absent` end to end (Grounding), and `_oeio_het_count` for the keyed category.

Spec: section 10.1 "Codec edge cases", section 7.3 rows `header_verbatim` and `_oeio_conn_element`, Decisions items "A non-wwPDB HEADER is typed..." and "A comma inside one mmCIF author name...".

- [ ] **Step 1: Write the failing HEADER tests.** Codec tests in `tests/cpp/structure/test_pdb_records_core.cpp` (records are `PdbRecord = std::pair<std::string, std::string>`, tag then the text after column 6, as the existing HEADER tests at :41-130 build them):

```cpp
/// A HEADER the codec cannot re-render is typed field by field and kept verbatim.
TEST(PdbRecords, NonWwpdbHeaderIsTyped) {
    Structure s;
    from_pdb_records({{"HEADER", "    SIGNALING PROTEIN                       01-JAN-20   IL2-CD25"}}, s);
    EXPECT_EQ(s.meta.classification, "SIGNALING PROTEIN");
    EXPECT_EQ(s.meta.deposition_date, "2020-01-01");
    EXPECT_EQ(s.meta.entry_id, "IL2-CD25");
    EXPECT_TRUE(s.meta.id_code.empty());
    EXPECT_FALSE(s.meta.header_verbatim.empty());
    ASSERT_EQ(s.extra_pdb_records.size(), 1u);   // the verbatim line
    EXPECT_EQ(to_pdb_records(s), (std::vector<PdbRecord>{s.extra_pdb_records[0]}));
}

/// ISO date with a 4-character id: the id goes to id_code.
TEST(PdbRecords, IsoDateHeaderWithFourCharacterId) {
    Structure s;
    from_pdb_records({{"HEADER", "    HYDROLASE                               2007-08-20  9ZZX"}}, s);
    EXPECT_EQ(s.meta.classification, "HYDROLASE");
    EXPECT_EQ(s.meta.deposition_date, "2007-08-20");
    EXPECT_EQ(s.meta.id_code, "9ZZX");
}

/// Editing a typed field drops the verbatim line and regenerates HEADER; a
/// non-PDB entry_id has no HEADER column.
TEST(PdbRecords, EditedNonWwpdbHeaderIsRegenerated) {
    Structure s;
    from_pdb_records({{"HEADER", "    SIGNALING PROTEIN                       01-JAN-20   IL2-CD25"}}, s);
    s.meta.classification = "HYDROLASE";
    std::vector<std::string> headers;
    for (const PdbRecord& r : to_pdb_records(s)) if (r.first == "HEADER") headers.push_back(join_line(r));
    ASSERT_EQ(headers.size(), 1u);
    EXPECT_NE(headers[0].find("HYDROLASE"), std::string::npos);
    EXPECT_NE(headers[0].find("01-JAN-20"), std::string::npos);
    EXPECT_EQ(headers[0].find("IL2-CD25"), std::string::npos);
}
```

and end-to-end tests in `tests/cpp/structure/test_roundtrip.cpp`, next to `Lossless_MaestroHeader` (`header_with_id`, `glycine_pdb`, `lines_starting`, `expect_lossless_text` are defined there; `expect_lossless_text` runs OEChem read -> `from_oemol` -> `write_mmcif_block` -> mmCIF read -> `to_oemol` -> PDB write):

```cpp
/// spec 10.1: a 4-character-id non-re-renderable HEADER keeps its line through
/// PDB -> mmCIF -> PDB although mmCIF read-back sets both id_code and entry_id.
TEST(Roundtrip, Lossless_IsoDateHeaderWithPdbId) {
    const std::string header = header_with_id("TRANSFERASE", "2007-08-20", "1ABC");
    const std::string via = expect_lossless_text("iso_date_pdb_id.pdb", glycine_pdb(header));
    EXPECT_EQ(lines_starting(via, "HEADER"), (std::vector<std::string>{header.substr(0, header.size() - 1)})) << via;
}

/// The non-PDB id case: typed into _entry.id and _struct_keywords, and the
/// line still survives.
TEST(Roundtrip, NonWwpdbHeaderIsTypedInMmcif) {
    const std::string header = header_with_id("SIGNALING PROTEIN", "01-JAN-20", "IL2-CD25");
    Structure s;
    from_pdb_records({{"HEADER", header.substr(6, header.size() - 7)}}, s);
    std::ostringstream written;
    write_mmcif_block(s, written);
    const std::string cif = written.str();
    EXPECT_NE(cif.find("IL2-CD25"), std::string::npos) << cif;
    EXPECT_NE(cif.find("SIGNALING PROTEIN"), std::string::npos) << cif;
    EXPECT_NE(cif.find("_oeio_structure.header_verbatim"), std::string::npos) << cif;
    const std::string via = expect_lossless_text("moe_typed_header.pdb", glycine_pdb(header));
    EXPECT_EQ(lines_starting(via, "HEADER"), (std::vector<std::string>{header.substr(0, header.size() - 1)})) << via;
}
```

An edited HEADER leaves no stale carrier in mmCIF (the private line and the fingerprint are both dropped), in `tests/cpp/structure/test_roundtrip.cpp`:

```cpp
/// After an edit, mmCIF carries neither the verbatim line nor the
/// fingerprint, and the PDB view holds only the regenerated HEADER.
TEST(Roundtrip, EditedNonWwpdbHeaderLeavesNoStaleCarrier) {
    Structure s;
    from_pdb_records({{"HEADER", "    SIGNALING PROTEIN                       01-JAN-20   IL2-CD25"}}, s);
    s.meta.classification = "HYDROLASE";
    std::ostringstream written;
    write_mmcif_block(s, written);
    EXPECT_EQ(written.str().find("header_verbatim"), std::string::npos) << written.str();
    EXPECT_EQ(written.str().find("SIGNALING PROTEIN"), std::string::npos) << written.str();
    const Structure back = MmcifDocument(written.str(), "w").read_block(0);
    std::vector<std::string> headers;
    for (const PdbRecord& r : to_pdb_records(back)) if (r.first == "HEADER") headers.push_back(join_line(r));
    ASSERT_EQ(headers.size(), 1u);
    EXPECT_NE(headers[0].find("HYDROLASE"), std::string::npos);
}
```

Add loose-date boundary cases to `PdbRecords.IsoDateHeaderWithFourCharacterId`'s neighbourhood:

```cpp
/// spec 10.1: an impossible date is left empty; the first valid ISO token wins.
TEST(PdbRecords, LooseHeaderDateBoundaries) {
    Structure bad;
    from_pdb_records({{"HEADER", "    HYDROLASE                               2007-02-30  MYID5"}}, bad);
    EXPECT_EQ(bad.meta.deposition_date, "");
    EXPECT_EQ(bad.meta.classification, "HYDROLASE");
    Structure later;
    from_pdb_records({{"HEADER", "    HYDROLASE                               X 2007-08-20 MYID5"}}, later);
    EXPECT_EQ(later.meta.deposition_date, "2007-08-20");
    EXPECT_EQ(later.meta.entry_id, "MYID5");
    Structure embedded;   // a date-shaped substring inside a word is not a token
    from_pdb_records({{"HEADER", "    HYDROLASE                               X2007-08-20Y 2008-01-02 MYID5"}}, embedded);
    EXPECT_EQ(embedded.meta.deposition_date, "2008-01-02");
    EXPECT_EQ(embedded.meta.entry_id, "MYID5");
}
```

(For the impossible-date case there is no date token, so the id is columns 60-80 trimmed; assert only what the test states.) A fingerprint test pins the encoding against delimiter collisions:

```cpp
/// Moving a character between classification and id is an edit.
TEST(PdbRecords, HeaderFingerprintHasNoFieldCollisions) {
    Metadata a, b;
    a.classification = "A";  a.entry_id = "|B";
    b.classification = "A|"; b.entry_id = "B";
    EXPECT_NE(header_fingerprint(a), header_fingerprint(b));
    a.header_verbatim = header_fingerprint(a);
    a.classification = "A|"; a.entry_id = "B";
    EXPECT_TRUE(header_verbatim_stale(a));
}
```

(`header_fingerprint` and `header_verbatim_stale` come from `src/structure/pdb_records_internal.h`; include it in the test the way other tests include internal headers, e.g. `test_mmcif_write.cpp` includes `mmcif_write_internal.h`.) The existing `Lossless_MaestroHeader`, `Lossless_MoeHeader` and `Lossless_IsoDateHeader` must stay green unchanged.

- [ ] **Step 2: Write the failing AUTHOR tests** in `tests/cpp/structure/test_pdb_records_core.cpp`, next to `PdbRecords.AuthorShapesRoundTripExactly`:

```cpp
/// A run of spaces wider than a line never produces an all-space AUTHOR line.
TEST(PdbRecords, AuthorSpaceRunNeverWritesAnEmptyLine) {
    Structure s;
    s.meta.authors = {"A" + std::string(75, ' ') + "B, C.", "SMITH, J."};
    const std::vector<PdbRecord> records = to_pdb_records(s);
    for (const PdbRecord& r : records) {
        if (r.first != "AUTHOR") continue;
        const std::string line = join_line(r);
        EXPECT_LE(line.size(), 80u) << line;
        EXPECT_NE(line.find_first_not_of(" ", 10), std::string::npos) << "all-space AUTHOR line";
    }
    Structure back;
    from_pdb_records(records, back);
    // 69 spaces is the longest run AUTHOR columns can carry between two
    // characters: a line cannot end in a space (the reader trims it) and a
    // break between a short line and the next consumes exactly one space,
    // so at most 1 + 68 leading spaces of a 69-column continuation survive.
    // Longer runs are shortened to 69; logical PDB equality collapses
    // whitespace runs anyway (spec section 9).
    EXPECT_EQ(back.meta.authors, (std::vector<std::string>{"A" + std::string(69, ' ') + "B, C.", "SMITH, J."}));
}

/// A run that fits still reads back exactly.
TEST(PdbRecords, AuthorSpaceRunThatFitsReadsBackExactly) {
    Structure s;
    s.meta.authors = {"A" + std::string(69, ' ') + "B, C.", "SMITH, J."};
    Structure back;
    from_pdb_records(to_pdb_records(s), back);
    EXPECT_EQ(back.meta.authors, s.meta.authors);
}

/// spec Decisions: a comma inside one mmCIF author name has one fixed PDB form.
TEST(PdbFormat, AuthorCommaInsideNameHasOneFixedForm) {
    EXPECT_EQ(author_to_pdb("Smith, J., Jr."), "J.JR.SMITH");
    EXPECT_EQ(author_from_pdb("J.JR.SMITH"), "SMITH, J.JR.");
    EXPECT_EQ(author_to_pdb("Hendrickson, W.A."), "W.A.HENDRICKSON");   // unchanged
}
```

Before writing these, call `author_to_pdb("Smith, J., Jr.")` and render `{"A"+75 spaces+"B, C."}` on the current code and record the outputs in the report (today the second gives a 69-space continuation line: `wrap_at_commas`, `src/structure/pdb_records.cpp:132-147`, finds the space run starting at index 0 and falls through to the full-width hard break). If the current code already gives `J.JR.SMITH`, that test documents existing behaviour (keep it) and the matching Step 7 change is skipped.

- [ ] **Step 3: Write the failing LINK element test** in `tests/cpp/structure/test_roundtrip.cpp`, next to `Lossless_LinkToAbsentIon`:

```cpp
/// HEM FE is absent from the atoms: the reader's name rule would guess "F"
/// from " FE " and misalign the atom name; _oeio_conn_element carries FE.
TEST(Roundtrip, Lossless_LinkToAbsentHemIron) {
    const std::string links =
        "LINK         NE2 HIS A  93                FE   HEM A 201     1555   1555  2.10\n";
    const std::string via = expect_lossless_text("link_absent_hem_fe.pdb", glycine_pdb(links));
    EXPECT_EQ(lines_starting(via, "LINK").size(), 1u) << via;
}
```

and in `tests/cpp/structure/test_mmcif_write.cpp` assert that `WwpdbFixturesWriteNoPrivateItems` still lists no `_oeio_conn_element` (it checks every `_oeio_` prefix already; confirm by reading it, add nothing if so).

- [ ] **Step 4: Run and confirm the new tests fail**

Run: `cmake --build build-mmcif -j 8 && build-mmcif/tests/cpp/oeio_tests --gtest_filter='PdbRecords.NonWwpdb*:PdbRecords.IsoDateHeader*:PdbRecords.EditedNonWwpdb*:Roundtrip.NonWwpdb*:Roundtrip.Lossless_IsoDateHeaderWithPdbId:Roundtrip.Lossless_LinkToAbsentHemIron:PdbRecords.AuthorSpaceRun*:PdbFormat.AuthorComma*:PdbRecords.LooseHeaderDate*:PdbRecords.HeaderFingerprint*:Roundtrip.EditedNonWwpdbHeader*:MmcifWrite.ConnElement*'`
Expected: FAIL (missing `header_verbatim`, typed fields empty, all-space line or comma form, misaligned LINK).

- [ ] **Step 5: Implement HEADER typing.** In `include/oeio/structure/structure.h`, add to `Metadata` after `cell`-related flags (next to `het_absent`):

```cpp
    /// Set when the PDB HEADER did not re-render (non-wwPDB writers) and was
    /// decoded into classification, deposition_date and id_code/entry_id: a
    /// fingerprint of classification, date and the effective id (id_code when
    /// set, else entry_id). While those still give it, to_pdb_records emits
    /// the passthrough HEADER instead of a regenerated one. Empty otherwise.
    std::string header_verbatim;
```

Declare in `src/structure/pdb_records_internal.h` (included by both `pdb_records*.cpp` and `mmcif_write.cpp`):

```cpp
/// \brief Fingerprint of the typed HEADER fields: classification, date and
/// the effective id (id_code when set, else entry_id).
std::string header_fingerprint(const Metadata& m);

/// \brief True when Metadata::header_verbatim is set but the typed fields
/// no longer give it: the passthrough HEADER is stale and must not be
/// written to PDB or mmCIF.
bool header_verbatim_stale(const Metadata& m);

/// \brief Index in Structure::extra_pdb_records of the stale passthrough
/// HEADER (the first HEADER there), or npos when header_verbatim_stale is false.
std::size_t stale_header_index(const Structure& s);
```

In `src/structure/pdb_records.cpp`, define them and a loose decoder, and use the decoder in `read_free_text` when `map_or_pass` returns false:

```cpp
std::string header_fingerprint(const Metadata& m) {
    const std::string& id = m.id_code.empty() ? m.entry_id : m.id_code;
    // Length-prefixed fields, so no edit can collide with the original
    // values whatever characters they hold.
    std::string out;
    for (const std::string* field : {&m.classification, &m.deposition_date, &id}) {
        out += std::to_string(field->size()) + ':' + *field;
    }
    return out;
}

bool header_verbatim_stale(const Metadata& m) {
    return !m.header_verbatim.empty() && header_fingerprint(m) != m.header_verbatim;
}

std::size_t stale_header_index(const Structure& s) {
    if (!header_verbatim_stale(s.meta)) return std::string::npos;
    for (std::size_t i = 0; i < s.extra_pdb_records.size(); ++i) {
        if (col(s.extra_pdb_records[i].first, 1, 6) == "HEADER") return i;
    }
    return std::string::npos;
}

namespace {
/// Field-by-field decode of a HEADER the codec cannot re-render (spec 10.1).
void decode_loose_header(const std::string& line, Metadata& m) {
    m.classification = trim(col(line, 11, 50));
    std::string rest;                                   // text after the date
    const std::string pdb_date = pdb_date_to_iso(col(line, 51, 59));
    if (!pdb_date.empty()) {
        m.deposition_date = pdb_date;
        rest = col_raw(line, 60, 80);
    } else {
        const std::string tail = col_raw(line, 51, 80);
        const std::size_t at = find_iso_date(tail);    // first valid YYYY-MM-DD token, npos if none
        if (at != std::string::npos) {
            m.deposition_date = tail.substr(at, 10);
            rest = tail.substr(at + 10);
        } else {
            rest = col_raw(line, 60, 80);
        }
    }
    const std::string id = trim(rest);
    if (is_pdb_id(id)) m.id_code = id; else if (!id.empty()) m.entry_id = id;
}
}  // namespace
```

`find_iso_date` returns the start of the first standalone valid token: a position where `DDDD-DD-DD` begins at the field start or after whitespace and ends at the field end or before whitespace (so `X2007-08-20Y` is not a date), with month and day validated by the rule `iso_to_pdb_date` applies (`iso_to_pdb_date(token).empty()` means invalid); npos when there is none. `is_pdb_id` is exactly 4 characters with no space (spec 10.1: "a 4-character id goes to `id_code`, anything else to `entry_id`"). Put both in the anonymous namespace; `col`, `col_raw`, `pdb_date_to_iso` and `join_line` are declared in `src/structure/pdb_format.h` (:41-63); `trim` is in `pdb_format.cpp`'s anonymous namespace, so use the local equivalent `pdb_records.cpp` already has or `col`'s trimming. In `read_free_text`:

```cpp
        HeaderFields h;
        if (map_or_pass({headers.front()}, decode, render_header, h, s)) {
            m.classification = h.classification;
            m.deposition_date = h.date;
            m.id_code = h.id_code;
        } else {
            decode_loose_header(join_line(headers.front()), m);
            m.header_verbatim = header_fingerprint(m);
        }
```

In `write_free_text`, render the HEADER from the fields only when the fingerprint does not hold:

```cpp
    const bool verbatim = !m.header_verbatim.empty() && header_fingerprint(m) == m.header_verbatim;
    if (!verbatim) render_header({pdb_free_text(m, m.classification), m.deposition_date, m.id_code}, out);
```

and where passthrough records are merged into the output (`to_pdb_records`, `pdb_records.cpp`, the loop over `extra_pdb_records`), skip index `stale_header_index(s)` (that HEADER is the verbatim line the fields replaced).

Make sure `from_pdb_records` clears `m.header_verbatim` with the other free-text fields it resets (near :355-357). Add `OEIO_CMP(header_verbatim)` to `structures_equal` (`src/structure/structure.cpp:350`).

- [ ] **Step 6: Carry `header_verbatim` through mmCIF.** In `src/structure/mmcif_write.cpp`, next to the `het_absent` item (:635-637):

```cpp
    if (!s.meta.header_verbatim.empty() && !header_verbatim_stale(s.meta)) {
        st.items.push_back("header_verbatim");
        st.rows[0].push_back(cif_quote(s.meta.header_verbatim, "_oeio_structure.header_verbatim"));
    }
```

In `src/structure/mmcif_read_meta.cpp` next to :559: `s.meta.header_verbatim = st.str(0, "header_verbatim", "");`. The length-prefixed value is printable whenever the fields are, so `cif_quote` takes it. When `header_verbatim_stale(s.meta)` is true, write neither the `header_verbatim` item nor the `_oeio_pdb_record` row for `stale_header_index(s)`: in the `_oeio_pdb_record` loop (`mmcif_write.cpp:795` onward) skip that index, which also skips its `rank_position` (the position lambda takes the same index). `Roundtrip.EditedNonWwpdbHeaderLeavesNoStaleCarrier` pins this. Confirm that reading `_entry.id` back sets `entry_id` (and `id_code` for a 4-character id) so `header_fingerprint` gives the same value on both paths.

- [ ] **Step 7: Implement the AUTHOR fixes.** In `src/structure/pdb_format.cpp` `author_to_pdb`, split at the first comma; the rest has commas and spaces removed:

```cpp
std::string author_to_pdb(const std::string& name) {
    const std::size_t comma = name.find(',');
    if (comma == std::string::npos) return upper(trim(name));
    std::string initials;
    for (char ch : name.substr(comma + 1))
        if (ch != ' ' && ch != ',') initials += ch;
    return upper(initials) + upper(trim(name.substr(0, comma)));
}
```

(keep whatever case handling the current function applies to the initials; the test pins the output). In `wrap_at_commas` (`pdb_records.cpp:117-152`), inside the `while (current.empty() && piece.size() > width())` loop, before the break search, shorten a leading space run that leaves no text on the line:

```cpp
            // A continuation that starts with a space run of a whole line or
            // more would be all spaces, which the reader trims to nothing.
            // Keep width - 1 of them so a character follows on this line
            // (the longest run AUTHOR columns can carry, with the one space
            // the previous short line's join adds).
            const std::size_t lead = piece.find_first_not_of(' ');
            if (lead != std::string::npos && lead >= line_width) piece.erase(0, lead - (line_width - 1));
```

Keep the 69/70 widths and the existing break rules; `PdbRecords.AuthorShapesRoundTripExactly` and `PdbRecords.LongAuthorStaysWithinEightyColumns` prove nothing else moved. Add one sentence on the shortened run to the CHANGELOG known limits with the comma rule (Step 10).

- [ ] **Step 8: Implement `_oeio_conn_element`.** In `src/structure/mmcif_carriers.{h,cpp}` add the rule the reader uses today (moved from `mmcif_read_meta.cpp:1215-1226`):

```cpp
/// \brief The element the mmCIF reader gives a connection partner.
/// \param atom_element the partner atom's element when the atom is present, else nullptr.
std::string derived_conn_element(const ConnPartner& p, const std::string* atom_element) {
    if (atom_element && !atom_element->empty()) return *atom_element;
    const bool ion_name = p.atom.size() == 2 && p.atom == p.res.name &&
                          std::all_of(p.atom.begin(), p.atom.end(), [](unsigned char ch) { return std::isalpha(ch); });
    if (ion_name) return upper(p.atom);
    return element_from_pdb_field(p.atom.size() >= 4 ? p.atom : fixed(" " + p.atom, 4));
}
```

Replace the reader's inline block with a call to it. The key is the `_struct_conn.id` actually written, which is not always `conn_id(s.connections, i)`: `conn_rows` (`mmcif_write_meta.cpp:607-619`) puts that id as an `unstored` cell, and `owned_table` (`mmcif_write.cpp:910-940`) may replace it with a preserved source id from `extra_items` and then runs `keep_ids_unique`. So in `mmcif_write.cpp`, keep the built `_struct_conn` `OutTable` (the one printed for the category) and read its `id` column: row `i < s.connections.size()` is connection `i` (rows from `extra_rows` follow them). After `_oeio_het_count`, write one row per partner of each connection whose `element` differs from `derived_conn_element(partner, <element of that atom in models[0] or nullptr>)`; look the atom up by chain, seq, icode, residue name and atom name (and alt loc when set). Columns: `conn_id` = that written id, `partner` = `1`/`2`, `element`. Write the category only when it has rows. In `mmcif_read_meta.cpp`, while building connections from `_struct_conn` (:1243-1267), record `written_ids[k]` = the row's `id` value for each connection pushed (rows that build no connection push no id); afterwards read `_oeio_conn_element` and set `s.connections[k].p1/p2.element` for the `k` whose `written_ids[k]` matches. Add to Step 3's tests one whose `_struct_conn.id` is a preserved non-generated value:

```cpp
/// The carrier is keyed by the _struct_conn.id actually written, also when
/// a preserved source id ("metalc_src") stands in for the generated one.
TEST(MmcifWrite, ConnElementKeyedByTheWrittenStructConnId) {
    const std::string text = std::string("data_t\n") + MINIMAL_ATOMS + R"(loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_auth_asym_id
_struct_conn.ptnr1_auth_comp_id
_struct_conn.ptnr1_auth_seq_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.ptnr2_auth_asym_id
_struct_conn.ptnr2_auth_comp_id
_struct_conn.ptnr2_auth_seq_id
_struct_conn.ptnr2_label_atom_id
metalc_src metalc A GLY 5 N A HEM 201 FE
)";
    Structure s = MmcifDocument(text, "t").read_block(0);
    ASSERT_EQ(s.connections.size(), 1u);
    ASSERT_NE(s.connections[0].p2.element, "FE");   // the name rule's guess for an absent " FE "
    s.connections[0].p2.element = "FE";
    std::ostringstream out;
    write_mmcif_block(s, out);
    const auto cats = parse_categories(out.str());
    const ParsedCategory& conn = cats.at("_struct_conn");
    const std::string written_id = conn.rows[0][static_cast<std::size_t>(conn.column("id"))];
    const ParsedCategory& carrier = cats.at("_oeio_conn_element");
    ASSERT_EQ(carrier.rows.size(), 1u) << out.str();
    EXPECT_EQ(carrier.rows[0][static_cast<std::size_t>(carrier.column("conn_id"))], written_id);
    EXPECT_EQ(MmcifDocument(out.str(), "w").read_block(0).connections[0].p2.element, "FE");
}
```

If the column names of the `_struct_conn` loop above do not match what the reader requires (compare with `LABEL_ATOM_DISULFIDE` in `tests/cpp/support/fixtures.cpp`), copy that fixture's column set; keep the `metalc_src` id and the absent HEM FE partner.

- [ ] **Step 9: Run the new and neighbouring tests**

Run: `cmake --build build-mmcif -j 8 && build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.*:PdbRecords.*:PdbFormat.*:PdbAnnot.*:MmcifWrite.*:MmcifMeta.*'`
Expected: PASS, including `MmcifWrite.WwpdbFixturesWriteNoPrivateItems`.

- [ ] **Step 10: Docs and backlog.** Add the comma-in-name limit to the CHANGELOG known limits (next to the other known limits; one sentence with the `J.JR.SMITH` example). Delete the `# 2026-12-02: Rare PDB-codec edge cases` entry (heading, body and Source line) from `BACKLOG.md`.

- [ ] **Step 11: Full suites**

Run: `ctest --test-dir build-mmcif --output-on-failure` and `PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python -q`
Expected: all pass (722+ ctest, 157 passed / 11 skipped pytest).

- [ ] **Step 12: Commit**

```bash
git add include/oeio/structure/structure.h src/structure/structure.cpp src/structure/pdb_records.cpp src/structure/pdb_records_internal.h src/structure/pdb_format.cpp src/structure/mmcif_carriers.h src/structure/mmcif_carriers.cpp src/structure/mmcif_read_meta.cpp src/structure/mmcif_write.cpp tests/cpp/structure/test_roundtrip.cpp tests/cpp/structure/test_pdb_records_core.cpp tests/cpp/structure/test_mmcif_write.cpp CHANGELOG.md BACKLOG.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "fix: type non-wwPDB HEADER fields, AUTHOR wrapping, carried LINK partner element"
```

### Task 2: COMPND SYNONYM leftovers and non-finite atom values

**Risk tier:** high — changes what the mmCIF writer (a durable-record writer) accepts and which `_entity_name_com` rows it keeps.

**Depends on:** Task 1

**Files:**
- Modify: `src/structure/pdb_records_entity.cpp`, `src/structure/mmcif_write.cpp`, `CHANGELOG.md`, `BACKLOG.md`
- Test: `tests/cpp/structure/test_mmcif_read_meta.cpp`, `tests/cpp/structure/test_roundtrip.cpp`, `tests/cpp/structure/test_pdb_records_entity.cpp`, `tests/cpp/structure/test_mmcif_write.cpp`, `tests/python/test_mmcif.py`

**Interfaces:**
- Consumes: nothing new.
- Produces: `FormatError("oeio: mmCIF: atom <name> of <res> <chain><seq><icode> has a non-finite <field>")` from the mmCIF writer.

**Mirror:** `MmcifMeta.CompndSynonymDecodedAgainstTheNameRows` (`tests/cpp/structure/test_mmcif_read_meta.cpp:380`) for SYNONYM tests; `check_representable` (`src/structure/mmcif_write.cpp:63-75`) for the error.

Spec: section 10.1 "COMPND SYNONYM and the writer"; Decisions item "Non-finite atom values are a write error".

- [ ] **Step 1: Write the failing SYNONYM tests.** Read `CompndSynonymDecodedAgainstTheNameRows` and `Roundtrip.CompndSynonymRowsSurviveThePairsPass` first, then add three tests built the same way (an mmCIF block with one polymer entity and `_entity_name_com` rows, pushed through the pairs pass the existing test uses):
  - `Roundtrip.CompndSynonymSpacingKeepsItsRows`: rows `'FIRST NAME'` and `'SECOND  NAME'` (two spaces), and a second case with `'SECOND NAME '` (trailing space): after the pass both rows are still two rows, with their source text.
  - `Roundtrip.CompndUnsafeSynonymStaysOutOfCompnd`: rows `'FIRST NAME'` and `'A; MOLECULE: X'`: the PDB view's COMPND parses (no `_oeio_pdb_record` COMPND row, no `compnd_absent`), `SYNONYM` holds only `FIRST NAME`, and after the pairs pass both `_entity_name_com` rows and `_entity.pdbx_description` survive.
  - `PdbEntity.ExtraNamesIndexPerCategory` in `test_pdb_records_entity.cpp`: a hand-built `Structure` whose `extra_rows` hold two `_entity_name_com` raw categories (two rows each, entity `1` in both); decoding an edited SYNONYM replaces the right rows in each category (assert the exact row texts).

- [ ] **Step 2: Write the failing non-finite test** in `tests/cpp/structure/test_mmcif_write.cpp`:

```cpp
TEST(MmcifWrite, NonFiniteAtomValuesAreAFormatError) {
    for (int field = 0; field < 5; ++field) {
        Structure s = MmcifDocument(std::string("data_t\n") + MINIMAL_ATOMS, "t").read_block(0);
        Atom& a = s.models[0].chains[0].residues[0].atoms[0];
        const double bad = field % 2 ? std::numeric_limits<double>::infinity()
                                     : std::numeric_limits<double>::quiet_NaN();
        (field == 0 ? a.xyz.x : field == 1 ? a.xyz.y : field == 2 ? a.xyz.z
                     : field == 3 ? a.occupancy : a.b_iso) = bad;
        std::ostringstream out;
        EXPECT_THROW(write_mmcif_block(s, out), oeio::FormatError) << field;
    }
}
```

and in `tests/python/test_mmcif.py`:

```python
def test_nan_coordinate_is_a_write_error(tmp_path):
    with oeio.read(str(DATA / "1crn.pdb.gz")) as reader:
        mol = next(reader)
    atom = next(iter(mol.GetAtoms()))
    x, y, z = mol.GetCoords(atom)
    mol.SetCoords(atom, oechem.OEFloatArray([float("nan"), y, z]))
    with pytest.raises(Exception, match="non-finite"):
        oeio.to_string(mol, "mmcif")
```

(match the exception type `oeio.to_string` raises for other `FormatError`s in `test_mmcif.py`.)

- [ ] **Step 3: Run and confirm failure**

Run: `cmake --build build-mmcif -j 8 && build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.CompndSynonym*:Roundtrip.CompndUnsafe*:PdbEntity.ExtraNames*:MmcifWrite.NonFinite*'` and `PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_mmcif.py -q -k nan`
Expected: FAIL.

- [ ] **Step 4: Implement the SYNONYM fixes** in `src/structure/pdb_records_entity.cpp` (grounding: `token_end` :29-40 is the parser's token grammar, upper-case letters or `_` followed by `": "`; `for_each_extra_name` :116-133; `set_extra_names` :153-176; the suffix match in `read_compnd_source` :278-300). `trim` is not visible in this file (it is local to `pdb_format.cpp`), so the helpers below carry their own whitespace handling:

```cpp
/// Upper-cased text with ends trimmed and every whitespace run (space, tab,
/// newline) collapsed to one space, the form COMPND gives a name.
std::string normalized_name(const std::string& text) {
    std::string out;
    bool gap = false;
    for (char ch : text) {
        if (std::isspace(static_cast<unsigned char>(ch))) {
            gap = !out.empty();
            continue;
        }
        if (gap) out += ' ';
        gap = false;
        out += static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
    }
    return out;
}

/// False when \p name holds ';' followed (after spaces) by a COMPND token,
/// which would end the SYNONYM value early when the family is parsed back.
bool compnd_safe(const std::string& name) {
    for (std::size_t semi = name.find(';'); semi != std::string::npos; semi = name.find(';', semi + 1)) {
        std::size_t at = semi + 1;
        while (at < name.size() && name[at] == ' ') ++at;
        if (token_end(name, at) != std::string::npos) return false;
    }
    return true;
}
```

  - `for_each_extra_name` skips rows whose name fails `compnd_safe`, so COMPND never lists them, the decoder never expects them, and `set_extra_names` never touches them (their rows survive through mmCIF unchanged).
  - `for_each_extra_name` passes `f(category_index, row_index, text)`, where `category_index` is the position in `s.extra_rows`; `set_extra_names` collects `(category_index, row_index)` pairs and, walking `s.extra_rows` with its own index, matches both, so the counter is per category. Update `extra_names` to the new callback shape.
  - In the suffix match, keep today's exact (case-insensitive, same-length) path; when it fails, compare `normalized_name` of the SYNONYM tail with `normalized_name(names_suffix(rows))`, scanning the tail start backwards over candidate positions where the normalized forms are equal. On that match, the rows keep their own source text (`names_from_compnd[b.id] = rows`) and the SYNONYM value is cut where the matched tail starts. On no match, behaviour is unchanged.

Add a tab case in `test_pdb_records_entity.cpp`, built like `PdbEntity.ExtraNamesIndexPerCategory` (a hand-built Structure, so no CIF quoting question arises): an entity with COMPND `SYNONYM` tokens and one `_entity_name_com` row whose name is `"SECOND\tNAME"` (via `raw_from_text`); `from_pdb_records(to_pdb_records(s), back)` with `back.extra_rows = s.extra_rows` beforehand keeps that row's text, tab included.

- [ ] **Step 5: Implement the non-finite check** in `src/structure/mmcif_write.cpp`, just before the `_atom_site` numbers are formatted (:555):

```cpp
    const double values[] = {a.xyz.x, a.xyz.y, a.xyz.z, a.occupancy, a.b_iso};
    static const char* const NAMES[] = {"Cartn_x", "Cartn_y", "Cartn_z", "occupancy", "B_iso_or_equiv"};
    for (int k = 0; k < 5; ++k) {
        if (!std::isfinite(values[k])) {
            throw FormatError("oeio: mmCIF: atom " + a.name + " of " + r.name + " " + c.auth_id +
                              std::to_string(r.seq_num) + (r.icode == ' ' ? "" : std::string(1, r.icode)) +
                              " has a non-finite " + NAMES[k]);
        }
    }
```

(use the loop variables' real names at that site; check the `Atom` field names for occupancy and B in `include/oeio/structure/structure.h` and use them in the test too).

- [ ] **Step 6: Run the tests**

Run: the Step 3 commands, then `build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.*:MmcifMeta.*:PdbEntity.*:MmcifWrite.*'`
Expected: PASS.

- [ ] **Step 7: Docs and backlog.** CHANGELOG: under the change notes, "The mmCIF writer raises FormatError for a NaN or infinite coordinate, occupancy or B-factor." Delete the `# 2026-12-02: COMPND SYNONYM row handling on the edited-pairs pass` and `# 2026-12-02: Writer accepts non-finite coordinates` entries from `BACKLOG.md`.

- [ ] **Step 8: Full suites** (ctest and pytest as in Task 1 Step 11). Expected: all pass.

- [ ] **Step 9: Commit**

```bash
git add src/structure/pdb_records_entity.cpp src/structure/mmcif_write.cpp tests/cpp/structure/test_mmcif_read_meta.cpp tests/cpp/structure/test_roundtrip.cpp tests/cpp/structure/test_pdb_records_entity.cpp tests/cpp/structure/test_mmcif_write.cpp tests/python/test_mmcif.py CHANGELOG.md BACKLOG.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "fix: SYNONYM rows survive spacing and unsafe names; non-finite atom values are a write error"
```

### Task 3: Label-id and entity derivation

**Risk tier:** high — the label-id provenance that decides what the OEMol and the written file carry.

**Depends on:** Task 2

**Files:**
- Create: `src/structure/oemol_internal.h`
- Modify: `src/structure/oemol_from.cpp`, `src/structure/oemol_to.cpp`, `src/structure/mmcif_carriers.h`, `src/structure/mmcif_carriers.cpp` (only if the label fingerprint helpers move), `src/structure/mmcif_read_meta.cpp`, `BACKLOG.md`
- Test: `tests/cpp/structure/test_oemol_from.cpp`, `tests/cpp/structure/test_oemol_to.cpp`, `tests/cpp/structure/test_roundtrip.cpp`, `tests/cpp/structure/test_mmcif_read_meta.cpp`

**Interfaces:**
- Produces: `src/structure/oemol_internal.h` declaring `bool derives_label_ids(const OEChem::OEMolBase& mol, const std::string& fingerprint);` (moved from `mmcif_carriers.h:319-324`, signature unchanged unless Step 5 needs the block, in which case `derives_label_ids(const OEChem::OEMolBase& mol, const std::string& fingerprint, const std::string& block)`); `void read_metadata_document(const gemmi::cif::Block& block, Structure& s);` is NOT exposed in a header that a non-`.cpp` file includes (gemmi stays in `.cpp` files): the parse-once path uses an opaque holder declared in `mmcif_carriers.h`:

```cpp
/// A parsed MMCIF block, so from_oemol reads it twice without parsing twice.
class ParsedMetadata {
public:
    explicit ParsedMetadata(const std::string& text);   // throws FormatError like read_metadata_text
    ~ParsedMetadata();
    void read_into(Structure& s) const;                // read_metadata on the parsed block
    /// Component id -> entity id for the block's non-polymer entities, from
    /// `_pdbx_entity_nonpoly` (entity_id, comp_id), then `_pdbx_nonpoly_scheme`
    /// (entity_id, mon_id) for entities the first lacks. A component listed
    /// under two entities, or an entity under two components, is left out.
    std::map<std::string, std::string> nonpoly_components() const;
private:
    struct Impl; std::unique_ptr<Impl> impl_;
};
```

**Mirror:** `ToOEMol.DerivedLabelIdsStayOffTheMolecule` (`tests/cpp/structure/test_oemol_to.cpp:921`) and `FromOEMol.LigandSharingAPolymerNameKeepsIt` (`tests/cpp/structure/test_oemol_from.cpp:556`) for test shape.

Spec: section 10.1 "Label ids and entities".

- [ ] **Step 1: Record the timing baseline before any code change.** Two measurements (spec 10.1), both median of five, same machine, one session.

`from_oemol` itself, through a C++ test that skips unless a file is given, in `tests/cpp/structure/test_oemol_from.cpp`:

```cpp
/// Median of five from_oemol runs on the PDB file named by OEIO_TIMING_PDB
/// (spec 10.1 timing gate). Skipped when the variable is unset, so ctest
/// stays independent of the download.
TEST(Timing, FromOemolMedianOfFive) {
    const char* path = std::getenv("OEIO_TIMING_PDB");
    if (path == nullptr) GTEST_SKIP() << "OEIO_TIMING_PDB not set";
    OEChem::oemolistream ifs(path);
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OEReadMolecule(ifs, mol)) << path;
    std::vector<double> seconds;
    for (int i = 0; i < 5; ++i) {
        const auto start = std::chrono::steady_clock::now();
        const Structure s = from_oemol(mol);
        ASSERT_FALSE(s.models.empty());
        seconds.push_back(std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
    }
    std::sort(seconds.begin(), seconds.end());
    std::cout << "from_oemol median " << seconds[2] << " s\n";
}
```

(`Structure from_oemol(const OEChem::OEMolBase&)`, `include/oeio/structure/oemol_bridge.h:68`.) The write-then-read round trip, through `/Users/johnss51/.cache/hyperpowers/backlog-round/timing.py` (scratch, outside the repository):

```python
"""Median-of-five timing of from_string(to_string(mol, "mmcif"), "mmcif")."""
import statistics, sys, time
import oeio
from openeye import oechem

with oeio.read(sys.argv[1]) as reader:
    mol = oechem.OEGraphMol(next(reader))
times = []
for _ in range(5):
    start = time.perf_counter()
    oeio.from_string(oeio.to_string(mol, "mmcif"), "mmcif")
    times.append(time.perf_counter() - start)
print("roundtrip median", round(statistics.median(times), 3), "s")
```

The 1JJ2 file is `/Users/johnss51/.cache/hyperpowers/backlog-round/1jj2.pdb.gz`; if it is missing, download it (network, outside the sandbox; report NEEDS_CONTEXT if refused): `curl -fsSL -o /Users/johnss51/.cache/hyperpowers/backlog-round/1jj2.pdb.gz https://files.wwpdb.org/pub/pdb/data/structures/divided/pdb/jj/pdb1jj2.ent.gz`. Build, then run from the repository root: `OEIO_TIMING_PDB=/Users/johnss51/.cache/hyperpowers/backlog-round/1jj2.pdb.gz build-mmcif/tests/cpp/oeio_tests --gtest_filter=Timing.*` and `PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python /Users/johnss51/.cache/hyperpowers/backlog-round/timing.py /Users/johnss51/.cache/hyperpowers/backlog-round/1jj2.pdb.gz`. Record both medians in the report as "before". (The timing test is added before any code change so "before" and "after" use the same harness.)

- [ ] **Step 2: Write the failing tests.**
  - `FromOEMol.KeptDescribedLigandKeepsItsEntity` (test_oemol_from.cpp): read a block with a polymer entity `1` and a non-polymer entity `2` (`pdbx_description 'HEME'`, component `HEM`) into an OEMol through `to_oemol`, strip the molecule's label ids (as `LigandSharingAPolymerNameKeepsIt` does to force reassignment), run `from_oemol`: the HEM residues have entity id `2` and `s.entities` still holds description `HEME` for it, with no new entity added. Write it twice: once with the block carrying `_pdbx_entity_nonpoly` (`2 HEME HEM`) and once with only `_pdbx_nonpoly_scheme` rows for HEM, so both sources of `nonpoly_components` are exercised. A unit test `MmcifMeta.NonpolyComponentsFromEitherCategory` (test_mmcif_read_meta.cpp) checks `ParsedMetadata(text).nonpoly_components()` for both shapes and leaves out an ambiguous component.
  - `ToOEMol.BlockDerivedLabelIdsStayOffTheMolecule` (test_oemol_to.cpp): a molecule read by OEChem's PDB reader (no label ids) with an MMCIF block attached whose `_entity` rows change the derivation (a ligand gets the block's entity id); write through `oeio.to_string`-equivalent C++ (`from_oemol` + `write_mmcif_block`), read back and `to_oemol`: the OEMol has no EntityID/SubChainID/SequenceID set (assert the way `DerivedLabelIdsStayOffTheMolecule` asserts), and `from_oemol` of that OEMol gives the same label ids as the first `from_oemol`.
  - `FromOEMol.RederivePathParsesTheBlockOnce`: not a timing test; assert behaviour is unchanged on the re-derive path (`ToOEMol.UneditedDerivedLabelIdsStayOffAndComeBack` already covers it; extend it with a second round trip and `structures_equal` between the two `from_oemol` results).

- [ ] **Step 3: Run and confirm failure**

Run: `cmake --build build-mmcif -j 8 && build-mmcif/tests/cpp/oeio_tests --gtest_filter='FromOEMol.KeptDescribed*:ToOEMol.BlockDerived*:ToOEMol.UneditedDerived*:MmcifMeta.NonpolyComponents*'`
Expected: the first two FAIL.

- [ ] **Step 4: Parse once, and seed `by_name`.** Implement `ParsedMetadata` (Interfaces) in `mmcif_read_meta.cpp`: the `Impl` holds the `gemmi::cif::Document`; the constructor does what `read_metadata_text` (:1636-1650) does up to `read_memory`; `read_into` does the block-name and `read_metadata` part; `nonpoly_components` reads the two categories from the parsed block with the file's existing `find_table` helper. Make `read_metadata_text(text, s)` a two-line wrapper over `ParsedMetadata(text).read_into(s)`.

The seed has to come from the block, not the residues: when `from_oemol` re-derives ids, the molecule's residues carry no `entity_id` (`build_first_model`, `oemol_from.cpp:140-149`, sets it only for labelled residues), and the metadata reader does not apply `_pdbx_nonpoly_scheme` to residues (it is a regenerated category, `mmcif_carriers.cpp:264`). So give `assign_label_ids` a parameter:

```cpp
void assign_label_ids(Structure& s, const Built& b, bool keep = false,
                      const std::map<std::string, std::string>& component_entities = {});
```

and before the unit loop (:551) seed `by_name` from it, keeping only entities that are still in `s.entities` as described non-polymer entities:

```cpp
    for (const auto& [component, id] : component_entities) {
        const auto e = std::find_if(s.entities.begin(), s.entities.end(),
                                    [&id = id](const Entity& x) { return x.id == id; });
        if (e == s.entities.end() || lower(e->type) != "non-polymer" || e->description.empty()) continue;
        by_name.emplace(component, id);
    }
```

The ids are already in `used_entity` (it is filled from `s.entities`), so `new_entity()` never hands them out again. In `from_oemol`, when `has_block`, build one `ParsedMetadata parsed(block)` and pass `parsed.nonpoly_components()` to the final `assign_label_ids` call (:938); without a block pass `{}`.

- [ ] **Step 5: Block-aware fingerprint.** Today `from_oemol` keeps `labels_derived` only when the final labels equal `label_from_pairs` (molecule alone, :955). Change it so the fingerprint is kept whenever the molecule was unlabelled and the final labels came from the derivation (with or without the block's entities): set `s.meta.labels_derived = label_fingerprint(s.models[0])` in that case. `derives_label_ids` must then replay the same derivation: when the OEMol carries an MMCIF block, rebuild the model, read the block's entities (one `ParsedMetadata` of the block: `read_into` for the entities, `nonpoly_components()` for the seed) and run `assign_label_ids` with that seed before comparing fingerprints; without a block it stays as today. Keep the existing tests in `test_oemol_to.cpp:921-1160` green; they pin every other case (edits set the labels again).

- [ ] **Step 6: Use the single parse in `from_oemol`.** Call `parsed.read_into(s)` (Step 4's `ParsedMetadata`) for pass 1 (:895) and for the re-derive (:915) instead of `read_metadata_text`. For the pass-2 test (:920-923), compute `to_pdb_records(s)` once and reuse it if later code builds it again in the same call.

- [ ] **Step 7: Move `derives_label_ids`.** Create `src/structure/oemol_internal.h`:

```cpp
#pragma once
/// \file oemol_internal.h
/// \brief Helpers shared by oemol_from.cpp and oemol_to.cpp (not installed).

#include <string>

namespace OEChem { class OEMolBase; }

namespace oeio::structure {

/// \brief True when \p mol carries no label ids and from_oemol would derive
/// the ones \p fingerprint records (from the molecule and its MMCIF block).
bool derives_label_ids(const OEChem::OEMolBase& mol, const std::string& fingerprint);

}  // namespace oeio::structure
```

Remove the declaration from `mmcif_carriers.h`, include `oemol_internal.h` in both `.cpp` files.

- [ ] **Step 8: Run the tests**

Run: `cmake --build build-mmcif -j 8 && build-mmcif/tests/cpp/oeio_tests --gtest_filter='FromOEMol.*:ToOEMol.*:Roundtrip.*'`
Expected: PASS.

- [ ] **Step 9: Timing after.** Rebuild (`cmake --build build-mmcif -j 8` also rebuilds the SWIG module into `python/oeio`), re-run both Step 1 commands and record "after". Acceptance (spec 10.1): each after-median is at most 10% above its before-median. If not, report DONE_WITH_CONCERNS with both numbers rather than tuning blindly.

- [ ] **Step 10: Backlog.** In `BACKLOG.md`'s `# 2026-12-02: Label-id and entity derivation leftovers` entry, delete every sentence this task resolved; leave only the sentence about `num` gaps in new `_pdbx_branch_scheme` rows (Task 5 resolves it).

- [ ] **Step 11: Full suites** (ctest and pytest). Expected: all pass.

- [ ] **Step 12: Commit**

```bash
git add src/structure/oemol_internal.h src/structure/oemol_from.cpp src/structure/oemol_to.cpp src/structure/mmcif_carriers.h src/structure/mmcif_read_meta.cpp tests/cpp/structure/test_oemol_from.cpp tests/cpp/structure/test_oemol_to.cpp tests/cpp/structure/test_roundtrip.cpp tests/cpp/structure/test_mmcif_read_meta.cpp BACKLOG.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "fix: reuse described ligand entities, block-aware label fingerprint, parse the MMCIF block once"
```

(add `src/structure/mmcif_carriers.cpp` only if it changed.)

### Task 4: Test coverage and tidy-up

**Risk tier:** high — moves the writer's `has_pairs` decision (durable-record writer) into a named function, plus tests, a fixture and helper refactors.

**Depends on:** Task 3

**Files:**
- Create: `src/gz_suffix.h`, `tests/data/mmcif/1aon_trim.pdb.gz`
- Delete: `tests/data/mmcif/1aon_header.pdb.gz`
- Modify: `src/mmcif_handler.cpp`, `src/structure/mmcif_read.cpp`, `src/structure/mmcif_write.cpp`, `src/structure/mmcif_write_internal.h`, `src/structure/oemol_internal.h`, `src/structure/oemol_to.cpp`, `tests/cpp/support/fixtures.h`, `tests/cpp/support/fixtures.cpp`, `tests/cpp/test_pipeline.cpp`, `tests/cpp/test_mmcif_handler.cpp`, `tests/cpp/test_oechem_handler.cpp`, `tests/cpp/structure/test_roundtrip.cpp`, `tests/cpp/structure/test_pdb_records_remark.cpp`, `BACKLOG.md`
- Test: `tests/cpp/structure/test_mmcif_write.cpp`, `tests/cpp/structure/test_oemol_to.cpp`

**Interfaces:**
- Consumes: `src/structure/oemol_internal.h` (Task 3).
- Produces: `bool has_gz_suffix(const std::string& path);` (inline, `src/gz_suffix.h`, namespace `oeio::detail`); `bool written_block_has_pdb_pairs(const Structure& s);` (`mmcif_write_internal.h`, the former `has_pairs` lambda's logic); `bool needs_label_index(const Structure& s, const Model& model);` (`oemol_internal.h`); `std::size_t count_of(const std::string& text, const std::string& needle);` (`tests/cpp/support/fixtures.h`, namespace `oeio::test`).

**Mirror:** `FormatReal.*` (`tests/cpp/structure/test_mmcif_write.cpp:107-141`) for testing an internal helper; `fixture_path` (`tests/cpp/support/fixtures.h:28`) for a shared test helper.

Spec: section 10.1 "Tests and tidy-up"; section 9.1 (1AON fixture).

- [ ] **Step 1: `has_pairs` cross test.** Move the lambda body (`mmcif_write.cpp:653-664`) into `bool written_block_has_pdb_pairs(const Structure& s)` (it needs the header values the writer computes; pass what it needs as parameters if the header is not derivable from `s`, and keep the writer calling it). Add to `test_mmcif_write.cpp`:

```cpp
TEST(MmcifWrite, WriterAndReaderAgreeOnPdbPairs) {
    for (const Structure& s : {pdb_origin_structure(), headerless_structure(), title_only_structure(),
                               edited_entry_id_structure()}) {
        const bool writer = written_block_has_pdb_pairs(s);
        std::ostringstream out;
        write_mmcif_block(s, out);
        const Structure back = MmcifDocument(out.str(), "w").read_block(0);
        EXPECT_EQ(writer, !to_pdb_records(back).empty());
    }
}
```

Build the four structures as small local lambdas: `read_fixture("1crn.cif.gz")` (`test_mmcif_write.cpp:34`; use whichever wwPDB fixture name it already reads); `MmcifDocument(std::string("data_t\n") + MINIMAL_ATOMS, "t").read_block(0)` with no header; the same with only `meta.title` set; and the blanked-`_entry.id` structure `PdbPairsJudgedAgainstTheWrittenEntryId` (:409) builds.

- [ ] **Step 2: Label-index function.** Move the decision at `oemol_to.cpp:143-144` into `needs_label_index(s, model)` in `oemol_internal.h` (define it inline there or in `oemol_to.cpp` with external linkage) and call it. Test in `test_oemol_to.cpp`:

```cpp
TEST(ToOEMol, LabelIndexOnlyForLaterModelsWithoutBonds) {
    Structure s = two_model_structure_with_disulfide();   // build from an existing two-model fixture text
    EXPECT_FALSE(needs_label_index(s, s.models[0]));
    EXPECT_TRUE(needs_label_index(s, s.models[1]));
    s.models[1].bonds.push_back(s.models[0].bonds.empty() ? Bond{} : s.models[0].bonds[0]);
    EXPECT_FALSE(needs_label_index(s, s.models[1]));
    s.connections.clear();
    s.models[1].bonds.clear();
    EXPECT_FALSE(needs_label_index(s, s.models[1]));
}
```

- [ ] **Step 3: Quiet-open test.** Run the test `ExplicitFormatDoesNotSilenceOEChemOpenWarnings` and print the warning text it captures (temporarily, or read OEChem's message from the test's input); replace `EXPECT_NE(warnings.str(), "")` with `EXPECT_NE(warnings.str().find("<the exact OEChem warning fragment>"), std::string::npos) << warnings.str();` for both blocks of the test.

- [ ] **Step 4: Shared helpers.** Create `src/gz_suffix.h`:

```cpp
#pragma once
/// \file gz_suffix.h
/// \brief Case-insensitive ".gz" suffix test shared by the mmCIF handler and reader (not installed).

#include <cctype>
#include <string>

namespace oeio::detail {

inline bool has_gz_suffix(const std::string& path) {
    if (path.size() < 3) return false;
    std::string tail = path.substr(path.size() - 3);
    for (char& ch : tail) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
    return tail == ".gz";
}

}  // namespace oeio::detail
```

Use it in `src/mmcif_handler.cpp` (drop the anonymous-namespace copy at :27-33) and `src/structure/mmcif_read.cpp:437`. Move `count_of` into `tests/cpp/support/fixtures.{h,cpp}` (namespace `oeio::test`), delete `occurrences` (`test_pipeline.cpp:307-311`) and the local `count_of` (`test_mmcif_handler.cpp:84-88`), and call the shared one.

- [ ] **Step 5: Trimmed 1AON fixture.** Download the wwPDB file to scratch (network outside the sandbox; report NEEDS_CONTEXT if refused): `curl -fsSL -o /Users/johnss51/.cache/hyperpowers/backlog-round/1aon.pdb.gz https://files.wwpdb.org/pub/pdb/data/structures/divided/pdb/ao/pdb1aon.ent.gz`. Write `/Users/johnss51/.cache/hyperpowers/backlog-round/trim_1aon.py` that keeps every record before the first `ATOM`/`HETATM`/`MODEL` line, then the `ATOM`/`HETATM`/`ANISOU`/`TER` lines of every residue (chain, residue number, insertion code) named in a LINK, SSBOND or SITE record, then `END`; run it with `python3 -I <script> <in> <out>` and gzip the result to `tests/data/mmcif/1aon_trim.pdb.gz` (`gzip -9n`). Check it is under 100 KB. Rewrite `Lossless_AndChainsOver12`:

```cpp
TEST(Roundtrip, Lossless_AndChainsOver12) {
    const std::string text = read_text_file(fixture_path("1aon_trim.pdb.gz"));
    const std::string via = expect_lossless_text("1aon_trim.pdb", text);
    EXPECT_EQ(lines_starting(via, "LINK"), lines_starting(text, "LINK"));
    EXPECT_EQ(lines_starting(via, "SSBOND"), lines_starting(text, "SSBOND"));
    EXPECT_EQ(lines_starting(via, "SITE"), lines_starting(text, "SITE"));
    // keep the existing 3-line "10, 9, 2 chains" AND CHAINS assertion here
}
```

Update `test_pdb_records_remark.cpp:417` to read `1aon_trim.pdb.gz` (the file is removed in the Step 9 commit). If the trimmed text is not lossless, that is a real codec finding: report it as DONE_WITH_CONCERNS with the diff rather than filtering lines.

- [ ] **Step 6: Run the tests**

Run: `cmake --build build-mmcif -j 8 && build-mmcif/tests/cpp/oeio_tests --gtest_filter='MmcifWrite.*:ToOEMol.*:Roundtrip.Lossless_AndChains*:PdbRemark.*:*Pipeline*.*:MmcifHandler*.*:OEChemHandler*.*'`
Expected: PASS.

- [ ] **Step 7: Backlog.** Delete the `# 2026-12-02: Test coverage and tidy-up gaps` entry from `BACKLOG.md`.

- [ ] **Step 8: Full suites** (ctest and pytest). Expected: all pass.

- [ ] **Step 9: Commit**

```bash
git add src/gz_suffix.h src/mmcif_handler.cpp src/structure/mmcif_read.cpp src/structure/mmcif_write.cpp src/structure/mmcif_write_internal.h src/structure/oemol_internal.h src/structure/oemol_to.cpp tests/cpp/support/fixtures.h tests/cpp/support/fixtures.cpp tests/cpp/test_pipeline.cpp tests/cpp/test_mmcif_handler.cpp tests/cpp/test_oechem_handler.cpp tests/cpp/structure/test_roundtrip.cpp tests/cpp/structure/test_pdb_records_remark.cpp tests/cpp/structure/test_mmcif_write.cpp tests/cpp/structure/test_oemol_to.cpp tests/data/mmcif/1aon_trim.pdb.gz BACKLOG.md
git rm -q tests/data/mmcif/1aon_header.pdb.gz   # skip if Step 5 already removed it
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "test: has_pairs cross test, label-index unit test, specific quiet-open warning, real 1AON partners; share gz and count helpers"
```

### Task 5: Verifications: glycoprotein branch scheme and README source build

**Risk tier:** high — changes the rows the mmCIF writer (a durable-record writer) emits for `_pdbx_branch_scheme`, decided by real data; plus a fixture and docs.

**Depends on:** Task 4

**Files:**
- Create: `tests/data/mmcif/<id>.cif.gz`, `tests/data/mmcif/<id>.pdb.gz` (the chosen glycoprotein)
- Modify: `src/structure/mmcif_write.cpp` (`regenerate_branch_scheme`), `README.md`, `BACKLOG.md` (deleted at the end), `CHANGELOG.md` (only if a README or behaviour fix warrants a note)
- Test: `tests/cpp/structure/test_roundtrip.cpp`

**Interfaces:**
- Consumes: nothing new.
- Produces: no new functions.

**Mirror:** `Roundtrip.BranchSchemeFollowsDeletedGlycan` (`tests/cpp/structure/test_roundtrip.cpp:1923`).

Spec: section 10.1 "Verifications", section 7.2 "Regenerated branch scheme". Assumption (spec 10.1): wwPDB fills `pdb_asym_id`/`pdb_mon_id`/`pdb_seq_num` with the PDB-format (author) chain, component and residue number; validated in Step 2 of this task, before Step 4.

- [ ] **Step 1: Choose and download the glycoprotein** (network outside the sandbox; report NEEDS_CONTEXT if refused). Query the RCSB search API for X-ray entries with a branched entity and few atoms:

```bash
curl -fsS -X POST https://search.rcsb.org/rcsbsearch/v2/query -H 'Content-Type: application/json' -d '{"query":{"type":"group","logical_operator":"and","nodes":[{"type":"terminal","service":"text","parameters":{"attribute":"rcsb_entry_info.polymer_entity_count_branched","operator":"greater_or_equal","value":1}},{"type":"terminal","service":"text","parameters":{"attribute":"rcsb_entry_info.deposited_atom_count","operator":"less","value":5000}},{"type":"terminal","service":"text","parameters":{"attribute":"exptl.method","operator":"exact_match","value":"X-RAY DIFFRACTION"}}]},"return_type":"entry","request_options":{"paginate":{"start":0,"rows":25}}}'
```

From the results take the first entry whose mmCIF (`https://files.wwpdb.org/pub/pdb/data/structures/divided/mmCIF/<mid two>/<id>.cif.gz`) has a `_pdbx_branch_scheme` loop of at least 3 rows on one subchain linked to an ASN (`_struct_conn` `covale` to ND2), and whose PDB file (`.../pdb/<mid two>/pdb<id>.ent.gz`) exists. Download both into `/Users/johnss51/.cache/hyperpowers/backlog-round/`. If the attribute name is rejected, list the API error in the report and try `rcsb_entry_info.branched_entity_count`.

- [ ] **Step 2: Validate the assumption.** In a scratch script, print the `_pdbx_branch_scheme` rows and the matching `_atom_site` auth/label values for one glycan; record in the report which values wwPDB puts in `pdb_asym_id`, `pdb_mon_id`, `pdb_seq_num`, `auth_seq_num` and how `num` runs. If the assumption fails (e.g. `pdb_asym_id` holds the label asym), the rule in Step 4 follows the data, and the report says so (this is the validation the spec names, not a plan conflict).

- [ ] **Step 3: Write the failing tests** in `test_roundtrip.cpp`, next to `BranchSchemeFollowsDeletedGlycan` (:1923; helpers `GLYCOPEPTIDE` :1593, `edited_glycopeptide`, `row_maps`, and the `Structure`-level edit shape of `BranchSchemeListsAnAddedGlycanResidue`). Synthetic cases on `GLYCOPEPTIDE`, whose glycan rows are `B 2 NAG 1 B NAG 1 A NAG 101 n` and `B 2 NAG 2 B NAG 2 A NAG 102 n` (:1714-1715):

```cpp
/// GLYCOPEPTIDE with its two branch-scheme rows' num replaced by \p n1, \p n2.
std::string glycopeptide_with_nums(const std::string& n1, const std::string& n2) {
    std::string text = GLYCOPEPTIDE;
    const auto swap_row = [&text](const std::string& from, const std::string& to) {
        const std::size_t at = text.find(from);
        EXPECT_NE(at, std::string::npos) << from;
        if (at != std::string::npos) text.replace(at, from.size(), to);
    };
    swap_row("B 2 NAG 1 B NAG 1 A NAG 101 n", "B 2 NAG " + n1 + " B NAG 1 A NAG 101 n");
    swap_row("B 2 NAG 2 B NAG 2 A NAG 102 n", "B 2 NAG " + n2 + " B NAG 2 A NAG 102 n");
    return text;
}

/// spec 10.1: an unedited subchain keeps its source rows exactly, duplicate
/// or gapped num values included.
TEST(Roundtrip, UneditedBranchSchemeKeepsGappedAndDuplicateNum) {
    for (const auto& [n1, n2] : std::vector<std::pair<std::string, std::string>>{{"1", "3"}, {"1", "1"}}) {
        const std::string text = glycopeptide_with_nums(n1, n2);
        const Structure s = MmcifDocument(text, "9gly").read_block(0);
        std::ostringstream out;
        write_mmcif_block(s, out);
        const auto before = row_maps(MmcifDocument(text, "a").raw_categories(0), "_pdbx_branch_scheme");
        const auto after = row_maps(MmcifDocument(out.str(), "b").raw_categories(0), "_pdbx_branch_scheme");
        EXPECT_EQ(after, before) << n1 << "," << n2;
    }
}

/// spec 10.1: a moved residue edits the subchain; num follows atom order 1..n
/// and each matched row keeps its other values.
TEST(Roundtrip, MovedGlycanResidueRenumbersNum) {
    Structure s = MmcifDocument(glycopeptide_with_nums("1", "3"), "9gly").read_block(0);
    bool moved = false;
    for (Chain& chain : s.models[0].chains) {
        const auto first = std::find_if(chain.residues.begin(), chain.residues.end(),
                                        [](const Residue& r) { return r.name == "NAG" && r.seq_num == 101; });
        if (first == chain.residues.end() || first + 1 == chain.residues.end()) continue;
        std::iter_swap(first, first + 1);   // atom order now 102 then 101
        moved = true;
        break;
    }
    ASSERT_TRUE(moved);
    std::ostringstream out;
    write_mmcif_block(s, out);
    const auto rows = row_maps(MmcifDocument(out.str(), "w").raw_categories(0), "_pdbx_branch_scheme");
    ASSERT_EQ(rows.size(), 2u);
    EXPECT_EQ(rows[0].at("num"), "1");
    EXPECT_EQ(rows[0].at("auth_seq_num"), "102");
    EXPECT_EQ(rows[0].at("pdb_seq_num"), "2");   // the matched source row's own value
    EXPECT_EQ(rows[1].at("num"), "2");
    EXPECT_EQ(rows[1].at("auth_seq_num"), "101");
    EXPECT_EQ(rows[1].at("pdb_seq_num"), "1");
}
```

(If the NAG residues sit in another chain object than the one the lambda finds first, locate them the way `BranchSchemeListsAnAddedGlycanResidue` does.) Real-data cases on the Step 1 fixture, with the literals Step 2 printed:

```cpp
TEST(Roundtrip, GlycoproteinBranchSchemeUnchangedWhenUnedited) {
    const std::string text = read_text_file(oeio::test::fixture_path("<id>.cif.gz"));
    std::ostringstream out;
    write_mmcif_block(MmcifDocument(text, "<id>").read_block(0), out);
    EXPECT_EQ(row_maps(MmcifDocument(out.str(), "w").raw_categories(0), "_pdbx_branch_scheme"),
              row_maps(MmcifDocument(text, "s").raw_categories(0), "_pdbx_branch_scheme"));
}

TEST(Roundtrip, GlycoproteinBranchSchemeNewResidueFollowsWwpdb) {
    // Copy the chosen glycan's last residue as in BranchSchemeListsAnAddedGlycanResidue
    // (seq_num + 1, atoms shifted 5 A in z, serials + 1000), write, read back,
    // and assert the new row's pdb_asym_id / pdb_mon_id / pdb_seq_num / auth_*
    // equal the literals Step 2 recorded for wwPDB's convention, and num == n.
}
```

The second body is completed with the residue and values Step 2 records (Unknown: the fixture's glycan residues and the wwPDB `pdb_*` convention, validate via Step 2's printout, before Step 3 of this task). When Step 2 confirms the author-value convention, update the expected new-row values in the existing `BranchSchemeListsAnAddedGlycanResidue` (`pdb_asym_id`, `pdb_seq_num`) to match it, and say so in the report.

- [ ] **Step 4: Implement the edit rule** in `regenerate_branch_scheme` (`mmcif_write.cpp:378-496`): per subchain, compare its residues in atom order with its matched source rows; when they match one to one in order (no addition, deletion, renumbering or move), emit the source rows exactly; otherwise emit rows in residue order with `num` = 1..n, matched rows keeping every other value, new rows built per Step 2. Update the doc comment at :378-391 to state the rule.

- [ ] **Step 5: Run the tests**

Run: `cmake --build build-mmcif -j 8 && build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.*Branch*:Roundtrip.Glycoprotein*:Roundtrip.MovedGlycan*:Roundtrip.MmcifToMmcif_Branched*'`
Expected: PASS.

- [ ] **Step 6: Verify the README source build** (network outside the sandbox; NEEDS_CONTEXT if refused). In a scratch clone so the repository's build directories are untouched:

```bash
git clone -q /Users/johnss51/Development/cpp/oeio /Users/johnss51/.cache/hyperpowers/backlog-round/readme-clone
cd /Users/johnss51/.cache/hyperpowers/backlog-round/readme-clone
uv venv -q --python 3.12 .venv
uv pip install -q --python .venv/bin/python scikit-build-core 'swig>=4.4.1' openeye-toolkits
OPENEYE_ROOT=/Users/johnss51/Support/openeye/lib/openeye/toolkits/2026.1.0/macOS-14-clang++16-universal uv build --python .venv/bin/python --no-build-isolation
```

(the `OPENEYE_ROOT=` prefix is the documented environment variable, not a proxy variable). Then run the editable-install command exactly as `README.md:136` writes it with `.venv/bin/python -m pip` (install `pip` into the venv with `uv pip install pip` first) and `.venv/bin/python -c "import oeio; print(oeio.__version__)"`. For each command the README states that fails, fix the README text (`README.md:132-155`) and re-run until every corrected command succeeds; put each command and its last output lines in the report. Delete the scratch clone afterwards (`rm -rf /Users/johnss51/.cache/hyperpowers/backlog-round/readme-clone`).

- [ ] **Step 7: Backlog.** Delete the `# 2026-12-02: Unverified build commands and branch-scheme convention` entry and the remaining `# 2026-12-02: Label-id and entity derivation leftovers` entry. If `BACKLOG.md` then holds no entries, `git rm BACKLOG.md`. If a verification raised a question only the user can answer, leave that entry (rewritten to state the question) and report NEEDS_CONTEXT.

- [ ] **Step 8: Full suites** (ctest and pytest). Expected: all pass.

- [ ] **Step 9: Commit**

```bash
git add src/structure/mmcif_write.cpp tests/cpp/structure/test_roundtrip.cpp tests/data/mmcif/<id>.cif.gz tests/data/mmcif/<id>.pdb.gz README.md
git add CHANGELOG.md   # only when Step 6 or Step 4 changed it
git rm -q BACKLOG.md   # or: git add BACKLOG.md, when an entry remains
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "fix: branch-scheme rows follow wwPDB for edited glycans; README source build verified"
```

(`<id>` is the entry chosen in Step 1; write the real file names.)
