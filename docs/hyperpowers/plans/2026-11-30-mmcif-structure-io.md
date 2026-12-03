# Native mmCIF Reader/Writer Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. A correction added during execution that alters one of the spec's decisions names it: `Correction (<date>), decision <N> (<title>):`.

**Spec:** `docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md`

**Goal:** Read and write mmCIF natively in oeio through a format-neutral `oeio::structure::Structure` model, so a Schrodinger mmCIF reads completely and PDB -> oeio mmCIF -> PDB is lossless.

**Architecture:** gemmi's header-only CIF tokenizer parses the file; `mmcif_read` turns a block into a `Structure`; `to_oemol` builds the OEMol (OEChem's PDB-reader perception pipeline plus file templates) and attaches PDB data pairs from the `pdb_records` codec and the OEChem MMCIF block. The write path runs `from_oemol` then `mmcif_write`. `MmcifHandler` owns `.cif`/`.mmcif`.

**Tech Stack:** C++17, OpenEye Toolkits 2026.1 (OEChem), gemmi v0.7.5 headers (`gemmi/cif.hpp`, PEGTL), GoogleTest 1.15.2, SWIG 4.4.1+, Python 3.11+, pytest.

## Global Constraints

- gemmi is pinned to tag `v0.7.5`, used for `gemmi/cif.hpp` only, and included only from `src/structure/*.cpp`; no oeio public header includes a gemmi header. No gemmi source is copied into oeio files.
- oeio's own sources stay MIT; the MPL-2.0 notice duties are Task 20.
- New code follows oeio's existing style: PascalCase types, lower_snake_case functions and methods, `CAPITAL_SNAKE_CASE` constants, Doxygen `///` comments with `\brief`/`\param`.
- New C++ code lives in namespace `oeio::structure` (model, codec, adapters, bridge) or `oeio::builtin` (handler).
- Errors: `oeio::FormatError` / `oeio::FileError` (`include/oeio/exceptions.h`); per-block read failures use `oeio::structure::BlockError` (Task 10).
- The default `OEIFlavor::MMCIF` flags are `OEChem::OEIFlavor::MMCIF::DEFAULT` (FormalCrg | ImplicitH | BondOrder | Rings | Connect | SecStruct).
- Coordinates are written `%.3f`, occupancy and B `%.2f`.
- Fixtures: gzipped wwPDB pairs in `tests/data/mmcif/` (1crn, 3htb, 1l2y, 1bna, 1aho, 2buk); the user's GRPR project file is never committed.
- Every commit passes the leak scan: `git diff --cached | python3 ~/.claude/scripts/realval-scan.py` prints `hits: 0`.
- Commit messages carry no attribution lines.
- **Merge-expected files:** `CMakeLists.txt`, `tests/cpp/CMakeLists.txt`, `CHANGELOG.md`

### Build and test commands (used by every task)

Sandboxed builds cannot clone FetchContent dependencies, so the configure step points at pre-fetched sources. Configure once per worktree (paths are literal; run from the worktree root):

```bash
cmake --preset default -B build-mmcif -DOEIO_BUILD_TESTS=ON -DOPENEYE_ROOT=/Users/johnss51/Support/openeye/lib/openeye/toolkits/2026.1.0/macOS-14-clang++16-universal -DPython3_EXECUTABLE=/Users/johnss51/Applications/micromamba/envs/main/bin/python -DFETCHCONTENT_SOURCE_DIR_CMAKE_OPENEYE=/Users/johnss51/Development/cpp/oeio/build/_deps/cmake_openeye-src -DFETCHCONTENT_SOURCE_DIR_GOOGLETEST=/Users/johnss51/Development/cpp/oeio/build/_deps/googletest-src -DFETCHCONTENT_SOURCE_DIR_GEMMI=/Users/johnss51/.cache/oeio-deps/gemmi-v0.7.5
```

Build and run C++ tests:

```bash
cmake --build build-mmcif -j
ctest --test-dir build-mmcif -R <filter> --output-on-failure
```

Commands that reach the network (`uv build`, `uv pip install`) use the proxy variables the session environment already provides; never prefix a command with `HTTP_PROXY=`/`HTTPS_PROXY=` or export them.

If the first build fails with `gtest_discover_tests` timing out, rebuild once; it is a known flake of a freshly linked binary on macOS, not a code bug.

Python tests (after `cmake --build build-mmcif --target oeio_python -j`, which copies `_oeio.so` into `python/oeio/`):

```bash
PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python -q
```

## Grounding

- Naming, header layout, Doxygen style: `include/oeio/fchk_handler.h:1-50`.
- Handler registration and force-link: `src/fchk_handler.cpp:1-46`.
- `FormatInfo` / `MolSource` / `MolSink` / `FormatHandler` contracts: `include/oeio/format_handler.h:28-213`.
- Config via `std::any` with bad-cast warning: `src/oechem_handler.cpp:342-370`.
- `.mmcif` alias and quiet open (moves in Task 17): `src/oechem_handler.cpp:63-123`.
- `try_next` / resynchronization contract: `src/oechem_handler.cpp:212-253`, `include/oeio/read_status.h:22-42`.
- Exceptions: `include/oeio/exceptions.h:9-29`.
- Shared parse helpers: `include/oeio/detail/parse_util.h:23-80`.
- C++ test shape (gtest, `OEIO_TEST_DATA_DIR`, `data_path`): `tests/cpp/test_fchk_handler.cpp:1-50`; fixture class with temp dir: `tests/cpp/test_oechem_handler.cpp:16-80`.
- Test target and data-dir definition: `tests/cpp/CMakeLists.txt:1-40`.
- Existing `.mmcif` behaviour tests that Task 17 rewrites: `tests/cpp/test_oechem_handler.cpp:446-496`.
- Serialization API and dispatch: `include/oeio/serialize.h:1-78`, `src/serialize.cpp:1-127`; tests `tests/cpp/test_serialize.cpp:1-30`.
- SWIG serialize entry points: `swig/oeio.i:613-641`; force-link block: `swig/oeio.i:500-507`; reader re-attach: `swig/oeio.i:770-800` and `swig/oeio.i:979-1000`; writer handle: `swig/oeio.i:809-836`.
- Python serialize wrappers and static gate: `python/oeio/__init__.py:768-930`.
- Python test shape: `tests/python/test_fchk.py:1-60`, `tests/python/test_serialize.py:1-30`, fixtures `tests/python/conftest.py:1-40`.
- Packaging: `pyproject.toml:1-60` (`license-files`).
- Docs: `README.md:15-40` (format table), `CHANGELOG.md:1-30`.
- none: no existing pattern for a format-neutral structure model, a CIF writer, or third-party license notices in this repository.

## File Structure

```
include/oeio/structure/structure.h      Task 1   model structs, structures_equal
include/oeio/structure/pdb_records.h    Task 2   codec API, record ranking
include/oeio/structure/mmcif.h          Task 10  MmcifDocument (pimpl), BlockError, read_text_file
include/oeio/structure/oemol_bridge.h   Task 13  to_oemol, from_oemol
include/oeio/structure/mmcif_write.h    Task 12  write_mmcif_block, make_block_name
include/oeio/mmcif_handler.h            Task 17  MmcifHandler
src/structure/structure.cpp             Task 1
src/structure/pdb_format.h/.cpp         Task 2   column/continuation/wrap/date/author helpers (internal)
src/structure/pdb_records.cpp           Task 2   dispatch, ranking, passthrough, free-text families
src/structure/pdb_records_crystal.cpp   Task 3   CRYST1 ORIGX SCALE MTRIX REMARK 2
src/structure/pdb_records_entity.cpp    Task 4/5 COMPND SOURCE DBREF* SEQADV SEQRES MODRES
src/structure/pdb_records_het.cpp       Task 6   HET HETNAM HETSYN FORMUL
src/structure/pdb_records_annot.cpp     Task 7   HELIX SHEET SSBOND LINK CISPEP SITE
src/structure/pdb_records_remark.cpp    Task 8   REMARK 350 465 470
src/structure/pdb_records_internal.h    Task 2   per-family function declarations
src/structure/cif_table.h/.cpp          Task 10  gemmi table access, raw values (internal)
src/structure/mmcif_read.cpp            Task 10  document classification, atoms
src/structure/mmcif_read_meta.cpp       Task 11  section 6.1 carriers -> Structure
src/structure/oemol_to.cpp              Task 13  to_oemol
src/structure/oemol_from.cpp            Task 15  from_oemol
src/structure/mmcif_write.cpp           Task 12  writer
src/mmcif_handler.cpp                   Task 17  handler, sources, sinks
tests/cpp/support/fixtures.h/.cpp       Task 2   paths, gz reading, PDB logical comparison
tests/cpp/structure/test_*.cpp          per task
tests/data/mmcif/*                      Task 9   fixtures
THIRD_PARTY_NOTICES.txt, LICENSES/*     Task 20
```

---

## Stage 1: Model and PDB-record codec

### Task 1: Structure model and equality

**Risk tier:** standard — new public header that every later task builds on.

**Depends on:** none

**Files:**
- Create: `include/oeio/structure/structure.h`, `src/structure/structure.cpp`, `tests/cpp/structure/test_structure.cpp`
- Modify: `CMakeLists.txt` (add `src/structure/structure.cpp` to `OEIO_SOURCES`), `tests/cpp/CMakeLists.txt` (add test file)

**Interfaces:**
- Produces: everything in `structure.h` below, used by every later task; `bool structures_equal(const Structure&, const Structure&, std::string* why = nullptr)`.

**Mirror:** `include/oeio/fchk_handler.h:1-50` (header layout and comments).

- [ ] **Step 1: Write the header.** Create `include/oeio/structure/structure.h` with exactly this content (comments may be extended, fields may not be renamed):

```cpp
#pragma once

/// \file structure.h
/// \brief Format-neutral macromolecular structure model shared by oeio's
/// structure formats (mmCIF today; PDB, PQR, mmJSON later).
///
/// Plain data only: no OpenEye or gemmi types, so any adapter can fill it and
/// the OEMol bridge (oemol_bridge.h) can convert it.

#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace oeio {
namespace structure {

struct Vec3 { double x = 0.0, y = 0.0, z = 0.0; };

/// 3x3 matrix plus translation, row-major (PDB ORIGX/SCALE/MTRIX/BIOMT layout).
struct Transform {
    double m[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    double t[3] = {0, 0, 0};
};

/// Author-numbered residue identity, as PDB records cite residues.
struct ResidueId {
    std::string chain;      ///< auth_asym_id
    int seq_num = 0;        ///< auth_seq_id
    char icode = ' ';       ///< pdbx_PDB_ins_code (' ' when none)
    std::string name;       ///< auth_comp_id; may be empty where a record omits it
};

struct Atom {
    std::string name;            ///< auth_atom_id, unpadded ("CA")
    std::string element;         ///< type_symbol, upper case ("C", "CL")
    char alt_loc = ' ';
    Vec3 xyz;
    double occupancy = 1.0;
    double b_iso = 0.0;
    std::optional<int> charge;   ///< unset = unknown (distinct from 0)
    int serial = 0;
};

struct Residue {
    std::string name;            ///< auth_comp_id
    int seq_num = 0;             ///< auth_seq_id
    char icode = ' ';
    bool het = false;            ///< HETATM record
    std::string label_asym_id;
    std::optional<int> label_seq_id;
    std::string label_comp_id;
    std::string entity_id;
    int segment = 1;             ///< 1-based TER segment (OEResidue::FragmentNumber)
    std::vector<Atom> atoms;
};

struct Chain {
    std::string auth_id;         ///< auth_asym_id, possibly multi-character
    std::vector<Residue> residues;
};

/// Index path to an atom inside one Model.
struct AtomRef { std::size_t chain = 0, residue = 0, atom = 0; };

enum class BondSource { TEMPLATE, STRUCT_CONN, CONECT, PERCEIVED };

struct Bond {
    AtomRef a, b;
    int order = 1;
    bool aromatic = false;
    BondSource source = BondSource::PERCEIVED;
};

struct Model {
    int number = 1;              ///< pdbx_PDB_model_num (>= 1)
    std::vector<Chain> chains;
    std::vector<Bond> bonds;
};

struct ComponentAtom { std::string name, element; int charge = 0; };
struct ComponentBond { std::string atom1, atom2; int order = 1; bool aromatic = false; };

/// A chemical component (_chem_comp) with an optional bond template.
struct Component {
    std::string id;              ///< label_comp_id as written in the file
    std::string name;            ///< HETNAM text
    std::string type;            ///< _chem_comp.type ("L-peptide linking", "non-polymer", ...)
    std::string formula;         ///< FORMUL text without count ("O4 P 3-")
    std::string synonyms;        ///< HETSYN text, ';'-separated
    int formul_number = 0;       ///< FORMUL component number; 0 = derive from entity
    bool has_template = false;
    std::vector<ComponentAtom> atoms;
    std::vector<ComponentBond> bonds;
};

struct DbRef {
    std::string id_code;         ///< PDB idCode column
    std::string chain;
    int seq_begin = 0; char ins_begin = ' ';
    int seq_end = 0;   char ins_end = ' ';
    std::string db_name, db_accession, db_id_code;
    long db_seq_begin = 0; char db_ins_begin = ' ';
    long db_seq_end = 0;   char db_ins_end = ' ';
    bool long_form = false;      ///< written as DBREF1/DBREF2
};

struct SeqAdv {
    std::string id_code;
    ResidueId res;               ///< name empty for a deletion
    std::string db_name, db_accession, db_res;
    std::optional<long> db_seq;
    std::string conflict;
};

/// One COMPND or SOURCE specification token ("MOLECULE", "LYSOZYME").
using SpecToken = std::pair<std::string, std::string>;

struct Entity {
    std::string id;              ///< _entity.id == COMPND MOL_ID
    std::string type;            ///< polymer, non-polymer, water, branched
    std::string polymer_type;    ///< _entity_poly.type
    std::string description;     ///< _entity.pdbx_description
    std::vector<std::string> sequence;   ///< full sequence, one component id per position
    std::vector<std::string> strand_ids; ///< author chains (pdbx_strand_id)
    std::vector<std::string> subchains;  ///< label_asym_ids
    std::vector<SpecToken> compnd;       ///< COMPND tokens after MOL_ID, wwPDB order
    std::vector<SpecToken> source;       ///< SOURCE tokens after MOL_ID, wwPDB order
};

struct Helix {
    int serial = 0; std::string id;
    ResidueId begin, end;
    int helix_class = 1; std::string comment; int length = 0;
};

struct Strand {
    int strand = 0; ResidueId begin, end; int sense = 0;
    std::string cur_atom; ResidueId cur;   ///< registration (empty when absent)
    std::string prev_atom; ResidueId prev;
};
struct Sheet { std::string id; int num_strands = 0; std::vector<Strand> strands; };

struct ConnPartner {
    ResidueId res; std::string atom;
    std::string element;         ///< upper case; decides PDB atom-name alignment in LINK
    char alt_loc = ' '; std::string symmetry; ///< "1555"
};
struct Connection {
    std::string type;            ///< "disulf", "covale", "metalc", ...
    int serial = 0;              ///< SSBOND serial (0 for LINK)
    ConnPartner p1, p2;
    std::optional<double> distance;
};

struct CisPep {
    int serial = 0; ResidueId pep1, pep2; int model = 0; double angle = 0.0;
};

struct ModRes { std::string id_code; ResidueId res; std::string std_res, comment; };

struct Site {
    std::string id; std::string evidence, description;
    std::vector<ResidueId> residues;
};

struct AssemblyGen { std::vector<std::string> chains; std::vector<int> oper_ids; };
struct Assembly {
    std::string id;
    std::string author_unit, software_unit, software;  ///< REMARK 350 text fields
    std::vector<std::pair<std::string, double>> properties; ///< ("ABSA (A^2)", 1230.0), ...
    std::vector<AssemblyGen> gens;
};
struct Operator { int id = 0; Transform op; std::string type; };

struct MissingResidue { int model = 0; ResidueId res; };
struct MissingAtoms { int model = 0; ResidueId res; std::vector<std::string> atoms; };

struct Crystal {
    bool has_cell = false;
    double a = 1, b = 1, c = 1, alpha = 90, beta = 90, gamma = 90;
    std::string space_group;     ///< H-M symbol as in CRYST1
    int z = 1;
    bool has_origx = false; Transform origx;
    bool has_scale = false; Transform scale;
    struct Ncs { int serial = 0; Transform op; bool given = false; };
    std::vector<Ncs> ncs;
};

struct Metadata {
    std::string id_code;         ///< 4-character PDB id, or empty
    std::string entry_id;        ///< _entry.id as given
    std::string deposition_date; ///< ISO YYYY-MM-DD, or empty
    std::string classification;
    std::string title;
    std::string keywords;
    std::vector<std::string> methods;
    std::vector<std::string> authors;   ///< mmCIF form "Last, I.N."
    std::optional<double> resolution;
    bool resolution_not_applicable = false;
    bool model_numbers_explicit = false;
};

/// An mmCIF category kept as raw values.
struct RawCategory {
    std::string name;                          ///< "_refine"
    std::vector<std::string> items;            ///< item names without prefix
    std::vector<std::vector<std::string>> rows;///< raw values ('?', '.' kept)
};

/// Unmodelled items of an owned category: category -> row key -> item -> value.
using ExtraItems = std::map<std::string,
                   std::map<std::string, std::vector<std::pair<std::string, std::string>>>>;

struct Structure {
    std::string block_name;
    Metadata meta;
    Crystal crystal;
    std::vector<Model> models;
    std::vector<Component> components;
    std::vector<Entity> entities;
    std::vector<DbRef> dbrefs;
    std::vector<SeqAdv> seqadvs;
    std::vector<ModRes> modres;
    std::map<std::string, std::string> het_text; ///< "A 165 PO4" -> HET text column
    std::vector<Helix> helices;
    std::vector<Sheet> sheets;
    std::vector<Connection> connections;
    std::vector<CisPep> cispeps;
    std::vector<Site> sites;
    std::vector<Assembly> assemblies;
    std::vector<Operator> operators;
    std::vector<MissingResidue> missing_residues;
    std::vector<MissingAtoms> missing_atoms;
    std::vector<RawCategory> extra_categories;
    ExtraItems extra_items;
    std::vector<std::pair<std::string, std::string>> extra_pdb_records;
};

/// Key used in Structure::het_text: "<chain> <seq><icode-or-empty> <name>".
std::string het_key(const ResidueId& id);

/// Field-by-field equality for tests. Coordinates compare within 0.0005 A,
/// occupancy and B within 0.005; everything else exactly. On mismatch, writes
/// the first differing path (e.g. "models[0].chains[1].residues[3].name") to
/// *why when why is not null.
bool structures_equal(const Structure& a, const Structure& b, std::string* why = nullptr);

}  // namespace structure
}  // namespace oeio
```

- [ ] **Step 2: Write the failing tests** in `tests/cpp/structure/test_structure.cpp`:

```cpp
/// \file test_structure.cpp
/// \brief Tests for the Structure model's equality helper.

#include <gtest/gtest.h>

#include "oeio/structure/structure.h"

namespace {
using namespace oeio::structure;

Structure one_atom() {
    Structure s;
    Model m; Chain c; c.auth_id = "A";
    Residue r; r.name = "ALA"; r.seq_num = 1;
    Atom a; a.name = "CA"; a.element = "C"; a.xyz = {1.0, 2.0, 3.0};
    r.atoms.push_back(a); c.residues.push_back(r); m.chains.push_back(c);
    s.models.push_back(m);
    return s;
}

TEST(StructureEqual, IdenticalStructuresAreEqual) {
    EXPECT_TRUE(structures_equal(one_atom(), one_atom()));
}

TEST(StructureEqual, CoordinatesWithinWrittenPrecisionAreEqual) {
    Structure b = one_atom();
    b.models[0].chains[0].residues[0].atoms[0].xyz.x += 0.0004;
    EXPECT_TRUE(structures_equal(one_atom(), b));
}

TEST(StructureEqual, CoordinatesBeyondPrecisionDifferAndReportPath) {
    Structure b = one_atom();
    b.models[0].chains[0].residues[0].atoms[0].xyz.x += 0.002;
    std::string why;
    EXPECT_FALSE(structures_equal(one_atom(), b, &why));
    EXPECT_EQ(why, "models[0].chains[0].residues[0].atoms[0].xyz");
}

TEST(StructureEqual, ChargeUnknownDiffersFromZero) {
    Structure b = one_atom();
    b.models[0].chains[0].residues[0].atoms[0].charge = 0;
    EXPECT_FALSE(structures_equal(one_atom(), b));
}

TEST(StructureEqual, ExtraCategoriesCompareByRawValues) {
    Structure a = one_atom(), b = one_atom();
    a.extra_categories.push_back({"_refine", {"ls_R_factor_obs"}, {{"0.19"}}});
    b.extra_categories.push_back({"_refine", {"ls_R_factor_obs"}, {{"0.190"}}});
    EXPECT_FALSE(structures_equal(a, b));
}

TEST(StructureEqual, HetKeyFormat) {
    EXPECT_EQ(het_key({"A", 165, ' ', "PO4"}), "A 165 PO4");
    EXPECT_EQ(het_key({"B", 7, 'A', "HOH"}), "B 7A HOH");
}

}  // namespace
```

- [ ] **Step 3: Register files.** In `CMakeLists.txt` add `src/structure/structure.cpp` to `OEIO_SOURCES`. In `tests/cpp/CMakeLists.txt` add `structure/test_structure.cpp` to `oeio_tests`.

- [ ] **Step 4: Configure and build; confirm the tests fail to link** (`structures_equal` undefined). Run the configure command from Global Constraints, then `cmake --build build-mmcif -j`. Expected: link error naming `structures_equal`.

- [ ] **Step 5: Implement `src/structure/structure.cpp`.** Write a recursive comparison: one `compare(path, a, b, why)` overload per struct, comparing every field listed in the header in declaration order and stopping at the first difference. Doubles in `Atom::xyz` use `std::abs(a-b) <= 0.0005`; `occupancy`, `b_iso` use `0.005`; every other double (cell, transforms, distances, angles, resolution) compares exactly. Vectors compare size first (path `"<field>.size"`), then elements (`"<field>[i]"`). `het_key`:

```cpp
std::string het_key(const ResidueId& id) {
    std::string key = id.chain + " " + std::to_string(id.seq_num);
    if (id.icode != ' ') key += id.icode;
    return key + " " + id.name;
}
```

- [ ] **Step 6: Run** `ctest --test-dir build-mmcif -R StructureEqual --output-on-failure`. Expected: 6 tests pass.

- [ ] **Step 7: Commit**

```bash
git add include/oeio/structure/structure.h src/structure/structure.cpp tests/cpp/structure/test_structure.cpp CMakeLists.txt tests/cpp/CMakeLists.txt
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "feat: add format-neutral Structure model"
```

### Task 2: PDB-record codec core, free-text families, test support

**Risk tier:** standard — defines the codec contract and the shared lossless comparator.

**Depends on:** Task 1

**Files:**
- Create: `include/oeio/structure/pdb_records.h`, `src/structure/pdb_format.h`, `src/structure/pdb_format.cpp`, `src/structure/pdb_records_internal.h`, `src/structure/pdb_records.cpp`, `tests/cpp/support/fixtures.h`, `tests/cpp/support/fixtures.cpp`, `tests/cpp/structure/test_pdb_records_core.cpp`
- Modify: `CMakeLists.txt`, `tests/cpp/CMakeLists.txt`

**Interfaces:**
- Consumes: `structure.h` (Task 1).
- Produces:
  - `using PdbRecord = std::pair<std::string, std::string>;` (tag padded to 6, value = columns 7-80 right-trimmed — the form `OEGetPDBDataPairs` returns).
  - `std::vector<PdbRecord> to_pdb_records(const Structure&)`
  - `void from_pdb_records(const std::vector<PdbRecord>&, Structure&)`
  - `int pdb_record_rank(const PdbRecord&)` and `int remark_number(const PdbRecord&)` (−1 when not a REMARK)
  - `bool is_mapped_record(const PdbRecord&)`, `bool is_free_text_tag(const std::string& tag)`
  - internal `pdb_format.h`: `std::string fixed(const std::string&, std::size_t width)`, `std::string rjust(...)`, `PdbRecord split_line(const std::string& line)`, `std::string join_line(const PdbRecord&)`, `std::vector<std::string> wrap_words(const std::string& text, std::size_t first_width, std::size_t next_width)`, `std::string pdb_date_to_iso(const std::string&)`, `std::string iso_to_pdb_date(const std::string&)`, `std::string author_to_pdb(const std::string&)`, `std::string author_from_pdb(const std::string&)`, `std::string col(const std::string& line, int first, int last)` (1-based inclusive, trimmed), `std::string col_raw(...)` (untrimmed).
  - internal `pdb_records_internal.h`: one `void write_<family>(const Structure&, std::vector<PdbRecord>&)` and `void read_<family>(const std::vector<PdbRecord>& family_records, Structure&)` pair per family group, declared here for every later Stage 1 task (Tasks 3-8 add definitions; until then `pdb_records.cpp` calls only the families that exist, and each later task adds its calls).
  - test support `tests/cpp/support/fixtures.h`: namespace `oeio::test`: `std::string fixture_path(const std::string& name)` (`<data>/mmcif/<name>`), `std::string read_text_gz(const std::string& path)` (via `OEPlatform::oeifstream`), `std::vector<std::string> logical_records(const std::string& pdb_text)`, `::testing::AssertionResult pdb_logically_equal(const std::string& expected, const std::string& actual)`.

**Mirror:** `src/fchk_reader.cpp:1-60` (internal helpers in an anonymous namespace, trim helpers).

- [ ] **Step 1: Write `pdb_records.h`** with the declarations above, each with a `///` comment. Document the canonical order exactly as spec section 6 lists it.

- [ ] **Step 2: Write the failing tests** `tests/cpp/structure/test_pdb_records_core.cpp`:

```cpp
#include <gtest/gtest.h>

#include "oeio/structure/pdb_records.h"
#include "../../../src/structure/pdb_format.h"
#include "../support/fixtures.h"

namespace {
using namespace oeio::structure;

TEST(PdbFormat, DateConversionBothCenturies) {
    EXPECT_EQ(pdb_date_to_iso("30-APR-81"), "1981-04-30");
    EXPECT_EQ(pdb_date_to_iso("11-JUN-09"), "2009-06-11");
    EXPECT_EQ(iso_to_pdb_date("1981-04-30"), "30-APR-81");
    EXPECT_EQ(iso_to_pdb_date("2009-06-11"), "11-JUN-09");
    EXPECT_EQ(pdb_date_to_iso(""), "");
}

TEST(PdbFormat, AuthorConversion) {
    EXPECT_EQ(author_to_pdb("Hendrickson, W.A."), "W.A.HENDRICKSON");
    EXPECT_EQ(author_from_pdb("W.A.HENDRICKSON"), "HENDRICKSON, W.A.");
    EXPECT_EQ(author_to_pdb(author_from_pdb("M.M.TEETER")), "M.M.TEETER");
    EXPECT_EQ(author_from_pdb("SMITH"), "SMITH");
    EXPECT_EQ(author_to_pdb("SMITH"), "SMITH");
}

TEST(PdbRecords, CanonicalRankOrdersRemarksByNumber) {
    EXPECT_LT(pdb_record_rank({"HEADER", ""}), pdb_record_rank({"TITLE ", ""}));
    EXPECT_LT(pdb_record_rank({"REMARK", "   2"}), pdb_record_rank({"REMARK", " 350"}));
    EXPECT_LT(pdb_record_rank({"JRNL  ", ""}), pdb_record_rank({"REMARK", "   1"}));
    EXPECT_LT(pdb_record_rank({"MTRIX3", ""}), pdb_record_rank({"USER  ", ""}));
    EXPECT_EQ(remark_number({"REMARK", " 465 MISSING"}), 465);
}

TEST(PdbRecords, FreeTextFamiliesRoundTrip) {
    const std::vector<PdbRecord> in = {
        {"HEADER", "    PLANT PROTEIN                           30-APR-81   1CRN"},
        {"TITLE ", "    WATER STRUCTURE OF A HYDROPHOBIC PROTEIN AT ATOMIC RESOLUTION."},
        {"TITLE ", "   2 PENTAGON RINGS OF WATER MOLECULES IN CRYSTALS OF CRAMBIN"},
        {"KEYWDS", "    PLANT SEED PROTEIN, PLANT PROTEIN"},
        {"EXPDTA", "    X-RAY DIFFRACTION"},
        {"AUTHOR", "    W.A.HENDRICKSON,M.M.TEETER"},
    };
    Structure s;
    from_pdb_records(in, s);
    EXPECT_EQ(s.meta.classification, "PLANT PROTEIN");
    EXPECT_EQ(s.meta.deposition_date, "1981-04-30");
    EXPECT_EQ(s.meta.id_code, "1CRN");
    EXPECT_EQ(s.meta.authors, (std::vector<std::string>{"HENDRICKSON, W.A.", "TEETER, M.M."}));
    std::string a, b;
    for (const auto& r : in) a += join_line(r) + "\n";
    for (const auto& r : to_pdb_records(s)) b += join_line(r) + "\n";
    EXPECT_TRUE(pdb_logically_equal(a, b));
}

TEST(PdbRecords, PassthroughKeptVerbatimAndMergedCanonically) {
    const std::vector<PdbRecord> in = {
        {"HEADER", "    PLANT PROTEIN                           30-APR-81   1CRN"},
        {"REVDAT", "   1   16-JUL-81 1CRN    0"},
        {"REMARK", "   3 REFINEMENT."},
        {"USER  ", " SCHRODINGER NOTE  "},
    };
    Structure s;
    from_pdb_records(in, s);
    ASSERT_EQ(s.extra_pdb_records.size(), 3u);
    const auto out = to_pdb_records(s);
    ASSERT_EQ(out.size(), 4u);
    EXPECT_EQ(out[1], in[1]);
    EXPECT_EQ(out[2], in[2]);
    EXPECT_EQ(out[3], in[3]);  // non-standard tag last, value untouched
}

TEST(FixtureSupport, LogicalEqualityIgnoresWrapAndTrailingSpace) {
    const std::string a = "TITLE     ONE TWO\nTITLE    2 THREE\nCRYST1   40.960   18.650   22.520  90.00  90.77  90.00 P 1 21 1      2\n";
    const std::string b = "TITLE     ONE\nTITLE    2 TWO THREE\nCRYST1   40.960   18.650   22.520  90.00  90.77  90.00 P 1 21 1      2   \n";
    EXPECT_TRUE(pdb_logically_equal(a, b));
    EXPECT_FALSE(pdb_logically_equal(a, "TITLE     ONE TWO THREE FOUR\n"));
}

TEST(FixtureSupport, LogicalEqualityExcludesMasterAndEnd) {
    EXPECT_TRUE(pdb_logically_equal("HEADER    X\nMASTER    1\nEND\n", "HEADER    X\n"));
}

}  // namespace
```

- [ ] **Step 3: Register** `src/structure/pdb_format.cpp` and `src/structure/pdb_records.cpp` in `OEIO_SOURCES`; add `structure/test_pdb_records_core.cpp` and `support/fixtures.cpp` to `oeio_tests`; add `target_include_directories(oeio_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})`. Build; expected: compile/link errors for the missing functions.

- [ ] **Step 4: Implement `pdb_format.cpp`.**
  - `split_line(line)`: tag = first 6 characters padded with spaces to 6; value = `line.substr(6)` with trailing whitespace removed. `join_line(r)`: `r.first` padded to 6 + `r.second`.
  - `col(line, first, last)`: substring of 1-based columns, missing columns treated as spaces, then trimmed.
  - `wrap_words(text, first_width, next_width)`: greedy word wrap on spaces; a word longer than the width is split at the width.
  - Dates: months `JAN..DEC`; two-digit year `YY >= 70` → `19YY`, else `20YY`; `iso_to_pdb_date` takes the last two digits of the year. Empty in → empty out; malformed input → empty out.
  - `author_to_pdb("Last, I.N.")` → `"I.N." + upper(Last)` with internal spaces in the last name kept (`"Van der Berg, J."` → `"J.VAN DER BERG"`); no comma → `upper(name)`. `author_from_pdb("I.N.LAST")`: split after the final `.` that is followed by a letter run to the end; `LAST, I.N.`; no `.` → unchanged.

- [ ] **Step 5: Implement ranking and dispatch in `pdb_records.cpp`.**
  - Canonical rank table (spec section 6): HEADER 0, OBSLTE 1, TITLE 2, SPLIT 3, CAVEAT 4, COMPND 5, SOURCE 6, KEYWDS 7, EXPDTA 8, NUMMDL 9, MDLTYP 10, AUTHOR 11, REVDAT 12, SPRSDE 13, JRNL 14, REMARK 15, DBREF 16, DBREF1 17, DBREF2 18, SEQADV 19, SEQRES 20, MODRES 21, HET 22, HETNAM 23, HETSYN 24, FORMUL 25, HELIX 26, SHEET 27, SSBOND 28, LINK 29, CISPEP 30, SITE 31, CRYST1 32, ORIGX1-3 33-35, SCALE1-3 36-38, MTRIX1-3 39-41, anything else 100. REMARK sorts by `(15, remark_number)`; make `pdb_record_rank` return `15 * 10000 + remark_number` for REMARKs and `rank * 10000` otherwise so one integer orders everything.
  - `is_mapped_record`: the spec section 3 mapped list (REMARK only for 2, 350, 465, 470). MASTER and END are neither mapped nor kept: `from_pdb_records` drops them.
  - `from_pdb_records`: group records by family, call each family's `read_*`, and append every non-mapped record (except MASTER/END) to `extra_pdb_records` in source order.
  - `to_pdb_records`: call every family's `write_*` into one vector, append `extra_pdb_records`, then `std::stable_sort` by `pdb_record_rank`.
  - Free-text families (this task): HEADER `HEADER    %-40s%-9s   %-4s` (classification cols 11-50, date cols 51-59 via `iso_to_pdb_date`, id code cols 63-66); TITLE (first line `TITLE     ` + 70 chars, continuation n ≥ 2 `TITLE   ` + `%2d` + ` ` + 69 chars); KEYWDS and EXPDTA and AUTHOR use the TITLE continuation layout. EXPDTA joins methods with `"; "`; AUTHOR joins `author_to_pdb` names with `","`; KEYWDS is the keyword text. Parsing joins continuation lines: text from col 11 of the first line and col 12 of each continuation, joined with a single space for TITLE/KEYWDS/EXPDTA; AUTHOR and KEYWDS continuation lines join without an extra space when the previous line ends with `,`.

- [ ] **Step 6: Implement `tests/cpp/support/fixtures.cpp`.**
  - `read_text_gz(path)`: open `OEPlatform::oeifstream`, read all with `read(buf, n)` in a loop, return the string. (`oeifstream` decompresses `.gz`.)
  - `logical_records(text)`: split lines; drop MASTER and END; header records (every record before the first ATOM/HETATM/MODEL line) are stable-sorted by `oeio::structure::pdb_record_rank`; coordinate-section records keep order. Then normalize: free-text tags (`is_free_text_tag`: TITLE, COMPND, SOURCE, KEYWDS, EXPDTA, AUTHOR, HETNAM, HETSYN) — consecutive records with the same tag (and, for HETNAM/HETSYN, the same het id in cols 12-14) join into one logical record of `tag + " " + collapsed text`, where text excludes the continuation columns; every other record is right-trimmed.
  - `pdb_logically_equal`: compare `logical_records` element by element; on failure return `AssertionFailure()` naming the first differing index and both records.

- [ ] **Step 7: Run** `ctest --test-dir build-mmcif -R "PdbFormat|PdbRecords|FixtureSupport" --output-on-failure`. Expected: all pass.

- [ ] **Step 8: Commit** (`feat: add PDB-record codec core and lossless comparator`), after the leak scan.

### Task 3: Crystal families and REMARK 2

**Risk tier:** standard — fixed-column numeric formatting that must byte-match wwPDB.

**Depends on:** Task 2

**Files:**
- Create: `src/structure/pdb_records_crystal.cpp`, `tests/cpp/structure/test_pdb_records_crystal.cpp`
- Modify: `src/structure/pdb_records.cpp` (call the new families), `CMakeLists.txt`, `tests/cpp/CMakeLists.txt`

**Interfaces:**
- Consumes: `pdb_format.h`, `pdb_records_internal.h` (Task 2).
- Produces: `write_crystal`/`read_crystal`, `write_remark2`/`read_remark2` (declared in `pdb_records_internal.h`).

**Mirror:** the HEADER implementation from Task 2 in `src/structure/pdb_records.cpp`.

- [ ] **Step 1: Write the failing tests**:

```cpp
#include <gtest/gtest.h>
#include "oeio/structure/pdb_records.h"
#include "../../../src/structure/pdb_format.h"

namespace {
using namespace oeio::structure;

std::vector<PdbRecord> roundtrip(const std::vector<PdbRecord>& in) {
    Structure s; from_pdb_records(in, s); return to_pdb_records(s);
}

TEST(PdbCrystal, Cryst1OrigxScaleByteExact) {
    const std::vector<PdbRecord> in = {
        {"CRYST1", "   40.960   18.650   22.520  90.00  90.77  90.00 P 1 21 1      2"},
        {"ORIGX1", "      1.000000  0.000000  0.000000        0.00000"},
        {"ORIGX2", "      0.000000  1.000000  0.000000        0.00000"},
        {"ORIGX3", "      0.000000  0.000000  1.000000        0.00000"},
        {"SCALE1", "      0.024414  0.000000  0.000328        0.00000"},
        {"SCALE2", "      0.000000  0.053619  0.000000        0.00000"},
        {"SCALE3", "      0.000000  0.000000  0.044409        0.00000"},
    };
    EXPECT_EQ(roundtrip(in), in);
}

TEST(PdbCrystal, MtrixWithGivenFlag) {
    const std::vector<PdbRecord> in = {
        {"MTRIX1", "   1  0.309017 -0.809017  0.500000        0.00000    1"},
        {"MTRIX2", "   1  0.809017  0.500000  0.309017        0.00000    1"},
        {"MTRIX3", "   1 -0.500000  0.309017  0.809017        0.00000    1"},
    };
    Structure s; from_pdb_records(in, s);
    ASSERT_EQ(s.crystal.ncs.size(), 1u);
    EXPECT_TRUE(s.crystal.ncs[0].given);
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbCrystal, Remark2ResolutionAndNotApplicable) {
    const std::vector<PdbRecord> res = {{"REMARK", "   2"}, {"REMARK", "   2 RESOLUTION.    1.50 ANGSTROMS."}};
    Structure s; from_pdb_records(res, s);
    ASSERT_TRUE(s.meta.resolution);
    EXPECT_DOUBLE_EQ(*s.meta.resolution, 1.5);
    EXPECT_EQ(to_pdb_records(s), res);
    const std::vector<PdbRecord> na = {{"REMARK", "   2"}, {"REMARK", "   2 RESOLUTION. NOT APPLICABLE."}};
    EXPECT_EQ(roundtrip(na), na);
}

}  // namespace
```

(Check the MTRIX values against `2buk.pdb.gz` when Task 9 lands; the layout here is the wwPDB one.)

- [ ] **Step 2: Run; expected FAIL** (records land in `extra_pdb_records` but CRYST1 is mapped and not yet produced, so the output lacks them).

- [ ] **Step 3: Implement** with `snprintf` into a line buffer, then `split_line`:
  - CRYST1: `"CRYST1%9.3f%9.3f%9.3f%7.2f%7.2f%7.2f %-11s%4d"`; parse a/b/c cols 7-15/16-24/25-33, angles 34-40/41-47/48-54, space group 56-66 (trimmed), Z 67-70 (blank parses as 1; always written as `%4d`).
  - ORIGXn / SCALEn: `"ORIGX%d    %10.6f%10.6f%10.6f     %10.5f"`; parse cols 11-20, 21-30, 31-40, 46-55.
  - MTRIXn: `"MTRIX%d %3d%10.6f%10.6f%10.6f     %10.5f    %c"` with `'1'` when given else `' '`; parse serial 8-10, given = col 60 == `'1'`.
  - REMARK 2: empty first line `"REMARK   2"` then `"REMARK   2 RESOLUTION.%8.2f ANGSTROMS."` or `"REMARK   2 RESOLUTION. NOT APPLICABLE."`. Values from OEChem pairs are right-trimmed, so compare against `split_line` output.
  - Add the calls in `pdb_records.cpp`.

- [ ] **Step 4: Run** `ctest --test-dir build-mmcif -R PdbCrystal --output-on-failure`. Expected: PASS.

- [ ] **Step 5: Commit** (`feat: map CRYST1, ORIGX, SCALE, MTRIX and REMARK 2`).

### Task 4: COMPND and SOURCE

**Risk tier:** standard — tokenized free text with wwPDB token order.

**Depends on:** Task 3

**Files:**
- Create: `src/structure/pdb_records_entity.cpp`, `tests/cpp/structure/test_pdb_records_entity.cpp`
- Modify: `src/structure/pdb_records.cpp`, `CMakeLists.txt`, `tests/cpp/CMakeLists.txt`

**Interfaces:**
- Produces: `write_compnd_source`/`read_compnd_source`. `Entity::compnd` and `Entity::source` hold `(TOKEN, value)` pairs after `MOL_ID`, in file order; `Entity::id` is the MOL_ID.

**Mirror:** Task 2's TITLE continuation code in `src/structure/pdb_records.cpp`.

Clarification for the implementer: COMPND/SOURCE are carried as ordered token lists, so the PDB side round-trips exactly. Task 11 maps known tokens to mmCIF items; the wwPDB token order used when regenerating from mmCIF is the order the tables in Task 11 list.

- [ ] **Step 1: Write the failing tests**:

```cpp
#include <gtest/gtest.h>
#include "oeio/structure/pdb_records.h"
#include "../../../src/structure/pdb_format.h"
#include "../support/fixtures.h"

namespace {
using namespace oeio::structure;

const std::vector<PdbRecord> COMPND_3HTB = {
    {"COMPND", "    MOL_ID: 1;"},
    {"COMPND", "   2 MOLECULE: LYSOZYME;"},
    {"COMPND", "   3 CHAIN: A;"},
    {"COMPND", "   4 EC: 3.2.1.17;"},
    {"COMPND", "   5 ENGINEERED: YES;"},
    {"COMPND", "   6 MUTATION: YES"},
};

TEST(PdbEntity, CompndParsesTokens) {
    Structure s; from_pdb_records(COMPND_3HTB, s);
    ASSERT_EQ(s.entities.size(), 1u);
    EXPECT_EQ(s.entities[0].id, "1");
    EXPECT_EQ(s.entities[0].compnd.front(), (SpecToken{"MOLECULE", "LYSOZYME"}));
    EXPECT_EQ(s.entities[0].compnd.back(), (SpecToken{"MUTATION", "YES"}));
}

TEST(PdbEntity, CompndAndSourceRoundTripLogically) {
    std::vector<PdbRecord> in = COMPND_3HTB;
    in.push_back({"SOURCE", "    MOL_ID: 1;"});
    in.push_back({"SOURCE", "   2 ORGANISM_SCIENTIFIC: ENTEROBACTERIA PHAGE T4;"});
    in.push_back({"SOURCE", "   3 ORGANISM_TAXID: 10665;"});
    in.push_back({"SOURCE", "   4 GENE: E;"});
    in.push_back({"SOURCE", "   5 EXPRESSION_SYSTEM: ESCHERICHIA COLI;"});
    in.push_back({"SOURCE", "   6 EXPRESSION_SYSTEM_TAXID: 562"});
    Structure s; from_pdb_records(in, s);
    std::string a, b;
    for (const auto& r : in) a += join_line(r) + "\n";
    for (const auto& r : to_pdb_records(s)) b += join_line(r) + "\n";
    EXPECT_TRUE(pdb_logically_equal(a, b));
}

TEST(PdbEntity, TwoMoleculesAndWrappedValue) {
    const std::vector<PdbRecord> in = {
        {"COMPND", "    MOL_ID: 1;"},
        {"COMPND", "   2 MOLECULE: HEMOGLOBIN ALPHA CHAIN WITH A VERY LONG NAME THAT"},
        {"COMPND", "   3 WRAPS ONTO THE NEXT LINE;"},
        {"COMPND", "   4 CHAIN: A, C;"},
        {"COMPND", "   5 MOL_ID: 2;"},
        {"COMPND", "   6 MOLECULE: HEMOGLOBIN BETA CHAIN;"},
        {"COMPND", "   7 CHAIN: B, D"},
    };
    Structure s; from_pdb_records(in, s);
    ASSERT_EQ(s.entities.size(), 2u);
    EXPECT_EQ(s.entities[0].compnd[0].second,
              "HEMOGLOBIN ALPHA CHAIN WITH A VERY LONG NAME THAT WRAPS ONTO THE NEXT LINE");
    EXPECT_EQ(s.entities[0].strand_ids, (std::vector<std::string>{"A", "C"}));
}

}  // namespace
```

- [ ] **Step 2: Run; expected FAIL.**
- [ ] **Step 3: Implement.** Parse: join all COMPND text (col 11 onward on the first line, col 12 onward on continuations, single space between lines), split on `;` that ends a `TOKEN: value` pair (a `;` followed by optional space and `[A-Z_]+:`, or end of text), split each pair at the first `": "`. `MOL_ID` starts a new entity (create or reuse `Entity` with that id); `CHAIN` also fills `strand_ids` (split on `, `). Write: for each entity with tokens, emit `MOL_ID: <id>;` then each token `TOKEN: value;` (the last token of the last entity has no `;`), wrapping with `wrap_words(text, 70, 69)` and continuation numbers `%3d` in cols 8-10 for lines ≥ 2 (COMPND/SOURCE use 3-digit continuation: first line `"COMPND    "`, then `"COMPND  " + "%3d" + " "`). Each `MOL_ID` after the first starts on a new line.
- [ ] **Step 4: Run** `ctest --test-dir build-mmcif -R PdbEntity --output-on-failure`. Expected: PASS.
- [ ] **Step 5: Commit** (`feat: map COMPND and SOURCE`).

### Task 5: DBREF, DBREF1/2, SEQADV, SEQRES, MODRES

**Risk tier:** standard — sequence records seqresolver depends on.

**Depends on:** Task 4

**Files:**
- Modify: `src/structure/pdb_records_entity.cpp`, `src/structure/pdb_records.cpp`, `tests/cpp/structure/test_pdb_records_entity.cpp`

**Interfaces:**
- Produces: `write_seq`/`read_seq` (DBREF*, SEQADV, SEQRES, MODRES). SEQRES fills `Entity::sequence` and `Entity::strand_ids` by chain: chains with identical sequences share an entity (match the COMPND CHAIN list when present; otherwise create entities in chain order, ids continuing after existing ones).
- Writing SEQRES: one block per author chain in `strand_ids` order across entities, sorted by first appearance of the chain in `models[0]` when atoms exist, else entity order.

**Mirror:** Task 3's fixed-column code in `src/structure/pdb_records_crystal.cpp`.

- [ ] **Step 1: Add the failing tests** to `test_pdb_records_entity.cpp`:

```cpp
TEST(PdbSeq, FixedColumnRecordsByteExact) {
    const std::vector<PdbRecord> in = {
        {"DBREF ", " 3HTB A    1   164  UNP    P00720   LYS_BPT4         1    164"},
        {"SEQADV", " 3HTB ASP A   38  UNP  P00720    SER    38 ENGINEERED MUTATION"},
        {"SEQRES", "   1 A   14  MET ASN ILE PHE GLU MET LEU ARG ILE ASP GLU GLY LEU"},
        {"SEQRES", "   2 A   14  ARG"},
        {"MODRES", " 1ABC MSE A   12  MET  SELENOMETHIONINE"},
    };
    Structure s; from_pdb_records(in, s);
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbSeq, Dbref1Dbref2) {
    const std::vector<PdbRecord> in = {
        {"DBREF1", " 1ABC A    1   300  UNIPROT              A0A0B4J2F0_HUMAN"},
        {"DBREF2", " 1ABC A     A0A0B4J2F0                         10         309"},
    };
    Structure s; from_pdb_records(in, s);
    ASSERT_EQ(s.dbrefs.size(), 1u);
    EXPECT_TRUE(s.dbrefs[0].long_form);
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbSeq, SeqresBuildsSharedEntityForIdenticalChains) {
    const std::vector<PdbRecord> in = {
        {"SEQRES", "   1 A    2  ALA GLY"},
        {"SEQRES", "   1 B    2  ALA GLY"},
    };
    Structure s; from_pdb_records(in, s);
    ASSERT_EQ(s.entities.size(), 1u);
    EXPECT_EQ(s.entities[0].strand_ids, (std::vector<std::string>{"A", "B"}));
    EXPECT_EQ(to_pdb_records(s), in);
}
```

- [ ] **Step 2: Run; expected FAIL.**
- [ ] **Step 3: Implement** (formats are 1-based columns of the wwPDB guide v3.3):
  - DBREF: `"DBREF  %-4s %c %4d%c %4d%c %-6s %-8s %-12s %5ld%c %5ld%c"`.
  - DBREF1: `"DBREF1 %-4s %c %4d%c %4d%c %-6s               %-20s"`; DBREF2: `"DBREF2 %-4s %c     %-22s     %10ld  %10ld"`. A DBREF1 is followed by its DBREF2 (same chain); merge into one `DbRef` with `long_form = true`.
  - SEQADV: `"SEQADV %-4s %3s %c %4d%c %-4s %-9s %3s %5s %-21s"` where the db-seq column is blank when `db_seq` is unset.
  - SEQRES: `"SEQRES %3d %c %4d  "` then up to 13 names each `"%-3s "`; right-trim via `split_line`.
  - MODRES: `"MODRES %-4s %3s %c %4d%c %3s  %-41s"`.
- [ ] **Step 4: Run** `ctest --test-dir build-mmcif -R "PdbSeq|PdbEntity" --output-on-failure`. Expected: PASS.
- [ ] **Step 5: Commit** (`feat: map DBREF, SEQADV, SEQRES and MODRES`).

### Task 6: HET, HETNAM, HETSYN, FORMUL

**Risk tier:** standard — records derived partly from atoms.

**Depends on:** Task 5

**Files:**
- Create: `src/structure/pdb_records_het.cpp`, `tests/cpp/structure/test_pdb_records_het.cpp`
- Modify: `src/structure/pdb_records.cpp`, `CMakeLists.txt`, `tests/cpp/CMakeLists.txt`

**Interfaces:**
- Produces: `write_het`/`read_het`.
  - Reading HET stores only the free-text column (cols 31-70) in `Structure::het_text[het_key(res)]`; the atom count is derived from atoms when writing.
  - Reading HETNAM/HETSYN/FORMUL fills `Component::name`, `synonyms`, `formula`, `formul_number`, creating the component when absent.
  - Writing HET: one record per HETATM residue in `models[0]` (excluding water `HOH`/`DOD`), in atom order, with the residue's atom count over all alt locs. HETNAM/HETSYN/FORMUL: one group per component that has a HETATM residue (water included for FORMUL), ordered by `formul_number` then first appearance; FORMUL count = number of such residues; formula text = `count(formula)` when count > 1, else `formula`; water gets `*` in col 19 and the text `count(H2 O)`.

**Mirror:** Task 5's fixed-column code in `src/structure/pdb_records_entity.cpp`.

- [ ] **Step 1: Write the failing tests**, building a `Structure` with atoms in code (two PO4 residues with 5 atoms each, one HOH):

```cpp
#include <gtest/gtest.h>
#include "oeio/structure/pdb_records.h"

namespace {
using namespace oeio::structure;

Structure with_hets() {
    Structure s; Model m; Chain c; c.auth_id = "A";
    for (int seq : {165, 166}) {
        Residue r; r.name = "PO4"; r.seq_num = seq; r.het = true;
        for (const char* n : {"P", "O1", "O2", "O3", "O4"}) { Atom a; a.name = n; r.atoms.push_back(a); }
        c.residues.push_back(r);
    }
    Residue w; w.name = "HOH"; w.seq_num = 200; w.het = true; Atom o; o.name = "O"; w.atoms.push_back(o);
    c.residues.push_back(w); m.chains.push_back(c); s.models.push_back(m);
    return s;
}

TEST(PdbHet, HetRecordsFromAtomsAndText) {
    Structure s = with_hets();
    const std::vector<PdbRecord> in = {
        {"HET   ", "   PO4  A 165       5"},
        {"HET   ", "   PO4  A 166       5"},
        {"HETNAM", "     PO4 PHOSPHATE ION"},
        {"FORMUL", "   2  PO4    2(O4 P 3-)"},
        {"FORMUL", "   3  HOH   *1(H2 O)"},
    };
    from_pdb_records(in, s);
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbHet, HetsynContinuation) {
    Structure s = with_hets();
    const std::vector<PdbRecord> in = {
        {"HET   ", "   PO4  A 165       5"},
        {"HET   ", "   PO4  A 166       5"},
        {"HETNAM", "     PO4 PHOSPHATE ION"},
        {"HETSYN", "     PO4 ORTHOPHOSPHATE; PHOSPHATE TRIANION WITH A LONG SYNONYM LIST"},
        {"HETSYN", "   2 PO4  THAT CONTINUES"},
        {"FORMUL", "   2  PO4    2(O4 P 3-)"},
        {"FORMUL", "   3  HOH   *1(H2 O)"},
    };
    from_pdb_records(in, s);
    EXPECT_EQ(s.components.front().synonyms,
              "ORTHOPHOSPHATE; PHOSPHATE TRIANION WITH A LONG SYNONYM LIST THAT CONTINUES");
}

}  // namespace
```

- [ ] **Step 2: Run; expected FAIL.**
- [ ] **Step 3: Implement**: HET `"HET    %3s  %c%4d%c  %5d     %-40s"`; HETNAM/HETSYN first line `"HETNAM     %3s %s"`, continuation `"HETNAM  %2d %3s  %s"` (text wraps at 55 columns, continuation text starts col 17); FORMUL `"FORMUL  %2d  %3s %2s%c%s"` with continuation blank on the first line. A nonzero `formul_number` (read from FORMUL) is written unchanged. When it is 0, derive it: the integer id of the component's non-polymer entity when one exists, otherwise one more than the largest number used so far (polymer entity ids included).
- [ ] **Step 4: Run** `ctest --test-dir build-mmcif -R PdbHet --output-on-failure`. Expected: PASS.
- [ ] **Step 5: Commit** (`feat: map HET, HETNAM, HETSYN and FORMUL`).

### Task 7: HELIX, SHEET, SSBOND, LINK, CISPEP, SITE

**Risk tier:** standard — fixed-column annotation records.

**Depends on:** Task 6

**Files:**
- Create: `src/structure/pdb_records_annot.cpp`, `tests/cpp/structure/test_pdb_records_annot.cpp`
- Modify: `src/structure/pdb_records.cpp`, `CMakeLists.txt`, `tests/cpp/CMakeLists.txt`

**Interfaces:**
- Produces: `write_annotations`/`read_annotations`. SSBOND → `Connection{type="disulf", serial}`; LINK → `Connection{type="covale"}` unless either partner's `element` is a metal (then `"metalc"`); `Connection::p*.symmetry` holds the 6-character symmetry column trimmed (`"1555"`).

**Mirror:** `src/structure/pdb_records_entity.cpp` (Task 5).

- [ ] **Step 1: Write the failing tests** (byte-exact round trips):

```cpp
#include <gtest/gtest.h>
#include "oeio/structure/pdb_records.h"

namespace {
using namespace oeio::structure;

void expect_roundtrip(const std::vector<PdbRecord>& in) {
    Structure s; from_pdb_records(in, s);
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbAnnot, HelixSheet) {
    expect_roundtrip({
        {"HELIX ", "   1   1 ASN A    2  GLY A   12  1                                  11"},
        {"SHEET ", "   1   A 3 ARG A  14  LYS A  19  0"},
        {"SHEET ", "   2   A 3 TYR A  25  ILE A  29 -1  O  TYR A  25   N  ARG A  14"},
    });
}

TEST(PdbAnnot, SsbondLinkCispep) {
    expect_roundtrip({
        {"SSBOND", "   1 CYS A    3    CYS A   40                          1555   1555  2.00"},
        {"LINK  ", "        ZN    ZN A 201                 SG  CYS A  97     1555   1555  2.31"},
        {"CISPEP", "   1 LYS A  162    ASN A  163          0       -10.12"},
    });
}

TEST(PdbAnnot, SiteWithContinuation) {
    expect_roundtrip({
        {"SITE  ", "   1 AC1  5 ARG A  14  LYS A  19  ARG A 125  TRP A 126"},
        {"SITE  ", "   2 AC1  5 HOH A 213"},
    });
}

}  // namespace
```

- [ ] **Step 2: Run; expected FAIL.**
- [ ] **Step 3: Implement** with these layouts:
  - HELIX `"HELIX  %3d %3s %3s %c %4d%c %3s %c %4d%c%2d%-30s %5d"`.
  - SHEET `"SHEET  %3d %3s%2d %3s %c%4d%c %3s %c%4d%c%2d"`, then when registration exists `" %-4s%3s %c%4d%c %-4s%3s %c%4d%c"`.
  - SSBOND `"SSBOND %3d CYS %c %4d%c   CYS %c %4d%c                       %6s %6s %5.2f"` (distance blank when unset).
  - LINK `"LINK        %-4s%c%3s %c%4d%c               %-4s%c%3s %c%4d%c  %6s %6s %5.2f"`. Atom names are written in the PDB 4-column convention: names shorter than 4 characters with a 1-letter element start in column 2 (`" SG "`); 2-letter elements and 4-character names start in column 1 (`"ZN  "`). Put the helpers `std::string pdb_atom_name(const std::string& name, const std::string& element)` (4-character name → column 1; 2-letter element → column 1; else column 2) and `std::string element_from_pdb_field(const std::string& field4)` in `pdb_format.cpp`. Reading a LINK partner stores the trimmed name in `ConnPartner::atom` and `element_from_pdb_field(raw cols)` in `ConnPartner::element`: first character blank → the second character (`" SG "` → `S`); trimmed length 4 → the first character (`"HD11"` → `H`); otherwise the leading two letters (`"ZN  "` → `ZN`). These two rules invert each other for every field wwPDB writes, which the `SsbondLinkCispep` test checks. SSBOND partners are always `SG`/`S`.
  - CISPEP `"CISPEP %3d %3s %c %4d%c   %3s %c %4d%c       %3d       %6.2f"`.
  - SITE `"SITE   %3d %3s %2d"` then up to 4 × `" %3s %c%4d%c"`.
- [ ] **Step 4: Run** `ctest --test-dir build-mmcif -R PdbAnnot --output-on-failure`. Expected: PASS.
- [ ] **Step 5: Commit** (`feat: map HELIX, SHEET, SSBOND, LINK, CISPEP and SITE`).

### Task 8: REMARK 350, 465, 470

**Risk tier:** standard — templated remark text that must reproduce wwPDB wording.

**Depends on:** Task 7

**Files:**
- Create: `src/structure/pdb_records_remark.cpp`, `tests/cpp/structure/test_pdb_records_remark.cpp`
- Modify: `src/structure/pdb_records.cpp`, `CMakeLists.txt`, `tests/cpp/CMakeLists.txt`

**Interfaces:**
- Produces: `write_remarks`/`read_remarks` for 350 (assemblies + operators), 465, 470.

**Mirror:** `src/structure/pdb_records_annot.cpp` (Task 7).

- [ ] **Step 1: Write the failing tests** using the exact 3HTB/2BUK/1AHO text:

```cpp
#include <gtest/gtest.h>
#include "oeio/structure/pdb_records.h"

namespace {
using namespace oeio::structure;

std::vector<PdbRecord> R(const std::vector<std::string>& values) {
    std::vector<PdbRecord> out;
    for (const auto& v : values) out.push_back({"REMARK", v});
    return out;
}

TEST(PdbRemark, Remark350Monomer) {
    const auto in = R({
        " 350",
        " 350 COORDINATES FOR A COMPLETE MULTIMER REPRESENTING THE KNOWN",
        " 350 BIOLOGICALLY SIGNIFICANT OLIGOMERIZATION STATE OF THE",
        " 350 MOLECULE CAN BE GENERATED BY APPLYING BIOMT TRANSFORMATIONS",
        " 350 GIVEN BELOW.  BOTH NON-CRYSTALLOGRAPHIC AND",
        " 350 CRYSTALLOGRAPHIC OPERATIONS ARE GIVEN.",
        " 350",
        " 350 BIOMOLECULE: 1",
        " 350 AUTHOR DETERMINED BIOLOGICAL UNIT: MONOMERIC",
        " 350 SOFTWARE DETERMINED QUATERNARY STRUCTURE: MONOMERIC",
        " 350 SOFTWARE USED: PISA",
        " 350 APPLY THE FOLLOWING TO CHAINS: A",
        " 350   BIOMT1   1  1.000000  0.000000  0.000000        0.00000",
        " 350   BIOMT2   1  0.000000  1.000000  0.000000        0.00000",
        " 350   BIOMT3   1  0.000000  0.000000  1.000000        0.00000",
    });
    Structure s; from_pdb_records(in, s);
    ASSERT_EQ(s.assemblies.size(), 1u);
    EXPECT_EQ(s.assemblies[0].software, "PISA");
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbRemark, Remark465And470) {
    const auto in465 = R({
        " 465",
        " 465 MISSING RESIDUES",
        " 465 THE FOLLOWING RESIDUES WERE NOT LOCATED IN THE",
        " 465 EXPERIMENT. (M=MODEL NUMBER; RES=RESIDUE NAME; C=CHAIN",
        " 465 IDENTIFIER; SSSEQ=SEQUENCE NUMBER; I=INSERTION CODE.)",
        " 465",
        " 465   M RES C SSSEQI",
        " 465     MET A     0",
        " 465     ALA A     1",
    });
    Structure s; from_pdb_records(in465, s);
    ASSERT_EQ(s.missing_residues.size(), 2u);
    EXPECT_EQ(to_pdb_records(s), in465);

    const auto in470 = R({
        " 470",
        " 470 MISSING ATOM",
        " 470 THE FOLLOWING RESIDUES HAVE MISSING ATOMS (M=MODEL NUMBER;",
        " 470 RES=RESIDUE NAME; C=CHAIN IDENTIFIER; SSEQ=SEQUENCE NUMBER;",
        " 470 I=INSERTION CODE):",
        " 470   M RES CSSEQI  ATOMS",
        " 470     ASP A   9    OD2",
        " 470     LYS A  30    CD   CE   NZ",
    });
    Structure t; from_pdb_records(in470, t);
    ASSERT_EQ(t.missing_atoms.size(), 2u);
    EXPECT_EQ(t.missing_atoms[1].atoms, (std::vector<std::string>{"CD", "CE", "NZ"}));
    EXPECT_EQ(to_pdb_records(t), in470);
}

}  // namespace
```

- [ ] **Step 2: Run; expected FAIL.**
- [ ] **Step 3: Implement.**
  - REMARK 350: the fixed six-line preamble above (written once when any assembly exists); per assembly: blank `" 350"`, `"BIOMOLECULE: <id>"`, optional `AUTHOR DETERMINED BIOLOGICAL UNIT:`, `SOFTWARE DETERMINED QUATERNARY STRUCTURE:`, `SOFTWARE USED:`, then each property as `"TOTAL BURIED SURFACE AREA: %.0f ANGSTROM**2"`, `"SURFACE AREA OF THE COMPLEX: %.0f ANGSTROM**2"`, `"CHANGE IN SOLVENT FREE ENERGY: %.1f KCAL/MOL"` (property names `"ABSA (A^2)"`, `"SSA (A^2)"`, `"MORE"`), then per gen `"APPLY THE FOLLOWING TO CHAINS: A, B"` (continuation lines `"                   AND CHAINS: C"` when the list exceeds 80 columns) and per operator three `"  BIOMT%d %3d%10.6f%10.6f%10.6f     %10.5f"` lines. Parsing is line-driven on these prefixes; operator ids are the BIOMT serials, collected into `Structure::operators` (deduplicated by id).
  - REMARK 465: preamble as above; rows `"  %3s %3s %c %5d%c"` where the model column is blank when `model == 0` (multi-model files write the number).
  - REMARK 470: preamble as above; rows `"  %3s %3s %c%4d%c  "` followed by atom names each as `"%-4s "` (right-trimmed).
- [ ] **Step 4: Run** `ctest --test-dir build-mmcif -R PdbRemark --output-on-failure`. Expected: PASS.
- [ ] **Step 5: Commit** (`feat: map REMARK 350, 465 and 470`).

### Task 9: Stage 1 verification — fixtures and fixture codec round trip

**Risk tier:** standard — first end-to-end check of the codec against real wwPDB headers.

**Depends on:** Task 8

**Files:**
- Create: `tests/data/mmcif/` (12 wwPDB files, 2 synthetic files), `tests/cpp/structure/test_pdb_records_fixtures.cpp`
- Modify: `tests/cpp/CMakeLists.txt`

**Interfaces:**
- Produces: fixture files used by every later stage:
  - `tests/data/mmcif/{1crn,3htb,1l2y,1bna,1aho,2buk}.{pdb,cif}.gz`
  - `tests/data/mmcif/schrodinger_style.cif` (Step 2)
  - `tests/data/mmcif/interleaved_model1.pdb` (Step 3)

**Mirror:** `tests/cpp/test_fchk_handler.cpp:17-25` (data path helper).

- [ ] **Step 1: Copy the wwPDB fixtures** (already downloaded and gzipped):

```bash
mkdir -p tests/data/mmcif
cp /Users/johnss51/.cache/oeio-deps/fixtures/*.gz tests/data/mmcif/
ls tests/data/mmcif
```

Expected: 12 files.

- [ ] **Step 2: Write the synthetic Schrodinger-style fixture** `tests/data/mmcif/schrodinger_style.cif`. It must contain, in this order: the `#  Schrodinger Suite` comment header; `data_SCHRODINGER_STYLE`; `_entry.id "SYNTHETIC - 1"`; `_cell` and `_space_group` items (P 1, 50 Å cube); an `_entity` loop with entities 1 and 2 (polymer) and 3 (non-polymer `LIG`); `_struct_asym` A→1, B→2, C→3; `_chem_comp` and `_chem_comp_atom` and `_chem_comp_bond` loops (with `value_order` `sing`/`doub`) for `ALA1` (N-terminal Ala with H1/H2), `GLY`, `CYS`, `SER1` (C-terminal Ser with OXT) and `LIG` (acetate: C1, C2, O1, O2 with a C=O double bond and a charged O-, three H on C2); `_entity_poly_seq` for entity 1 (`ALA1 GLY CYS`) and entity 2 (`CYS GLY SER1`); `_struct_conn` with one `disulf` between `A CYS 3` and `B CYS 1`; and an `_atom_site` loop with exactly the 17 columns of the GRPR file (`id type_symbol label_atom_id label_alt_id label_comp_id label_asym_id label_entity_id label_seq_id pdbx_PDB_ins_code Cartn_x Cartn_y Cartn_z pdbx_formal_charge auth_atom_id auth_comp_id auth_seq_id auth_asym_id`), all atoms with `auth_asym_id` `R`, `auth_comp_id` the standard name (`ALA`, `GLY`, `CYS`, `SER`, `LIG`), auth numbering 45-47 for segment A and 60-62 for segment B, ligand `R 401`, explicit hydrogens on every residue, and `pdbx_formal_charge` +1 on the ALA N and −1 on the acetate O2. Build the coordinates with OEChem rather than by hand, using a throwaway script outside the repository:

```bash
/Users/johnss51/Applications/micromamba/envs/main/bin/python - <<'EOF'
from openeye import oechem
# Two peptides AGC and CGS plus acetate, placed apart; protonated N-term on the first.
for smi, name in [("[NH3+][C@@H](C)C(=O)NCC(=O)N[C@@H](CS)C(=O)O", "seg_a"),
                  ("N[C@@H](CS)C(=O)NCC(=O)N[C@@H](CO)C(=O)O", "seg_b"),
                  ("CC(=O)[O-]", "lig")]:
    m = oechem.OEMol(); oechem.OESmilesToMol(m, smi); oechem.OEAddExplicitHydrogens(m)
    from openeye import oeomega
    om = oeomega.OEOmega(); om.SetMaxConfs(1); om(m)
    for a in m.GetAtoms():
        x, y, z = m.GetCoords(a)
        print(name, a.GetIdx(), oechem.OEGetAtomicSymbol(a.GetAtomicNum()), f"{x:.3f} {y:.3f} {z:.3f}")
EOF
```

Then assign PDB atom names per residue by hand into the `_atom_site` loop (segment A shifted by +0 Å, segment B by +12 Å in x, ligand by +24 Å, so that the A CYS SG and B CYS SG are placed 2.05 Å apart by editing the B coordinates: translate segment B so its SG sits at A's SG + (2.05, 0, 0)). Check the file parses: `c++` is not needed; Task 10's tests read it. Keep the file under 200 lines.

- [ ] **Step 3: Write the synthetic PDB fixture** `tests/data/mmcif/interleaved_model1.pdb` with exactly this content (columns matter; the ATOM lines are wwPDB format):

```
HEADER    TEST STRUCTURE                          01-JAN-20   9ZZZ
TITLE     INTERLEAVED RECORD ORDER TEST
REMARK   1 REFERENCE NOTE
USER      NON-STANDARD RECORD BEFORE REMARK 2
REMARK   2
REMARK   2 RESOLUTION.    2.00 ANGSTROMS.
REMARK 999 FREE TEXT REMARK
CRYST1   10.000   10.000   10.000  90.00  90.00  90.00 P 1           1
MODEL        1
ATOM      1  N   GLY A   1       0.000   0.000   0.000  1.00 10.00           N
ATOM      2  CA  GLY A   1       1.458   0.000   0.000  1.00 10.00           C
ATOM      3  C   GLY A   1       2.009   1.420   0.000  1.00 10.00           C
ATOM      4  O   GLY A   1       1.251   2.390   0.000  1.00 10.00           O
TER       5      GLY A   1
ENDMDL
END
```

- [ ] **Step 4: Write the fixture codec test** `tests/cpp/structure/test_pdb_records_fixtures.cpp`: for each of the six wwPDB `.pdb.gz` fixtures, read it with OEChem (`oemolistream`, `OEGraphMol`), take `OEGetPDBDataPairs` into `std::vector<PdbRecord>`, run `from_pdb_records` then `to_pdb_records`, and assert `pdb_logically_equal` on the joined text **after removing HET, HETNAM, HETSYN and FORMUL records from both sides** (Task 6 writes them only for components with HETATM residues and derives counts from atoms, which Stage 1 does not populate; Task 11's fixture header tests and Task 16 cover them end to end). Name each test by fixture (`TEST(PdbRecordsFixtures, Crn)`, `Htb`, `L2y`, `Bna`, `Aho`, `Buk`), plus `TEST(PdbRecordsFixtures, InterleavedOrderCanonicalizes)`, which reads `interleaved_model1.pdb` the same way and checks that `to_pdb_records` puts `USER` last and that `pdb_logically_equal` holds.

```cpp
std::vector<PdbRecord> oechem_pairs(const std::string& path) {
    OEChem::oemolistream ifs(path);
    OEChem::OEGraphMol mol;
    EXPECT_TRUE(OEChem::OEReadMolecule(ifs, mol));
    std::vector<PdbRecord> out;
    for (OESystem::OEIter<OEChem::OEPDBDataPair> p = OEChem::OEGetPDBDataPairs(mol); p; ++p)
        out.push_back({p->GetTag(), p->GetValue()});
    return out;
}
```

- [ ] **Step 5: Run** `ctest --test-dir build-mmcif -R PdbRecordsFixtures --output-on-failure`. Expected: PASS. A failure here means a family's format is wrong; fix it in that family's file and keep its unit test passing.

- [ ] **Step 6: Run the whole suite** `ctest --test-dir build-mmcif --output-on-failure`. Expected: every test passes (existing tests unchanged).

- [ ] **Step 7: Commit** (`test: add mmCIF fixtures and codec fixture round trips`).

## Stage 2: mmCIF reader, block writer, and OEMol read bridge

### Task 10: gemmi dependency, document classification, atom reading

**Risk tier:** standard — new third-party dependency and the coordinate parser.

**Depends on:** Task 9

**Files:**
- Create: `include/oeio/structure/mmcif.h`, `src/structure/cif_table.h`, `src/structure/cif_table.cpp`, `src/structure/mmcif_read.cpp`, `tests/cpp/structure/test_mmcif_read.cpp`
- Modify: `CMakeLists.txt` (FetchContent gemmi, PRIVATE include, sources)

**Interfaces:**
- Produces (`mmcif.h`, no gemmi types):

```cpp
namespace oeio { namespace structure {

/// A data block that parsed but cannot be converted (missing coordinate
/// columns, a bad number, duplicate items).
class BlockError : public oeio::Error { public: using oeio::Error::Error; };

enum class DocumentKind { MMCIF, SMALL_MOLECULE };

/// Read a whole text file (gzip handled by OEPlatform::oeifstream).
/// \raises FileError when the file cannot be opened.
std::string read_text_file(const std::string& path);

/// A parsed CIF document. Construction parses with gemmi (check level 0).
class MmcifDocument {
public:
    /// \raises FormatError on a CIF syntax error, with gemmi's line number.
    MmcifDocument(std::string text, const std::string& source_name);
    ~MmcifDocument();
    MmcifDocument(MmcifDocument&&) noexcept;
    MmcifDocument& operator=(MmcifDocument&&) noexcept;

    DocumentKind kind() const;                  ///< MMCIF when any block has _atom_site.
    std::size_t num_blocks() const;             ///< coordinate-bearing blocks
    const std::vector<std::string>& skipped_blocks() const;  ///< names of blocks without _atom_site.
    std::string block_name(std::size_t i) const;
    /// Convert coordinate block i. \raises BlockError.
    Structure read_block(std::size_t i) const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

}}  // namespace oeio::structure
```

- Internal `cif_table.h`: `struct Table` wrapping a gemmi category (`gemmi::cif::Table`) with `bool has(const std::string& item) const`, `std::size_t rows() const`, `std::optional<std::string> raw(std::size_t row, const std::string& item) const` (unquoted value; `std::nullopt` for a missing column), `bool is_null(const std::string& raw)` (true for `?` and `.`), `std::string str(row, item, default)` (null → default), `std::optional<double> num(row, item)` (null → nullopt; unparseable → `BlockError("<category>.<item> row <n>: not a number: <value>")`), `std::optional<int> integer(row, item)`. `Table find_table(const gemmi::cif::Block&, const std::string& category)`.

**Mirror:** `src/fchk_reader.cpp:1-60` (internal helpers, error messages naming the field).

- [ ] **Step 1: Add gemmi to CMake** in `CMakeLists.txt` after `FetchContent_MakeAvailable(cmake_openeye)`:

```cmake
# gemmi supplies the CIF tokenizer only (gemmi/cif.hpp + bundled PEGTL), which
# is header-only; its compiled library is never built. Populate without
# add_subdirectory so gemmi's own targets and options stay out of the build.
FetchContent_Declare(
    gemmi
    GIT_REPOSITORY https://github.com/project-gemmi/gemmi.git
    GIT_TAG v0.7.5
    GIT_SHALLOW TRUE
)
FetchContent_GetProperties(gemmi)
if(NOT gemmi_POPULATED)
    FetchContent_Populate(gemmi)
endif()
```

and after `add_library(oeio ...)`:

```cmake
target_include_directories(oeio PRIVATE ${gemmi_SOURCE_DIR}/include)
```

Add `src/structure/cif_table.cpp` and `src/structure/mmcif_read.cpp` to `OEIO_SOURCES`. If CMake ≥ 3.30 warns that `FetchContent_Populate` is deprecated, set `cmake_policy(SET CMP0169 OLD)` guarded by `if(POLICY CMP0169)` next to the existing `CMP0144` block.

- [ ] **Step 2: Write the failing tests** `tests/cpp/structure/test_mmcif_read.cpp` (CIF text inline):

```cpp
#include <gtest/gtest.h>
#include "oeio/exceptions.h"
#include "oeio/structure/mmcif.h"
#include "../support/fixtures.h"

namespace {
using namespace oeio::structure;

const char* MINIMAL = R"(data_min
loop_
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
ATOM   1 N N  . GLY A 1 1 ? 0.000 0.000 0.000 1.00 10.00 ? 5 GLY A N  1
ATOM   2 C CA . GLY A 1 1 ? 1.458 0.000 0.000 1.00 10.00 ? 5 GLY A CA 1
HETATM 3 O O  . HOH B 2 . ? 5.000 0.000 0.000 0.50 20.00 ? 101 HOH A O 1
)";

TEST(MmcifRead, MinimalBlock) {
    MmcifDocument doc(MINIMAL, "mem");
    ASSERT_EQ(doc.kind(), DocumentKind::MMCIF);
    ASSERT_EQ(doc.num_blocks(), 1u);
    Structure s = doc.read_block(0);
    ASSERT_EQ(s.models.size(), 1u);
    ASSERT_EQ(s.models[0].chains.size(), 1u);
    const auto& res = s.models[0].chains[0].residues;
    ASSERT_EQ(res.size(), 2u);
    EXPECT_EQ(res[0].name, "GLY");
    EXPECT_EQ(res[0].seq_num, 5);
    EXPECT_EQ(res[0].label_seq_id, 1);
    EXPECT_FALSE(res[0].het);
    EXPECT_TRUE(res[1].het);
    EXPECT_DOUBLE_EQ(res[1].atoms[0].occupancy, 0.5);
    EXPECT_FALSE(res[0].atoms[0].charge.has_value());
    EXPECT_EQ(res[0].segment, 1);
    EXPECT_EQ(res[1].segment, 2);  // after the last atom of polymer subchain A
}

TEST(MmcifRead, SchrodingerStyleDefaultsAndAuthNames) {
    MmcifDocument doc(read_text_file(oeio::test::fixture_path("schrodinger_style.cif")), "s");
    Structure s = doc.read_block(0);
    ASSERT_EQ(s.models.size(), 1u);
    EXPECT_EQ(s.models[0].number, 1);
    ASSERT_EQ(s.models[0].chains.size(), 1u);
    const auto& chain = s.models[0].chains[0];
    EXPECT_EQ(chain.auth_id, "R");
    ASSERT_EQ(chain.residues.size(), 7u);
    EXPECT_EQ(chain.residues[0].name, "ALA");
    EXPECT_EQ(chain.residues[0].label_comp_id, "ALA1");
    EXPECT_DOUBLE_EQ(chain.residues[0].atoms[0].occupancy, 1.0);
    EXPECT_DOUBLE_EQ(chain.residues[0].atoms[0].b_iso, 0.0);
    EXPECT_FALSE(chain.residues[0].het);
    EXPECT_TRUE(chain.residues[6].het);
    EXPECT_EQ(chain.residues[2].segment, 1);
    EXPECT_EQ(chain.residues[3].segment, 2);
    EXPECT_EQ(chain.residues[6].segment, 3);
}

TEST(MmcifRead, SyntaxErrorIsFormatErrorWithLine) {
    try {
        MmcifDocument doc("data_x\nloop_\n_a.b\n_a.c\n1\n", "bad.cif");
        FAIL() << "expected FormatError";
    } catch (const oeio::FormatError& e) {
        EXPECT_NE(std::string(e.what()).find("bad.cif"), std::string::npos) << e.what();
    }
}

TEST(MmcifRead, MissingCoordinatesIsBlockError) {
    MmcifDocument doc("data_x\nloop_\n_atom_site.id\n_atom_site.label_atom_id\n1 N\n", "m");
    EXPECT_THROW(doc.read_block(0), BlockError);
}

TEST(MmcifRead, DuplicateItemIsBlockError) {
    std::string text = std::string(MINIMAL) + "_cell.length_a 10\n_cell.length_a 11\n";
    MmcifDocument doc(text, "dup");
    EXPECT_THROW(doc.read_block(0), BlockError);
}

TEST(MmcifRead, BadNumberIsBlockError) {
    std::string text(MINIMAL);
    text.replace(text.find("1.458"), 5, "1.4x8");
    MmcifDocument doc(text, "num");
    EXPECT_THROW(doc.read_block(0), BlockError);
}

TEST(MmcifRead, MetadataOnlyFirstBlockIsSkipped) {
    std::string text = "data_meta\n_entry.id META\n" + std::string(MINIMAL);
    MmcifDocument doc(text, "multi");
    EXPECT_EQ(doc.kind(), DocumentKind::MMCIF);
    EXPECT_EQ(doc.num_blocks(), 1u);
    EXPECT_EQ(doc.skipped_blocks(), (std::vector<std::string>{"meta"}));
    EXPECT_EQ(doc.block_name(0), "min");
}

TEST(MmcifRead, SmallMoleculeCifClassified) {
    MmcifDocument doc("data_nacl\n_cell_length_a 5.64\nloop_\n_atom_site_label\n_atom_site_fract_x\nNa1 0.0\n", "sm");
    EXPECT_EQ(doc.kind(), DocumentKind::SMALL_MOLECULE);
    EXPECT_EQ(doc.num_blocks(), 0u);
}

TEST(MmcifRead, MultiModelFixture) {
    MmcifDocument doc(read_text_file(oeio::test::fixture_path("1l2y.cif.gz")), "1l2y");
    Structure s = doc.read_block(0);
    EXPECT_EQ(s.models.size(), 38u);
    EXPECT_EQ(s.models[37].number, 38);
}

}  // namespace
```

- [ ] **Step 3: Build; expected compile errors** (missing header/implementation).

- [ ] **Step 4: Implement `read_text_file`, `MmcifDocument`, `cif_table`.**
  - `read_text_file`: `OEPlatform::oeifstream ifs; if (!ifs.open(path)) throw FileError(...)`; read in 64 KiB chunks.
  - Constructor: `gemmi::cif::read_memory(text.data(), text.size(), source_name.c_str(), 0)` inside `try`; catch `std::exception` (covers `tao::pegtl::parse_error`) and rethrow `oeio::FormatError(std::string("oeio: mmCIF syntax error: ") + e.what())`. Keep `text` alive in `Impl` (gemmi stores copies, but keep it simple and safe). Classify: a block is coordinate-bearing when any item or loop tag starts with `_atom_site.`; `kind()` is MMCIF if any block is.
  - `read_block`: first validate (spec 5.2): duplicate item names in the block (walk `block.items`, collecting pair tags and loop tags into a set; a repeat → `BlockError("duplicate item <tag> in block <name>")`); `_atom_site` must have `Cartn_x`, `Cartn_y`, `Cartn_z`, and `auth_atom_id` or `label_atom_id`.
  - Atom conversion rules (spec 5.3), per `_atom_site` row in file order:
    - model = `pdbx_PDB_model_num` or 1; start a new `Model` when the number changes.
    - chain = `auth_asym_id` else `label_asym_id`; start a new `Chain` when it changes within a model.
    - residue key = (chain, `auth_seq_id` else `label_seq_id`, ins code, `auth_comp_id` else `label_comp_id`, `label_asym_id`); a new `Residue` when the key changes. `label_seq_id` `.` → unset. Ins code `?`/`.` → `' '`.
    - atom name = `auth_atom_id` else `label_atom_id`; element = upper-cased `type_symbol`, else the leading letters of the atom name (first letter only unless the name is a known two-letter element and the residue is HETATM); alt loc `.`/`?` → `' '`; occupancy default 1.0; B default 0.0; charge `?`/`.`/missing → unset; serial = `id` as integer when it parses, else the 1-based row number.
    - HETATM: `group_PDB == "HETATM"` when the column exists; otherwise HETATM when the residue's entity type (from `_entity.type` via `label_entity_id`) is `non-polymer` or `water`, or when `_chem_comp.type` for `label_comp_id` exists and does not contain `peptide`, `DNA` or `RNA` (case-insensitive), or when neither table is present and the residue name is `HOH`/`WAT`/`DOD`.
    - segment: walk all residues of a model in order; `segment` starts at 1; when the current residue belongs to a polymer subchain (entity type `polymer`, or not HETATM when `_entity` is absent) and the next residue has a different `label_asym_id`, the next residue starts a new segment.

- [ ] **Step 5: Run** `ctest --test-dir build-mmcif -R MmcifRead --output-on-failure`. Expected: PASS.

- [ ] **Step 6: Commit** (`feat: read mmCIF coordinates into Structure via gemmi`).

### Task 11: mmCIF metadata carriers (read side)

**Risk tier:** standard — the section 6.1 mapping, which the writer mirrors.

**Depends on:** Task 10

**Files:**
- Create: `src/structure/mmcif_read_meta.cpp`, `src/structure/mmcif_carriers.h`, `tests/cpp/structure/test_mmcif_read_meta.cpp`
- Modify: `src/structure/mmcif_read.cpp` (call the metadata reader), `CMakeLists.txt`, `tests/cpp/CMakeLists.txt`

**Interfaces:**
- Produces:
  - `src/structure/mmcif_carriers.h` (shared with the writer, Task 12): `struct CarrierSpec { const char* category; std::vector<const char*> key_items; std::vector<const char*> modelled_items; bool patched; };` and `const std::vector<CarrierSpec>& carrier_specs();` listing every row of spec section 6.1 (`_entity_poly` and `_pdbx_poly_seq_scheme` are owned, as the table says) plus the regenerated categories of spec 6.1's rules, exactly `_atom_site`, `_atom_type`, `_chem_comp_atom`, `_chem_comp_bond`, `_struct_asym`, `_pdbx_nonpoly_scheme`. Owned modelled items for the two poly categories: `_entity_poly` key `entity_id`, modelled `entity_id type pdbx_strand_id` (from `Entity::polymer_type`, `Entity::strand_ids`); `_pdbx_poly_seq_scheme` key `asym_id|seq_id|mon_id`, modelled `asym_id entity_id seq_id mon_id ndb_seq_num pdb_seq_num auth_seq_num pdb_mon_id auth_mon_id pdb_strand_id pdb_ins_code hetero`, written as one row per (subchain in `Entity::subchains`, position in `Entity::sequence`) with author fields from the matching residue in `models[0]` (`?` when unobserved); every other item of both survives in `extra_items`; `bool is_owned_category(const std::string&)`, `bool is_patched_category(const std::string&)`, `bool is_regenerated_category(const std::string&)`.
  - COMPND token table (token → `_entity`/`_entity_name_com`/`_entity_poly` item): `MOLECULE` → `_entity.pdbx_description`; `CHAIN` → `_entity_poly.pdbx_strand_id`; `FRAGMENT` → `_entity.pdbx_fragment`; `SYNONYM` → `_entity_name_com.name`; `EC` → `_entity.pdbx_ec`; `ENGINEERED` → `YES` when `_entity.src_method` is `man`; `MUTATION` → `_entity.pdbx_mutation` (non-empty → `YES`); `OTHER_DETAILS` → `_entity.details`. Regeneration order is exactly this list.
  - SOURCE token table (token → `_entity_src_gen` item; `_entity_src_nat` uses the `pdbx_organism_scientific`/`common_name`/`pdbx_ncbi_taxonomy_id`/`strain`/`organ`/`tissue`/`cellular_location` subset; `_pdbx_entity_src_syn` uses `organism_scientific`/`organism_common_name`/`ncbi_taxonomy_id` and adds `SYNTHETIC: YES` first): `FRAGMENT` → `pdbx_gene_src_fragment`; `ORGANISM_SCIENTIFIC` → `pdbx_gene_src_scientific_name`; `ORGANISM_COMMON` → `gene_src_common_name`; `ORGANISM_TAXID` → `pdbx_gene_src_ncbi_taxonomy_id`; `STRAIN` → `gene_src_strain`; `VARIANT` → `pdbx_gene_src_variant`; `CELL_LINE` → `pdbx_gene_src_cell_line`; `ATCC` → `pdbx_gene_src_atcc`; `ORGAN` → `pdbx_gene_src_organ`; `TISSUE` → `gene_src_tissue`; `CELL` → `pdbx_gene_src_cell`; `ORGANELLE` → `pdbx_gene_src_organelle`; `CELLULAR_LOCATION` → `pdbx_gene_src_cellular_location`; `GENE` → `pdbx_gene_src_gene`; `EXPRESSION_SYSTEM` → `pdbx_host_org_scientific_name`; `EXPRESSION_SYSTEM_COMMON` → `pdbx_host_org_common_name`; `EXPRESSION_SYSTEM_TAXID` → `pdbx_host_org_ncbi_taxonomy_id`; `EXPRESSION_SYSTEM_STRAIN` → `pdbx_host_org_strain`; `EXPRESSION_SYSTEM_VARIANT` → `pdbx_host_org_variant`; `EXPRESSION_SYSTEM_CELL_LINE` → `pdbx_host_org_cell_line`; `EXPRESSION_SYSTEM_ATCC_NUMBER` → `pdbx_host_org_atcc`; `EXPRESSION_SYSTEM_ORGAN` → `pdbx_host_org_organ`; `EXPRESSION_SYSTEM_TISSUE` → `pdbx_host_org_tissue`; `EXPRESSION_SYSTEM_CELL` → `pdbx_host_org_cell`; `EXPRESSION_SYSTEM_ORGANELLE` → `pdbx_host_org_organelle`; `EXPRESSION_SYSTEM_CELLULAR_LOCATION` → `pdbx_host_org_cellular_location`; `EXPRESSION_SYSTEM_VECTOR_TYPE` → `pdbx_host_org_vector_type`; `EXPRESSION_SYSTEM_VECTOR` → `pdbx_host_org_vector`; `EXPRESSION_SYSTEM_PLASMID` → `plasmid_name`; `EXPRESSION_SYSTEM_GENE` → `pdbx_host_org_gene`; `OTHER_DETAILS` → `pdbx_description`. Values are upper-cased when producing PDB tokens (wwPDB convention); a token without a carrier is dropped with one `OEThrow.Warning` naming it.
  - `void read_metadata(const gemmi::cif::Block&, Structure&)` (internal, called by `read_block`).

**Mirror:** `src/structure/mmcif_read.cpp` (Task 10) for table access.

- [ ] **Step 1: Write the failing tests.** For each carrier, a small CIF block → `read_block` → assert the modelled field and, for owned categories, one extra item in `extra_items`. Then one test per real fixture: `read_block` on `<id>.cif.gz` then `to_pdb_records`, compared against OEChem's pairs from `<id>.pdb.gz` with `pdb_logically_equal`, including HET and FORMUL (the Structure has atoms here, so their counts are derivable). Core examples:

```cpp
TEST(MmcifMeta, HeaderCarriers) {
    const char* cif = R"(data_1ABC
_entry.id 1ABC
_struct_keywords.entry_id 1ABC
_struct_keywords.pdbx_keywords 'PLANT PROTEIN'
_struct_keywords.text 'PLANT SEED PROTEIN, PLANT PROTEIN'
_pdbx_database_status.entry_id 1ABC
_pdbx_database_status.recvd_initial_deposition_date 1981-04-30
_pdbx_database_status.status_code REL
_struct.entry_id 1ABC
_struct.title 'WATER STRUCTURE OF A HYDROPHOBIC PROTEIN'
_struct.pdbx_descriptor CRAMBIN
loop_
_audit_author.name
_audit_author.pdbx_ordinal
'Hendrickson, W.A.' 1
'Teeter, M.M.' 2
)" /* plus the MINIMAL atom_site loop from test_mmcif_read.cpp */;
    Structure s = MmcifDocument(std::string(cif) + MINIMAL_ATOMS, "h").read_block(0);
    EXPECT_EQ(s.meta.id_code, "1ABC");
    EXPECT_EQ(s.meta.deposition_date, "1981-04-30");
    EXPECT_EQ(s.meta.classification, "PLANT PROTEIN");
    EXPECT_EQ(s.meta.authors.size(), 2u);
    // patched category stays passthrough, with its other items intact
    ASSERT_EQ(s.extra_categories.size(), 1u);
    EXPECT_EQ(s.extra_categories[0].name, "_pdbx_database_status");
    // owned category's unmodelled item survives in extra_items
    EXPECT_EQ(s.extra_items.at("_struct").at("1ABC").at(0),
              (std::pair<std::string, std::string>{"pdbx_descriptor", "CRAMBIN"}));
}

TEST(MmcifMeta, EntryIdLongerThanFourIsNotIdCode) {
    Structure s = MmcifDocument(read_text_file(oeio::test::fixture_path("schrodinger_style.cif")), "s").read_block(0);
    EXPECT_EQ(s.meta.id_code, "");
    EXPECT_EQ(s.meta.entry_id, "SYNTHETIC - 1");
}

TEST(MmcifMeta, OeioPrivateCategories) {
    std::string cif = std::string("data_p\n_oeio_structure.model_numbers_explicit yes\n"
        "loop_\n_oeio_pdb_record.ordinal\n_oeio_pdb_record.tag\n_oeio_pdb_record.value\n"
        "1 REVDAT '   1   16-JUL-81 1CRN    0'\n2 HEADER 'IGNORED BECAUSE MAPPED'\n") + MINIMAL_ATOMS;
    Structure s = MmcifDocument(cif, "p").read_block(0);
    EXPECT_TRUE(s.meta.model_numbers_explicit);
    ASSERT_EQ(s.extra_pdb_records.size(), 1u);
    EXPECT_EQ(s.extra_pdb_records[0].first, "REVDAT");
}

TEST(MmcifMeta, SeqresJoinsSegmentsSharingAuthorChain) {
    Structure s = MmcifDocument(read_text_file(oeio::test::fixture_path("schrodinger_style.cif")), "s").read_block(0);
    std::vector<std::string> seqres;
    for (const auto& r : to_pdb_records(s)) if (r.first == "SEQRES") seqres.push_back(r.second);
    ASSERT_EQ(seqres.size(), 1u);
    EXPECT_EQ(seqres[0], "   1 R    6  ALA GLY CYS CYS GLY SER");
}

TEST(MmcifMeta, FixtureHeadersMatchOEChemPdb) {
    for (const char* id : {"1crn", "3htb", "1bna", "1aho", "2buk", "1l2y"}) {
        // compare to_pdb_records(read_block(0)) with OEGetPDBDataPairs of the .pdb.gz
        SCOPED_TRACE(id);
        EXPECT_TRUE(header_matches(id));  // helper defined in this file
    }
}
```

(`MINIMAL_ATOMS` is the `loop_ _atom_site...` part of Task 10's `MINIMAL` string, moved into `tests/cpp/support/fixtures.h` as `extern const char* const MINIMAL_ATOMS;` so both test files share it. `header_matches` reads the `.cif.gz`, the `.pdb.gz` pairs as in Task 9, joins both with `join_line`, and returns `pdb_logically_equal`.) The SEQRES test above writes the sequence as the six author-visible names because SEQRES lists auth names; mapping label variants (`ALA1`, `SER1`) to auth names uses the residues' `auth_comp_id` where `label_comp_id` matches, else the label name.

- [ ] **Step 2: Run; expected FAIL.**
- [ ] **Step 3: Implement `mmcif_read_meta.cpp`** carrier by carrier, using `cif_table.h`:
  - Owned categories: for each row, copy modelled items into the `Structure`, and every other item (non-null or not) into `extra_items[category][row key][]` in item order, where the row key is the key items' values joined with `"|"`.
  - Patched categories (`_pdbx_database_status`, `_refine`, `_reflns`, `_em_3d_reconstruction`): read the mapped item; keep the whole category in `extra_categories`.
  - Unconsumed categories (not owned, not regenerated, not `_atom_site`, not `_oeio_*`): copy into `extra_categories` in file order (pair categories become one-row tables).
  - REMARK 2 precedence: `_refine.ls_d_res_high` (first row) → `_reflns.d_resolution_high` → `_em_3d_reconstruction.resolution`; when `_exptl.method` contains no `DIFFRACTION`/`MICROSCOPY` and no resolution exists, set `resolution_not_applicable = true`.
  - SEQRES: `_entity_poly_seq` gives each entity's sequence (first `mon_id` for each `num`; heterogeneity alternatives are kept as later entries only when `Structure` needs them — keep the first); `_entity_poly.pdbx_strand_id` gives the author chains; when absent (Schrodinger), derive author chains from the residues' `entity_id` → chain mapping. When one author chain carries several entities (Schrodinger segments), the chain's SEQRES is the concatenation in order of first appearance; store it by creating a synthetic entity for the joined chain only in the PDB view: implement this inside `write_seq` (Task 5 file) by grouping `Entity::strand_ids` across entities — adjust Task 5's writer accordingly and keep its tests green.
  - Dates and authors are stored in mmCIF form; the codec converts.
  - `_struct_conn` partners: `ConnPartner::element` is the `type_symbol` of the matching atom in `models[0]` (matched by chain, sequence number, insertion code, residue name and atom name through a map built once per block), else `element_from_pdb_field` applied to the atom name left-padded to the PDB convention (a name of 4 characters as-is, else `" " + name`).
- [ ] **Step 4: Run** `ctest --test-dir build-mmcif -R "MmcifMeta|MmcifRead|PdbSeq" --output-on-failure`. Expected: PASS.
- [ ] **Step 5: Commit** (`feat: read mmCIF metadata carriers into Structure`).

### Task 12: `mmcif_write`

**Risk tier:** high — the durable mmCIF file writer (rubric: durable-record writers); CIF syntax correctness and the section 6.1 writer side.

**Depends on:** Task 11

**Files:**
- Create: `include/oeio/structure/mmcif_write.h`, `src/structure/mmcif_write.cpp`, `tests/cpp/structure/test_mmcif_write.cpp`
- Modify: `CMakeLists.txt`, `tests/cpp/CMakeLists.txt`

**Interfaces:**
- Produces (`mmcif_write.h`):

```cpp
namespace oeio { namespace structure {
/// Quote one value per CIF 1.1. \raises FormatError naming `item` when the
/// value cannot be represented (a line after the first starts with ';').
std::string cif_quote(const std::string& value, const std::string& item);
/// Write one data block. The block is built in memory and copied to `out`
/// only when complete, so a FormatError leaves `out` untouched.
/// include_atoms=false omits the coordinate categories _atom_site and
/// _atom_type; used for the OEChem MMCIF block (spec 5.5: every
/// non-coordinate category).
void write_mmcif_block(const Structure& s, std::ostream& out, bool include_atoms = true);
/// CIF-safe, unique block name from a title: characters outside [A-Za-z0-9_-]
/// become '_', empty becomes "molecule", repeats get "_2", "_3", ...
std::string make_block_name(const std::string& title, std::set<std::string>& used);
}}
```

**Mirror:** `src/cube_writer.cpp` (text writer structure and number formatting).

- [ ] **Step 1: Write the failing tests**:

```cpp
TEST(CifQuote, Table) {
    EXPECT_EQ(cif_quote("ABC", "x"), "ABC");
    EXPECT_EQ(cif_quote("", "x"), "''");
    EXPECT_EQ(cif_quote("two words", "x"), "'two words'");
    EXPECT_EQ(cif_quote("_lead", "x"), "'_lead'");
    EXPECT_EQ(cif_quote("data_x", "x"), "'data_x'");
    EXPECT_EQ(cif_quote("loop_", "x"), "'loop_'");
    EXPECT_EQ(cif_quote("?", "x"), "'?'");
    EXPECT_EQ(cif_quote("it's here", "x"), "\"it's here\"");
    EXPECT_EQ(cif_quote("a\nb", "x"), "\n;a\nb\n;");
    EXPECT_EQ(cif_quote(";first\nsecond", "x"), "\n;;first\nsecond\n;");
    EXPECT_THROW(cif_quote("first\n;second", "_refine.details"), oeio::FormatError);
}

TEST(CifQuote, EveryCaseReparsesToSameValue) {
    for (const std::string v : {"ABC", "", "two words", "_lead", "data_x", "it's here",
                                "a\nb", ";first\nsecond", "both ' and \""}) {
        std::string text = "data_t\n_t.v " + cif_quote(v, "_t.v") + "\n" + std::string(MINIMAL_ATOMS);
        Structure s = MmcifDocument(text, "q").read_block(0);
        ASSERT_EQ(s.extra_categories.size(), 1u) << v;
        EXPECT_EQ(s.extra_categories[0].rows[0][0], v);
    }
}

TEST(MmcifWrite, StructureRoundTripsThroughText) {
    for (const char* id : {"1crn", "3htb", "1aho", "2buk", "1bna"}) {
        Structure a = MmcifDocument(read_text_file(oeio::test::fixture_path(std::string(id) + ".cif.gz")), id).read_block(0);
        std::ostringstream out; write_mmcif_block(a, out);
        Structure b = MmcifDocument(out.str(), "w").read_block(0);
        std::string why;
        EXPECT_TRUE(structures_equal(a, b, &why)) << id << ": " << why;
    }
}

TEST(MmcifWrite, PatchedCategoriesCreatedPatchedAndCleared) {
    Structure s;
    { Model m; Chain c; c.auth_id = "A"; Residue r; r.name = "GLY"; r.seq_num = 1;
      Atom a; a.name = "CA"; a.element = "C"; r.atoms.push_back(a); c.residues.push_back(r);
      m.chains.push_back(c); s.models.push_back(m); }
    s.meta.entry_id = "1ABC"; s.meta.deposition_date = "1981-04-30"; s.meta.resolution = 1.5;
    std::ostringstream out; write_mmcif_block(s, out);
    EXPECT_NE(out.str().find("_pdbx_database_status.recvd_initial_deposition_date"), std::string::npos);
    EXPECT_NE(out.str().find("_refine.ls_d_res_high"), std::string::npos);
    // now with existing _refine/_reflns/_em_3d_reconstruction and no model values -> '?'
    s.meta.resolution.reset(); s.meta.deposition_date.clear();
    s.extra_categories = {{"_refine", {"pdbx_refine_id", "ls_d_res_high", "ls_R_factor_obs"}, {{"X-RAY DIFFRACTION", "1.50", "0.19"}}},
                          {"_reflns", {"entry_id", "d_resolution_high"}, {{"1ABC", "1.40"}}},
                          {"_em_3d_reconstruction", {"id", "resolution"}, {{"1", "3.1"}}},
                          {"_pdbx_database_status", {"entry_id", "recvd_initial_deposition_date"}, {{"1ABC", "1981-04-30"}}}};
    std::ostringstream out2; write_mmcif_block(s, out2);
    Structure back = MmcifDocument(out2.str() + "", "w").read_block(0);
    EXPECT_FALSE(back.meta.resolution.has_value());
    EXPECT_TRUE(back.meta.deposition_date.empty());
    EXPECT_NE(out2.str().find("0.19"), std::string::npos);  // other items kept
}

TEST(MmcifWrite, UnrepresentableValueLeavesStreamUntouched) {
    Structure s;
    s.extra_categories = {{"_refine", {"details"}, {{"first\n;second"}}}};
    std::ostringstream out;
    EXPECT_THROW(write_mmcif_block(s, out), oeio::FormatError);
    EXPECT_TRUE(out.str().empty());
}

TEST(MmcifWrite, MetadataBlockOmitsCoordinatesKeepsOwnedCategories) {
    Structure s = MmcifDocument(read_text_file(oeio::test::fixture_path("3htb.cif.gz")), "h").read_block(0);
    std::ostringstream out; write_mmcif_block(s, out, /*include_atoms=*/false);
    EXPECT_EQ(out.str().find("_atom_site."), std::string::npos);
    EXPECT_NE(out.str().find("_entity_poly_seq."), std::string::npos);
    EXPECT_NE(out.str().find("_entity.formula_weight"), std::string::npos);  // extra_items survive
}

TEST(MmcifWrite, BlockNames) {
    std::set<std::string> used;
    EXPECT_EQ(make_block_name("", used), "molecule");
    EXPECT_EQ(make_block_name("my mol!", used), "my_mol_");
    EXPECT_EQ(make_block_name("my mol!", used), "my_mol__2");
}
```


- [ ] **Step 2: Run; expected FAIL.**
- [ ] **Step 3: Implement `cif_quote`** per spec 7.2: check unrepresentable first; then text field (`"\n;" + value + "\n;"`) for newline or both quote kinds; bare when safe; `'...'` unless the value contains `'` followed by whitespace, then `"..."`; if both quote forms are impossible for a single-line value, use a text field.
- [ ] **Step 4: Implement `make_block_name`**: map each character outside `[A-Za-z0-9_-]` to `_`; empty → `molecule`; if the result is in `used`, append `_2`, `_3`, ... until it is not; insert the result into `used` and return it.
- [ ] **Step 5: Implement `write_mmcif_block`.**
  - Build into a local `std::ostringstream` and copy it to `out` as the last statement.
  - `data_<name>` where `name = s.block_name.empty() ? "molecule" : s.block_name`.
  - Owned categories in `carrier_specs()` order, each written as key/value pairs when one row, else as a loop; each row emits modelled items from the `Structure` then that row's `extra_items` (in stored order); rows whose key has no `extra_items` emit only modelled items.
  - Regenerated categories beside their related owned ones (spec 7.2): `_struct_asym` after `_entity_poly`, `_chem_comp_atom` / `_chem_comp_bond` after `_chem_comp` (templates for components with `has_template`), `_pdbx_nonpoly_scheme` after `_pdbx_poly_seq_scheme`.
  - With `include_atoms` only: `_atom_type`, then `_atom_site` with the 21 columns of spec 7.2, `%.3f`/`%.2f`, `group_PDB` from `het`, `pdbx_formal_charge` as the integer or `?`, model number `max(model.number, 1)`.
  - `extra_categories` in order; patched categories get their mapped item set (or `?` when the model has no value) in the first row; create `_pdbx_database_status` / `_refine` (`entry_id`, `pdbx_refine_id`, `ls_d_res_high`) only when the model has a value and no carrier exists.
  - `_oeio_structure.model_numbers_explicit yes` when set; `_oeio_pdb_record` loop (`ordinal tag value`, value always quoted, `'...'` or text field so trailing spaces survive).
- [ ] **Step 6: Run** `ctest --test-dir build-mmcif -R "CifQuote|MmcifWrite" --output-on-failure`. Expected: PASS.
- [ ] **Step 7: Commit** (`feat: write mmCIF from Structure`).

### Task 13: `to_oemol` — topology pipeline, residue data, metadata

**Risk tier:** standard — central behaviour; parity with OEChem's PDB reader.

**Depends on:** Task 12

**Files:**
- Create: `include/oeio/structure/oemol_bridge.h`, `src/structure/oemol_to.cpp`, `tests/cpp/structure/test_oemol_to.cpp`
- Modify: `CMakeLists.txt` (source, and add `OpenEye::OEBio` to `target_link_libraries(oeio PUBLIC ...)` at `CMakeLists.txt:99-103`, because `OEPerceiveSecondaryStructure` is `OEBio::OEPerceiveSecondaryStructure` in `oebio/secondarystruct.h`; `FindOpenEye.cmake` already defines the target), `tests/cpp/CMakeLists.txt`

**Interfaces:**
- Consumes: `write_mmcif_block(const Structure&, std::ostream&, bool include_atoms)` (Task 12) for the MMCIF block.
- Produces (`oemol_bridge.h`):

```cpp
namespace oeio { namespace structure {
/// Convert model `model_index` of `s` into `mol` (cleared first). `iflavor`
/// takes OEIFlavor::MMCIF flags; 0 means OEIFlavor::MMCIF::DEFAULT.
void to_oemol(const Structure& s, std::size_t model_index, OEChem::OEMolBase& mol,
              unsigned int iflavor = 0);
/// Convert `mol` back into a Structure (Task 15).
Structure from_oemol(const OEChem::OEMolBase& mol);
}}
```

**Mirror:** the verified pipeline in spec section 2; residue handling in `src/fchk_reader.cpp` (atom creation).

- [ ] **Step 1: Write the failing tests**:

```cpp
#include <gtest/gtest.h>
#include <oechem.h>
#include "oeio/structure/mmcif.h"
#include "oeio/structure/oemol_bridge.h"
#include "../support/fixtures.h"

namespace {
using namespace oeio::structure;

Structure schrodinger() {
    return MmcifDocument(read_text_file(oeio::test::fixture_path("schrodinger_style.cif")), "s").read_block(0);
}

TEST(ToOEMol, SchrodingerReadsEveryResidueWithTemplateChemistry) {
    OEChem::OEGraphMol mol;
    to_oemol(schrodinger(), 0, mol);
    std::set<std::pair<std::string, int>> residues;
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        const OEChem::OEResidue& r = OEChem::OEAtomGetResidue(a);
        residues.insert({r.GetName(), r.GetResidueNumber()});
        EXPECT_EQ(r.GetExtChainID(), "R");
    }
    EXPECT_EQ(residues.size(), 7u);
    // acetate C=O double bond and O- charge come from the template/file
    bool found_double = false; int lig_charge = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        if (OEChem::OEAtomGetResidue(a).GetName() != "LIG") continue;
        lig_charge += a->GetFormalCharge();
        for (OESystem::OEIter<OEChem::OEBondBase> b = a->GetBonds(); b; ++b)
            if (b->GetOrder() == 2) found_double = true;
    }
    EXPECT_TRUE(found_double);
    EXPECT_EQ(lig_charge, -1);
    // peptide bonds exist between consecutive residues of each segment
    EXPECT_GT(mol.NumBonds(), mol.NumAtoms() - 3);
}

TEST(ToOEMol, SingleModelGetsModelZeroAndFragmentsFromSegments) {
    OEChem::OEGraphMol mol;
    to_oemol(schrodinger(), 0, mol);
    std::set<int> frags;
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        EXPECT_EQ(OEChem::OEAtomGetResidue(a).GetModelNumber(), 0);
        frags.insert(OEChem::OEAtomGetResidue(a).GetFragmentNumber());
    }
    EXPECT_EQ(frags, (std::set<int>{1, 2, 3}));
}

TEST(ToOEMol, PdbPairsAndMmcifBlockAttached) {
    OEChem::OEGraphMol mol;
    to_oemol(schrodinger(), 0, mol);
    bool seqres = false;
    for (OESystem::OEIter<OEChem::OEPDBDataPair> p = OEChem::OEGetPDBDataPairs(mol); p; ++p)
        if (std::string(p->GetTag()) == "SEQRES") seqres = true;
    EXPECT_TRUE(seqres);
    EXPECT_TRUE(OEChem::OEHasMMCIFData(mol));
    EXPECT_NE(OEChem::OEGetMMCIFData(mol).find("_entity_poly_seq"), std::string::npos);
    EXPECT_EQ(OEChem::OEGetMMCIFData(mol).find("_atom_site."), std::string::npos);
}

TEST(ToOEMol, FlagMatrixEachFlagGatesOnlyItsStep) {
    Structure s = MmcifDocument(read_text_file(oeio::test::fixture_path("1crn.cif.gz")), "c").read_block(0);
    namespace F = OEChem::OEIFlavor::MMCIF;
    OEChem::OEGraphMol all; to_oemol(s, 0, all, F::DEFAULT);
    OEChem::OEGraphMol noconn; to_oemol(s, 0, noconn, F::DEFAULT & ~F::Connect);
    EXPECT_LT(noconn.NumBonds(), all.NumBonds());
    OEChem::OEGraphMol noorder; to_oemol(s, 0, noorder, F::DEFAULT & ~F::BondOrder);
    for (OESystem::OEIter<OEChem::OEBondBase> b = noorder.GetBonds(); b; ++b) EXPECT_EQ(b->GetOrder(), 1u);
    OEChem::OEGraphMol nocharge; to_oemol(s, 0, nocharge, F::DEFAULT & ~F::FormalCrg);
    for (OESystem::OEIter<OEChem::OEAtomBase> a = nocharge.GetAtoms(); a; ++a) EXPECT_EQ(a->GetFormalCharge(), 0);
    OEChem::OEGraphMol nosec; to_oemol(s, 0, nosec, F::DEFAULT & ~F::SecStruct);
    for (OESystem::OEIter<OEChem::OEAtomBase> a = nosec.GetAtoms(); a; ++a)
        EXPECT_EQ(OEChem::OEAtomGetResidue(a).GetSecondaryStructure(), 0);
}

TEST(ToOEMol, AltLocFirstKeptByDefaultAllWithFlag) {
    Structure s = MmcifDocument(read_text_file(oeio::test::fixture_path("1aho.cif.gz")), "a").read_block(0);
    OEChem::OEGraphMol def, all;
    to_oemol(s, 0, def);
    to_oemol(s, 0, all, OEChem::OEIFlavor::MMCIF::DEFAULT | OEChem::OEIFlavor::MMCIF::ALTLOC);
    EXPECT_LT(def.NumAtoms(), all.NumAtoms());
}

}  // namespace
```

- [ ] **Step 2: Run; expected FAIL** (missing `oemol_bridge.h`).
- [ ] **Step 3: Implement `to_oemol`** following spec 5.4/5.5 exactly:
  1. `mol.Clear()`; resolve `iflavor == 0` to `OEIFlavor::MMCIF::DEFAULT`.
  2. Atoms in model order. With ALTLOC off, for each residue keep, per atom name, only the first alt loc encountered (blank alt loc always kept), matching the spec's assumption (validated in Task 14). For each atom: `mol.NewAtom(OEGetAtomicNum(element))`, `mol.SetCoords`, name padded with `pdb_atom_name(name, element)` from Task 7, and an `OEResidue` with `SetName`, `SetExtChainID`, `SetChainID(auth_id.empty() ? ' ' : auth_id[0])`, `SetResidueNumber`, `SetInsertCode`, `SetSerialNumber`, `SetOccupancy`, `SetBFactor`, `SetHetAtom`, `SetAlternateLocation`, `SetSubChainID(label_asym_id)`, `SetEntityID(entity_id)`, `SetSequenceID(label_seq_id.value_or(0))`, `SetFragmentNumber(segment)`, `SetModelNumber(...)` (model number rule: `meta.model_numbers_explicit` → `model.number`; else `models.size() == 1 ? 0 : model.number`), then `OEAtomSetResidue`.
  3. Explicit bonds, added before perception and not gated by any flag: (a) the model's `Model::bonds` (filled by `from_oemol`; the mmCIF reader leaves it empty), with their order and aromatic flag; (b) `connections` of type `disulf`/`covale`/`metalc`; (c) template bonds for residues whose component (`Component::id == residue.label_comp_id`, falling back to the auth name) has `has_template`. Resolve connection partners through an `std::unordered_map` from `(chain, seq_num, icode, residue name, atom name, alt loc)` to the created atom, built once while creating atoms, so lookup is O(1) per partner. Skip a bond whose atom pair already has one (first source wins, in the order a, b, c) and skip partners not found in this model.
  4. `if (Connect) OEDetermineConnectivity(mol)`; `if (Rings) OEFindRingAtomsAndBonds(mol)`; `if (BondOrder) OEPerceiveBondOrders(mol)`; `if (ImplicitH) OEAssignImplicitHydrogens(mol)`; `if (FormalCrg) OEAssignFormalCharges(mol)`.
  5. Template overlay when any residue has a template: per template residue, delete intra-residue bonds not in the template, set each intra-residue bond order to the template's (`SetOrder`), set each atom's formal charge from `Atom::charge` when it has a value, else from the template's `ComponentAtom::charge`; then `if (Rings) OEFindRingAtomsAndBonds(mol)`, `if (ImplicitH) OEAssignImplicitHydrogens(mol)`.
  6. `if (BondOrder) OEAssignAromaticFlags(mol)`; `if (SecStruct) OEBio::OEPerceiveSecondaryStructure(mol)` (include `<oebio.h>`).
  7. Title: `mol.SetTitle(title)` where title = the first COMPND `MOLECULE` token value, else `meta.title`, else `meta.entry_id`, else `block_name` (Task 14 checks this against OEChem's rule and corrects it if it differs).
  8. Metadata: `for (auto& r : to_pdb_records(s)) OEChem::OEAddPDBData(mol, r.first, r.second);` (pass the 6-character tag as-is). MMCIF block: `std::ostringstream out; write_mmcif_block(s, out, /*include_atoms=*/false); OEChem::OESetMMCIFData(mol, out.str());`.
  - Into an `OEMCMolBase`: build into a temporary `OEGraphMol` and `OECopyMol` into it; conformer coordinates come from the single model (the reader asks for one model per record).
- [ ] **Step 4: Run** `ctest --test-dir build-mmcif -R ToOEMol --output-on-failure`. Expected: PASS. If the Schrodinger test fails because perception (steps 3-5 of the pipeline) damages template bonds in a way the overlay cannot repair, that is the spec assumption failing: stop and report it rather than changing the pipeline order.
- [ ] **Step 5: Commit** (`feat: build OEMol from Structure with OEChem PDB-reader perception`).

Correction (2026-12-01), decision 8 (Topology reproduces OEChem's PDB-reader pipeline, then overlays file templates): only charged templates drive topology. Current wwPDB entries carry `_chem_comp_atom`/`_chem_comp_bond` copied from the chemical component dictionary, with bond orders for one fixed protonation state and no charge column. Overlaying them diverged from OEChem's PDB reader on every wwPDB fixture and left invalid valences. `ComponentAtom::charge` is optional: the reader leaves it unset when the value is absent or null, and the writer emits `?` for an unset charge, or omits the charge column when no atom in the loop has one, so these templates round-trip without gaining charges. A template is used for topology (step 3(c) template bonds and the step 5 overlay) only when every one of its atoms has a charge. Templates built by `from_oemol` and those in Schrodinger-style files have charges. A charge-less template stays charge-less through mmCIF -> mmCIF, which overrides decision 10's "with formal charges" for that case. Charge-less templates are data only, so wwPDB reads match OEChem's PDB reader (spec 9.4.1). Decided by the user after a probe (workspace `reports/template-chemistry-probe.md`).

### Task 14: Stage 2 verification — reader parity with OEChem's PDB reader

**Risk tier:** standard — validates three spec assumptions (alt locs, title, TER/fragments).

**Depends on:** Task 13

**Files:**
- Create: `tests/cpp/structure/test_reader_parity.cpp`
- Modify: `src/structure/oemol_to.cpp` (only if parity fails on title or alt-loc choice), `tests/cpp/CMakeLists.txt`

**Interfaces:**
- Consumes: `MmcifDocument`, `to_oemol`, fixtures.

Assumption: OEChem's PDB reader keeps the first alternate location per atom, validate via `ReaderParity.Aho` in this task, before Task 15.
Assumption: OEChem's title rule is reproducible from the header, validate via `ReaderParity.*` title checks in this task, before Task 15.

- [ ] **Step 1: Write the parity tests.** For each fixture id, read `<id>.cif.gz` with `MmcifDocument` + `to_oemol` (default flavor) for every model, and read `<id>.pdb.gz` with `OEChem::oemolistream` into `OEGraphMol` records. Assert per record: same atom count; per atom in order — same element, atom name, coordinates within 0.001, and residue fields (name, chain, residue number, insertion code, occupancy, B, HETATM, alt loc, model number, fragment number, secondary structure); same bond set (`(min idx, max idx, order)`); same formal charges; same title; and `pdb_logically_equal` between the joined PDB pairs of both molecules. Name tests `ReaderParity.Crn`, `Htb`, `L2y` (all 38 records), `Bna`, `Aho`, `Buk`.

```cpp
void expect_parity(const std::string& id) {
    MmcifDocument doc(read_text_file(oeio::test::fixture_path(id + ".cif.gz")), id);
    Structure s = doc.read_block(0);
    OEChem::oemolistream ifs(oeio::test::fixture_path(id + ".pdb.gz"));
    for (std::size_t m = 0; m < s.models.size(); ++m) {
        OEChem::OEGraphMol ours, theirs;
        to_oemol(s, m, ours);
        ASSERT_TRUE(OEChem::OEReadMolecule(ifs, theirs)) << "model " << m;
        expect_same_molecule(ours, theirs);  // the per-atom/bond/pair checks above
    }
}
```

- [ ] **Step 2: Run** `ctest --test-dir build-mmcif -R ReaderParity --output-on-failure`.
- [ ] **Step 3: Resolve differences.** Expected differences and their fixes, in order:
  - Title mismatch → read OEChem's title for each fixture, derive the rule (for example the first COMPND MOLECULE value, or HEADER classification), implement it in `to_oemol`, re-run.
  - Alt-loc atom choice mismatch → if OEChem keeps the highest-occupancy alternate (or alt `A`) instead of the first, implement that rule and record the observed rule as a note under this task (it resolves an Assumption, not a spec decision).
  - Fragment-number mismatch → compare per-residue fragment numbers; adjust the segment rule in Task 10's reader to match OEChem's PDB reader and keep `MmcifRead` tests green.
  - Any other difference (bond orders, charges, secondary structure) is a spec conflict: report it to the user with the differing atoms, do not paper over it.
- [ ] **Step 4: Run the full suite** `ctest --test-dir build-mmcif --output-on-failure`. Expected: all pass.
- [ ] **Step 5: Commit** (`test: reader parity with OEChem's PDB reader on wwPDB fixtures`).

Correction (2026-12-01), decision 8 (Topology reproduces OEChem's PDB-reader pipeline, then overlays file templates): `_struct_conn` connections of type `metalc` are not added as bonds; only `disulf` and `covale` are (spec 5.4 step 2 and the Task 13 brief's step 3(b)). On 2BUK, bonding the nine Ca links made Ca neutral, removed carboxylate charges and C=O double bonds, and changed secondary structure, while OEChem's PDB reader leaves the Ca unbonded. Without the links, 2BUK matches OEChem exactly. Metal links stay in `Structure::connections` and are still written as LINK records and `_struct_conn` rows. Decided by the user from the Task 14 parity results.

Observed rules (Task 14): OEChem's title is the first COMPND MOLECULE value, and only the first model of a multi-model PDB gets a title and PDB pairs. Residue names shorter than 3 characters keep OEChem's left padding (" DC", " CA"). Without the ALTLOC flavor, OEChem's PDB reader keeps only atoms whose alternate location is blank, `A` or `1`; file order and occupancy play no part, and an atom present only as `B`/`C` is dropped. A synthetic test (`ReaderParity.AltLocRule`) found this, which replaces the spec 5.4 assumption that the first alternate is kept. With ALTLOC, every alternate is kept in file order.

## Stage 3: OEMol write bridge and lossless round trips

### Task 15: `from_oemol`

**Risk tier:** standard — label-id derivation, metadata precedence, component variants.

**Depends on:** Task 14

**Files:**
- Create: `src/structure/oemol_from.cpp`, `tests/cpp/structure/test_oemol_from.cpp`
- Modify: `CMakeLists.txt`, `tests/cpp/CMakeLists.txt`

**Interfaces:**
- Produces: `Structure from_oemol(const OEChem::OEMolBase& mol)` (declared in Task 13's header). An `OEMCMolBase` with N conformers yields N models numbered 1..N; any other molecule yields one model.

**Mirror:** `src/structure/oemol_to.cpp` (Task 13) for residue field access.

- [ ] **Step 1: Write the failing tests**:

```cpp
TEST(FromOEMol, PdbReadMoleculeDerivesLabelIds) {
    OEChem::oemolistream ifs(oeio::test::fixture_path("3htb.pdb.gz"));
    OEChem::OEGraphMol mol; ASSERT_TRUE(OEChem::OEReadMolecule(ifs, mol));
    Structure s = from_oemol(mol);
    ASSERT_EQ(s.models.size(), 1u);
    std::set<std::string> subchains;
    for (const auto& c : s.models[0].chains) for (const auto& r : c.residues) subchains.insert(r.label_asym_id);
    EXPECT_GE(subchains.size(), 5u);  // protein, PO4 x2, JZ4, BME, waters
    EXPECT_EQ(s.meta.id_code, "3HTB");
    EXPECT_FALSE(s.meta.model_numbers_explicit);
}

TEST(FromOEMol, PairsWinButBlockExtrasSurvive) {
    OEChem::OEGraphMol mol;
    to_oemol(MmcifDocument(read_text_file(oeio::test::fixture_path("3htb.cif.gz")), "h").read_block(0), 0, mol);
    OEChem::OEDeletePDBData(mol, "SEQRES");  // caller deletes SEQRES
    Structure s = from_oemol(mol);
    for (const auto& e : s.entities) EXPECT_TRUE(e.sequence.empty());
    bool refine_kept = false;
    for (const auto& c : s.extra_categories) if (c.name == "_refine") refine_kept = true;
    EXPECT_TRUE(refine_kept);
    EXPECT_TRUE(s.extra_items.count("_entity"));  // e.g. formula_weight
}

TEST(FromOEMol, ComponentVariantsAvoidCollisions) {
    // Two ALA residues with different atom sets plus an existing residue named ALA1.
    OEChem::OEGraphMol mol = make_variant_peptide();  // helper in this file builds it with OEResidue fields
    Structure s = from_oemol(mol);
    std::set<std::string> labels;
    for (const auto& r : s.models[0].chains[0].residues) labels.insert(r.label_comp_id);
    EXPECT_TRUE(labels.count("ALA"));
    EXPECT_TRUE(labels.count("ALA1"));   // the pre-existing auth name
    EXPECT_TRUE(labels.count("ALA2"));   // the second ALA signature skips ALA1
}

TEST(FromOEMol, MultiConformerBecomesModels) {
    OEChem::OEMol mc;
    // read 1l2y models 1 and 2 as two conformers of one OEMol
    build_two_conformer_mol(mc);  // helper: OEReadMolecule twice, add the second's coords as a conformer
    Structure s = from_oemol(mc);
    ASSERT_EQ(s.models.size(), 2u);
    EXPECT_EQ(s.models[1].number, 2);
}

```

(`make_variant_peptide` builds `N-CA-C-O` ALA 1, `N-CA-C-O-CB` ALA 2 and a residue named `ALA1` 3, each atom with an `OEResidue`. `build_two_conformer_mol` reads two 1l2y records and uses `OEMol::NewConf(coords)`.)

- [ ] **Step 2: Run; expected FAIL.**
- [ ] **Step 3: Implement** per spec 7.1:
  - Walk atoms in index order; group into chains by `ExtChainID` (fallback `ChainID`), residues by (chain, number, icode, name, alt-loc-independent); `segment = FragmentNumber`; `het = IsHetAtom`.
  - Label ids from `SubChainID`/`EntityID`/`SequenceID` when non-empty/non-zero, else derive: new `label_asym_id` (`A`, `B`, ..., `Z`, `AA`, `BA`, ... as gemmi does) at each change of chain, segment, or polymer/non-polymer status; each non-polymer residue gets its own subchain except waters of one chain, which share one; entities: polymers grouped by identical residue-name sequence, non-polymers by residue name, waters one entity; entity ids numbered from 1 in first-appearance order; `label_seq_id` from SEQRES alignment when the entity has a sequence (exact match of auth names in order, else sequential 1..n).
  - Bonds: every OE bond → `Bond{source = PERCEIVED}`; inter-residue bonds that are not polymer links (C–N peptide between consecutive residues, O3'–P nucleic) → `Connection` (`disulf` for SG–SG, `metalc` when an atom is a metal, else `covale`) with `ResidueId`s, atom names, partner elements (`OEGetAtomicSymbol`, upper-cased) and distance.
  - Components: for each auth name, a signature = sorted (atom name, element, formal charge) plus sorted intra-residue bonds (names, order); allocate `label_comp_id` per the spec allocator; build `Component{has_template=true}` per signature.
  - Metadata pass 1: if `OEHasMMCIFData(mol)`, parse `OEGetMMCIFData(mol)` with `MmcifDocument`-internal metadata reader (factor `read_metadata` so it accepts a block without `_atom_site`: call it on block 0 directly via a new internal function `read_metadata_text(const std::string&, Structure&)` in `mmcif_read_meta.cpp`).
  - Metadata pass 2: if the molecule has any PDB pairs, clear every mapped-family field (entities' `compnd`/`source`/`sequence`/`strand_ids`, `dbrefs`, `seqadvs`, `modres`, `het_text`, component names/synonyms/formulas, `helices`, `sheets`, `connections` from records, `cispeps`, `sites`, `assemblies`, `operators`, `missing_*`, crystal, `meta` except `entry_id`/`model_numbers_explicit`), then `from_pdb_records(pairs, s)`; drop `extra_items` rows whose key no longer exists (entity ids, struct_conf ids, etc.).
  - Model numbers: residue model `m` → `max(m, 1)`; `model_numbers_explicit = any residue model number != 0`.
- [ ] **Step 4: Run** `ctest --test-dir build-mmcif -R FromOEMol --output-on-failure`. Expected: PASS.
- [ ] **Step 5: Commit** (`feat: convert OEMol to Structure with metadata precedence`).

Correction (2026-12-01), decision 10 (The writer always emits chemical-component templates): component variants are only for non-polymer residues. Polymer residues (those in a polymer entity) always keep their auth name as `label_comp_id`, so termini and edited residues are not renamed. Only non-polymer components get variant names and the charged templates `from_oemol` builds. Decided by the user: variant names at every chain end (1CRN 15 -> 17 components) would show up as non-standard residues in other tools.

Correction (2026-12-01), decision 8 (Topology reproduces OEChem's PDB-reader pipeline, then overlays file templates): exact chemistry rides in a private `_oeio_bond` category, so that hand-edited chemistry survives OEMol -> mmCIF -> OEMol without renaming residues.
- The writer emits `_oeio_bond` for every model with `Model::bonds` (which `from_oemol` fills with every OE bond). Each row holds the model number, the two atoms' `_atom_site.id`, the order (`sing`/`doub`/`trip`/`quad`) and the aromatic flag. Every atom's charge goes in `_atom_site.pdbx_formal_charge`.
- The reader fills `Model::bonds` from `_oeio_bond` and skips rows naming unknown atoms.
- In `to_oemol`, a model with non-empty `Model::bonds` takes them as the complete, authoritative bond list. It skips Connect, BondOrder perception, FormalCrg and the template overlay. Each atom's formal charge comes from `Atom::charge` (unset means 0). Rings, implicit hydrogens, `OEAssignAromaticFlags` (when BondOrder is set) and SecStruct still run as flagged.
- Files without `_oeio_bond` (wwPDB, Schrodinger, other writers) are read exactly as before, so parity with OEChem's PDB reader is unchanged.
- Standard categories still carry what they can, for other tools: ligand templates in `_chem_comp_atom`/`_chem_comp_bond`, per-atom charges, and links in `_struct_conn`. None of them can express per-instance bond orders inside a polymer residue.
- Decided by the user.

### Task 16: Stage 3 verification — lossless and mmCIF round trips

**Risk tier:** standard — the acceptance tests for the user's lossless requirement.

**Depends on:** Task 15

**Files:**
- Create: `tests/cpp/structure/test_roundtrip.cpp`
- Modify: `tests/cpp/CMakeLists.txt`; any `src/structure/*` file whose defect these tests expose

**Interfaces:**
- Consumes: everything in Stages 1-3.

Assumption: OEChem's PDB writer places TER records from fragment-number changes, validate via `Roundtrip.Lossless_Htb` and `Roundtrip.Lossless_L2y` in this task, before Task 17.

- [ ] **Step 1: Write the tests.** Helpers:

```cpp
// OEChem read of a PDB file, every record, written back by OEChem to PDB text.
std::string oechem_pdb_to_pdb(const std::string& pdb_path);
// OEChem read -> from_oemol -> write_mmcif_block (one block per record) -> MmcifDocument
// -> to_oemol per block/model -> OEChem PDB write of every record.
std::string pdb_via_oeio_mmcif(const std::string& pdb_path);
```

Both write through `OEChem::oemolostream` opened on an `oeosstream` with `SetFormat(OEFormat::PDB)` and the default flavor. Tests: `Roundtrip.Lossless_<Id>` for the six fixtures and `Roundtrip.Lossless_InterleavedModel1` (`interleaved_model1.pdb`), each `EXPECT_TRUE(pdb_logically_equal(oechem_pdb_to_pdb(p), pdb_via_oeio_mmcif(p)))`. `Roundtrip.MmcifToMmcif_<Id>` for the six `.cif.gz` fixtures: read → `to_oemol` → `from_oemol` → write → read; `structures_equal` between the first and second `read_block` results, excluding fields the bridge regenerates (compare metadata, `extra_categories`, `extra_items`, entities, annotations; atoms by name/coords/occupancy/B/charge). Plus the direct check: parse source and output with `MmcifDocument`'s internal block access (add a test-only accessor `raw_categories(std::size_t block)` returning `std::vector<RawCategory>` for every category in the block) and assert every non-owned, non-regenerated category, and every unmodelled item of owned categories, has identical raw values, except the mapped items of patched categories (`_pdbx_database_status.recvd_initial_deposition_date`, `_refine.ls_d_res_high`, `_reflns.d_resolution_high`, `_em_3d_reconstruction.resolution`): the writer rewrites those from the model, so they are compared through `Metadata` (`deposition_date`, `resolution`) by `structures_equal`, while every other item and row of those categories is still compared raw.
- [ ] **Step 2: Bridge metadata pass tests** (spec 9.3 last bullet): from `3htb.cif.gz`, after `to_oemol`: (a) add a `SEQRES` pair for chain A with a changed sequence → written `_entity_poly_seq` has it; (b) `OEDeletePDBData(mol, "REMARK")` would remove every REMARK, so instead rebuild the pairs without the REMARK 2 records (`OEClearPDBData(mol)` then re-add all but REMARK 2) → written `_refine.ls_d_res_high` is `?` and `_reflns`/`_em_3d_reconstruction` (add them to the block first via `OESetMMCIFData` with an extended block) also read `?`, other items intact, and the value does not reappear after reading back; (c) remove HEADER → `recvd_initial_deposition_date` is `?`; (d) `_entity.formula_weight` survives.
- [ ] **Step 3: Run** `ctest --test-dir build-mmcif -R Roundtrip --output-on-failure`; fix defects in the responsible file, keeping that file's unit tests green. A TER mismatch that fragment numbers cannot explain is a spec conflict: report it.
- [ ] **Step 4: Run the full suite** `ctest --test-dir build-mmcif --output-on-failure`. Expected: all pass.
- [ ] **Step 5: Commit** (`test: lossless PDB/mmCIF round trips`).

### Task 22: Lossless PDB header families beyond the wwPDB fixtures

**Risk tier:** high — durable-record codec: the user's lossless requirement for PDB files that do not follow wwPDB conventions (docking output, hand-edited headers).

**Depends on:** Task 16

**Files:**
- Modify: `src/structure/pdb_records.cpp`, `src/structure/pdb_records_het.cpp`, `src/structure/pdb_records_entity.cpp`, `src/structure/pdb_records_crystal.cpp`, `src/structure/oemol_to.cpp`, `src/structure/mmcif_write.cpp`, `src/structure/mmcif_read_meta.cpp`, `include/oeio/structure/structure.h`, `src/structure/structure.cpp`
- Test: `tests/cpp/structure/test_roundtrip.cpp`, `tests/cpp/structure/test_pdb_records_*.cpp`

**Interfaces:**
- Consumes: `from_pdb_records`, `to_pdb_records`, `logical_pdb_records`, the round-trip helpers `oechem_pdb_to_pdb` and `pdb_via_oeio_mmcif` (Task 16), the `_oeio_structure` private items and `Structure::extra_pdb_positions` (Task 16).
- Produces: no new public functions. New `Structure`/`Metadata` fields are compared in `structures_equal` and carried through mmCIF in `_oeio_structure` (or a private `_oeio_*` category), written only when they differ from what the mmCIF reader would derive, so wwPDB blocks gain no private items.

The invariant (Task 16): a record the codec cannot reproduce exactly is kept verbatim, and nothing is both kept verbatim and regenerated. For each gap below, PDB -> mmCIF -> PDB must equal OEChem's PDB -> PDB under spec 9.2 (`Roundtrip` helpers). An in-memory edit of the corresponding model fields must still change the output, so "keep verbatim" applies only while the decoded family is unedited (for example: store a fingerprint of the decoded family at read time and use the verbatim records only while regenerating from the model still yields that fingerprint).

- [ ] **Step 1: Write the failing lossless tests** (synthetic PDB texts in `test_roundtrip.cpp`, each through `oechem_pdb_to_pdb` vs `pdb_via_oeio_mmcif`):
  - `Roundtrip.Lossless_NoHetRecords`: HETATM residues (a ligand and waters) and no HET, HETNAM or FORMUL records. Nothing is gained.
  - `Roundtrip.Lossless_UndecodableWaterFormul`: a water FORMUL the codec cannot decode comes back once.
  - `Roundtrip.Lossless_CompndTokensVerbatim`: COMPND without MOL_ID or CHAIN, with tokens in non-standard order, and an unknown token (`BIOLOGICAL_UNIT`). The same for SOURCE.
  - `Roundtrip.Lossless_FormulNumbers`: FORMUL component numbers that differ from the wwPDB numbering (for example `FORMUL   7`).
  - `Roundtrip.Lossless_TitleWithoutCompnd`: TITLE and no COMPND. No COMPND is gained. Check the title OEChem's PDB reader gives for such a file and match it in `to_oemol`.
  - `Roundtrip.Lossless_InterleavedIncompleteMtrix`: incomplete MTRIX sets whose serials interleave (serial 1 row 1, serial 2 row 1, serial 1 row 2, serial 2 row 2) keep source order. This is Task 16's open Codex finding: `rank_positions` positions are not monotonic when `read_crystal` groups by serial.
  - For each family, add an edit test: change the decoded model field after reading (for example an entity description, a component's FORMUL number) and check that the written PDB reflects the edit.
- [ ] **Step 2: Run** `build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.*'`. Expected: the new tests FAIL.
- [ ] **Step 3: Implement**, family by family, keeping every existing test green (including the six wwPDB fixtures, where no private items may appear):
  - HET, HETNAM and FORMUL are regenerated from atoms only when the source had them, or when the Structure came from mmCIF.
  - A FORMUL kept as passthrough suppresses its regenerated twin.
  - COMPND and SOURCE are kept verbatim while unedited.
  - Source FORMUL numbers are kept.
  - The `to_oemol` title rule matches OEChem's reader for TITLE-only files.
  - The passthrough position is restored in source order for interleaved MTRIX.
- [ ] **Step 4: Run** the full suite `build-mmcif/tests/cpp/oeio_tests`. Expected: all pass.
- [ ] **Step 5: Commit** (`fix: lossless PDB header families beyond wwPDB conventions`).

## Stage 4: Integration

### Task 17: `MmcifHandler`

**Risk tier:** high — the file sink that writes mmCIF to disk (rubric: durable-record writers), and it changes which handler owns `.cif`/`.mmcif` for every caller.

**Depends on:** Task 16, Task 22

**Files:**
- Create: `include/oeio/mmcif_handler.h`, `src/mmcif_handler.cpp`, `tests/cpp/test_mmcif_handler.cpp`
- Modify: `src/oechem_handler.cpp:63-123` (remove `.cif`, `.mmcif`, `.cif.gz`, `.mmcif.gz` from `oechem_extensions()`; move `extension_alias_format`/`open_quietly_if_aliased` into the new handler's delegation path), `tests/cpp/test_oechem_handler.cpp:446-496` (move the two `.mmcif` tests into `test_mmcif_handler.cpp`, adjusted), `swig/oeio.i:500-507` (force-link), `CMakeLists.txt`, `tests/cpp/CMakeLists.txt`

**Interfaces:**
- Produces: `oeio::builtin::MmcifHandler` (`FormatInfo{"mmCIF", {".cif", ".mmcif", ".cif.gz", ".mmcif.gz"}, "Macromolecular CIF (oeio native)", true, true, false, false}`), `oeio::builtin::MmcifMolSource`, `oeio::builtin::MmcifMolSink`, and `void oeio::oeio_force_link_mmcif_handler()`.
- Reader: `MmcifMolSource(path, oechem::ReaderConfig)`: config `format != 0` → construct an internal OEChem source (reuse `OEChemHandler::make_reader` through `FormatRegistry::instance()` is impossible since the extension now maps here — instead expose a factory `std::unique_ptr<MolSource> make_oechem_source(const std::string& path, const oechem::ReaderConfig&)` from `oechem_handler.cpp`, declared in a new internal header `src/oechem_internal.h`, with the matching `make_oechem_sink`); small-molecule documents also delegate with `format = OEFormat::CIF`. Otherwise records are (block, model) pairs; `next(OEMolBase&)`/`next(OEGraphMol&)` call `to_oemol`; `try_next` converts `BlockError` into `read_error(message, true)` and moves to the next block; `can_resynchronize()` returns true; `position()` returns `std::nullopt`.
- Warnings (`OESystem::OEThrow.Warning`, once per reader/writer): skipped blocks; non-default `conf_test`; `iflavor_format` not 0/`MMCIF`; non-zero `oflavor`/`oflavor_format`.
- Writer: `MmcifMolSink(path, oechem::WriterConfig)`: `format != 0` → OEChem sink; else open `OEPlatform::oeofstream` (handles `.gz`), keep a `std::set<std::string>` of block names, and per `write(mol)`: `from_oemol`, set `block_name = make_block_name(mol.GetTitle(), used)`, `write_mmcif_block(s, file)`. Because `write_mmcif_block` copies a block to the stream only once it is complete, a `FormatError` from `cif_quote` writes nothing: `write` catches it, warns, and returns false, and the file still holds only the earlier complete blocks.

**Mirror:** `src/oechem_handler.cpp:342-385` (handler shape), `src/fchk_handler.cpp:1-46` (registration, force-link).

- [ ] **Step 1: Write the failing tests** `tests/cpp/test_mmcif_handler.cpp`:

```cpp
TEST_F(MmcifHandlerTest, CifAndMmcifRouteToNewHandler) {
    for (const char* ext : {"x.cif", "x.mmcif", "x.cif.gz", "X.MMCIF.GZ"})
        EXPECT_EQ(oeio::FormatRegistry::instance().lookup(ext)->info().name, "mmCIF") << ext;
}

TEST_F(MmcifHandlerTest, ReadsSchrodingerFileThroughRegistry) {
    std::size_t n = 0;
    for (auto& mol : oeio::read(oeio::test::fixture_path("schrodinger_style.cif"))) {
        ++n;
        EXPECT_TRUE(OEChem::OEHasPDBData(mol, "SEQRES"));
    }
    EXPECT_EQ(n, 1u);
}

TEST_F(MmcifHandlerTest, MultiModelYieldsOneRecordPerModel) {
    std::size_t n = 0;
    for (auto& mol : oeio::read(oeio::test::fixture_path("1l2y.cif.gz"))) { (void)mol; ++n; }
    EXPECT_EQ(n, 38u);
}

TEST_F(MmcifHandlerTest, SmallMoleculeCifDelegatesToOEChem) {
    // write a small-molecule CIF with OEChem, read it back through oeio
    const auto path = tmpdir_ / "nacl.cif";
    write_small_molecule_cif(path);  // OEChem oemolostream with OEFormat::CIF
    std::size_t n = 0;
    for (auto& mol : oeio::read(path.string())) { EXPECT_GT(mol.NumAtoms(), 0u); ++n; }
    EXPECT_EQ(n, 1u);
}

TEST_F(MmcifHandlerTest, ExplicitFormatUsesOEChem) {
    oeio::oechem::ReaderConfig cfg; cfg.format = OEChem::OEFormat::MMCIF;
    auto src = oeio::FormatRegistry::instance().lookup("x.cif")->make_reader(
        oeio::test::fixture_path("1crn.cif.gz"), cfg);
    OEChem::OEGraphMol mol; ASSERT_TRUE(src->next(mol));
    EXPECT_FALSE(OEChem::OEHasPDBData(mol));  // OEChem's own reader attaches no PDB pairs
}

TEST_F(MmcifHandlerTest, BadBlockResynchronizes) {
    const auto path = tmpdir_ / "two.cif";
    write_text(path, "data_bad\nloop_\n_atom_site.id\n_atom_site.label_atom_id\n1 N\n" + good_block_text());
    auto src = oeio::FormatRegistry::instance().lookup(path.string())->make_reader(path.string(), {});
    OEChem::OEGraphMol mol;
    auto r1 = src->try_next(mol);
    EXPECT_EQ(r1.status, oeio::ReadStatus::RecordError);
    EXPECT_TRUE(r1.resynchronized);
    EXPECT_EQ(src->try_next(mol).status, oeio::ReadStatus::Ok);
    EXPECT_EQ(src->try_next(mol).status, oeio::ReadStatus::EndOfStream);
}

TEST_F(MmcifHandlerTest, SyntaxErrorAtOpenIsFormatError) {
    const auto path = tmpdir_ / "syntax.cif";
    write_text(path, "data_x\nloop_\n_atom_site.id\n_atom_site.Cartn_x\n1\n");
    EXPECT_THROW(oeio::read(path.string()), oeio::FormatError);
}

TEST_F(MmcifHandlerTest, WritesMmcifThatOEChemReads) {
    for (const char* name : {"out.cif", "out.mmcif", "out.mmcif.gz"}) {
        const std::string path = (tmpdir_ / name).string();
        { auto w = oeio::write(path); OEChem::OEGraphMol m; OEChem::OESmilesToMol(m, "CCO"); m.SetTitle("ethanol"); EXPECT_TRUE(w.append(m)); }
        OEChem::oemolistream ifs;
        { OESystem::OEScopedErrorLevelOverride quiet(OESystem::OEErrorLevel::Error); ASSERT_TRUE(ifs.open(path)); }
        ifs.SetFormat(OEChem::OEFormat::MMCIF);
        OEChem::OEGraphMol back; ASSERT_TRUE(OEChem::OEReadMolecule(ifs, back)) << name;
        EXPECT_EQ(back.NumAtoms(), 3u) << name;
    }
}

TEST_F(MmcifHandlerTest, UnrepresentableRecordWritesNothingAndKeepsEarlierBlocks) {
    const std::string path = (tmpdir_ / "partial.cif").string();
    {
        auto w = oeio::write(path);
        OEChem::OEGraphMol good; OEChem::OESmilesToMol(good, "CCO"); good.SetTitle("good");
        EXPECT_TRUE(w.append(good));
        OEChem::OEGraphMol bad; OEChem::OESmilesToMol(bad, "CC"); bad.SetTitle("bad");
        OEChem::OEAddPDBData(bad, "USER  ", "line one\n;line two");  // passthrough value CIF cannot hold
        EXPECT_FALSE(w.append(bad));
    }
    const std::string text = read_text_file(path);
    EXPECT_NE(text.find("data_good"), std::string::npos);
    EXPECT_EQ(text.find("data_bad"), std::string::npos);
    std::size_t n = 0;
    for (auto& mol : oeio::read(path)) { (void)mol; ++n; }
    EXPECT_EQ(n, 1u);
}
```

(The fixture class mirrors `OEChemHandlerTest` in `tests/cpp/test_oechem_handler.cpp:16-80`, calling `oeio_force_link_mmcif_handler()` in `SetUp`; `write_text`, `good_block_text` (Task 10's `MINIMAL`), and `write_small_molecule_cif` are local helpers.) Delete the two `.mmcif` tests from `test_oechem_handler.cpp`; `MmcifExtensionReadsAsMmcif` is replaced by `CifAndMmcifRouteToNewHandler`, `MmcifExtensionWritesMmcif` by `WritesMmcifThatOEChemReads`.

- [ ] **Step 2: Run; expected FAIL.**
- [ ] **Step 3: Implement** the handler, sources, sink, the OEChem factories in `src/oechem_internal.h` / `src/oechem_handler.cpp`, the extension removal, and the force-link in `swig/oeio.i` (add `void oeio_force_link_mmcif_handler();` to the declaration line and call it in the struct constructor).
- [ ] **Step 4: Run** `ctest --test-dir build-mmcif --output-on-failure`. Expected: all pass, including the existing `OEChemHandler*`, `Registry*` and `ExtensionMatching*` suites (update any expectation that `.cif` maps to `"OEChem"`; do not change unrelated expectations).
- [ ] **Step 5: Commit** (`feat: add native mmCIF format handler for .cif and .mmcif`).

### Task 18: Serialization tokens

**Risk tier:** high — writes mmCIF through the serialization API (rubric: durable-record writers); public API routing in C++ and Python.

**Depends on:** Task 17

**Files:**
- Modify: `include/oeio/serialize.h`, `src/serialize.cpp`, `swig/oeio.i:613-641`, `python/oeio/__init__.py:768-930`, `tests/cpp/test_serialize.cpp`, `tests/python/test_serialize.py`

**Interfaces:**
- Produces:
  - C++: the `std::string fmt` overloads of `mol_to_string`/`mol_from_string`/`mol_to_bytes`/`mol_from_bytes` route `cif`/`mmcif` (any case, optional leading dot) to the oeio adapter; numeric overloads are unchanged. New `bool is_mmcif_token(const std::string&)` in `serialize.h`.
  - Read from string: `MmcifDocument(text, "<string>")`, first coordinate block, model 0 → `to_oemol` (flavor = the `flavor` argument as `OEIFlavor::MMCIF`). Small-molecule text falls back to OEChem with `OEFormat::CIF`.
  - Write: `from_oemol` + `write_mmcif_block` into a string; `gzip=true` compresses.
  - SWIG: `_mol_to_string_token`, `_mol_from_string_token`, `_mol_to_bytes_token`, `_mol_from_bytes_token` taking `const std::string& fmt`.
  - Python: `to_string`/`from_string`/`to_bytes`/`from_bytes`/`from_bytes_into`/`from_string_into` call the `_token` entry points when `format` is a string and an mmCIF token, else behave as today.

In-memory gzip uses OEPlatform's wrapper streams (`oeplatform/oegzstream.h`, verified present in 2026.1): write through `OEPlatform::oeogzstream(&oeosstream, false)` and read through `OEPlatform::oeigzstream(&oeisstream, false)` (`oeplatform/oesstream.h`).

**Mirror:** `src/serialize.cpp:69-127`, `tests/cpp/test_serialize.cpp:20-30`, `tests/python/test_serialize.py:14-30`.

- [ ] **Step 1: Write the failing tests.** C++:

```cpp
TEST(Serialize, MmcifTokenUsesOeioAdapter) {
    OEChem::OEGraphMol mol;
    { OEChem::oemolistream ifs(oeio::test::fixture_path("1crn.pdb.gz")); ASSERT_TRUE(OEChem::OEReadMolecule(ifs, mol)); }
    const std::string text = oeio::mol_to_string(mol, "cif");
    EXPECT_NE(text.find("_oeio_pdb_record"), std::string::npos);  // REVDAT etc. passthrough
    OEChem::OEGraphMol back;
    ASSERT_TRUE(oeio::mol_from_string(back, text, ".MMCIF"));
    EXPECT_EQ(back.NumAtoms(), mol.NumAtoms());
    EXPECT_TRUE(OEChem::OEHasPDBData(back, "SEQRES"));
}

TEST(Serialize, MmcifBytesGzipRoundTrip) {
    OEChem::OEGraphMol mol; OEChem::OESmilesToMol(mol, "CCO"); mol.SetTitle("ethanol");
    const std::string gz = oeio::mol_to_bytes(mol, "cif", 0, true);
    ASSERT_GE(gz.size(), 2u);
    EXPECT_EQ(static_cast<unsigned char>(gz[0]), 0x1f);
    OEChem::OEGraphMol back;
    ASSERT_TRUE(oeio::mol_from_bytes(back, gz, "cif", 0, true));
    EXPECT_EQ(back.NumAtoms(), 3u);
}

TEST(Serialize, NumericMmcifCodeStillUsesOEChem) {
    OEChem::OEGraphMol mol; OEChem::OESmilesToMol(mol, "CCO");
    const std::string text = oeio::mol_to_string(mol, OEChem::OEFormat::MMCIF);
    EXPECT_EQ(text.find("_oeio_"), std::string::npos);
}
```

Python (`tests/python/test_serialize.py`):

```python
class TestMmcifTokens:
    def test_to_string_cif_round_trip_keeps_pdb_data(self):
        mol = oechem.OEGraphMol()
        oechem.OESmilesToMol(mol, "CCO")
        mol.SetTitle("ethanol")
        oechem.OEAddPDBData(mol, "HEADER", "    TEST                                    01-JAN-20   9ZZZ")
        text = oeio.to_string(mol, "cif")
        assert "_struct_keywords.pdbx_keywords" in text
        back = oeio.from_string(text, "mmcif")
        assert back.NumAtoms() == 3
        assert oechem.OEHasPDBData(back, "HEADER")

    def test_to_bytes_cif_gzip(self):
        mol = _ethanol()
        data = oeio.to_bytes(mol, "cif", gzip=True)
        assert data[:2] == b"\x1f\x8b"
        assert oeio.from_bytes(data, "cif", gzip=True).NumAtoms() == 3
```

- [ ] **Step 2: Run** the C++ tests (`ctest -R Serialize`) and Python tests; expected FAIL.
- [ ] **Step 3: Implement** the C++ routing, SWIG wrappers, and the Python branch (a helper `_is_mmcif_token(format)` returning `isinstance(format, str) and format.lower().lstrip(".") in ("cif", "mmcif")`). On static builds the Python wrappers keep calling `oechem` directly for every other token; mmCIF tokens go to the `_token` entry points (Task 19 adds the bridge around them).
- [ ] **Step 4: Run** `ctest --test-dir build-mmcif -R Serialize --output-on-failure`, then `cmake --build build-mmcif --target oeio_python -j` and `PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_serialize.py -q`. Expected: PASS.
- [ ] **Step 5: Commit** (`feat: route cif and mmcif serialization tokens to the oeio adapter`).

### Task 19: Static-build metadata bridge

**Risk tier:** high — changes what the writer persists on static builds (rubric: durable-record writers); Python/C++ boundary.

**Depends on:** Task 18

**Files:**
- Modify: `swig/oeio.i` (helpers, Reader re-attach, Writer, serialize wrappers), `python/oeio/__init__.py`, `tests/python/test_mmcif.py` (create)

**Interfaces:**
- Produces (SWIG `%inline`, all in oeio's registry):

```cpp
PyObject* _bridge_pdb_pairs(OEChem::OEMolBase& mol);        // list[(tag, value)]
std::string _bridge_mmcif_block(OEChem::OEMolBase& mol);    // "" when absent
void _bridge_apply(OEChem::OEMolBase& mol, PyObject* pairs, const std::string& block);
void _bridge_clear(OEChem::OEMolBase& mol);
```

- Python, gated on `_NEEDS_DATA_REATTACH`:
  - `Reader._reattach_cpp_data(mol)` additionally: `pairs = _bridge_pdb_pairs(mol)`; if pairs and `not oechem.OEHasPDBData(mol)`: `oechem.OEAddPDBData(mol, tag, value)` for each; `block = _bridge_mmcif_block(mol)`; if block and `not oechem.OEHasMMCIFData(mol)`: `oechem.OESetMMCIFData(mol, block)`; then `_bridge_clear(mol)`.
  - `Writer.append` (and `append` with grids): before the C++ write, `_bridge_apply(mol, [(p.GetTag(), p.GetValue()) for p in oechem.OEGetPDBDataPairs(mol)], oechem.OEGetMMCIFData(mol) if oechem.OEHasMMCIFData(mol) else "")`; after it (in `finally`), `_bridge_clear(mol)`.
  - mmCIF-token serialization on static builds: `to_*` wraps the `_token` call with apply/clear; `from_*` runs the same re-attach + clear on the result.

**Mirror:** `swig/oeio.i:770-800` (`generic_data_pairs`) and `swig/oeio.i:979-1000` (`_reattach_cpp_data`).

- [ ] **Step 1: Write the failing Python tests** `tests/python/test_mmcif.py` (they run on both builds; on a shared build they pass through the normal path):

```python
"""Tests for oeio's native mmCIF reader/writer from Python."""

from pathlib import Path

from openeye import oechem

import oeio

DATA = Path(__file__).resolve().parents[1] / "data" / "mmcif"


def _pairs(mol):
    return [(p.GetTag(), p.GetValue()) for p in oechem.OEGetPDBDataPairs(mol)]


class TestMmcifRead:
    def test_schrodinger_file_has_seqres_for_chain_r(self):
        with oeio.read(str(DATA / "schrodinger_style.cif")) as reader:
            mol = next(reader)
        seqres = [v for t, v in _pairs(mol) if t == "SEQRES"]
        assert seqres and seqres[0].split()[1] == "R"
        assert oechem.OEHasMMCIFData(mol)

    def test_pdb_read_pairs_visible(self):
        with oeio.read(str(DATA / "1crn.pdb.gz")) as reader:
            mol = next(reader)
        assert any(t == "SEQRES" for t, _ in _pairs(mol))


class TestMmcifWrite:
    def test_python_side_seqres_edit_reaches_file(self, tmp_path):
        with oeio.read(str(DATA / "1crn.pdb.gz")) as reader:
            mol = next(reader)
        oechem.OEDeletePDBData(mol, "SEQRES")
        oechem.OEAddPDBData(mol, "SEQRES", "   1 A    2  THR CYS")
        out = tmp_path / "edited.cif"
        with oeio.write(str(out)) as writer:
            writer.append(mol)
        text = out.read_text()
        assert "_entity_poly_seq" in text
        assert "THR" in text and text.count("_entity_poly_seq.mon_id") == 1
        with oeio.read(str(out)) as reader:
            back = next(reader)
        assert [v for t, v in _pairs(back) if t == "SEQRES"] == ["   1 A    2  THR CYS"]
        # the caller's molecule is unchanged by the write bridge
        assert [v for t, v in _pairs(mol) if t == "SEQRES"] == ["   1 A    2  THR CYS"]

    def test_round_trip_through_cif_preserves_header(self, tmp_path):
        with oeio.read(str(DATA / "3htb.pdb.gz")) as reader:
            mol = next(reader)
        out = tmp_path / "3htb.cif"
        with oeio.write(str(out)) as writer:
            writer.append(mol)
        with oeio.read(str(out)) as reader:
            back = next(reader)
        tags = {t for t, _ in _pairs(back)}
        assert {"HEADER", "COMPND", "SOURCE", "SEQRES", "HELIX", "SHEET", "REVDAT", "JRNL"} <= tags
```

- [ ] **Step 2: Build a static variant for testing** in a second build dir (C++ tests off), then run the Python tests against it:

```bash
cmake --preset default -B build-mmcif-static -DOPENEYE_USE_SHARED=OFF -DOEIO_BUILD_TESTS=OFF -DOPENEYE_ROOT=/Users/johnss51/Support/openeye/lib/openeye/toolkits/2026.1.0/macOS-14-clang++16-universal -DPython3_EXECUTABLE=/Users/johnss51/Applications/micromamba/envs/main/bin/python -DFETCHCONTENT_SOURCE_DIR_CMAKE_OPENEYE=/Users/johnss51/Development/cpp/oeio/build/_deps/cmake_openeye-src -DFETCHCONTENT_SOURCE_DIR_GEMMI=/Users/johnss51/.cache/oeio-deps/gemmi-v0.7.5
rm -f build-mmcif-static/swig/_oeio.so
cmake --build build-mmcif-static --target oeio_python -j
grep OPENEYE_LIBRARY_TYPE python/oeio/_build_info.py
PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_mmcif.py -q
```

Expected before implementing: `OPENEYE_LIBRARY_TYPE = "STATIC"`, and the SEQRES/PDB-pair tests FAIL. (Both build dirs copy into `python/oeio/`; after static testing, rebuild the shared one with `rm -f build-mmcif/swig/_oeio.so && cmake --build build-mmcif --target oeio_python -j` and confirm `_build_info.py` reads `SHARED`.)

- [ ] **Step 3: Implement** the SWIG helpers and Python changes. `_bridge_apply` parses the Python list of 2-tuples of `str`, calls `OEChem::OEClearPDBData(mol)` then `OEChem::OEAddPDBData(mol, tag, value)` for each, and `OEChem::OESetMMCIFData(mol, block)` when non-empty else `OEChem::OEClearMMCIFData(mol)`. `_bridge_clear` calls `OEClearPDBData` and `OEClearMMCIFData`.
- [ ] **Step 4: Run** the static Python tests (Step 2 commands): expected PASS. Rebuild shared, run `PYTHONPATH=python ... -m pytest tests/python -q`: expected PASS (full suite).
- [ ] **Step 5: Commit** (`feat: bridge PDB data and the MMCIF block across registries on static builds`).

### Task 20: Third-party notices, packaging, docs

**Risk tier:** standard — release compliance for MPL-2.0 executable distribution.

**Depends on:** Task 19

**Files:**
- Create: `THIRD_PARTY_NOTICES.txt`, `LICENSES/gemmi-MPL-2.0.txt`, `LICENSES/PEGTL-MIT.txt` (and `LICENSES/fast_float-MIT.txt` if Step 1 finds it included), `tests/python/test_package_notices.py`
- Test artifacts (not committed): a wheel and sdist under `/tmp/claude/oeio-dist`, a throwaway venv at `/tmp/claude/oeio-wheelcheck`
- Modify: `pyproject.toml` (`license-files`), `README.md:15-40`, `CHANGELOG.md`

**Interfaces:**
- Produces: notice files listed in `license-files`, so they appear under the wheel's `.dist-info/licenses/`.

**Mirror:** `pyproject.toml:9-10`.

- [ ] **Step 1: Find every bundled third-party header compiled in.** Run:

```bash
grep -rhoE '#include "(third_party/[^"]+)"' /Users/johnss51/.cache/oeio-deps/gemmi-v0.7.5/include/gemmi/cif.hpp /Users/johnss51/.cache/oeio-deps/gemmi-v0.7.5/include/gemmi/cifdoc.hpp /Users/johnss51/.cache/oeio-deps/gemmi-v0.7.5/include/gemmi/fileutil.hpp /Users/johnss51/.cache/oeio-deps/gemmi-v0.7.5/include/gemmi/numb.hpp 2>/dev/null | sort -u
grep -rh '#include' src/structure/*.cpp | grep gemmi | sort -u
```

List each third-party header reachable from the gemmi headers that `src/structure/*.cpp` includes.

- [ ] **Step 2: Write the failing test** `tests/python/test_package_notices.py`:

```python
"""The distribution must carry third-party notices for compiled-in headers."""

from pathlib import Path

import os
from importlib import metadata

import pytest

ROOT = Path(__file__).resolve().parents[2]


@pytest.mark.skipif(os.environ.get("OEIO_CHECK_INSTALLED") != "1",
                    reason="set OEIO_CHECK_INSTALLED=1 to check an installed wheel")
def test_installed_distribution_carries_notices():
    names = {str(f) for f in metadata.distribution("oeio").files or []}
    for suffix in ("licenses/THIRD_PARTY_NOTICES.txt",
                   "licenses/LICENSES/gemmi-MPL-2.0.txt",
                   "licenses/LICENSES/PEGTL-MIT.txt"):
        assert any(n.endswith(suffix) for n in names), suffix


def test_notice_and_licenses_exist_and_are_packaged():
    notices = (ROOT / "THIRD_PARTY_NOTICES.txt").read_text()
    assert "gemmi" in notices and "v0.7.5" in notices and "MPL-2.0" in notices
    assert "https://github.com/project-gemmi/gemmi" in notices
    assert (ROOT / "LICENSES" / "gemmi-MPL-2.0.txt").exists()
    assert (ROOT / "LICENSES" / "PEGTL-MIT.txt").exists()
    import tomllib
    cfg = tomllib.loads((ROOT / "pyproject.toml").read_text())
    files = cfg["project"]["license-files"]
    assert "THIRD_PARTY_NOTICES.txt" in files
    assert any(f.startswith("LICENSES/") for f in files)
```

- [ ] **Step 3: Run; expected FAIL.**
- [ ] **Step 4: Create the files.** Copy license texts verbatim: `cp /Users/johnss51/.cache/oeio-deps/gemmi-v0.7.5/LICENSE.txt LICENSES/gemmi-MPL-2.0.txt`, `cp /Users/johnss51/.cache/oeio-deps/gemmi-v0.7.5/include/gemmi/third_party/tao/LICENSE LICENSES/PEGTL-MIT.txt` (and the fast_float license from its header comment if Step 1 found it). `THIRD_PARTY_NOTICES.txt`:

```
oeio includes compiled code from the following third-party projects.
oeio's own source code is licensed under the MIT License (see LICENSE).

gemmi v0.7.5 (CIF tokenizer headers: gemmi/cif.hpp and the headers it includes)
  License: Mozilla Public License 2.0 (LICENSES/gemmi-MPL-2.0.txt)
  Source:  https://github.com/project-gemmi/gemmi (tag v0.7.5)
  The MPL-2.0-covered source code is available unmodified at the URL above.

PEGTL (bundled by gemmi under include/gemmi/third_party/tao)
  License: MIT (LICENSES/PEGTL-MIT.txt)
  Source:  https://github.com/taocpp/PEGTL, as bundled in gemmi v0.7.5
```

(Add a fast_float entry if Step 1 found it.) Set `license-files = ["LICENSE", "THIRD_PARTY_NOTICES.txt", "LICENSES/*.txt"]`.

- [ ] **Step 5: Docs.** README format table: change the mmCIF row to `| mmCIF / CIF | .cif, .mmcif | read, write (oeio native; small-molecule CIF reads through OEChem) |` and replace the paragraph sentence about `.mmcif` aliasing with a short description: what the native reader adds (Schrodinger files, PDB data pairs, OEChem MMCIF block), the `format = OEFormat::MMCIF` escape hatch, `conf_test` being ignored, and that PDB -> mmCIF -> PDB is lossless except MASTER/END. CHANGELOG: an `## [Unreleased]` section with `### Added` (native mmCIF reader/writer, `oeio::structure::Structure`, serialization tokens, static-build bridge, third-party notices) and `### Changed` (`.cif`/`.mmcif` no longer go to OEChem by default; writing `.cif` produces mmCIF; `conf_test` ignored for mmCIF).
- [ ] **Step 6: Run** `PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_package_notices.py -q`. Expected: 1 passed, 1 skipped.
- [ ] **Step 7: Build the wheel and sdist and check the installed metadata.** `uv build` uses build isolation, so it downloads `scikit-build-core` and `swig` from PyPI; if the sandbox blocks that download, re-run the same command with network access approved. Run each command on its own:

```bash
uv build --sdist --wheel --out-dir /tmp/claude/oeio-dist -C cmake.define.OPENEYE_ROOT=/Users/johnss51/Support/openeye/lib/openeye/toolkits/2026.1.0/macOS-14-clang++16-universal -C cmake.define.FETCHCONTENT_SOURCE_DIR_CMAKE_OPENEYE=/Users/johnss51/Development/cpp/oeio/build/_deps/cmake_openeye-src -C cmake.define.FETCHCONTENT_SOURCE_DIR_GEMMI=/Users/johnss51/.cache/oeio-deps/gemmi-v0.7.5
/Users/johnss51/Applications/micromamba/envs/main/bin/python -c "import glob, tarfile, zipfile; w = zipfile.ZipFile(glob.glob('/tmp/claude/oeio-dist/*.whl')[0]).namelist(); s = tarfile.open(glob.glob('/tmp/claude/oeio-dist/*.tar.gz')[0]).getnames(); need = ['THIRD_PARTY_NOTICES.txt', 'LICENSES/gemmi-MPL-2.0.txt', 'LICENSES/PEGTL-MIT.txt']; missing = [n for n in need if not any(x.endswith('licenses/' + n) for x in w)] + [n for n in need if not any(x.endswith('/' + n) for x in s)]; print('missing:', missing)"
uv venv /tmp/claude/oeio-wheelcheck --python /Users/johnss51/Applications/micromamba/envs/main/bin/python
uv pip install --python /tmp/claude/oeio-wheelcheck/bin/python pytest
uv pip install --python /tmp/claude/oeio-wheelcheck/bin/python --no-deps /tmp/claude/oeio-dist/oeio-*.whl
OEIO_CHECK_INSTALLED=1 /tmp/claude/oeio-wheelcheck/bin/python -m pytest --noconftest -p no:cacheprovider tests/python/test_package_notices.py -q
```

Expected: `missing: []`, then 2 passed. (`--noconftest` keeps `tests/python/conftest.py`, which imports OpenEye, out of the throwaway venv; `--no-deps` applies only to the oeio wheel, skipping the OpenEye wheel, which the metadata check does not need; pytest installs with its own dependencies.) Delete `/tmp/claude/oeio-dist` and `/tmp/claude/oeio-wheelcheck` afterwards.
- [ ] **Step 8: Commit** (`docs: add third-party notices, packaging and mmCIF documentation`).

### Task 21: Final verification

**Risk tier:** standard — whole-branch acceptance, including the user's original file.

**Depends on:** Task 20

**Files:**
- Modify: none expected (fix defects in their own files if found)

- [ ] **Step 1: Full C++ suite** (shared build): `cmake --build build-mmcif -j && ctest --test-dir build-mmcif --output-on-failure`. Expected: all pass.
- [ ] **Step 2: Full Python suite, shared:** `rm -f build-mmcif/swig/_oeio.so && cmake --build build-mmcif --target oeio_python -j && PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python -q`. Expected: all pass.
- [ ] **Step 3: Full Python suite, static:** rebuild `build-mmcif-static` as in Task 19 Step 2 and run `PYTHONPATH=python ... -m pytest tests/python -q`. Expected: all pass. Then restore the shared `_oeio.so` (Step 2's build command) and confirm `_build_info.py` reads `SHARED`.
- [ ] **Step 4: The user's file (read-only, nothing written into the data directory):**

```bash
PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python - <<'EOF'
import oeio
from openeye import oechem
path = "<the user's private GRPR mmCIF file; path kept outside the repository>"
with oeio.read(path) as reader:
    mol = next(reader)
residues = {(oechem.OEAtomGetResidue(a).GetChainID(), oechem.OEAtomGetResidue(a).GetResidueNumber())
            for a in mol.GetAtoms() if not oechem.OEAtomGetResidue(a).IsHetAtom()}
seqres = [p.GetValue() for p in oechem.OEGetPDBDataPairs(mol) if p.GetTag() == "SEQRES"]
print("atoms", mol.NumAtoms(), "polymer residues", len(residues), "SEQRES lines", len(seqres))
print(seqres[0] if seqres else "NO SEQRES")
EOF
```

Expected: 4104 atoms, 246 polymer residues on chain R, SEQRES lines present for chain R. Report the printed numbers.
- [ ] **Step 5: Leak scan the branch:** `git diff main...HEAD | python3 ~/.claude/scripts/realval-scan.py`. Expected: `hits: 0`.
- [ ] **Step 6: Commit** any fixes (`fix: ...`), each with its test.

## Stage 5: Final-review fixes

The final whole-branch review (2026-12-02) found lossless gaps on PDB files from non-wwPDB writers (Maestro, MOE, Phenix, docking output). The user chose to fix every final-review finding and every deferred minor now. Settled user decisions bind these tasks:

- Item 5: pairs win. When a molecule carries PDB pairs or an MMCIF block, `from_oemol` does not add bond-derived connections to SSBOND/LINK. Bonds still reach mmCIF through `_oeio_bond`. A molecule with no pairs and no block still gets connections from its bonds.
- F1: a `label_asym_id` is one polymer segment if any of its residues is ATOM, so a trailing HETATM cap stays in its chain.
- F2: verify the REMARK 350 `AND CHAINS:` wrapping on a real wwPDB entry with more than 12 chains in one assembly, match it, and add the entry as a fixture.
- F3: keep trusting EntityID and SubChainID when both are set. No change.
- F4: model branched entities as units with their own strand and asym ids, so `_pdbx_entity_branch*` round-trips through mmCIF. Glycans read from PDB stay non-polymer.

One rule holds across the PDB codec: a mapped record whose re-rendering differs from its source line passes through verbatim, as incomplete MTRIX sets already do. Every lossless test compares OEChem's PDB -> PDB with PDB -> oeio mmCIF -> PDB, using `expect_lossless_text` in `tests/cpp/structure/test_roundtrip.cpp:157-167`. Synthetic inputs are small PDB texts in the style of each writer, written inline in the test file. Never copy a user data file into the repository.

### Task 23: Chains, segments, TER and titles from non-wwPDB files

**Risk tier:** high — the user's lossless requirement; atom records change today.

**Depends on:** Task 21, Task 22

**Files:**
- Modify: `src/structure/mmcif_write.cpp`, `src/structure/mmcif_read.cpp`, `src/structure/oemol_to.cpp`, `src/structure/oemol_from.cpp`, `src/mmcif_handler.cpp`, `src/serialize.cpp`, `src/structure/mmcif_write_meta.cpp`, `src/structure/mmcif_read_meta.cpp`, `include/oeio/structure/structure.h`, `src/structure/structure.cpp`
- Test: `tests/cpp/structure/test_roundtrip.cpp`, `tests/cpp/structure/test_mmcif_read.cpp`, `tests/cpp/structure/test_oemol_to.cpp`

**Interfaces:**
- Consumes: `expect_lossless_text`, `Metadata` private flags and the `_oeio_structure` writer pattern (written only when the model differs from what the reader derives).
- Produces: no new public functions. Any new Metadata field is compared in structures_equal and carried in the private structure category only when needed.

Items:
1. Final review Critical 1: blank chain IDs come back as invented IDs. `mmcif_write.cpp:326-327` writes an empty `auth_asym_id` as `?`, and `auth_or_label` in `mmcif_read.cpp:192-196,265` then falls back to `label_asym_id`. Write an empty chain as `''`. Fall back to the label column only when the auth column is absent or null (`?`/`.`), using `Table::raw` with `is_null`.
2. Final minor 8 (open item 2): keep TER position and serial for non-wwPDB layouts. Today segments are re-derived from `label_asym_id` (`mmcif_read.cpp:168-179`), and a Phenix TER after `ZN B3999` moves to after `ASP B 428`.
3. F1 segment rule (replaces the Task 10 plan rule for blocks without `_entity`): a `label_asym_id` is one polymer segment if any of its residues is ATOM.
4. Final review Important 6: carry the molecule title. Today `title_for` (`oemol_to.cpp:317-330`) ends at `block_name`. A molecule titled `My protein (prepared) v2` reads back as `My_protein__prepared__v2`, and a PDB with pairs but no COMPND/TITLE (Phenix `real_space_refine` output) reads back titled `molecule`, so OEChem's PDB writer adds `COMPND molecule`. Write a private title item only when `title_for` would not reproduce the title, and stop falling back to the block name for records that carry pairs.

- [ ] **Step 1: Write the failing tests** in `test_roundtrip.cpp`:
  - `Roundtrip.Lossless_BlankChainIds`: ATOM records for ALA and a HETATM LIG, both with a blank chain id, and no TER between them.
  - `Roundtrip.Lossless_BlankChainLigandWithHetAbsent`: the MOE pattern, a blank-chain ligand with no HET record.
  - `Roundtrip.Lossless_PhenixTerAfterHetatm`: chain B protein, then `HETATM ZN B3999`, then TER.
  - `Roundtrip.Lossless_HetatmCapStaysInChain`: an ATOM chain ending in an NME HETATM cap, then TER.
  - `Roundtrip.Lossless_PairsWithoutCompndOrTitle`: CRYST1 and atoms only.
  - `MmcifRead.SegmentByLabelAsymWhenAnyResidueIsAtom`: the F1 rule on a block without `_entity`.
  - `ToOEMol.TitleSurvivesMmcifWhenNotDerivable`: a molecule with no PDB data titled `My protein (prepared) v2` keeps its title through write and read.
- [ ] **Step 2: Run** `cmake --build build-mmcif -j 8 && build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.*:MmcifRead*.*:ToOEMol.*:FromOEMol.*'`. Expected: the new tests FAIL.
- [ ] **Step 3: Implement** items 1-4, keeping every existing test green. The six wwPDB fixtures must still write no `_oeio_` items.
- [ ] **Step 4: Run** the Step 2 command, then `ctest --test-dir build-mmcif --output-on-failure`. Expected: all pass.
- [ ] **Step 5: Commit** (`fix: keep blank chains, TER placement and titles through mmCIF`).

### Task 24: PDB codec passes through what it cannot re-render

**Risk tier:** high — the user's lossless requirement across the PDB-record codec.

**Depends on:** Task 23

**Files:**
- Modify: `src/structure/pdb_records.cpp`, `src/structure/pdb_records_het.cpp`, `src/structure/pdb_records_crystal.cpp`, `src/structure/pdb_records_entity.cpp`, `src/structure/pdb_records_assembly.cpp` (or wherever REMARK 350 lives), `src/structure/pdb_records_annot.cpp`, `src/structure/pdb_format.cpp`, `include/oeio/structure/structure.h`, `src/structure/structure.cpp`, `src/structure/mmcif_write*.cpp`, `src/structure/mmcif_read_meta.cpp`, `src/structure/mmcif_carriers.cpp`
- Test: `tests/cpp/structure/test_roundtrip.cpp`, `tests/cpp/structure/test_pdb_records_*.cpp`; add `tests/data/mmcif/<id>.pdb.gz` for F2

**Interfaces:**
- Consumes: the passthrough machinery (`Structure::extra_pdb_records`, `extra_pdb_positions`, `_oeio_pdb_record`) and the Task 22 private-carrier pattern.
- Produces: one codec rule, written once and used by every family: a mapped record whose re-rendering differs from its source line passes through verbatim, and its decoded twin is not emitted.

Items:
1. Final review Important 2: HEADER and CRYST1 are decoded without a re-render check (`pdb_records.cpp:258-262,282-290`, `pdb_records_crystal.cpp:56-60,100-108`). Maestro `P1PK0` becomes `P1PK`; MOE `IL2-CD25` becomes `IL2-` and `NSD2 - M` becomes `NSD2`; `1ZMV_-_p` becomes `1ZMV`; a `2007-08-20` date is lost; a Phenix CRYST1 without Z gains ` 1`.
2. Final review Important 3: HETNAM/HETSYN continuation lines lose column 16 (`pdb_records_het.cpp:225,340`). Maestro writes continuation text from column 16, so `pyrazol-4-yl` becomes `pyrazo -4-yl`. Pass the group through when column 16 of a continuation is not blank. The FORMUL call (columns 19/20) has the same pattern.
3. Final review Important 4: HET atom counts of alt-loc het groups are regenerated from kept atoms (`pdb_records_het.cpp:260-265,311-322`). A GOL with A/B conformers turns `12` into `6`. Carry the source count when it differs from the derived one, using the Task 22 private-carrier pattern.
4. Final minor 7 (open item 1): keep the source HET record order (Maestro IFD swaps `HET ZN`/`HET LIG`).
5. F2: find a real wwPDB entry whose REMARK 350 lists more than 12 chains on one `AND CHAINS:` group. Download it from files.wwpdb.org or RCSB; network access is needed, so approve the host for that one command. Match its wrapping in the writer and add it as a gzipped fixture with a codec round-trip test.
6. Deferred minors in the codec (from the per-task reviews; fix each and add a test):
   - Task 2: `wrap_at_commas` emits a single author longer than 69/70 columns past column 80 (`pdb_records.cpp:121`). `pdb_date_to_iso`/`iso_to_pdb_date` accept impossible days such as 31-FEB and 00-JAN.
   - Task 3: `to_double`/`to_int` use atof/atoi, so a malformed CRYST1 field parses as 0. Passthrough extras of a shared rank re-emit after mapped rows. An MTRIX given-flag on only some rows does not round-trip.
   - Task 4: `wrap_words` collapses internal multi-space runs in COMPND/SOURCE values, and hard-split unspaced words gain a space at the join.
   - Task 5: the SEQRES writer truncates component ids longer than 3 characters and multi-character chain ids. Pass such entities through instead. Add a test for a SEQRES block of 3+ lines.
   - Task 6: a malformed HET naming a real residue passes through and is also regenerated. Derived FORMUL numbers can collide with non-polymer entity ids when entity data is partial, and continuation numbers are not checked.
   - Task 7: re-reading a Structure whose second LINK/SSBOND group is unreproducible leaves the first read's connection next to the passthrough record. `same_partner` ignores residue name/type.
   - Task 8: multi-assembly entries whose BIOMT serials repeat with different matrices pass REMARK 350 through, so give them typed `_pdbx_struct_assembly*`. ABSA/SSA are printed `%.0f`, so fractional values pass the group through. mmCIF assembly properties other than ABSA/SSA/MORE are dropped by the 350 writer. The unresolved-operator warning lists a repeated id twice.
   - Task 11: COMPND SYNONYM takes only the first `_entity_name_com` row. Non-numeric values of held numeric items are replaced by defaults.
   - Task 16: undecoded records of a mapped family move after the regenerated ones.
   - Task 22: a COMPND CHAIN token in a listed non-standard list overrides an `Entity::strand_ids` edit. A MOLECULE-token-only edit on an mmCIF-read Structure is lost through mmCIF. Literal `.`/`?` token values read back as placeholders.
   - Task 22: an edit to the water component's formula alone does not end `water_formul_absent` suppression.

- [ ] **Step 1: Write the failing tests:**
  - Lossless tests per item, in `test_roundtrip.cpp`: `Lossless_MaestroHeader`, `Lossless_MoeHeader`, `Lossless_IsoDateHeader`, `Lossless_PhenixCryst1NoZ`, `Lossless_MaestroHetnamColumn16`, `Lossless_AltLocLigandHetCount`, `Lossless_HetOrderKept`, `Lossless_AndChainsOver12` (the F2 fixture).
  - Unit tests in the matching `test_pdb_records_*.cpp` for every item under 6.
- [ ] **Step 2: Run** `cmake --build build-mmcif -j 8 && build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.*:Pdb*.*:MmcifMeta.*:MmcifWrite*.*'`. Expected: the new tests FAIL.
- [ ] **Step 3: Implement** the re-render rule and the items, keeping every existing test green. The six wwPDB fixtures must still write no `_oeio_` items.
- [ ] **Step 4: Run** the Step 2 command, then `ctest --test-dir build-mmcif --output-on-failure`. Expected: all pass.
- [ ] **Step 5: Commit** (`fix: pass through PDB records the codec cannot re-render`). Several commits are fine.

### Task 25: OEMol bridge connections, branched entities and residue grouping

**Risk tier:** high — the OEMol write bridge decides what the writer persists.

**Depends on:** Task 24

**Files:**
- Modify: `src/structure/oemol_from.cpp`, `src/structure/oemol_to.cpp`, `src/structure/mmcif_read.cpp`, `src/structure/mmcif_write.cpp`, `src/structure/mmcif_read_meta.cpp`, `src/structure/mmcif_write_meta.cpp`, `include/oeio/structure/structure.h`, `src/structure/structure.cpp`
- Test: `tests/cpp/structure/test_oemol_from.cpp`, `tests/cpp/structure/test_oemol_to.cpp`, `tests/cpp/structure/test_roundtrip.cpp`

Items:
1. Final review Important 5, settled as "pairs win": `oemol_from.cpp:263-292,312-325` merges bond-derived connections into the PDB view even when pairs exist. A disulfide with no SSBOND record gains `SSBOND 1 CYS A 1 CYS A 10 ... 2.04`, Maestro NME caps gain `LINK C THR A 680 N NME A 1`, and mmCIF -> mmCIF on an assembly file gains an SSBOND. When pairs or an MMCIF block exist, add no bond-derived connections. When neither exists, keep deriving them.
2. F4: model branched entities (entity type `branched`) as units with their own strand/asym ids, so `_pdbx_entity_branch`, `_pdbx_entity_branch_list`, `_pdbx_entity_branch_link` and `_pdbx_branch_scheme` round-trip through mmCIF -> OEMol -> mmCIF. Glycans read from PDB stay non-polymer. Add a small branched fixture: write it inline in the test, modelled on a real wwPDB glycoprotein block, with no network needed.
3. Deferred minors:
   - Task 13: partner label atom ids resolve against models[0] only. Label indexes are built for every model even with no connections. Author-name lookup runs first, so a later model reusing a model-0 author name for a different label atom bonds that atom.
   - Task 15: same-key residues that are not adjacent merge (OpenEye grouping). Mixed explicit and fallback serials can duplicate `_atom_site` ids. The `polymer[ci][ri]` guard is redundant.
   - Task 16: `header_of` clears all templates, though only non-polymer ones are regenerated.

- [ ] **Step 1: Write the failing tests:**
  - `Roundtrip.Lossless_UnlistedDisulfide`
  - `Roundtrip.Lossless_MaestroNmeCap`
  - `FromOEMol.NoPairsStillDerivesConnections`
  - `Roundtrip.MmcifToMmcif_Branched` (the branched categories are equal after the round trip)
  - A unit test per deferred item
- [ ] **Step 2: Run** `cmake --build build-mmcif -j 8 && build-mmcif/tests/cpp/oeio_tests --gtest_filter='Roundtrip.*:FromOEMol.*:ToOEMol.*:MmcifRead*.*:MmcifWrite*.*'`. Expected: the new tests FAIL.
- [ ] **Step 3: Implement.** Keep every existing test green.
- [ ] **Step 4: Run** the Step 2 command, then `ctest --test-dir build-mmcif --output-on-failure`. Expected: all pass.
- [ ] **Step 5: Commit** (`fix: pairs win over bond-derived connections; model branched entities`).

### Task 26: mmCIF writer and carrier edge cases

**Risk tier:** high — durable-record writer output validity.

**Depends on:** Task 25

**Files:**
- Modify: `src/structure/mmcif_write.cpp`, `src/structure/mmcif_write_meta.cpp`, `src/structure/mmcif_read_meta.cpp`, `src/structure/mmcif_carriers.cpp`, `src/structure/mmcif_carriers.h`, `src/structure/cif_table.cpp`
- Test: `tests/cpp/structure/test_mmcif_write.cpp`, `tests/cpp/structure/test_mmcif_read_meta.cpp`, `tests/cpp/structure/test_roundtrip.cpp`

Items:
1. Final minor 10 (open item 4): `make_block_name` (`mmcif_write.cpp:668-678`) checks uniqueness case-sensitively, but CIF block codes are case-insensitive. Make it case-insensitive.
2. Deferred Task 17 performance item: `make_block_name` is quadratic in repeated titles (20000 same-title molecules take 22.5 s, against 2.1 s with distinct titles). Make it linear, for example with a next-suffix counter per base name.
3. Deferred Task 12 items:
   - Tokens over CIF 1.1's 2048-character line limit are written bare (a huge `asym_id_list`). Write long tokens as text fields.
   - Quoted `'?'`/`'.'` strings read as null markers (`Table::raw`) and come back bare. Keep quoted literals distinct from nulls.
   - Regenerated-key collisions (assembly_gen rows whose label asyms share one author chain, duplicate `_exptl` methods) overwrite filed raw values. Keep such rows whole in `extra_rows`.
   - A null `_struct_ref.id` gets an unpredictable writer id. A source row without a `pdbx_src_id` column re-reads as source_id `1`.
   - Editing an identity field drops that row's extras. Deleting the first of two identical elements hands its extras to the second. Ids that matched their position are renumbered after a deletion.
4. Deferred Task 11 item: duplicate-key `_struct_site`, `_struct_sheet`, `_entity` and `_chem_comp` rows.
5. Deferred Task 22 item: `derived_compnd`/`derived_source` (`mmcif_write_meta.cpp`) duplicate the reader's token derivation (`mmcif_read_meta.cpp`). Share one derivation, as `derived_formul_numbers` does.

- [ ] **Step 1: Write the failing tests:**
  - `MmcifWrite.BlockNamesUniqueIgnoringCase`
  - `MmcifWrite.BlockNameLinearForRepeatedTitles`: 20000 names in under 1 s on this machine.
  - `MmcifWrite.LongTokenWrittenAsTextField`: the output re-parses through gemmi.
  - `MmcifRead.QuotedQuestionMarkIsNotNull`
  - A unit test per remaining item
- [ ] **Step 2: Run** `cmake --build build-mmcif -j 8 && build-mmcif/tests/cpp/oeio_tests --gtest_filter='Mmcif*.*:CifQuote.*:Roundtrip.*'`. Expected: the new tests FAIL.
- [ ] **Step 3: Implement.** Keep every existing test green. The six wwPDB fixtures must still write no `_oeio_` items.
- [ ] **Step 4: Run** the Step 2 command, then `ctest --test-dir build-mmcif --output-on-failure`. Expected: all pass.
- [ ] **Step 5: Commit** (`fix: valid block names, long tokens and keyed rows in mmCIF output`).

### Task 27: Integration behavior

**Risk tier:** high — file handlers, the pipeline and the static-build bridge.

**Depends on:** Task 26

**Files:**
- Modify: `src/oechem_handler.cpp`, `src/oechem_internal.h`, `src/mmcif_handler.cpp`, `src/pipeline.cpp`, `include/oeio/structure/mmcif.h`, `src/structure/mmcif_read.cpp`, `src/serialize.cpp`, `swig/oeio.i`, `python/oeio/__init__.py`, `README.md`
- Test: `tests/cpp/test_mmcif_handler.cpp`, `tests/cpp/test_oechem_handler.cpp`, `tests/cpp/test_pipeline.cpp` (or the existing pipeline test file), `tests/cpp/test_serialize.cpp`, `tests/python/test_mmcif.py`

Items (deferred from Tasks 17-20):
1. The OEChem source and sink open quietly whenever `cfg.format != 0`. Narrow this to a flag that only `make_oechem_source`/`make_oechem_sink` set when called from `MmcifHandler`.
2. Pipeline `operator|` discards `Writer::append` returning false. Count the rejected records and emit one summary warning after the writer closes (`OESystem::OEThrow.Warning`, "oeio: N of M records were not written to <path>"). Do not throw.
3. The explicit-format delegation path of `MmcifHandler` hands `.gz` files to OEPlatform, which is silent on truncation. Verify gzip integrity with `gunzip` before delegating, and raise a FormatError at open on failure.
4. Move the `gunzip` declaration out of the public `include/oeio/structure/mmcif.h` into an internal header under `src/`.
5. Static bridge: any Python-side edit makes the write use Python's whole copy, so an untouched non-UTF-8 HEADER byte becomes U+FFFD. Merge per pair: for each Python pair whose normalized text equals the normalized kept C++ pair, write the kept C++ bytes.
6. Tests:
   - `FileSizeLimit` checks the `getrlimit`/`setrlimit`/`signal` results and skips with a message if they fail.
   - `GzipCutAtBlockBoundaryIsFormatErrorAtOpen` no longer pins OEPlatform's silent truncation with `EXPECT_EQ`; record it as context instead.
   - The `read_text_gz` test helper doc says it decompresses but returns raw bytes. Make the doc and the behavior agree.
   - mmCIF-token write `FormatError` propagation gets C++ and Python tests.
   - `MmcifBlockErrorReturnsFalse` asserts `NumAtoms() == 0`.
   - A static test asserts the C++ side is empty after a write of an ordinary molecule.
7. README "Building from source": document that building needs `openeye-toolkits` in the build environment (or `OPENEYE_ROOT`), and that `uv build` needs `--python` with a supported interpreter. Do not change `build-system.requires`.

- [ ] **Step 1: Write the failing tests** for items 1-6.
- [ ] **Step 2: Run:** `cmake --build build-mmcif -j 8 && build-mmcif/tests/cpp/oeio_tests --gtest_filter='MmcifHandler*.*:OEChemHandler*.*:*Pipeline*.*:Serialize*.*'`, then the static Python set from Task 19 Step 2 (`tests/python/test_mmcif.py tests/python/test_serialize.py`). Expected: the new tests FAIL.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run:**
  - the Step 2 commands;
  - `ctest --test-dir build-mmcif --output-on-failure`;
  - the shared full Python suite (`rm -f build-mmcif/swig/_oeio.so && cmake --build build-mmcif --target oeio_python -j 8 && PYTHONPATH=python /Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python -q`).

  Expected: all pass. Leave the shared `_oeio.so` in `python/oeio/`.
- [ ] **Step 5: Commit** (`fix: narrow quiet opens, report rejected pipeline records, merge static pairs`).

### Task 28: Test coverage, spec text and docs

**Risk tier:** standard — tests and documents; no behavior change except helper de-duplication.

**Depends on:** Task 27

**Files:**
- Modify: test files under `tests/cpp/structure/`, `tests/cpp/support/fixtures.cpp`, `src/structure/*.cpp` (helper de-duplication only), `docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md`, `README.md`, `CHANGELOG.md`

Items:
1. Deferred test gaps and duplication:
   - Task 2: the comparator's `drop_space_after_commas` is also applied to KEYWDS; limit it to AUTHOR.
   - Task 5: `pdb_records_entity.cpp` holds two families in 607 lines; split only if that is clean.
   - Task 9: `trim_tag` is duplicated in `test_pdb_records_fixtures.cpp`. The Interleaved test does not assert that USER precedes REMARK 2 in the input.
   - Task 10: test gaps for the non-numeric id serial fallback, case-only duplicates, `label_seq_id` `.`, and the FormatError line number. `lower()` is duplicated in `cif_table.cpp`/`mmcif_read.cpp`.
   - Task 11: `same_residue` and `lower` are duplicated.
   - Task 13: the metalc row-count test keys on the connection id prefix.
   - Task 16: the raw comparison ignores row keys of owned categories; there is no fixture-level default-flavor metadata check; `atoms_survive` skips chain, element and het.
   - Task 6: no test covers a multi-line FORMUL.
   - Task 18/19: the deliberate OEThrow warnings in failure tests print to stderr. Capture them as the handler tests do.
2. Open item 12: update the spec text to match the plan's Correction paragraphs and the controller adjudications. That covers sections 5.3, 5.4, 5.5, 7.1 (pairs win) and 7.2, the F1/F4 rules, and every private `_oeio_` item and `_oeio_structure` flag the code writes, each with when it is written.
3. Open item 3: reword the README and CHANGELOG lossless claim to say exactly what is lossless after Tasks 23-27: everything except MASTER/END and ANISOU (spec 11). Add the Stage 5 changes to the CHANGELOG.
4. Open item 5 was done by the plan amendment that added this stage: the private path in Task 21 Step 4 is redacted. Check that no file under `docs/` names a path inside the user's private data directory.

- [ ] **Step 1:** add the missing tests (items 1) and confirm each new test can fail by breaking its target temporarily.
- [ ] **Step 2:** de-duplicate the helpers, then run `ctest --test-dir build-mmcif --output-on-failure`. Expected: all pass.
- [ ] **Step 3:** update the spec, README and CHANGELOG (items 2-3).
- [ ] **Step 4: Run** `ctest --test-dir build-mmcif --output-on-failure` and the shared full Python suite. Expected: all pass.
- [ ] **Step 5: Commit** (`test: close coverage gaps; docs: spec, README and CHANGELOG match the build`).
