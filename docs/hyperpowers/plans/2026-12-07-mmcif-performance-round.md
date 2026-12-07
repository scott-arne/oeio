# mmCIF Performance Round Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. A correction added during execution that alters one of the spec's decisions names it: `Correction (<date>), decision <N> (<title>):`.

**Spec:** docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md (section 10.7 and Decisions 33-34)

**Goal:** Make oeio's mmCIF reading and writing faster in four places found by profiling, with every output byte unchanged.

**Architecture:** Task 1 builds a byte-identity capture tool and a timing driver outside the repository and records the 0.7.5 baseline. Tasks 2-5 each make one change and must reproduce that capture exactly: `find_table` matches tags in place (`cif_table.cpp`); connection ids are counted in one pass (`mmcif_carriers.cpp`, `mmcif_read_meta.cpp`, `mmcif_write_meta.cpp`); `Table` cells skip redundant string copies and the `_atom_site` loop resolves its columns once (`cif_table.h/.cpp`, `mmcif_read.cpp`); the writer builds tag strings once and checks repeated serials by sorting (`mmcif_write.cpp`). Task 6 re-measures, records the result and runs every suite.

**Tech Stack:** C++17, OpenEye OEChem, gemmi (CIF tokenizer), GoogleTest, CMake/Ninja, Python 3 (pytest, and a small median script).

## Global Constraints

- Decision 33 (spec 10.7): every task reproduces, byte for byte, the capture of Task 1: the written mmCIF of `read_block` -> `write_mmcif_block` and of `to_oemol` -> `from_oemol` -> `write_mmcif_block`, the MMCIF block text, title and PDB pairs `to_oemol` attaches, and the atom and bond lists. `diff -r "$PERF_DIR/baseline" "$PERF_DIR/after"` must print nothing.
- OEChem perception steps and their order (spec 5.4) are not touched. No change to number formats (`snprintf` stays), to the order of written categories or rows, or to when the block is written (assembled in full first).
- Error messages the changed code can raise stay word for word: `not a number`, `not an integer` (Table), `coordinate is null` (`required_coordinate`), `non-finite` (writer). The duplicate-item check is not touched.
- Existing tests are not changed. New tests are added only where each task says.
- C++ naming: classes and structs `PascalCase`, free functions `lower_snake_case`, constants `CAPITAL_SNAKE_CASE`, variables and fields `lower_snake_case`; doc comments in the file's existing `///` style; comments explain why.
- No tracked file may contain an absolute home-directory path. Paths outside the repository use the stand-ins of spec 10.2 and 10.7. The controller supplies these environment values in each dispatch; never write their values into a tracked file:
  - `OPENEYE_ROOT`, `PYTHON`, `CMAKE_ARGS` (as in earlier rounds);
  - `PERF_DIR`: the cache directory for the capture tool, driver, corpus list, baseline and results (spec `<perf-dir>`);
  - `PUB_DATA`: the local data directory holding `5fqd.cif` and `6xk9.cif` (spec `<pub-data>`).
- Never stage `examples/01-Introduction.ipynb`. Never run `git add -A` or `git add .`; stage named paths only.
- Before every commit, run `git diff --cached | python3 ~/.claude/scripts/realval-scan.py` and expect `hits: 0`. Commit messages are plain conventional-commit lines with no trailers (no `Co-Authored-By`, no attribution).
- Build and test from the repository root. The per-task build is `build-prof` (Release with `-O3 -g`, tests on, Python off). If `build-prof/CMakeCache.txt` is missing, configure it with:
  `cmake -S . -B build-prof -G Ninja -DCMAKE_BUILD_TYPE=Release "-DCMAKE_CXX_FLAGS_RELEASE=-O3 -DNDEBUG -g" -DOPENEYE_USE_SHARED=ON -DOEIO_BUILD_PYTHON=OFF -DOEIO_BUILD_TESTS=ON -DOPENEYE_ROOT="$OPENEYE_ROOT" -DPython3_EXECUTABLE="$PYTHON" $CMAKE_ARGS`
  - build: `cmake --build build-prof -j` (if test discovery times out and deletes `oeio_tests`, rebuild once);
  - focused tests: `build-prof/tests/cpp/oeio_tests --gtest_filter='<pattern>'`;
  - C++ suite: `ctest --test-dir build-prof --output-on-failure`.
- The corpus check, run after the C++ suite in every code task:
  ```bash
  bash "$PERF_DIR/build.sh" "$PWD" build-prof "$PERF_DIR/capture.cpp" "$PERF_DIR/capture"
  rm -rf "$PERF_DIR/after"
  "$PERF_DIR/capture" "$PERF_DIR/after" $(cat "$PERF_DIR/corpus.txt")
  diff -r "$PERF_DIR/baseline" "$PERF_DIR/after" && echo CORPUS-IDENTICAL
  ```
  Expected: `CORPUS-IDENTICAL` and no other output from `diff`. Any difference is a failure of the task, not something to accept.
- Builds and the corpus capture take minutes: use a 600000 ms tool timeout.
- An existing test whose result changes is a failure to report by name, never something to update.
- **Merge-expected files:** `CHANGELOG.md`, `docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md`

## Grounding

- Category lookup: `src/structure/cif_table.cpp:110-130` (`find_table`, the `add` lambda comparing `lower(tag)` against `prefix`); `src/structure/pdb_format.cpp:49-53` (`lower`: `std::tolower` on `unsigned char`).
- Cell access: `src/structure/cif_table.cpp:17-35` (`cell`, `cell_of`), 44-90 (`has`, `raw`, `str`, `num`, `integer`); `src/structure/cif_table.h:33-56` (`Table`); `src/structure/structure.cpp:32-41` (`raw_from_text`, `text_from_raw`); gemmi `as_string` in `<deps-cache>/gemmi-v0.7.5/include/gemmi/cifdoc.hpp:80-90`.
- `_atom_site` loop: `src/structure/mmcif_read.cpp:104-110` (`required_coordinate`), 173-177 (`auth_or_label`), 251-355 (`convert_block`, row loop from 278).
- Connection ids: `src/structure/mmcif_carriers.cpp:300-306` (`conn_id`), `src/structure/mmcif_carriers.h:131`; `src/structure/mmcif_read_meta.cpp:1256-1282` (`read_connections`, `conn_id(s.connections, s.connections.size() - 1)` at 1280); `src/structure/mmcif_write_meta.cpp:609-622` (`conn_rows`).
- Writer: `src/structure/mmcif_write.cpp:181-226` (`build_table`), 609-611 (`name_token`), 616-628 (`written_ids`), 630-690 (`write_atom_site`).
- Test shape: `tests/cpp/structure/test_mmcif_write.cpp:79-84` (parse text with `gemmi::cif::read_memory`), 780-826 (`minimal_with_bonds`, `OeioBondStaysUnambiguousWithRepeatedSerials`); `tests/cpp/structure/test_mmcif_read_meta.cpp:18-23` (internal-header includes); `tests/cpp/CMakeLists.txt:11-38` (test source list).
- Error handling: none new. Every changed accessor keeps today's `BlockError` text.
- Timing driver: none in the repository (`benchmarks/` uses Google Benchmark, which this round does not build); Task 1 writes it outside the repository.

---

### Task 1: Capture tool, timing driver and the 0.7.5 baseline

**Risk tier:** high — creates the capture tool whose output every later task's byte-identity check trusts; no library code changes

**Depends on:** none

**Files:**
- Create (outside the repository, untracked): `$PERF_DIR/build.sh`, `$PERF_DIR/capture.cpp`, `$PERF_DIR/driver.cpp`, `$PERF_DIR/median.py`, `$PERF_DIR/corpus.txt`, `$PERF_DIR/baseline/`, `$PERF_DIR/timing-baseline.txt`
- Modify: `docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md` (section 10.7: add the baseline medians)

**Interfaces:**
- Produces: `bash "$PERF_DIR/build.sh" <repo> <build-dir> <source.cpp> <output>` (compiles a tool against `<build-dir>/liboeio.a`); `"$PERF_DIR/capture" <out-dir> <file>...`; `"$PERF_DIR/driver" phases <file> <reps>` (one line per repetition: `read_text <ms> | parse <ms> | read_block <ms> | to_oemol <ms> | from_oemol <ms> | write_block <ms>`); `python3 "$PERF_DIR/median.py" <driver output file>` (prints the median of each phase); `$PERF_DIR/corpus.txt` (one absolute path per line).

- [ ] **Step 1: Confirm the code is 0.7.5's**

Run: `git diff --stat aa16ce5 HEAD -- src include tests CMakeLists.txt`
Expected: no output (only documentation changed since the release).

- [ ] **Step 2: Write the corpus list and check every file exists**

```bash
mkdir -p "$PERF_DIR"
{
  for f in 1a14 1aho 1bna 1crn 1l2y 2buk 3htb; do echo "$PWD/tests/data/mmcif/$f.cif.gz"; done
  echo "$PWD/tests/data/mmcif/schrodinger_style.cif"
  echo "$(cd .. && pwd)/ChimeraX/testdata/1vqn.cif"
  echo "$PUB_DATA/5fqd.cif"
  echo "$PUB_DATA/6xk9.cif"
  echo "$(cd .. && pwd)/oeselect/tests/assets/9Q03.cif"
} > "$PERF_DIR/corpus.txt"
while read -r f; do test -f "$f" || echo "MISSING $f"; done < "$PERF_DIR/corpus.txt"
```

Expected: no `MISSING` line (12 paths). A missing file is a plan conflict: stop and report it (spec 10.7 assumption).

- [ ] **Step 3: Write the build script**

`$PERF_DIR/build.sh`:

```bash
#!/usr/bin/env bash
# Compiles a throwaway tool against a configured oeio build tree, linking the
# same OpenEye libraries the test binary links.
# Usage: build.sh <repo> <build-dir> <source.cpp> <output>
set -euo pipefail
repo=$1; build=$2; src=$3; out=$4
cmake --build "$build" --target oeio >/dev/null
link=$(ninja -C "$build" -t commands tests/cpp/oeio_tests | tail -1)
libs=$(printf '%s\n' $link | grep -E '\.dylib$|\.so(\.[0-9]+)*$|^-Wl,-rpath|\.tbd$' | tr '\n' ' ')
c++ -O3 -DNDEBUG -g -std=gnu++17 -I"$repo/include" -isystem "$OPENEYE_ROOT/include" \
    "$src" -o "$out" "$build/liboeio.a" $libs
```

- [ ] **Step 4: Write the capture tool**

`$PERF_DIR/capture.cpp`:

```cpp
// Byte-identity capture for the oeio performance round (spec 10.7).
// For each input file writes <out>/<file name>/ with the outputs the round
// must keep unchanged.
#include <cstdio>
#include <exception>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>

#include <oechem.h>

#include "oeio/structure/mmcif.h"
#include "oeio/structure/mmcif_write.h"
#include "oeio/structure/oemol_bridge.h"

namespace fs = std::filesystem;
using namespace oeio::structure;

namespace {

void put(const fs::path& p, const std::string& text) {
    std::ofstream f(p, std::ios::binary);
    f << text;
}

std::string full(double v) {
    char b[64];
    std::snprintf(b, sizeof b, "%.17g", v);
    return b;
}

void capture(const std::string& path, const fs::path& dir) {
    const Structure s = MmcifDocument(read_text_file(path), path).read_block(0);
    std::ostringstream structure;
    write_mmcif_block(s, structure);
    put(dir / "structure.cif", structure.str());

    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    put(dir / "mmcif_block.cif", OEChem::OEGetMMCIFData(mol));
    put(dir / "title.txt", mol.GetTitle());
    std::ostringstream pairs;
    for (OESystem::OEIter<OEChem::OEPDBDataPair> p = OEChem::OEGetPDBDataPairs(mol); p; ++p)
        pairs << p->GetTag() << '\t' << p->GetValue() << '\n';
    put(dir / "pdb_pairs.txt", pairs.str());

    std::ostringstream atoms;
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        const OEChem::OEResidue r = OEChem::OEAtomGetResidue(a);
        double xyz[3];
        mol.GetCoords(a, xyz);
        atoms << a->GetName() << '\t' << OEChem::OEGetAtomicSymbol(a->GetAtomicNum()) << '\t'
              << a->GetFormalCharge() << '\t' << r.GetName() << '\t' << r.GetChainID() << '\t'
              << r.GetResidueNumber() << '\t' << r.GetInsertCode() << '\t' << r.GetSubChainID() << '\t'
              << r.GetEntityID() << '\t' << r.GetSequenceID() << '\t' << full(xyz[0]) << '\t'
              << full(xyz[1]) << '\t' << full(xyz[2]) << '\n';
    }
    put(dir / "atoms.txt", atoms.str());
    std::ostringstream bonds;
    for (OESystem::OEIter<OEChem::OEBondBase> b = mol.GetBonds(); b; ++b)
        bonds << b->GetBgnIdx() << '\t' << b->GetEndIdx() << '\t' << b->GetOrder() << '\n';
    put(dir / "bonds.txt", bonds.str());

    std::ostringstream roundtrip;
    write_mmcif_block(from_oemol(mol), roundtrip);
    put(dir / "roundtrip.cif", roundtrip.str());
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 3) {
        std::fprintf(stderr, "usage: capture <out-dir> <file>...\n");
        return 2;
    }
    const fs::path out = argv[1];
    for (int i = 2; i < argc; ++i) {
        const fs::path dir = out / fs::path(argv[i]).filename();
        fs::create_directories(dir);
        try {
            capture(argv[i], dir);
        } catch (const std::exception& e) {
            put(dir / "error.txt", e.what());
        }
    }
    return 0;
}
```

- [ ] **Step 5: Write the timing driver and the median script**

`$PERF_DIR/driver.cpp`:

```cpp
// Phase timings for the oeio performance round (spec 10.7).
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <sstream>
#include <string>

#include <oechem.h>

#include "oeio/structure/mmcif.h"
#include "oeio/structure/mmcif_write.h"
#include "oeio/structure/oemol_bridge.h"

using clk = std::chrono::steady_clock;

static double ms(clk::time_point a, clk::time_point b) {
    return std::chrono::duration<double, std::milli>(b - a).count();
}

int main(int argc, char** argv) {
    if (argc < 4 || std::string(argv[1]) != "phases") {
        std::fprintf(stderr, "usage: driver phases <file> <reps>\n");
        return 2;
    }
    const std::string path = argv[2];
    const int reps = std::atoi(argv[3]);
    for (int r = 0; r < reps; ++r) {
        const auto t0 = clk::now();
        std::string text = oeio::structure::read_text_file(path);
        const auto t1 = clk::now();
        oeio::structure::MmcifDocument doc(std::move(text), path);
        const auto t2 = clk::now();
        const oeio::structure::Structure s = doc.read_block(0);
        const auto t3 = clk::now();
        OEChem::OEGraphMol mol;
        oeio::structure::to_oemol(s, 0, mol);
        const auto t4 = clk::now();
        const oeio::structure::Structure s2 = oeio::structure::from_oemol(mol);
        const auto t5 = clk::now();
        std::ostringstream out;
        oeio::structure::write_mmcif_block(s2, out);
        const auto t6 = clk::now();
        std::printf("read_text %.1f | parse %.1f | read_block %.1f | to_oemol %.1f | from_oemol %.1f | "
                    "write_block %.1f\n",
                    ms(t0, t1), ms(t1, t2), ms(t2, t3), ms(t3, t4), ms(t4, t5), ms(t5, t6));
    }
    return 0;
}
```

`$PERF_DIR/median.py`:

```python
"""Print the median of each phase from driver output lines."""

import statistics
import sys

values = {}
order = []
with open(sys.argv[1]) as f:
    for line in f:
        if " | " not in line:
            continue
        for field in line.strip().split(" | "):
            name, number = field.rsplit(" ", 1)
            if name not in values:
                values[name] = []
                order.append(name)
            values[name].append(float(number))
print(" | ".join(f"{name} {statistics.median(values[name]):.1f}" for name in order))
```

- [ ] **Step 6: Build the library and both tools, capture the baseline**

```bash
cmake --build build-prof -j
bash "$PERF_DIR/build.sh" "$PWD" build-prof "$PERF_DIR/capture.cpp" "$PERF_DIR/capture"
bash "$PERF_DIR/build.sh" "$PWD" build-prof "$PERF_DIR/driver.cpp" "$PERF_DIR/driver"
rm -rf "$PERF_DIR/baseline"
"$PERF_DIR/capture" "$PERF_DIR/baseline" $(cat "$PERF_DIR/corpus.txt")
ls "$PERF_DIR/baseline" | wc -l
find "$PERF_DIR/baseline" -name error.txt
```

Expected: `12` directories; the `find` prints nothing (no input fails to convert). If an `error.txt` appears, report its text: it is 0.7.5 behaviour and stays in the baseline, but the controller must know.

- [ ] **Step 7: Check the capture is deterministic**

```bash
rm -rf "$PERF_DIR/after"
"$PERF_DIR/capture" "$PERF_DIR/after" $(cat "$PERF_DIR/corpus.txt")
diff -r "$PERF_DIR/baseline" "$PERF_DIR/after" && echo CORPUS-IDENTICAL
```

Expected: `CORPUS-IDENTICAL`. A difference between two runs of unchanged code means the capture records something unstable: report it and stop.

- [ ] **Step 8: Measure the timing baseline**

```bash
: > "$PERF_DIR/timing-baseline.txt"
for f in "$(cd .. && pwd)/ChimeraX/testdata/1vqn.cif" "$PWD/tests/data/mmcif/1crn.cif.gz" "$PWD/tests/data/mmcif/1l2y.cif.gz"; do
  "$PERF_DIR/driver" phases "$f" 3 2>/dev/null > "$PERF_DIR/run.txt"
  echo "$(basename "$f"): $(python3 "$PERF_DIR/median.py" "$PERF_DIR/run.txt")" >> "$PERF_DIR/timing-baseline.txt"
done
cat "$PERF_DIR/timing-baseline.txt"
```

Expected: three lines, one per file, each with six phase medians in ms.

- [ ] **Step 9: Record the baseline in the spec**

In `docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md`, section 10.7, add this bullet directly after the "Measurement" bullet, filling each `<ms>` from `timing-baseline.txt` (one decimal, as printed):

```markdown
- **Baseline medians** (`aa16ce5`, three runs, ms):

  | File | read_text | parse | read_block | to_oemol | from_oemol | write_block |
  |---|---|---|---|---|---|---|
  | 1VQN | <ms> | <ms> | <ms> | <ms> | <ms> | <ms> |
  | 1CRN | <ms> | <ms> | <ms> | <ms> | <ms> | <ms> |
  | 1L2Y | <ms> | <ms> | <ms> | <ms> | <ms> | <ms> |
```

- [ ] **Step 10: Commit**

```bash
git add docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "docs: record the performance round's timing baseline"
```

---

### Task 2: `find_table` matches tags in place

**Risk tier:** standard — every category the reader looks up passes through this function; a wrong match changes what is read

**Depends on:** Task 1

**Files:**
- Modify: `src/structure/cif_table.cpp:110-130` (`find_table`)
- Create: `tests/cpp/structure/test_cif_table.cpp`
- Modify: `tests/cpp/CMakeLists.txt` (add the new test file to `oeio_tests`)

**Interfaces:**
- Consumes: `Table`, `find_table(const gemmi::cif::Block&, const std::string&)`, `lower` (existing).
- Produces: nothing new outside `cif_table.cpp` (a file-local helper `starts_with_lower`).

**Mirror:** `tests/cpp/structure/test_mmcif_write.cpp:79-84` for parsing test text with gemmi.

- [ ] **Step 1: Write the tests**

Create `tests/cpp/structure/test_cif_table.cpp`:

```cpp
/// \file test_cif_table.cpp
/// \brief Table and find_table: category lookup and typed cell access.

#include <gtest/gtest.h>

#include <string>

#include "../../../src/structure/cif_table.h"
#include "gemmi/cif.hpp"

using namespace oeio::structure;

namespace {

gemmi::cif::Document parse(const std::string& text) {
    return gemmi::cif::read_memory(text.data(), text.size(), "t");
}

}  // namespace

TEST(CifTable, FindTableMatchesTagsWhateverTheirCase) {
    const gemmi::cif::Document doc = parse("data_t\n_Struct.Title 'A'\n_STRUCT.pdbx_Descriptor B\n");
    const Table t = find_table(doc.blocks.at(0), "_struct");
    EXPECT_EQ(t.category, "_struct");
    EXPECT_EQ(t.rows(), 1u);
    EXPECT_EQ(t.columns.size(), 2u);
    EXPECT_EQ(t.columns.count("title"), 1u);
    EXPECT_EQ(t.columns.count("pdbx_descriptor"), 1u);
    EXPECT_EQ(t.str(0, "title", ""), "A");
    EXPECT_EQ(t.str(0, "pdbx_descriptor", ""), "B");
    // An upper-case category name finds the same columns.
    EXPECT_EQ(find_table(doc.blocks.at(0), "_STRUCT").columns.size(), 2u);
}

TEST(CifTable, FindTableLeavesALongerCategoryAlone) {
    const gemmi::cif::Document doc = parse(
        "data_t\n_struct.title A\nloop_\n_struct_conn.id\n_struct_conn.conn_type_id\n"
        "covale1 covale\ndisulf1 disulf\n");
    const Table s = find_table(doc.blocks.at(0), "_struct");
    EXPECT_EQ(s.columns.size(), 1u);
    EXPECT_EQ(s.rows(), 1u);
    const Table c = find_table(doc.blocks.at(0), "_struct_conn");
    EXPECT_EQ(c.columns.size(), 2u);
    EXPECT_EQ(c.rows(), 2u);
    EXPECT_EQ(c.str(1, "conn_type_id", ""), "disulf");
}

TEST(CifTable, FindTableKeepsATagWithNoItem) {
    // `_struct.` is the prefix itself: kept, as before, as an empty item name.
    // `_struct` without the dot is shorter than the prefix and is not taken.
    const gemmi::cif::Document doc = parse("data_t\n_struct. A\n_struct B\n_struct.title C\n");
    const Table t = find_table(doc.blocks.at(0), "_struct");
    EXPECT_EQ(t.columns.size(), 2u);
    ASSERT_EQ(t.columns.count(""), 1u);
    EXPECT_EQ(t.str(0, "", "none"), "A");
    EXPECT_EQ(t.str(0, "title", ""), "C");
}

TEST(CifTable, FindTableOfAnAbsentCategoryIsEmpty) {
    const gemmi::cif::Document doc = parse("data_t\n_struct.title A\n");
    const Table t = find_table(doc.blocks.at(0), "_entity");
    EXPECT_TRUE(t.columns.empty());
    EXPECT_EQ(t.rows(), 0u);
}
```

In `tests/cpp/CMakeLists.txt`, add `structure/test_cif_table.cpp` to `add_executable(oeio_tests ...)` after `structure/test_structure.cpp`.

- [ ] **Step 2: Run the tests on today's code**

Run: `cmake --build build-prof -j && build-prof/tests/cpp/oeio_tests --gtest_filter='CifTable.*'`
Expected: 4 tests PASS. They pin today's behaviour, which the change must keep; a failure here means a test is wrong about today's behaviour (fix the test, not the library, and report it).

- [ ] **Step 3: Match tags without copying**

In `src/structure/cif_table.cpp`, inside the anonymous namespace after `cell_of`, add:

```cpp
/// True when \p tag begins with \p prefix (lower case), comparing each of
/// the tag's characters through the transform lower() applies. Only the
/// tags of the requested category are copied, not every tag of the block.
bool starts_with_lower(const std::string& tag, const std::string& prefix) {
    if (tag.size() < prefix.size()) return false;
    for (std::size_t i = 0; i < prefix.size(); ++i) {
        if (static_cast<char>(std::tolower(static_cast<unsigned char>(tag[i]))) != prefix[i]) return false;
    }
    return true;
}
```

Replace the `add` lambda in `find_table` with:

```cpp
    auto add = [&](const gemmi::cif::Item& item, const std::string& tag, std::size_t col,
                   std::size_t rows) {
        if (!starts_with_lower(tag, prefix)) return;
        table.columns.emplace(lower(tag.substr(prefix.size())), std::make_pair(&item, col));
        table.row_count = std::max(table.row_count, rows);
    };
```

(`lower(tag).substr(n)` and `lower(tag.substr(n))` are equal because `lower` maps each character on its own; a tag shorter than the prefix failed today's `compare` too.)

- [ ] **Step 4: Build, run the tests and the C++ suite**

Run: `cmake --build build-prof -j && build-prof/tests/cpp/oeio_tests --gtest_filter='CifTable.*' && ctest --test-dir build-prof --output-on-failure`
Expected: all PASS.

- [ ] **Step 5: Run the corpus check**

Run the corpus check from Global Constraints.
Expected: `CORPUS-IDENTICAL`.

- [ ] **Step 6: Commit**

```bash
git add src/structure/cif_table.cpp tests/cpp/structure/test_cif_table.cpp tests/cpp/CMakeLists.txt
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "perf: match CIF tags in place in find_table"
```

---

### Task 3: Connection ids in one pass

**Risk tier:** high — changes how the mmCIF writer and reader number `_struct_conn` ids, which written files keep; a wrong count renames connections

**Depends on:** Task 2

**Files:**
- Modify: `src/structure/mmcif_carriers.h:131` (declare `conn_ids`), `src/structure/mmcif_carriers.cpp:300-306` (define it)
- Modify: `src/structure/mmcif_write_meta.cpp:609-622` (`conn_rows`)
- Modify: `src/structure/mmcif_read_meta.cpp:1256-1282` (`read_connections`)
- Test: `tests/cpp/structure/test_mmcif_read_meta.cpp`

**Interfaces:**
- Consumes: `Connection` (`include/oeio/structure/structure.h:165`), `conn_id(const std::vector<Connection>&, std::size_t)`.
- Produces: `std::vector<std::string> conn_ids(const std::vector<Connection>& connections);` in namespace `oeio::structure`, declared in `src/structure/mmcif_carriers.h`. Element `i` equals `conn_id(connections, i)`.

**Mirror:** `src/structure/mmcif_carriers.cpp:300-306` (`conn_id`), for naming and the id format.

- [ ] **Step 1: Write the failing test**

Append to `tests/cpp/structure/test_mmcif_read_meta.cpp`:

```cpp
TEST(MmcifMeta, ConnIdsMatchConnIdForInterleavedTypes) {
    const char* const types[] = {"covale", "disulf", "covale", "metalc", "disulf", "covale", "hydrog"};
    std::vector<Connection> connections(7);
    for (std::size_t i = 0; i < connections.size(); ++i) connections[i].type = types[i];
    const std::vector<std::string> ids = conn_ids(connections);
    ASSERT_EQ(ids.size(), connections.size());
    for (std::size_t i = 0; i < connections.size(); ++i) EXPECT_EQ(ids[i], conn_id(connections, i)) << i;
    EXPECT_EQ(ids, (std::vector<std::string>{"covale1", "disulf1", "covale2", "metalc1", "disulf2",
                                             "covale3", "hydrog1"}));
    EXPECT_TRUE(conn_ids({}).empty());
}
```

(The file already includes `mmcif_carriers.h`; qualify names with `oeio::structure::` if the file has no `using` for that namespace.)

- [ ] **Step 2: Run it to make sure it fails**

Run: `cmake --build build-prof -j`
Expected: compile error, `conn_ids` is not declared.

- [ ] **Step 3: Add `conn_ids`**

In `src/structure/mmcif_carriers.h`, after the `conn_id` declaration:

```cpp
/// \brief conn_id of every connection, in one pass: element i equals
/// conn_id(connections, i).
std::vector<std::string> conn_ids(const std::vector<Connection>& connections);
```

In `src/structure/mmcif_carriers.cpp`, after `conn_id` (add `#include <map>` if the file lacks it):

```cpp
std::vector<std::string> conn_ids(const std::vector<Connection>& connections) {
    std::map<std::string, std::size_t> counts;  // connections of each type so far
    std::vector<std::string> ids;
    ids.reserve(connections.size());
    for (const Connection& c : connections) ids.push_back(c.type + std::to_string(++counts[c.type]));
    return ids;
}
```

- [ ] **Step 4: Use it in the writer**

In `src/structure/mmcif_write_meta.cpp`, `conn_rows`:

```cpp
std::vector<Row> conn_rows(const Structure& s) {
    std::vector<Row> rows;
    const std::vector<std::string> ids = conn_ids(s.connections);
    for (std::size_t i = 0; i < s.connections.size(); ++i) {
        const Connection& c = s.connections[i];
        Row row;
        put(row, "id", unstored(ids[i]));
```

(the rest of the loop body is unchanged).

- [ ] **Step 5: Count per type in the reader**

In `src/structure/mmcif_read_meta.cpp`, `read_connections`, after `std::vector<std::string> written_ids;` add:

```cpp
    // Connections of each type so far, for the id conn_id would give the
    // connection appended last (it counts again from the start each call).
    std::map<std::string, std::size_t> type_counts;
    for (const Connection& o : s.connections) ++type_counts[o.type];
```

and replace

```cpp
        ledger.rekey(conn, row, {conn_id(s.connections, s.connections.size() - 1)});
```

with

```cpp
        ledger.rekey(conn, row, {c.type + std::to_string(++type_counts[c.type])});
```

(`c` is the connection just pushed; its type is unchanged by the push.)

- [ ] **Step 6: Build, run the tests and the C++ suite**

Run: `cmake --build build-prof -j && build-prof/tests/cpp/oeio_tests --gtest_filter='MmcifMeta.ConnIds*' && ctest --test-dir build-prof --output-on-failure`
Expected: all PASS.

- [ ] **Step 7: Run the corpus check**

Run the corpus check from Global Constraints.
Expected: `CORPUS-IDENTICAL`.

- [ ] **Step 8: Commit**

```bash
git add src/structure/mmcif_carriers.h src/structure/mmcif_carriers.cpp src/structure/mmcif_write_meta.cpp src/structure/mmcif_read_meta.cpp tests/cpp/structure/test_mmcif_read_meta.cpp
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "perf: number connection ids in one pass"
```

---

### Task 4: Table cells without redundant copies, and column handles for `_atom_site`

**Risk tier:** standard — every typed CIF value the reader takes goes through these accessors; a different parse changes values or error messages

**Depends on:** Task 3

**Files:**
- Modify: `src/structure/cif_table.h:33-56` (`Table::Column`, `Table::column`, overloads)
- Modify: `src/structure/cif_table.cpp:17-105` (accessors)
- Modify: `src/structure/mmcif_read.cpp:104-110`, `173-177`, `278-352` (`required_coordinate`, `auth_or_label`, the `_atom_site` row loop)
- Test: `tests/cpp/structure/test_cif_table.cpp`

**Interfaces:**
- Consumes: `Table`, `find_table` (Task 2's file), gemmi `as_string`, `literal_raw`, `is_null`, `lower`.
- Produces, in `struct Table` (`src/structure/cif_table.h`):
  ```cpp
  struct Column {
      const gemmi::cif::Item* item = nullptr;  ///< null for a missing column
      std::size_t col = 0;                     ///< column within a loop item
      std::string name;                        ///< item name as asked, for messages
  };
  Column column(const std::string& item) const;
  std::optional<std::string> raw(std::size_t row, const Column& c) const;
  std::string str(std::size_t row, const Column& c, const std::string& dflt) const;
  std::optional<double> num(std::size_t row, const Column& c) const;
  std::optional<int> integer(std::size_t row, const Column& c) const;
  ```
  Each returns what the item-name form returns for `c.name`, including the same `BlockError` text.

**Mirror:** `src/structure/cif_table.cpp:23-35` (`cell_of`: the short-column check), 60-90 (`num`, `integer`: parse and error text to keep).

- [ ] **Step 1: Write the tests**

Append to `tests/cpp/structure/test_cif_table.cpp` (add `#include <optional>`, `#include <sstream>` and `#include "oeio/structure/mmcif.h"` for `BlockError`):

```cpp
namespace {

/// Bare, quoted, double-quoted, text-field, null and malformed cells.
const char* const CELLS = R"(data_t
loop_
_t.id
_t.v
_t.s
1 1.5 bare
2 '2.5' 'quoted text'
3 "3.5" "double"
4
;4.5
;
;text
field
;
5 ? ?
6 . .
7 '?' '?'
8 abc x
_w.n '12'
_w.big 99999999999
_u.a 1
loop_
_u.b
5
6
)";

/// The value, "null", or "error: <message>" of a lookup.
template <class F>
std::string outcome(F f) {
    try {
        const auto v = f();
        if (!v) return "null";
        std::ostringstream out;
        out << *v;
        return out.str();
    } catch (const BlockError& e) {
        return std::string("error: ") + e.what();
    }
}

}  // namespace

TEST(CifTable, NumberCellsParseTheTextTheyStandFor) {
    const gemmi::cif::Document doc = parse(CELLS);
    const Table t = find_table(doc.blocks.at(0), "_t");
    EXPECT_EQ(outcome([&] { return t.num(0, "v"); }), "1.5");
    EXPECT_EQ(outcome([&] { return t.num(1, "v"); }), "2.5");
    EXPECT_EQ(outcome([&] { return t.num(2, "v"); }), "3.5");
    EXPECT_EQ(outcome([&] { return t.num(3, "v"); }), "4.5");
    EXPECT_EQ(outcome([&] { return t.num(4, "v"); }), "null");
    EXPECT_EQ(outcome([&] { return t.num(5, "v"); }), "null");
    EXPECT_EQ(outcome([&] { return t.num(6, "v"); }), "error: oeio: _t.v row 7: not a number: ?");
    EXPECT_EQ(outcome([&] { return t.num(7, "v"); }), "error: oeio: _t.v row 8: not a number: abc");
    EXPECT_EQ(outcome([&] { return t.num(0, "missing"); }), "null");
    EXPECT_EQ(outcome([&] { return t.integer(0, "id"); }), "1");
    EXPECT_EQ(outcome([&] { return t.integer(0, "v"); }), "error: oeio: _t.v row 1: not an integer: 1.5");
    const Table w = find_table(doc.blocks.at(0), "_w");
    EXPECT_EQ(outcome([&] { return w.integer(0, "n"); }), "12");
    EXPECT_EQ(outcome([&] { return w.integer(0, "big"); }),
              "error: oeio: _w.big row 1: not an integer: 99999999999");
}

TEST(CifTable, StringCellsAreUnquoted) {
    const gemmi::cif::Document doc = parse(CELLS);
    const Table t = find_table(doc.blocks.at(0), "_t");
    EXPECT_EQ(t.str(0, "s", "d"), "bare");
    EXPECT_EQ(t.str(1, "s", "d"), "quoted text");
    EXPECT_EQ(t.str(2, "s", "d"), "double");
    EXPECT_EQ(t.str(3, "s", "d"), "text\nfield");
    EXPECT_EQ(t.str(4, "s", "d"), "d");
    EXPECT_EQ(t.str(5, "s", "d"), "d");
    EXPECT_EQ(t.str(6, "s", "d"), "?");
    EXPECT_EQ(t.str(0, "missing", "d"), "d");
}

TEST(CifTable, ColumnHandlesGiveWhatItemNamesGive) {
    const gemmi::cif::Document doc = parse(CELLS);
    for (const char* category : {"_t", "_u", "_w"}) {
        const Table t = find_table(doc.blocks.at(0), category);
        for (const char* item : {"id", "v", "s", "a", "b", "n", "big", "missing"}) {
            const Table::Column c = t.column(item);
            EXPECT_EQ(c.name, item);
            for (std::size_t row = 0; row < 9; ++row) {
                const std::string where = std::string(category) + "." + item + " row " + std::to_string(row);
                EXPECT_EQ(outcome([&] { return t.raw(row, c); }), outcome([&] { return t.raw(row, item); })) << where;
                EXPECT_EQ(t.str(row, c, "d"), t.str(row, item, "d")) << where;
                EXPECT_EQ(outcome([&] { return t.num(row, c); }), outcome([&] { return t.num(row, item); })) << where;
                EXPECT_EQ(outcome([&] { return t.integer(row, c); }), outcome([&] { return t.integer(row, item); }))
                    << where;
            }
        }
    }
    // `_u.a` is a pair beside the two-row `_u.b` loop: row 1 has no `a`.
    const Table u = find_table(doc.blocks.at(0), "_u");
    ASSERT_EQ(u.rows(), 2u);
    EXPECT_EQ(outcome([&] { return u.num(1, u.column("a")); }), "null");
    EXPECT_EQ(u.column("missing").item, nullptr);
}
```

- [ ] **Step 2: Run them to make sure the handle test fails to build**

Run: `cmake --build build-prof -j`
Expected: compile errors for `Table::Column`, `column`, and the overloads. (Temporarily commenting out `ColumnHandlesGiveWhatItemNamesGive` shows the other two tests PASS on today's code: they pin today's values and messages.)

- [ ] **Step 3: Declare the handle and the overloads**

In `src/structure/cif_table.h`, inside `struct Table` after `integer_if`:

```cpp
    /// \brief A resolved column, so a loop over many rows looks the item
    /// up once.
    struct Column {
        const gemmi::cif::Item* item = nullptr;  ///< null for a missing column
        std::size_t col = 0;                     ///< column within a loop item
        std::string name;                        ///< item name as asked, for messages
    };
    Column column(const std::string& item) const;
    /// The item-name accessors above, for a resolved column; each returns
    /// what its item-name form returns for Column::name.
    std::optional<std::string> raw(std::size_t row, const Column& c) const;
    std::string str(std::size_t row, const Column& c, const std::string& dflt) const;
    std::optional<double> num(std::size_t row, const Column& c) const;
    std::optional<int> integer(std::size_t row, const Column& c) const;
```

- [ ] **Step 4: Implement the accessors on columns**

In `src/structure/cif_table.cpp`, replace `cell_of` in the anonymous namespace with:

```cpp
/// The value of column \p c in \p row as gemmi holds it (quoted or bare), or
/// null for a missing column or row.
const std::string* cell_at(const Table::Column& c, std::size_t row) {
    if (c.item == nullptr) return nullptr;
    const gemmi::cif::Item& ci = *c.item;
    // A category split across a loop and a pair has columns of unequal length.
    const std::size_t column_rows = ci.type == gemmi::cif::ItemType::Loop ? ci.loop.length() : 1;
    if (row >= column_rows) return nullptr;
    return &cell(ci, c.col, row);
}

/// The text a non-null cell stands for. A cell that does not start with a
/// quote or ';' is its own text (gemmi's as_string returns it unchanged), so
/// it is used in place; any other goes through as_string into \p buffer.
const std::string& cell_text(const std::string& value, std::string& buffer) {
    if (!value.empty() && value[0] != '\'' && value[0] != '"' && value[0] != ';') return value;
    buffer = gemmi::cif::as_string(value);
    return buffer;
}
```

Replace the bodies of `raw`, `str`, `num` and `integer` (the item-name forms) with delegations, and add the column forms and `column`:

```cpp
Table::Column Table::column(const std::string& item) const {
    Column c;
    c.name = item;
    // Column names are lower case, as are nearly all callers' item names, so
    // an exact match spares lower()'s copy.
    auto it = columns.find(item);
    if (it == columns.end()) it = columns.find(lower(item));
    if (it != columns.end()) {
        c.item = it->second.first;
        c.col = it->second.second;
    }
    return c;
}

std::optional<std::string> Table::raw(std::size_t row, const std::string& item) const {
    return raw(row, column(item));
}

std::optional<std::string> Table::raw(std::size_t row, const Column& c) const {
    const std::string* value = cell_at(c, row);
    if (value == nullptr) return std::nullopt;
    // as_string maps '?' and '.' to "", which would lose the distinction
    // between a null and an empty quoted value, so keep nulls as written.
    // gemmi has already told a bare token from a quoted one here.
    return is_null(*value) ? *value : literal_raw(gemmi::cif::as_string(*value));
}

std::string Table::str(std::size_t row, const std::string& item, const std::string& dflt) const {
    return str(row, column(item), dflt);
}

std::string Table::str(std::size_t row, const Column& c, const std::string& dflt) const {
    // raw_literal(literal_raw(text)) is text, so the raw value is skipped.
    const std::string* value = cell_at(c, row);
    if (value == nullptr || is_null(*value)) return dflt;
    std::string buffer;
    return cell_text(*value, buffer);
}

std::optional<double> Table::num(std::size_t row, const std::string& item) const {
    return num(row, column(item));
}

std::optional<double> Table::num(std::size_t row, const Column& c) const {
    // A bare '?' or '.' is null; any other cell is parsed as the text it
    // stands for, which raw_literal(raw()) gave before (the round trip is
    // the identity), so a quoted '?' is still "not a number: ?".
    const std::string* value = cell_at(c, row);
    if (value == nullptr || is_null(*value)) return std::nullopt;
    std::string buffer;
    const std::string& v = cell_text(*value, buffer);
    const char* begin = v.c_str();
    char* end = nullptr;
    const double d = std::strtod(begin, &end);
    if (v.empty() || end != begin + v.size() || !std::isfinite(d)) {
        throw BlockError("oeio: " + category + "." + c.name + " row " + std::to_string(row + 1) +
                         ": not a number: " + v);
    }
    return d;
}

std::optional<int> Table::integer(std::size_t row, const std::string& item) const {
    return integer(row, column(item));
}

std::optional<int> Table::integer(std::size_t row, const Column& c) const {
    const std::string* value = cell_at(c, row);
    if (value == nullptr || is_null(*value)) return std::nullopt;
    std::string buffer;
    const std::string& v = cell_text(*value, buffer);
    const char* begin = v.c_str();
    char* end = nullptr;
    errno = 0;
    const long n = std::strtol(begin, &end, 10);
    if (v.empty() || end != begin + v.size() || errno == ERANGE || n > INT_MAX || n < INT_MIN) {
        throw BlockError("oeio: " + category + "." + c.name + " row " + std::to_string(row + 1) +
                         ": not an integer: " + v);
    }
    return static_cast<int>(n);
}
```

`has`, `num_if`, `integer_if` and `find_table` stay as they are.

- [ ] **Step 5: Run the table tests and the C++ suite**

Run: `cmake --build build-prof -j && build-prof/tests/cpp/oeio_tests --gtest_filter='CifTable.*' && ctest --test-dir build-prof --output-on-failure`
Expected: all PASS.

- [ ] **Step 6: Resolve the `_atom_site` columns once**

In `src/structure/mmcif_read.cpp`, change the two helpers to take columns (they have no other callers in this file; `mmcif_read_meta.cpp` has its own `auth_or_label`, which stays):

```cpp
/// Coordinates have no default: a null or missing cell is a block error.
double required_coordinate(const Table& atoms, std::size_t row, const Table::Column& item) {
    const std::optional<double> v = atoms.num(row, item);
    if (!v)
        throw BlockError("oeio: _atom_site." + item.name + " row " + std::to_string(row + 1) +
                         ": coordinate is null");
    return *v;
}
```

```cpp
std::string auth_or_label(const Table& t, std::size_t row, const Table::Column& auth,
                          const Table::Column& label) {
    const std::optional<std::string> v = t.raw(row, auth);
    return v && !is_null(*v) ? raw_literal(*v) : t.str(row, label, "");
}
```

In `convert_block`, directly before `for (std::size_t row = 0; row < atoms.rows(); ++row) {`, add:

```cpp
    // Looked up once: the loop below reads every column on every row.
    const Table::Column model_num = atoms.column("pdbx_PDB_model_num");
    const Table::Column auth_asym = atoms.column("auth_asym_id");
    const Table::Column label_asym_col = atoms.column("label_asym_id");
    const Table::Column auth_comp = atoms.column("auth_comp_id");
    const Table::Column label_comp_col = atoms.column("label_comp_id");
    const Table::Column label_seq_col = atoms.column("label_seq_id");
    const Table::Column ins_code = atoms.column("pdbx_PDB_ins_code");
    const Table::Column auth_seq_col = atoms.column("auth_seq_id");
    const Table::Column entity_col = atoms.column("label_entity_id");
    const Table::Column group_col = atoms.column("group_PDB");
    const Table::Column auth_atom = atoms.column("auth_atom_id");
    const Table::Column label_atom_col = atoms.column("label_atom_id");
    const Table::Column type_symbol = atoms.column("type_symbol");
    const Table::Column alt_id = atoms.column("label_alt_id");
    const Table::Column cartn_x = atoms.column("Cartn_x");
    const Table::Column cartn_y = atoms.column("Cartn_y");
    const Table::Column cartn_z = atoms.column("Cartn_z");
    const Table::Column occupancy = atoms.column("occupancy");
    const Table::Column b_iso = atoms.column("B_iso_or_equiv");
    const Table::Column formal_charge = atoms.column("pdbx_formal_charge");
    const Table::Column atom_id = atoms.column("id");
```

Inside the row loop, replace each item-name argument with its column, one for one, and change nothing else:

| Today | After |
|---|---|
| `atoms.integer(row, "pdbx_PDB_model_num")` | `atoms.integer(row, model_num)` |
| `auth_or_label(atoms, row, "auth_asym_id", "label_asym_id")` | `auth_or_label(atoms, row, auth_asym, label_asym_col)` |
| `atoms.str(row, "label_asym_id", "")` | `atoms.str(row, label_asym_col, "")` |
| `auth_or_label(atoms, row, "auth_comp_id", "label_comp_id")` | `auth_or_label(atoms, row, auth_comp, label_comp_col)` |
| `atoms.str(row, "label_comp_id", "")` | `atoms.str(row, label_comp_col, "")` |
| `atoms.integer(row, "label_seq_id")` | `atoms.integer(row, label_seq_col)` |
| `atoms.str(row, "pdbx_PDB_ins_code", "")` | `atoms.str(row, ins_code, "")` |
| `atoms.integer(row, "auth_seq_id")` | `atoms.integer(row, auth_seq_col)` |
| `atoms.str(row, "label_entity_id", "")` | `atoms.str(row, entity_col, "")` |
| `atoms.str(row, "group_PDB", "")` | `atoms.str(row, group_col, "")` |
| `auth_or_label(atoms, row, "auth_atom_id", "label_atom_id")` | `auth_or_label(atoms, row, auth_atom, label_atom_col)` |
| `atoms.str(row, "label_atom_id", "")` | `atoms.str(row, label_atom_col, "")` |
| `atoms.str(row, "type_symbol", "")` | `atoms.str(row, type_symbol, "")` |
| `atoms.str(row, "label_alt_id", "")` | `atoms.str(row, alt_id, "")` |
| `required_coordinate(atoms, row, "Cartn_x")` (and `_y`, `_z`) | `required_coordinate(atoms, row, cartn_x)` (and `cartn_y`, `cartn_z`) |
| `atoms.num(row, "occupancy")` | `atoms.num(row, occupancy)` |
| `atoms.num(row, "B_iso_or_equiv")` | `atoms.num(row, b_iso)` |
| `atoms.integer(row, "pdbx_formal_charge")` | `atoms.integer(row, formal_charge)` |
| `atoms.integer(row, "id")` | `atoms.integer(row, atom_id)` |
| `atoms.str(row, "id", "")` | `atoms.str(row, atom_id, "")` |

Local names ending in `_col` avoid the loop's existing variables (`label_asym`, `label_comp`, `label_seq`, `auth_seq`, `label_atom`). The calls before the loop (`atoms.has(...)`) stay as they are.

- [ ] **Step 7: Build, run the reader tests and the C++ suite**

Run: `cmake --build build-prof -j && build-prof/tests/cpp/oeio_tests --gtest_filter='CifTable.*:MmcifRead*' && ctest --test-dir build-prof --output-on-failure`
Expected: all PASS.

- [ ] **Step 8: Run the corpus check**

Run the corpus check from Global Constraints.
Expected: `CORPUS-IDENTICAL`.

- [ ] **Step 9: Commit**

```bash
git add src/structure/cif_table.h src/structure/cif_table.cpp src/structure/mmcif_read.cpp tests/cpp/structure/test_cif_table.cpp
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "perf: read CIF cells without redundant copies and resolve atom_site columns once"
```

---

### Task 5: Writer builds tag strings once and checks serials by sorting

**Risk tier:** high — changes the mmCIF writer's table and `_atom_site` paths, which every written file passes through; a wrong column mapping changes written files

**Depends on:** Task 4

**Files:**
- Modify: `src/structure/mmcif_write.cpp:181-226` (`build_table`), 609-611 (`name_token`), 616-628 (`written_ids`), 630-690 (`write_atom_site`)
- Test: `tests/cpp/structure/test_mmcif_write.cpp`

**Interfaces:**
- Consumes: `Row`, `Cell`, `OutTable`, `token_of`, `cif_quote`, `lower` (existing).
- Produces: `name_token(const std::string& value, const std::string& tag)` (file-local; takes the full `_atom_site.<item>` tag instead of the item).

**Mirror:** `tests/cpp/structure/test_mmcif_write.cpp:780-826` (`minimal_with_bonds`, `oeio_bond_rows`, `OeioBondStaysUnambiguousWithRepeatedSerials`).

- [ ] **Step 1: Write the test**

In `tests/cpp/structure/test_mmcif_write.cpp`, after `TEST(MmcifWrite, OeioBondStaysUnambiguousWithRepeatedSerials)`:

```cpp
TEST(MmcifWrite, OeioBondFindsARepeatedSerialOutOfOrder) {
    // Serials 5, 3, 5: the repeat is not between neighbours in writing
    // order, so the writer must still number the atoms itself.
    Structure s = minimal_with_bonds();
    std::vector<Atom>& gly = s.models[0].chains[0].residues[0].atoms;
    gly[0].serial = 5;
    gly[1].serial = 3;
    s.models[0].chains[0].residues[1].atoms[0].serial = 5;
    std::ostringstream out;
    write_mmcif_block(s, out);
    EXPECT_EQ(oeio_bond_rows(out.str()), (std::vector<std::string>{"1 1 2 doub Y", "1 2 3 sing N"})) << out.str();
}
```

- [ ] **Step 2: Run it on today's code**

Run: `cmake --build build-prof -j && build-prof/tests/cpp/oeio_tests --gtest_filter='MmcifWrite.OeioBond*'`
Expected: PASS (today's `std::set` finds the repeat; the test pins that the sorted check does too).

- [ ] **Step 3: Build each column's tag once in `build_table`**

Replace `build_table` in `src/structure/mmcif_write.cpp` with:

```cpp
OutTable build_table(const std::string& category, const std::vector<Row>& rows,
                     const std::set<std::string>* source_items = nullptr) {
    std::vector<std::string> columns;
    std::map<std::string, std::size_t> index;    // lower-cased item -> column
    std::map<std::string, std::size_t> spelled;  // item as written in a row -> column
    std::vector<bool> has_value, needed;
    for (const Row& row : rows) {
        for (const auto& item : row) {
            // Rows repeat the same spellings, so each is lower-cased once.
            auto known = spelled.find(item.first);
            if (known == spelled.end()) {
                const std::string key = lower(item.first);
                auto it = index.find(key);
                if (it == index.end()) {
                    it = index.emplace(key, columns.size()).first;
                    columns.push_back(item.first);
                    has_value.push_back(false);
                    needed.push_back(source_items == nullptr || source_items->count(key) != 0);
                }
                known = spelled.emplace(item.first, it->second).first;
            }
            const std::size_t c = known->second;
            const Cell& cell = item.second;
            if (cell.kind != Cell::ABSENT) has_value[c] = true;
            if (cell.kind == Cell::RAW || (cell.kind == Cell::TEXT && !cell.null_equiv)) needed[c] = true;
        }
    }
    for (std::size_t c = 0; c < columns.size(); ++c) has_value[c] = has_value[c] && needed[c];
    OutTable table;
    table.name = category;
    std::vector<std::size_t> kept;
    for (std::size_t c = 0; c < columns.size(); ++c) {
        if (!has_value[c]) continue;
        kept.push_back(c);
        table.items.push_back(columns[c]);
    }
    if (kept.empty()) return table;
    // The full tag only names the item in token_of's errors; built once per column.
    std::vector<std::string> tags(columns.size());
    for (std::size_t c : kept) tags[c] = category + "." + columns[c];
    for (const Row& row : rows) {
        std::vector<const Cell*> cells(columns.size(), nullptr);
        for (const auto& item : row) cells[spelled.at(item.first)] = &item.second;
        std::vector<std::string> tokens;
        tokens.reserve(kept.size());
        for (std::size_t c : kept) tokens.push_back(cells[c] ? token_of(*cells[c], tags[c]) : "?");
        table.rows.push_back(std::move(tokens));
    }
    return table;
}
```

(Same columns, same order, same `needed`/`has_value` results: today's second pass built `spelled` from `index.at(lower(item))`, which is the mapping the first pass now records.)

- [ ] **Step 4: Build `_atom_site` tags once per call**

Change `name_token` to take the full tag:

```cpp
std::string name_token(const std::string& value, const std::string& tag) {
    return value.empty() ? "?" : cif_quote(value, tag);
}
```

At the top of `write_atom_site`, after the early `if (!any) return;`, add:

```cpp
    // Item names for cif_quote's errors, built once rather than per atom.
    const std::string AUTH_COMP = "_atom_site.auth_comp_id";
    const std::string LABEL_COMP = "_atom_site.label_comp_id";
    const std::string LABEL_ASYM = "_atom_site.label_asym_id";
    const std::string LABEL_ENTITY = "_atom_site.label_entity_id";
    const std::string INS_CODE = "_atom_site.pdbx_PDB_ins_code";
    const std::string LABEL_ATOM = "_atom_site.label_atom_id";
    const std::string TYPE_SYMBOL = "_atom_site.type_symbol";
    const std::string ALT_ID = "_atom_site.label_alt_id";
    const std::string AUTH_ASYM = "_atom_site.auth_asym_id";
```

and pass them in place of the item names, one for one:

| Today | After |
|---|---|
| `cif_quote(c.auth_id, "_atom_site.auth_asym_id")` | `cif_quote(c.auth_id, AUTH_ASYM)` |
| `name_token(r.name, "auth_comp_id")` | `name_token(r.name, AUTH_COMP)` |
| `name_token(r.label_comp_id, "label_comp_id")` | `name_token(r.label_comp_id, LABEL_COMP)` |
| `name_token(r.label_asym_id, "label_asym_id")` | `name_token(r.label_asym_id, LABEL_ASYM)` |
| `name_token(r.entity_id, "label_entity_id")` | `name_token(r.entity_id, LABEL_ENTITY)` |
| `name_token(std::string(1, r.icode), "pdbx_PDB_ins_code")` | `name_token(std::string(1, r.icode), INS_CODE)` |
| `name_token(a.name, "label_atom_id")` and `name_token(a.label_name, "label_atom_id")` | `name_token(a.name, LABEL_ATOM)` and `name_token(a.label_name, LABEL_ATOM)` |
| `name_token(a.element, "type_symbol")` | `name_token(a.element, TYPE_SYMBOL)` |
| `name_token(std::string(1, a.alt_loc), "label_alt_id")` | `name_token(std::string(1, a.alt_loc), ALT_ID)` |

The message text is unchanged: today's `name_token` built exactly these strings (`"_atom_site." + item`). Check with `grep -n 'name_token(' src/structure/mmcif_write.cpp` that no call with a bare item name is left.

- [ ] **Step 5: Check repeated serials by sorting**

In `written_ids`, replace

```cpp
    const std::set<int> distinct(ids.begin(), ids.end());
    if (distinct.size() == ids.size()) return ids;
```

with

```cpp
    std::vector<int> sorted = ids;
    std::sort(sorted.begin(), sorted.end());
    if (std::adjacent_find(sorted.begin(), sorted.end()) == sorted.end()) return ids;
```

(`<algorithm>` is already included if `std::all_of` is used in the file; add it otherwise.)

- [ ] **Step 6: Build, run the writer tests and the C++ suite**

Run: `cmake --build build-prof -j && build-prof/tests/cpp/oeio_tests --gtest_filter='MmcifWrite*:CifQuote*' && ctest --test-dir build-prof --output-on-failure`
Expected: all PASS.

- [ ] **Step 7: Run the corpus check**

Run the corpus check from Global Constraints.
Expected: `CORPUS-IDENTICAL`.

- [ ] **Step 8: Commit**

```bash
git add src/structure/mmcif_write.cpp tests/cpp/structure/test_mmcif_write.cpp
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "perf: build mmCIF tag strings once and find repeated serials by sorting"
```

---

### Task 6: Measure, record, and run every suite

**Risk tier:** standard — records the round's measured result in the spec and the changelog, and runs the full Python suite against the changed library

**Depends on:** Task 5

**Files:**
- Modify: `docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md` (section 10.7: the after medians)
- Modify: `CHANGELOG.md` (new `## [Unreleased]` section above `## [0.7.5] - 2026-12-07`)

**Interfaces:**
- Consumes: `$PERF_DIR/driver`, `$PERF_DIR/median.py`, `$PERF_DIR/timing-baseline.txt` (Task 1).

- [ ] **Step 1: Measure the changed library**

```bash
cmake --build build-prof -j
bash "$PERF_DIR/build.sh" "$PWD" build-prof "$PERF_DIR/driver.cpp" "$PERF_DIR/driver"
: > "$PERF_DIR/timing-after.txt"
for f in "$(cd .. && pwd)/ChimeraX/testdata/1vqn.cif" "$PWD/tests/data/mmcif/1crn.cif.gz" "$PWD/tests/data/mmcif/1l2y.cif.gz"; do
  "$PERF_DIR/driver" phases "$f" 3 2>/dev/null > "$PERF_DIR/run.txt"
  echo "$(basename "$f"): $(python3 "$PERF_DIR/median.py" "$PERF_DIR/run.txt")" >> "$PERF_DIR/timing-after.txt"
done
paste -d '\n' "$PERF_DIR/timing-baseline.txt" "$PERF_DIR/timing-after.txt"
```

Expected: each file's baseline line followed by its after line. Compare each phase: one more than 10% slower than its baseline median is reported to the controller as a finding (spec 10.7), with both numbers; do not change code in this task.

- [ ] **Step 2: Record the after medians in the spec**

In section 10.7, under the "Baseline medians" bullet Task 1 added, add:

```markdown
- **After the round** (three runs, ms):

  | File | read_text | parse | read_block | to_oemol | from_oemol | write_block |
  |---|---|---|---|---|---|---|
  | 1VQN | <ms> | <ms> | <ms> | <ms> | <ms> | <ms> |
  | 1CRN | <ms> | <ms> | <ms> | <ms> | <ms> | <ms> |
  | 1L2Y | <ms> | <ms> | <ms> | <ms> | <ms> | <ms> |
```

filling each `<ms>` from `timing-after.txt`.

- [ ] **Step 3: Add the changelog entry**

In `CHANGELOG.md`, above `## [0.7.5] - 2026-12-07`:

```markdown
## [Unreleased]

### Changed

- **Faster mmCIF reading and writing.** Category lookup no longer copies
  every tag of a block, connection ids are numbered in one pass instead of
  once per connection, `_atom_site` values are parsed without extra string
  copies, and the writer builds tag strings once per column. Output is byte
  for byte the same. On a 99,077-atom ribosome (1VQN) converting the block
  to a Structure takes <before> ms instead of <after> ms and writing it
  <before> ms instead of <after> ms; a small entry (1CRN) converts in
  <before> ms instead of <after> ms.
```

Fill the numbers from the 1VQN `read_block` and `write_block` medians and the 1CRN `read_block` median, before (`timing-baseline.txt`) and after (`timing-after.txt`), in that order.

- [ ] **Step 4: Run every suite**

```bash
ctest --test-dir build-prof --output-on-failure
cmake --build build-mmcif -j
ctest --test-dir build-mmcif --output-on-failure
PYTHONPATH=python "$PYTHON" -m pytest tests/python -q
```

(If `build-mmcif/CMakeCache.txt` is missing: `cmake -S . -B build-mmcif -DCMAKE_BUILD_TYPE=Release -DOPENEYE_ROOT="$OPENEYE_ROOT" -DPython3_EXECUTABLE="$PYTHON" -DOEIO_BUILD_TESTS=ON $CMAKE_ARGS`. Building `build-mmcif` refreshes the extension module in `python/oeio` (the `oeio_python` target), and `PYTHONPATH=python` makes pytest import that copy rather than any installed one. The Python suite takes about five minutes.)
Expected: all PASS.

- [ ] **Step 5: Run the corpus check a last time**

Run the corpus check from Global Constraints.
Expected: `CORPUS-IDENTICAL`.

- [ ] **Step 6: Commit**

```bash
git add docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md CHANGELOG.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "docs: record the performance round's results"
```
