# Gaussian CUBE File Support Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Read and write Gaussian CUBE files (`.cube`/`.cub`) as a C++-first built-in handler — one molecule + N `OEScalarGrid` per file — while preserving oeio's uniform molecule-only iteration contract.

**Architecture:** Add additive, defaulted grid overloads to the molecule-only `MolSource`/`MolSink` interfaces so every existing handler is unchanged. A new `CubeHandler` (self-contained parser/serializer, the only code that knows the CUBE byte format) overrides them. `MolRange` gains a by-reference grid `read_into` and a `.with_grids()` view; `Writer` gains a grid `append`; the SWIG `Reader`/writer expose `__next__`, `with_grids()`, `read_into(mol, *grids)`, and `append(mol, *grids)`. Grids are an explicit opt-in — bare iteration and `read_into(mol)` still yield molecules everywhere.

**Tech Stack:** C++17, OpenEye OEChem + OEGrid toolkit 2025.2.1, SWIG 4.4, scikit-build-core, GoogleTest, pytest.

**Source spec:** `docs/hyperpowers/specs/2026-07-05-cube-file-support-design.md`

## Global Constraints

- C++ standard `gnu++17`. Naming: classes/methods `PascalCase`, free functions `lower_snake_case`, variables `lower_snake_case`; Doxygen `///` comments.
- Python docstrings: reStructuredText (`:param:`/`:returns:`/`:raises:`).
- A CUBE = one molecule + **N** scalar grids (N≥1; N>1 for negative-atom-count MO cubes, orbital values interleaved fastest-per-voxel).
- **Uniform iteration contract (from 0.3.0):** bare iteration and `read_into(mol)` yield molecules in every format; grids are explicit opt-in via `.with_grids()` and `read_into(mol, *grids)`.
- `read_into(mol)` and `read_into(mol, *grids)` are **distinct overloads**, not one defaulted call.
- Grid read returns **`bool`** (true=record, false=EOF) + `int* num_grids` out-param (C++); Python `read_into(mol, *grids)` returns **N on success, `None` at EOF** (N=0 is a valid non-EOF read).
- `read_into(mol, *grids)` fills `min(K, N)` grids (K=provided, N=file's count); extras (K>N) untouched; surplus file grids (K<N) skipped.
- C++ represents `*grids` as `std::vector<OESystem::OEScalarGrid*>` (read) / `std::vector<const OESystem::OEScalarGrid*>` (write); Python `*grids` unpacks into these.
- **v1 grid geometry limit:** only axis-aligned grids with a single uniform (cubic-voxel) spacing and **positive** diagonal axes. Rotated/skewed/reflected/permuted/anisotropic → `FormatError` on read. `OEScalarGrid` cannot store axis vectors.
- **Units:** atom coords AND grid origin/spacing converted to **Ångström** on read, back to **Bohr** on write. Bohr↔Ångström factor: `1 Bohr = 0.52917721067 Å` (CODATA); use this exact constant.
- **Origin↔midpoint:** CUBE stores origin (corner = center of voxel (0,0,0)); `OEScalarGrid` stores midpoint. Read: `mid = origin + s*((nx-1)/2, (ny-1)/2, (nz-1)/2)`. Write: `origin = mid - s*(...)`.
- Extensions: `.cube`, `.cub` (gzip variants deferred to a future version). 
- `OEGrid` is already linked (`target_link_libraries(oeio ... OpenEye::OEGrid)`); the `OEScalarGrid` SWIG cross-runtime typemaps already exist (`swig/oeio.i`).
- Do not commit the spec or this plan file. No AI-attribution / `Co-Authored-By` lines in commit messages.
- Version bump to **0.4.0** across all `vrzn.toml` locations (final task).

## Build & Test Commands (reference)

Configure the test build (committed CMake preset points at a defunct Python — pass these flags):

```bash
PY=/Users/johnss51/Applications/micromamba/envs/main/bin/python
OE=/Users/johnss51/Support/openeye/lib/openeye/toolkits/2025.2.1/macOS-14.8-clang++16-universal
cmake -S . -B build-debug -DCMAKE_BUILD_TYPE=Debug \
  -DOEIO_BUILD_TESTS=ON -DOEIO_BUILD_PYTHON=ON -DOEIO_BUILD_BENCHMARKS=OFF \
  -DOPENEYE_ROOT=$OE -DPython3_EXECUTABLE=$PY
```

C++: `cmake --build build-debug --target oeio_tests` then `cd build-debug && ctest -R '<name>' --output-on-failure`
Python (rebuild after SWIG edits): `cmake --build build-debug --target oeio_python` then `/Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/<file> -v`

## File Structure

- `include/oeio/format_handler.h` — add grid overloads to `MolSource`/`MolSink` (Task 1).
- `include/oeio/mol_range.h` + `src/mol_range.cpp` — `read_into(mol, grids, num_grids)` and `GridMolRange` view + `with_grids()` (Task 2).
- `include/oeio/write.h` + `src/write.cpp` — `Writer::append(mol, grids)` (Task 3).
- `include/oeio/cube_grid.h` + `src/cube_grid.cpp` — unit conversion + geometry helpers (origin↔midpoint, axis validation), shared by read and write (Task 4).
- `src/cube_reader.cpp` (+ decls in `include/oeio/cube_handler.h`) — CUBE parsing (Task 5).
- `src/cube_writer.cpp` — CUBE serialization (Task 6).
- `src/cube_handler.cpp` + `include/oeio/cube_handler.h` — `CubeHandler`/`CubeMolSource`/`CubeMolSink`, registration, force-link (Task 7).
- `CMakeLists.txt` — add the new sources; `swig/oeio.i` force-link (Task 7).
- `swig/oeio.i` — `Reader.__next__`, `with_grids()`, `read_into(mol,*grids)`, writer `append(mol,*grids)` (Task 8).
- Tests: `tests/cpp/test_cube_handler.cpp`, `tests/python/test_cube.py`, fixtures in `tests/python/conftest.py`, sample files in `tests/data/` (created across Tasks 5-8).
- Version locations (Task 9); `README.md` + `CHANGELOG.md` (Task 10); regression (Task 11).

---

## Task 1: Grid overloads on MolSource / MolSink

**Files:**
- Modify: `include/oeio/format_handler.h`
- Test: `tests/cpp/test_cube_handler.cpp` (new file — a trivial subclass test proving the defaults)

**Interfaces:**
- Consumes: existing `MolSource::next(OEMolBase&)`, `MolSink::write(OEMolBase&)`.
- Produces:
  - `virtual bool MolSource::next(OEChem::OEMolBase&, const std::vector<OESystem::OEScalarGrid*>&, int* num_grids = nullptr)` — by-reference caller-owned grids; returns true/false(EOF), sets `*num_grids = N`.
  - `virtual bool MolSource::next(OEChem::OEMolBase&, std::vector<OESystem::OEScalarGrid>&)` — owned grids; resizes vector to N and fills all N; returns true/false(EOF).
  - `virtual bool MolSink::write(const OEChem::OEMolBase&, const std::vector<const OESystem::OEScalarGrid*>&)` — grid write; default rejects non-empty grids.

- [ ] **Step 1: Write the failing test**

Create `tests/cpp/test_cube_handler.cpp`:

```cpp
#include <gtest/gtest.h>

#include "oeio/format_handler.h"

#include <oechem.h>
#include <oegrid.h>

#include <vector>

namespace oeio {
namespace test {

// A minimal MolSource that yields exactly one empty molecule and no grids,
// used to prove the defaulted grid overloads delegate to the molecule path.
class OneMolSource : public MolSource {
public:
    // Bring the base grid overloads into scope: declaring next(OEGraphMol&)
    // otherwise HIDES the inherited next(mol, grids, ...) overloads for calls
    // made through the OneMolSource static type (C++ name hiding). This test
    // exercises the DEFAULT base implementations, so we must un-hide them.
    using MolSource::next;

    bool next(OEChem::OEGraphMol& mol) override {
        mol.Clear();
        if (done_) return false;
        done_ = true;
        return true;
    }
private:
    bool done_ = false;
};

TEST(MolSourceGridDefault, GridOverloadDelegatesToMolecule) {
    OneMolSource src;
    OEChem::OEMol mol;
    std::vector<OESystem::OEScalarGrid*> grids;  // caller supplies none
    int n = -99;
    EXPECT_TRUE(src.next(mol, grids, &n));   // first record read
    EXPECT_EQ(n, 0);                         // default reports 0 grids
    n = 99;                                  // sentinel: EOF must not touch *num_grids
    EXPECT_FALSE(src.next(mol, grids, &n));  // EOF
    EXPECT_EQ(n, 99);                        // unchanged on EOF (spec contract)
}

TEST(MolSourceGridDefault, OwnedGridOverloadClearsGrids) {
    OneMolSource src;
    OEChem::OEMol mol;
    std::vector<OESystem::OEScalarGrid> grids(3);  // pre-populated
    EXPECT_TRUE(src.next(mol, grids));
    EXPECT_TRUE(grids.empty());              // default clears to N=0
    EXPECT_FALSE(src.next(mol, grids));      // EOF
}

}  // namespace test
}  // namespace oeio
```

Add the new test file to `tests/cpp/CMakeLists.txt` in the `add_executable(oeio_tests ...)` list (insert `test_cube_handler.cpp` after `test_oechem_handler.cpp`).

- [ ] **Step 2: Run test to verify it fails**

```bash
cmake --build build-debug --target oeio_tests 2>&1 | tail -20
```

Expected: FAIL to compile — `MolSource` has no `next(mol, grids, num_grids)` or `next(mol, grids)` overload.

- [ ] **Step 3: Add the grid overloads**

In `include/oeio/format_handler.h`, add `#include <oegrid.h>` near the other OpenEye includes (after `#include <oechem.h>`), and `#include <vector>` if not present. Add these overloads inside `class MolSource` (after the existing `next(OEChem::OEMolBase&)` overload):

```cpp
    /// \brief Read the next molecule and up to grids.size() scalar grids
    /// (caller-owned, by-reference).
    ///
    /// \param mol The molecule to populate.
    /// \param grids Caller-owned grids to fill; min(grids.size(), N) are filled.
    /// \param num_grids If non-null, receives N (the record's grid count).
    /// \returns true if a record was read, false at end-of-stream.
    ///
    /// Default reads the molecule only and reports N=0, so non-grid handlers
    /// ignore grids for free.
    virtual bool next(OEChem::OEMolBase& mol,
                      const std::vector<OESystem::OEScalarGrid*>& grids,
                      int* num_grids = nullptr) {
        (void)grids;
        if (!next(mol)) return false;   // EOF: return false, do NOT touch *num_grids
        if (num_grids) *num_grids = 0;  // success: molecule only, N=0
        return true;
    }

    /// \brief Read the next molecule and all N scalar grids into an
    /// owned vector (resized to N).
    ///
    /// Used by the grid iterator view, which does not know N in advance.
    ///
    /// \param mol The molecule to populate.
    /// \param grids Resized to N and filled with the record's grids.
    /// \returns true if a record was read, false at end-of-stream.
    ///
    /// Default reads the molecule only and clears grids (N=0).
    virtual bool next(OEChem::OEMolBase& mol,
                      std::vector<OESystem::OEScalarGrid>& grids) {
        grids.clear();
        return next(mol);
    }
```

Add this overload inside `class MolSink` (after the existing `write(const OEChem::OEMolBase&)`):

```cpp
    /// \brief Write a molecule plus grids.
    ///
    /// Default rejects a non-empty grid list (format has no grid support) and
    /// delegates to the molecule-only write when grids is empty.
    ///
    /// \param mol The molecule to write.
    /// \param grids The grids to write alongside the molecule.
    /// \returns true on success, false otherwise.
    virtual bool write(const OEChem::OEMolBase& mol,
                       const std::vector<const OESystem::OEScalarGrid*>& grids) {
        return grids.empty() ? write(mol) : false;
    }
```

- [ ] **Step 4: Run test to verify it passes**

```bash
cmake --build build-debug --target oeio_tests
cd build-debug && ctest -R 'MolSourceGridDefault' --output-on-failure; cd ..
```

Expected: PASS (both tests).

- [ ] **Step 5: Commit**

```bash
git add include/oeio/format_handler.h tests/cpp/test_cube_handler.cpp tests/cpp/CMakeLists.txt
git commit -m "feat: add defaulted grid overloads to MolSource/MolSink"
```

---

## Task 2: MolRange grid read_into and with_grids view

**Files:**
- Modify: `include/oeio/mol_range.h`, `src/mol_range.cpp`
- Test: `tests/cpp/test_cube_handler.cpp`

**Interfaces:**
- Consumes: Task 1's `MolSource::next(mol, grids, num_grids)` and `next(mol, grids)`.
- Produces:
  - `bool MolRange::read_into(OEChem::OEMolBase&, const std::vector<OESystem::OEScalarGrid*>&, int* num_grids = nullptr)` — forwards to source; returns true/false(EOF).
  - `GridMolRange MolRange::with_grids()` — a view whose iterator yields `std::pair<OEChem::OEMol, std::vector<OESystem::OEScalarGrid>>`, moving the source out of the `MolRange`.
  - `class GridMolRange` with `begin()`/`end()`, mirroring `TypedMolRange`.

- [ ] **Step 1: Write the failing test**

Add to `tests/cpp/test_cube_handler.cpp` (reuse the `OneMolSource` above, extended to report grids). First add a source that yields one molecule with 2 grids, then the tests:

```cpp
// A source yielding one record: one molecule + two 1x1x1 grids (values 10, 20).
class MolWithTwoGridsSource : public MolSource {
public:
    bool next(OEChem::OEGraphMol& mol) override {
        mol.Clear();
        if (done_) return false;
        done_ = true;
        return true;
    }
    bool next(OEChem::OEMolBase& mol, const std::vector<OESystem::OEScalarGrid*>& grids,
              int* num_grids) override {
        mol.Clear();
        if (done_) { return false; }
        done_ = true;
        if (num_grids) *num_grids = 2;
        float v0 = 10.0f, v1 = 20.0f;
        if (grids.size() > 0 && grids[0]) grids[0]->SetValues(&v0, 1);
        if (grids.size() > 1 && grids[1]) grids[1]->SetValues(&v1, 1);
        return true;
    }
    bool next(OEChem::OEMolBase& mol, std::vector<OESystem::OEScalarGrid>& grids) override {
        mol.Clear();
        if (done_) { grids.clear(); return false; }
        done_ = true;
        grids.assign(2, OESystem::OEScalarGrid(1,1,1, 0,0,0, 1.0f));
        float v0 = 10.0f, v1 = 20.0f;
        grids[0].SetValues(&v0, 1);
        grids[1].SetValues(&v1, 1);
        return true;
    }
private:
    bool done_ = false;
};

TEST(MolRangeGrids, ReadIntoFillsMinKN) {
    MolRange range(std::make_unique<MolWithTwoGridsSource>());
    OEChem::OEMol mol;
    OESystem::OEScalarGrid g0;
    std::vector<OESystem::OEScalarGrid*> grids = { &g0 };  // K=1, file N=2
    int n = -1;
    ASSERT_TRUE(range.read_into(mol, grids, &n));
    EXPECT_EQ(n, 2);                          // reports file's N
    EXPECT_FLOAT_EQ(*g0.GetValues(), 10.0f);  // grid 0 filled
    EXPECT_FALSE(range.read_into(mol, grids, &n));  // EOF -> false
}

TEST(MolRangeGrids, WithGridsYieldsAllN) {
    MolRange range(std::make_unique<MolWithTwoGridsSource>());
    int rows = 0;
    for (auto& [mol, grids] : range.with_grids()) {
        (void)mol;
        ++rows;
        ASSERT_EQ(grids.size(), 2u);
        EXPECT_FLOAT_EQ(*grids[0].GetValues(), 10.0f);
        EXPECT_FLOAT_EQ(*grids[1].GetValues(), 20.0f);
    }
    EXPECT_EQ(rows, 1);
}
```

Add `#include "oeio/mol_range.h"` and `#include <memory>` to the test file if not already present.

- [ ] **Step 2: Run test to verify it fails**

```bash
cmake --build build-debug --target oeio_tests 2>&1 | tail -20
```

Expected: FAIL to compile — `MolRange` has no `read_into(mol, grids, num_grids)` or `with_grids()`.

- [ ] **Step 3: Add read_into grid overload + GridMolRange**

In `include/oeio/mol_range.h`, add `#include <oegrid.h>`, `#include <utility>`, and `#include <vector>` at the top (after existing includes). Forward-declare after `namespace oeio {` (near the `TypedMolRange` forward declaration):

```cpp
class GridMolRange;
```

Inside `class MolRange`, after the existing `bool read_into(OEChem::OEMolBase& mol);` declaration, add:

```cpp
    /// \brief Read the next molecule and up to grids.size() caller-owned grids.
    ///
    /// Distinct from read_into(mol): this fills grids alongside the molecule.
    /// Fills min(grids.size(), N) grids; leaves extras untouched; skips surplus
    /// file grids. \param num_grids (if non-null) receives N, the file's grid
    /// count for this record.
    ///
    /// \returns true while records remain, false at end-of-stream (same
    /// truthiness as read_into(mol), so `while (read_into(mol, grids, &n))`
    /// terminates correctly).
    bool read_into(OEChem::OEMolBase& mol,
                   const std::vector<OESystem::OEScalarGrid*>& grids,
                   int* num_grids = nullptr);

    /// \brief Return a view that yields (molecule, all-N-grids) per record.
    ///
    /// Moves the underlying MolSource into the returned view (like as<T>()).
    /// Only valid directly on a read(...) range — filter/transform produce
    /// molecule-only ranges that report N=0.
    ///
    /// \returns A GridMolRange over the moved source.
    GridMolRange with_grids();
```

After the `TypedMolRange` template class definition (and before the `template <typename T> TypedMolRange<T> MolRange::as()` definition, or after it — both are inside `namespace oeio`), add the `GridMolRange` class:

```cpp
/// \brief A view over a MolSource that yields (molecule, grids) per record.
///
/// The iterator calls MolSource::next(mol, grids) — the owned-grid overload —
/// which resizes the grid vector to N and fills all N, so the view never needs
/// to know N in advance.
class GridMolRange {
public:
    using Value = std::pair<OEChem::OEMol, std::vector<OESystem::OEScalarGrid>>;

    explicit GridMolRange(std::unique_ptr<MolSource> source)
        : source_(std::move(source)) {}

    GridMolRange(GridMolRange&&) noexcept = default;
    GridMolRange& operator=(GridMolRange&&) noexcept = default;
    GridMolRange(const GridMolRange&) = delete;
    GridMolRange& operator=(const GridMolRange&) = delete;

    struct Sentinel {};

    class Iterator {
    public:
        using value_type = Value;
        using reference = Value&;
        using pointer = Value*;
        using difference_type = std::ptrdiff_t;
        using iterator_category = std::input_iterator_tag;

        Iterator() = default;

        reference operator*() { return value_; }
        pointer operator->() { return &value_; }
        Iterator& operator++() {
            done_ = !source_ || !source_->next(value_.first, value_.second);
            return *this;
        }
        bool operator==(const Sentinel&) const { return done_; }
        bool operator!=(const Sentinel& s) const { return !(*this == s); }

    private:
        friend class GridMolRange;
        explicit Iterator(MolSource* source) : source_(source), done_(false) {
            ++(*this);
        }
        MolSource* source_ = nullptr;
        Value value_;
        bool done_ = true;
    };

    Iterator begin() { return Iterator(source_.get()); }
    Sentinel end() const { return Sentinel{}; }

private:
    std::unique_ptr<MolSource> source_;
};
```

In `src/mol_range.cpp`, add the two out-of-line definitions after the existing `read_into` definition:

```cpp
bool MolRange::read_into(OEChem::OEMolBase& mol,
                         const std::vector<OESystem::OEScalarGrid*>& grids,
                         int* num_grids) {
    return source_ && source_->next(mol, grids, num_grids);
}

GridMolRange MolRange::with_grids() {
    return GridMolRange(release_source());
}
```

- [ ] **Step 4: Run test to verify it passes**

```bash
cmake --build build-debug --target oeio_tests
cd build-debug && ctest -R 'MolRangeGrids' --output-on-failure; cd ..
```

Expected: PASS (both tests).

- [ ] **Step 5: Commit**

```bash
git add include/oeio/mol_range.h src/mol_range.cpp tests/cpp/test_cube_handler.cpp
git commit -m "feat: add MolRange grid read_into and with_grids view"
```

---

## Task 3: Writer grid append

**Files:**
- Modify: `include/oeio/write.h`, `src/write.cpp`
- Test: `tests/cpp/test_cube_handler.cpp`

**Interfaces:**
- Consumes: Task 1's `MolSink::write(mol, grids)`.
- Produces: `bool Writer::append(const OEChem::OEMolBase&, const std::vector<const OESystem::OEScalarGrid*>&)`.

- [ ] **Step 1: Write the failing test**

Add to `tests/cpp/test_cube_handler.cpp` a recording sink and a test:

```cpp
// A sink that records whether the grid write overload was called and with how
// many grids.
class RecordingSink : public MolSink {
public:
    bool write(const OEChem::OEMolBase&) override { mol_writes++; return true; }
    bool write(const OEChem::OEMolBase&,
               const std::vector<const OESystem::OEScalarGrid*>& grids) override {
        last_grid_count = static_cast<int>(grids.size());
        return true;
    }
    void close() override {}
    int mol_writes = 0;
    int last_grid_count = -1;
};

TEST(WriterGrids, AppendForwardsGrids) {
    auto sink = std::make_unique<RecordingSink>();
    RecordingSink* raw = sink.get();
    Writer writer(std::move(sink));
    OEChem::OEMol mol;
    OESystem::OEScalarGrid g0, g1;
    std::vector<const OESystem::OEScalarGrid*> grids = { &g0, &g1 };
    EXPECT_TRUE(writer.append(mol, grids));
    EXPECT_EQ(raw->last_grid_count, 2);
}
```

Add `#include "oeio/write.h"` to the test file if not present.

- [ ] **Step 2: Run test to verify it fails**

```bash
cmake --build build-debug --target oeio_tests 2>&1 | tail -20
```

Expected: FAIL to compile — `Writer` has no `append(mol, grids)`.

- [ ] **Step 3: Add the Writer grid overload**

In `include/oeio/write.h`, add `#include <oegrid.h>` and `#include <vector>` at the top, and add inside `class Writer` after the existing `bool append(const OEChem::OEMolBase& mol);`:

```cpp
    /// \brief Write a molecule plus grids to the file.
    ///
    /// Forwards to the sink's grid overload. Returns false if the underlying
    /// format does not support grids (the default MolSink rejects non-empty
    /// grid lists); grid-capable sinks such as the CUBE handler perform the
    /// write or raise FormatError on invalid input.
    ///
    /// \param mol The molecule to write.
    /// \param grids The grids to write alongside the molecule.
    /// \returns true on success, false otherwise.
    bool append(const OEChem::OEMolBase& mol,
                const std::vector<const OESystem::OEScalarGrid*>& grids);
```

In `src/write.cpp`, add after the existing `Writer::append` definition:

```cpp
bool Writer::append(const OEChem::OEMolBase& mol,
                    const std::vector<const OESystem::OEScalarGrid*>& grids) {
    return sink_ ? sink_->write(mol, grids) : false;
}
```

- [ ] **Step 4: Run test to verify it passes**

```bash
cmake --build build-debug --target oeio_tests
cd build-debug && ctest -R 'WriterGrids' --output-on-failure; cd ..
```

Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add include/oeio/write.h src/write.cpp tests/cpp/test_cube_handler.cpp
git commit -m "feat: add Writer grid append overload"
```

---

## Task 4: CUBE geometry & unit helpers

**Files:**
- Create: `include/oeio/cube_grid.h`, `src/cube_grid.cpp`
- Modify: `CMakeLists.txt` (add `src/cube_grid.cpp` to `OEIO_SOURCES`)
- Test: `tests/cpp/test_cube_handler.cpp`

**Interfaces:**
- Consumes: nothing new.
- Produces (in `namespace oeio::cube`):
  - `constexpr double BOHR_TO_ANGSTROM = 0.52917721067;`
  - `struct CubeAxes { double origin[3]; int nvox[3]; double vec[3][3]; };` — raw header geometry (in whatever unit the header used, before conversion).
  - `bool is_axis_aligned_uniform(const CubeAxes&, double tol, double& spacing_out);` — true iff each axis vector is parallel to its Cartesian axis (off-diagonal < tol), positive diagonal (> tol), and all three diagonal magnitudes equal (within tol); writes the common spacing.
  - `void origin_to_mid(const double origin[3], const int nvox[3], double spacing, double mid_out[3]);`
  - `void mid_to_origin(const double mid[3], const int nvox[3], double spacing, double origin_out[3]);`

- [ ] **Step 1: Write the failing test**

Add to `tests/cpp/test_cube_handler.cpp`:

```cpp
#include "oeio/cube_grid.h"

TEST(CubeGrid, AxisAlignedUniformAccepted) {
    oeio::cube::CubeAxes ax{};
    ax.nvox[0] = ax.nvox[1] = ax.nvox[2] = 3;
    ax.vec[0][0] = 0.5; ax.vec[1][1] = 0.5; ax.vec[2][2] = 0.5;  // cubic, positive
    double spacing = 0.0;
    EXPECT_TRUE(oeio::cube::is_axis_aligned_uniform(ax, 1e-6, spacing));
    EXPECT_DOUBLE_EQ(spacing, 0.5);
}

TEST(CubeGrid, SkewedRejected) {
    oeio::cube::CubeAxes ax{};
    ax.nvox[0] = ax.nvox[1] = ax.nvox[2] = 3;
    ax.vec[0][0] = 0.5; ax.vec[0][1] = 0.1;  // off-diagonal -> skew
    ax.vec[1][1] = 0.5; ax.vec[2][2] = 0.5;
    double spacing = 0.0;
    EXPECT_FALSE(oeio::cube::is_axis_aligned_uniform(ax, 1e-6, spacing));
}

TEST(CubeGrid, AnisotropicRejected) {
    oeio::cube::CubeAxes ax{};
    ax.nvox[0] = ax.nvox[1] = ax.nvox[2] = 3;
    ax.vec[0][0] = 0.5; ax.vec[1][1] = 0.6; ax.vec[2][2] = 0.5;  // unequal
    double spacing = 0.0;
    EXPECT_FALSE(oeio::cube::is_axis_aligned_uniform(ax, 1e-6, spacing));
}

TEST(CubeGrid, ReflectedRejected) {
    oeio::cube::CubeAxes ax{};
    ax.nvox[0] = ax.nvox[1] = ax.nvox[2] = 3;
    ax.vec[0][0] = -0.5;  // negative diagonal -> reflected
    ax.vec[1][1] = 0.5; ax.vec[2][2] = 0.5;
    double spacing = 0.0;
    EXPECT_FALSE(oeio::cube::is_axis_aligned_uniform(ax, 1e-6, spacing));
}

TEST(CubeGrid, OriginMidpointRoundTrip) {
    double origin[3] = { 1.0, 2.0, 3.0 };
    int nvox[3] = { 3, 5, 7 };
    double spacing = 0.5;
    double mid[3], origin_back[3];
    oeio::cube::origin_to_mid(origin, nvox, spacing, mid);
    // mid = origin + s*((n-1)/2)
    EXPECT_DOUBLE_EQ(mid[0], 1.0 + 0.5 * 1.0);  // (3-1)/2 = 1
    EXPECT_DOUBLE_EQ(mid[1], 2.0 + 0.5 * 2.0);  // (5-1)/2 = 2
    EXPECT_DOUBLE_EQ(mid[2], 3.0 + 0.5 * 3.0);  // (7-1)/2 = 3
    oeio::cube::mid_to_origin(mid, nvox, spacing, origin_back);
    EXPECT_DOUBLE_EQ(origin_back[0], origin[0]);
    EXPECT_DOUBLE_EQ(origin_back[1], origin[1]);
    EXPECT_DOUBLE_EQ(origin_back[2], origin[2]);
}
```

- [ ] **Step 2: Run test to verify it fails**

```bash
cmake --build build-debug --target oeio_tests 2>&1 | tail -20
```

Expected: FAIL — `oeio/cube_grid.h` does not exist.

- [ ] **Step 3: Implement the helpers**

Create `include/oeio/cube_grid.h`:

```cpp
#pragma once

/// \file cube_grid.h
/// \brief Geometry and unit helpers for Gaussian CUBE grids.

namespace oeio {
namespace cube {

/// CODATA Bohr radius in Angstrom (1 Bohr = 0.52917721067 A).
constexpr double BOHR_TO_ANGSTROM = 0.52917721067;

/// Raw CUBE header geometry (origin, voxel counts, and the three axis vectors),
/// in the unit the header used (converted to Angstrom by the caller afterward).
struct CubeAxes {
    double origin[3];
    int nvox[3];
    double vec[3][3];  // vec[i] is the step vector along grid dimension i
};

/// \brief Test whether the axes describe an axis-aligned, positively-oriented,
/// cubic-voxel grid, and if so report the common spacing.
///
/// Requires each axis vector parallel to its Cartesian axis (off-diagonal
/// magnitude <= tol), positive diagonal (> tol), and equal diagonal magnitudes
/// across all three axes (within tol).
///
/// \param ax The raw axis geometry.
/// \param tol Absolute tolerance for the checks.
/// \param spacing_out Set to the common axis length when the function returns true.
/// \returns true iff the grid is axis-aligned/positive/cubic.
bool is_axis_aligned_uniform(const CubeAxes& ax, double tol, double& spacing_out);

/// \brief Convert a CUBE origin (corner) to an OEScalarGrid midpoint.
///
/// mid = origin + spacing * ((nx-1)/2, (ny-1)/2, (nz-1)/2)
void origin_to_mid(const double origin[3], const int nvox[3], double spacing,
                   double mid_out[3]);

/// \brief Convert an OEScalarGrid midpoint to a CUBE origin (corner).
///
/// origin = mid - spacing * ((nx-1)/2, (ny-1)/2, (nz-1)/2)
void mid_to_origin(const double mid[3], const int nvox[3], double spacing,
                   double origin_out[3]);

}  // namespace cube
}  // namespace oeio
```

Create `src/cube_grid.cpp`:

```cpp
/// \file cube_grid.cpp
/// \brief Implementation of CUBE geometry and unit helpers.

#include "oeio/cube_grid.h"

#include <cmath>

namespace oeio {
namespace cube {

bool is_axis_aligned_uniform(const CubeAxes& ax, double tol, double& spacing_out) {
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            if (i == j) continue;
            if (std::fabs(ax.vec[i][j]) > tol) return false;  // off-diagonal -> skew
        }
    }
    const double s0 = ax.vec[0][0];
    const double s1 = ax.vec[1][1];
    const double s2 = ax.vec[2][2];
    if (s0 <= tol || s1 <= tol || s2 <= tol) return false;    // reflected/zero
    if (std::fabs(s0 - s1) > tol || std::fabs(s0 - s2) > tol) return false;  // anisotropic
    spacing_out = s0;
    return true;
}

void origin_to_mid(const double origin[3], const int nvox[3], double spacing,
                   double mid_out[3]) {
    for (int i = 0; i < 3; ++i) {
        mid_out[i] = origin[i] + spacing * ((nvox[i] - 1) / 2.0);
    }
}

void mid_to_origin(const double mid[3], const int nvox[3], double spacing,
                   double origin_out[3]) {
    for (int i = 0; i < 3; ++i) {
        origin_out[i] = mid[i] - spacing * ((nvox[i] - 1) / 2.0);
    }
}

}  // namespace cube
}  // namespace oeio
```

Add `src/cube_grid.cpp` to `OEIO_SOURCES` in `CMakeLists.txt` (after `src/pipeline.cpp`).

- [ ] **Step 4: Run test to verify it passes**

```bash
cmake --build build-debug --target oeio_tests
cd build-debug && ctest -R 'CubeGrid' --output-on-failure; cd ..
```

Expected: PASS (all 5 tests).

- [ ] **Step 5: Commit**

```bash
git add include/oeio/cube_grid.h src/cube_grid.cpp CMakeLists.txt tests/cpp/test_cube_handler.cpp
git commit -m "feat: add CUBE geometry and unit helpers"
```

---

## Task 5: CubeMolSource — parse CUBE into molecule + grids

**Files:**
- Create: `include/oeio/cube_handler.h`, `src/cube_reader.cpp`
- Modify: `CMakeLists.txt` (add `src/cube_reader.cpp`)
- Create: `tests/data/single_grid.cube`, `tests/data/mo_3grid.cube`, `tests/data/skewed.cube`, `tests/data/anisotropic.cube`, `tests/data/reflected.cube`, `tests/data/angstrom.cube`, `tests/data/truncated.cube`
- Test: `tests/cpp/test_cube_handler.cpp`

**Interfaces:**
- Consumes: Task 1 (`MolSource`), Task 4 (`cube::` helpers).
- Produces: `class oeio::builtin::CubeMolSource : public MolSource` implementing all three `next` overloads. Declared in `include/oeio/cube_handler.h`.

- [ ] **Step 1: Write the test data files**

Create `tests/data/single_grid.cube` — 1 atom (carbon at origin), a 2×2×2 grid, positive voxel counts (Bohr), origin (0,0,0), spacing 0.5 Bohr, values 0..7:

```
CUBE file generated for oeio tests
Density
    1    0.000000    0.000000    0.000000
    2    0.500000    0.000000    0.000000
    2    0.000000    0.500000    0.000000
    2    0.000000    0.000000    0.500000
    6    6.000000    0.000000    0.000000    0.000000
   0.00000   1.00000   2.00000   3.00000
   4.00000   5.00000   6.00000   7.00000
```

Create `tests/data/mo_3grid.cube` — 1 atom, negative atom count (MO cube), a 1×1×2 grid with 3 orbitals, orbital header line, values interleaved orbital-fastest (voxel0: 0,1,2 ; voxel1: 10,11,12):

```
MO cube file for oeio tests
MO coefficients
   -1    0.000000    0.000000    0.000000
    1    0.500000    0.000000    0.000000
    1    0.000000    0.500000    0.000000
    2    0.000000    0.000000    0.500000
    6    6.000000    0.000000    0.000000    0.000000
    3    1    2    3
   0.00000   1.00000   2.00000  10.00000  11.00000  12.00000
```

Create `tests/data/skewed.cube` — like single_grid but with a non-zero off-diagonal in the first axis vector (skew), to be rejected:

```
Skewed CUBE (must be rejected)
Density
    1    0.000000    0.000000    0.000000
    2    0.500000    0.100000    0.000000
    2    0.000000    0.500000    0.000000
    2    0.000000    0.000000    0.500000
    6    6.000000    0.000000    0.000000    0.000000
   0.00000   1.00000   2.00000   3.00000
   4.00000   5.00000   6.00000   7.00000
```

Create `tests/data/anisotropic.cube` — unequal axis lengths (0.5/0.6/0.5), to be rejected:

```
Anisotropic CUBE (must be rejected)
Density
    1    0.000000    0.000000    0.000000
    2    0.500000    0.000000    0.000000
    2    0.000000    0.600000    0.000000
    2    0.000000    0.000000    0.500000
    6    6.000000    0.000000    0.000000    0.000000
   0.00000   1.00000   2.00000   3.00000
   4.00000   5.00000   6.00000   7.00000
```

Create `tests/data/reflected.cube` — negative diagonal on the first axis, to be rejected:

```
Reflected CUBE (must be rejected)
Density
    1    0.000000    0.000000    0.000000
    2   -0.500000    0.000000    0.000000
    2    0.000000    0.500000    0.000000
    2    0.000000    0.000000    0.500000
    6    6.000000    0.000000    0.000000    0.000000
   0.00000   1.00000   2.00000   3.00000
   4.00000   5.00000   6.00000   7.00000
```

Create `tests/data/angstrom.cube` — negative voxel counts (coordinates in Ångström), single atom at (1,0,0) Å, spacing 0.5 Å, so no Bohr conversion is applied:

```
Angstrom-unit CUBE (negative voxel counts)
Density
    1    0.000000    0.000000    0.000000
   -2    0.500000    0.000000    0.000000
   -2    0.000000    0.500000    0.000000
   -2    0.000000    0.000000    0.500000
    6    6.000000    1.000000    0.000000    0.000000
   0.00000   1.00000   2.00000   3.00000
   4.00000   5.00000   6.00000   7.00000
```

Create `tests/data/truncated.cube` — a valid header but the volumetric block has fewer than nx·ny·nz values (only 3 of 8), to trigger the truncation error:

```
Truncated CUBE (must be rejected)
Density
    1    0.000000    0.000000    0.000000
    2    0.500000    0.000000    0.000000
    2    0.000000    0.500000    0.000000
    2    0.000000    0.000000    0.500000
    6    6.000000    0.000000    0.000000    0.000000
   0.00000   1.00000   2.00000
```

- [ ] **Step 2: Write the failing test**

Add to `tests/cpp/test_cube_handler.cpp`. Use a fixture that resolves the data dir from a compile definition (see Step 4 note) or a relative path. For simplicity use a helper that reads from `OEIO_TEST_DATA_DIR` (a compile definition added in Step 4):

```cpp
#include "oeio/cube_handler.h"
#include <string>

namespace {
std::string data_path(const char* name) {
    return std::string(OEIO_TEST_DATA_DIR) + "/" + name;
}
}

TEST(CubeReader, SingleGridReadsMolAndGrid) {
    oeio::builtin::CubeMolSource src(data_path("single_grid.cube"));
    OEChem::OEMol mol;
    std::vector<OESystem::OEScalarGrid> grids;
    ASSERT_TRUE(src.next(mol, grids));
    EXPECT_EQ(mol.NumAtoms(), 1u);
    ASSERT_EQ(grids.size(), 1u);
    EXPECT_EQ(grids[0].GetXDim(), 2u);
    EXPECT_EQ(grids[0].GetYDim(), 2u);
    EXPECT_EQ(grids[0].GetZDim(), 2u);
    // spacing 0.5 Bohr -> Angstrom
    EXPECT_NEAR(grids[0].GetSpacing(), 0.5 * oeio::cube::BOHR_TO_ANGSTROM, 1e-5);
    EXPECT_FLOAT_EQ(grids[0].GetValues()[0], 0.0f);
    EXPECT_FLOAT_EQ(grids[0].GetValues()[7], 7.0f);
    EXPECT_FALSE(src.next(mol, grids));  // one record only
}

TEST(CubeReader, MoCubeReadsThreeGrids) {
    oeio::builtin::CubeMolSource src(data_path("mo_3grid.cube"));
    OEChem::OEMol mol;
    std::vector<OESystem::OEScalarGrid> grids;
    ASSERT_TRUE(src.next(mol, grids));
    ASSERT_EQ(grids.size(), 3u);
    // orbital-fastest de-interleave: grid0 = {0,10}, grid1 = {1,11}, grid2 = {2,12}
    EXPECT_FLOAT_EQ(grids[0].GetValues()[0], 0.0f);
    EXPECT_FLOAT_EQ(grids[0].GetValues()[1], 10.0f);
    EXPECT_FLOAT_EQ(grids[1].GetValues()[0], 1.0f);
    EXPECT_FLOAT_EQ(grids[2].GetValues()[1], 12.0f);
}

TEST(CubeReader, ReadIntoFillsMinKN) {
    oeio::builtin::CubeMolSource src(data_path("mo_3grid.cube"));
    OEChem::OEMol mol;
    OESystem::OEScalarGrid g0;
    std::vector<OESystem::OEScalarGrid*> grids = { &g0 };  // K=1, N=3
    int n = -1;
    ASSERT_TRUE(src.next(mol, grids, &n));
    EXPECT_EQ(n, 3);
    EXPECT_FLOAT_EQ(g0.GetValues()[0], 0.0f);
}

TEST(CubeReader, SkewedRejected) {
    oeio::builtin::CubeMolSource src(data_path("skewed.cube"));
    OEChem::OEMol mol;
    std::vector<OESystem::OEScalarGrid> grids;
    EXPECT_THROW(src.next(mol, grids), oeio::FormatError);
}

TEST(CubeReader, AnisotropicRejected) {
    oeio::builtin::CubeMolSource src(data_path("anisotropic.cube"));
    OEChem::OEMol mol;
    std::vector<OESystem::OEScalarGrid> grids;
    EXPECT_THROW(src.next(mol, grids), oeio::FormatError);
}

TEST(CubeReader, ReflectedRejected) {
    oeio::builtin::CubeMolSource src(data_path("reflected.cube"));
    OEChem::OEMol mol;
    std::vector<OESystem::OEScalarGrid> grids;
    EXPECT_THROW(src.next(mol, grids), oeio::FormatError);
}

TEST(CubeReader, TruncatedVolumetricBlockRejected) {
    oeio::builtin::CubeMolSource src(data_path("truncated.cube"));
    OEChem::OEMol mol;
    std::vector<OESystem::OEScalarGrid> grids;
    EXPECT_THROW(src.next(mol, grids), oeio::FormatError);
}

TEST(CubeReader, AngstromUnitsNoBohrConversion) {
    // Negative voxel counts => coordinates already in Angstrom; spacing stays 0.5.
    oeio::builtin::CubeMolSource src(data_path("angstrom.cube"));
    OEChem::OEMol mol;
    std::vector<OESystem::OEScalarGrid> grids;
    ASSERT_TRUE(src.next(mol, grids));
    ASSERT_EQ(grids.size(), 1u);
    EXPECT_NEAR(grids[0].GetSpacing(), 0.5f, 1e-5);  // NOT scaled by Bohr factor
    // Atom at (1,0,0) Angstrom stays at x=1.0 (no Bohr->A scaling).
    float xyz[3];
    OESystem::OEIter<const OEChem::OEAtomBase> ai = mol.GetAtoms();
    ASSERT_TRUE(bool(ai));
    mol.GetCoords(&*ai, xyz);
    EXPECT_NEAR(xyz[0], 1.0f, 1e-4);
}
```

- [ ] **Step 3: Run test to verify it fails**

```bash
cmake --build build-debug --target oeio_tests 2>&1 | tail -20
```

Expected: FAIL — `oeio/cube_handler.h` / `CubeMolSource` do not exist.

- [ ] **Step 4: Wire the test-data dir and declare CubeMolSource**

In `tests/cpp/CMakeLists.txt`, after the `add_executable(oeio_tests ...)` block, add a compile definition so tests can find the data files:

```cmake
target_compile_definitions(oeio_tests PRIVATE
    OEIO_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/../data")
```

(Create the `tests/data/` directory when adding the sample files in Step 1.)

Create `include/oeio/cube_handler.h`:

```cpp
#pragma once

/// \file cube_handler.h
/// \brief Built-in Gaussian CUBE format handler.

#include <memory>
#include <string>
#include <vector>

#include <oechem.h>
#include <oegrid.h>

#include "oeio/format_handler.h"

namespace oeio {
namespace builtin {

/// \brief MolSource that reads Gaussian CUBE files (molecule + N scalar grids).
class CubeMolSource : public MolSource {
public:
    explicit CubeMolSource(const std::string& path);

    bool next(OEChem::OEGraphMol& mol) override;
    bool next(OEChem::OEMolBase& mol,
              const std::vector<OESystem::OEScalarGrid*>& grids,
              int* num_grids = nullptr) override;
    bool next(OEChem::OEMolBase& mol,
              std::vector<OESystem::OEScalarGrid>& grids) override;

private:
    // Reads one CUBE record from the file into mol + owned grids.
    // Returns false if the stream is exhausted (already consumed the single record).
    bool read_record(OEChem::OEMolBase& mol,
                     std::vector<OESystem::OEScalarGrid>& grids);

    std::string path_;
    bool consumed_ = false;  // CUBE holds exactly one record
};

}  // namespace builtin
}  // namespace oeio
```

Create `src/cube_reader.cpp`:

```cpp
/// \file cube_reader.cpp
/// \brief CUBE parsing: file -> OEMol + N OEScalarGrid.

#include "oeio/cube_handler.h"

#include "oeio/cube_grid.h"
#include "oeio/exceptions.h"

#include <cmath>
#include <fstream>
#include <sstream>
#include <vector>

namespace oeio {
namespace builtin {

namespace {
constexpr double AXIS_TOL = 1e-6;

// Read the next whitespace-delimited token stream line, throwing on failure.
std::vector<double> parse_doubles(std::istream& in, int count, const char* what) {
    std::vector<double> out;
    out.reserve(count);
    double v;
    for (int i = 0; i < count; ++i) {
        if (!(in >> v)) {
            throw FormatError(std::string("oeio: CUBE: malformed ") + what);
        }
        out.push_back(v);
    }
    return out;
}
}  // namespace

CubeMolSource::CubeMolSource(const std::string& path) : path_(path) {}

bool CubeMolSource::next(OEChem::OEGraphMol& mol) {
    std::vector<OESystem::OEScalarGrid> grids;  // discarded
    return read_record(mol, grids);
}

bool CubeMolSource::next(OEChem::OEMolBase& mol,
                        const std::vector<OESystem::OEScalarGrid*>& grids,
                        int* num_grids) {
    std::vector<OESystem::OEScalarGrid> owned;
    if (!read_record(mol, owned)) return false;
    if (num_grids) *num_grids = static_cast<int>(owned.size());
    const std::size_t k = std::min(grids.size(), owned.size());
    for (std::size_t i = 0; i < k; ++i) {
        if (grids[i]) *grids[i] = owned[i];  // copy-assign into caller's grid
    }
    return true;
}

bool CubeMolSource::next(OEChem::OEMolBase& mol,
                        std::vector<OESystem::OEScalarGrid>& grids) {
    return read_record(mol, grids);
}

bool CubeMolSource::read_record(OEChem::OEMolBase& mol,
                               std::vector<OESystem::OEScalarGrid>& grids) {
    mol.Clear();
    grids.clear();
    if (consumed_) return false;
    consumed_ = true;

    std::ifstream in(path_);
    if (!in) {
        throw FileError("oeio: unable to open '" + path_ + "' for reading");
    }

    std::string comment1, comment2;
    std::getline(in, comment1);
    std::getline(in, comment2);

    // Line 3: atom count + origin.
    long natom_raw = 0;
    if (!(in >> natom_raw)) throw FormatError("oeio: CUBE: missing atom count");
    const bool mo_cube = natom_raw < 0;
    const long natom = std::labs(natom_raw);
    auto origin = parse_doubles(in, 3, "origin");

    // Lines 4-6: voxel counts + axis vectors.
    cube::CubeAxes ax{};
    ax.origin[0] = origin[0]; ax.origin[1] = origin[1]; ax.origin[2] = origin[2];
    bool angstrom = false;
    for (int i = 0; i < 3; ++i) {
        long nv = 0;
        if (!(in >> nv)) throw FormatError("oeio: CUBE: missing voxel count");
        if (nv < 0) angstrom = true;   // negative voxel count -> Angstrom
        ax.nvox[i] = static_cast<int>(std::labs(nv));
        auto row = parse_doubles(in, 3, "axis vector");
        ax.vec[i][0] = row[0]; ax.vec[i][1] = row[1]; ax.vec[i][2] = row[2];
    }

    double spacing = 0.0;
    if (!cube::is_axis_aligned_uniform(ax, AXIS_TOL, spacing)) {
        throw FormatError(
            "oeio: CUBE: only axis-aligned, positively-oriented, cubic-voxel "
            "grids are supported (v1); rotated/skewed/reflected/anisotropic "
            "axes rejected");
    }

    // Unit conversion factor to Angstrom (positive voxel count -> Bohr).
    const double to_ang = angstrom ? 1.0 : cube::BOHR_TO_ANGSTROM;

    // Atoms: atomic number, charge, x, y, z. Build the molecule (coords in A).
    for (long a = 0; a < natom; ++a) {
        auto atom_line = parse_doubles(in, 5, "atom line");
        OEChem::OEAtomBase* atom = mol.NewAtom(static_cast<unsigned int>(atom_line[0]));
        const float x = static_cast<float>(atom_line[2] * to_ang);
        const float y = static_cast<float>(atom_line[3] * to_ang);
        const float z = static_cast<float>(atom_line[4] * to_ang);
        mol.SetCoords(atom, OESystem::OEFloatArray{x, y, z});
    }

    // MO cube: extra header line "M id1 id2 ... idM".
    int ngrid = 1;
    if (mo_cube) {
        long m = 0;
        if (!(in >> m)) throw FormatError("oeio: CUBE: missing orbital count");
        ngrid = static_cast<int>(m);
        for (long i = 0; i < m; ++i) {
            long id;
            if (!(in >> id)) throw FormatError("oeio: CUBE: malformed orbital ids");
        }
        if (ngrid < 1) throw FormatError("oeio: CUBE: non-positive orbital count");
    }

    // Grid geometry in Angstrom.
    const double spacing_ang = spacing * to_ang;
    double origin_ang[3] = { ax.origin[0] * to_ang, ax.origin[1] * to_ang,
                             ax.origin[2] * to_ang };
    double mid[3];
    cube::origin_to_mid(origin_ang, ax.nvox, spacing_ang, mid);

    const std::size_t voxels =
        static_cast<std::size_t>(ax.nvox[0]) * ax.nvox[1] * ax.nvox[2];

    // Allocate N grids, each nx*ny*nz.
    grids.reserve(ngrid);
    std::vector<std::vector<float>> buffers(ngrid, std::vector<float>(voxels));

    // Volumetric block: voxels*ngrid values, orbital-fastest then z,y,x.
    for (std::size_t vx = 0; vx < voxels; ++vx) {
        for (int g = 0; g < ngrid; ++g) {
            double val;
            if (!(in >> val)) {
                throw FormatError("oeio: CUBE: truncated volumetric block");
            }
            buffers[g][vx] = static_cast<float>(val);
        }
    }

    for (int g = 0; g < ngrid; ++g) {
        OESystem::OEScalarGrid grid(
            ax.nvox[0], ax.nvox[1], ax.nvox[2],
            static_cast<float>(mid[0]), static_cast<float>(mid[1]),
            static_cast<float>(mid[2]), static_cast<float>(spacing_ang));
        grid.SetValues(buffers[g].data(), static_cast<unsigned int>(voxels));
        grids.push_back(grid);
    }

    return true;
}

}  // namespace builtin
}  // namespace oeio
```

Add `src/cube_reader.cpp` to `OEIO_SOURCES` in `CMakeLists.txt`.

Note: verify `OESystem::OEFloatArray` construction from an initializer list compiles; if not, build a `float coords[3]` array and pass it to `SetCoords`. Confirm `mol.SetCoords(atom, coords)` signature against `<oechem.h>` during implementation and adjust if the API expects a pointer.

- [ ] **Step 5: Run tests to verify they pass**

```bash
cmake --build build-debug --target oeio_tests
cd build-debug && ctest -R 'CubeReader' --output-on-failure; cd ..
```

Expected: PASS (all CubeReader tests) — single grid, MO 3-grid de-interleave, read_into min(K,N), skewed/anisotropic/reflected/truncated rejection, and Ångström (negative voxel count) with no Bohr conversion.

- [ ] **Step 6: Commit**

```bash
git add include/oeio/cube_handler.h src/cube_reader.cpp CMakeLists.txt tests/cpp/CMakeLists.txt tests/cpp/test_cube_handler.cpp tests/data/
git commit -m "feat: add CubeMolSource CUBE parser"
```

---

## Task 6: CubeMolSink — serialize molecule + grids to CUBE

**Files:**
- Modify: `include/oeio/cube_handler.h` (add `CubeMolSink`), create `src/cube_writer.cpp`
- Modify: `CMakeLists.txt` (add `src/cube_writer.cpp`)
- Test: `tests/cpp/test_cube_handler.cpp`

**Interfaces:**
- Consumes: Task 1 (`MolSink`), Task 4 (`cube::` helpers), Task 5 (`CubeMolSource` for round-trip).
- Produces: `class oeio::builtin::CubeMolSink : public MolSink` with `write(mol)` (raises — CUBE needs grids), `write(mol, grids)`, and `close()`.

- [ ] **Step 1: Write the failing test**

Add to `tests/cpp/test_cube_handler.cpp` a round-trip test (write → read back) using a temp dir like the existing handler tests:

```cpp
#include <filesystem>

TEST(CubeWriter, RoundTripSingleGridPreservesOriginAndValues) {
    auto tmp = std::filesystem::temp_directory_path() /
               ("oeio_cube_" + std::to_string(getpid()) + ".cube");

    // Build a molecule (1 carbon at 1,2,3 A) and a 2x2x2 grid with a known
    // non-zero origin so the origin<->midpoint mapping is exercised.
    OEChem::OEMol mol;
    OEChem::OEAtomBase* a = mol.NewAtom(6);
    float coords[3] = { 1.0f, 2.0f, 3.0f };
    mol.SetCoords(a, coords);

    // midpoint chosen so derived origin is (0.5,0.5,0.5) A with spacing 0.5, n=2:
    // mid = origin + s*((2-1)/2) = 0.5 + 0.25 = 0.75
    OESystem::OEScalarGrid g(2, 2, 2, 0.75f, 0.75f, 0.75f, 0.5f);
    std::vector<float> vals = {0,1,2,3,4,5,6,7};
    g.SetValues(vals.data(), 8);

    {
        oeio::builtin::CubeMolSink sink(tmp.string());
        std::vector<const OESystem::OEScalarGrid*> grids = { &g };
        ASSERT_TRUE(sink.write(mol, grids));
        sink.close();
    }

    oeio::builtin::CubeMolSource src(tmp.string());
    OEChem::OEMol back;
    std::vector<OESystem::OEScalarGrid> back_grids;
    ASSERT_TRUE(src.next(back, back_grids));
    EXPECT_EQ(back.NumAtoms(), 1u);
    ASSERT_EQ(back_grids.size(), 1u);
    EXPECT_EQ(back_grids[0].GetXDim(), 2u);
    EXPECT_NEAR(back_grids[0].GetSpacing(), 0.5f, 1e-4);
    // Derived origin (center of voxel (0,0,0)) survives the round-trip.
    // NOTE: GetX(0) is the CUBE origin (voxel-0 center); GetXMin() is the grid's
    // low CORNER (mid - extent/2) and is NOT the origin — do not assert on it.
    EXPECT_NEAR(back_grids[0].GetX(0), 0.5f, 1e-3);
    EXPECT_NEAR(back_grids[0].GetY(0), 0.5f, 1e-3);
    EXPECT_NEAR(back_grids[0].GetZ(0), 0.5f, 1e-3);
    EXPECT_FLOAT_EQ(back_grids[0].GetValues()[5], 5.0f);

    std::filesystem::remove(tmp);
}

TEST(CubeWriter, WriteWithoutGridRaises) {
    auto tmp = std::filesystem::temp_directory_path() /
               ("oeio_cube_nogrid_" + std::to_string(getpid()) + ".cube");
    oeio::builtin::CubeMolSink sink(tmp.string());
    OEChem::OEMol mol; mol.NewAtom(6);
    EXPECT_THROW(sink.write(mol), oeio::FormatError);
    std::filesystem::remove(tmp);
}

TEST(CubeWriter, MismatchedDimsRaises) {
    auto tmp = std::filesystem::temp_directory_path() /
               ("oeio_cube_dims_" + std::to_string(getpid()) + ".cube");
    oeio::builtin::CubeMolSink sink(tmp.string());
    OEChem::OEMol mol; mol.NewAtom(6);
    OESystem::OEScalarGrid g0(2,2,2, 0,0,0, 0.5f);
    OESystem::OEScalarGrid g1(3,3,3, 0,0,0, 0.5f);  // different dims
    std::vector<const OESystem::OEScalarGrid*> grids = { &g0, &g1 };
    EXPECT_THROW(sink.write(mol, grids), oeio::FormatError);
    std::filesystem::remove(tmp);
}

TEST(CubeWriter, MismatchedSpacingRaises) {
    auto tmp = std::filesystem::temp_directory_path() /
               ("oeio_cube_spacing_" + std::to_string(getpid()) + ".cube");
    oeio::builtin::CubeMolSink sink(tmp.string());
    OEChem::OEMol mol; mol.NewAtom(6);
    OESystem::OEScalarGrid g0(2,2,2, 0,0,0, 0.5f);
    OESystem::OEScalarGrid g1(2,2,2, 0,0,0, 0.6f);  // different spacing
    std::vector<const OESystem::OEScalarGrid*> grids = { &g0, &g1 };
    EXPECT_THROW(sink.write(mol, grids), oeio::FormatError);
    std::filesystem::remove(tmp);
}

TEST(CubeWriter, MismatchedOriginRaises) {
    auto tmp = std::filesystem::temp_directory_path() /
               ("oeio_cube_origin_" + std::to_string(getpid()) + ".cube");
    oeio::builtin::CubeMolSink sink(tmp.string());
    OEChem::OEMol mol; mol.NewAtom(6);
    OESystem::OEScalarGrid g0(2,2,2, 0.0f,0.0f,0.0f, 0.5f);
    OESystem::OEScalarGrid g1(2,2,2, 1.0f,0.0f,0.0f, 0.5f);  // different midpoint/origin
    std::vector<const OESystem::OEScalarGrid*> grids = { &g0, &g1 };
    EXPECT_THROW(sink.write(mol, grids), oeio::FormatError);
    std::filesystem::remove(tmp);
}
```

Add `#include <unistd.h>` (for `getpid`) if not already pulled in by other tests in the file.

- [ ] **Step 2: Run test to verify it fails**

```bash
cmake --build build-debug --target oeio_tests 2>&1 | tail -20
```

Expected: FAIL — `CubeMolSink` does not exist.

- [ ] **Step 3: Declare and implement CubeMolSink**

In `include/oeio/cube_handler.h`, add after the `CubeMolSource` class (inside `namespace builtin`):

```cpp
/// \brief MolSink that writes Gaussian CUBE files (molecule + N scalar grids).
class CubeMolSink : public MolSink {
public:
    explicit CubeMolSink(const std::string& path);

    /// Writing a CUBE requires at least one grid; this raises FormatError.
    bool write(const OEChem::OEMolBase& mol) override;

    bool write(const OEChem::OEMolBase& mol,
               const std::vector<const OESystem::OEScalarGrid*>& grids) override;

    void close() override;

private:
    std::string path_;
};
```

Create `src/cube_writer.cpp`:

```cpp
/// \file cube_writer.cpp
/// \brief CUBE serialization: OEMol + N OEScalarGrid -> file.

#include "oeio/cube_handler.h"

#include "oeio/cube_grid.h"
#include "oeio/exceptions.h"

#include <cmath>
#include <fstream>
#include <vector>

namespace oeio {
namespace builtin {

namespace {
constexpr double GEOM_TOL = 1e-4;

bool same_geometry(const OESystem::OEScalarGrid& a, const OESystem::OEScalarGrid& b) {
    if (a.GetXDim() != b.GetXDim() || a.GetYDim() != b.GetYDim() ||
        a.GetZDim() != b.GetZDim()) return false;
    if (std::fabs(a.GetSpacing() - b.GetSpacing()) > GEOM_TOL) return false;
    return std::fabs(a.GetXMin() - b.GetXMin()) <= GEOM_TOL &&
           std::fabs(a.GetYMin() - b.GetYMin()) <= GEOM_TOL &&
           std::fabs(a.GetZMin() - b.GetZMin()) <= GEOM_TOL;
}
}  // namespace

CubeMolSink::CubeMolSink(const std::string& path) : path_(path) {}

bool CubeMolSink::write(const OEChem::OEMolBase&) {
    throw FormatError("oeio: CUBE requires at least one grid; use "
                      "append(mol, grid) / writer.append(mol, *grids)");
}

bool CubeMolSink::write(const OEChem::OEMolBase& mol,
                       const std::vector<const OESystem::OEScalarGrid*>& grids) {
    if (grids.empty()) {
        throw FormatError("oeio: CUBE requires at least one grid");
    }
    for (const auto* g : grids) {
        if (!g) throw FormatError("oeio: CUBE: null grid");
        if (!same_geometry(*grids[0], *g)) {
            throw FormatError(
                "oeio: CUBE: all grids must share geometry (dimensions, "
                "origin, and spacing)");
        }
    }

    std::ofstream out(path_);
    if (!out) throw FileError("oeio: unable to open '" + path_ + "' for writing");

    const OESystem::OEScalarGrid& g0 = *grids[0];
    const int nx = static_cast<int>(g0.GetXDim());
    const int ny = static_cast<int>(g0.GetYDim());
    const int nz = static_cast<int>(g0.GetZDim());
    const int ngrid = static_cast<int>(grids.size());

    // Convert Angstrom geometry back to Bohr for the file.
    const double inv = 1.0 / cube::BOHR_TO_ANGSTROM;
    const double spacing_bohr = g0.GetSpacing() * inv;
    float midx, midy, midz;
    g0.GetMid(midx, midy, midz);
    const double mid_ang[3] = { midx, midy, midz };
    const int nvox[3] = { nx, ny, nz };
    double origin_ang[3];
    cube::mid_to_origin(mid_ang, nvox, g0.GetSpacing(), origin_ang);
    const double origin_bohr[3] = { origin_ang[0] * inv, origin_ang[1] * inv,
                                    origin_ang[2] * inv };

    out << "CUBE file written by oeio\n";
    out << "OEScalarGrid volumetric data\n";

    // Atom count: negative if multi-grid (MO cube).
    const int natom = mol.NumAtoms();
    const int atom_count_field = (ngrid > 1) ? -natom : natom;
    out << atom_count_field << " " << origin_bohr[0] << " " << origin_bohr[1]
        << " " << origin_bohr[2] << "\n";

    // Axis vectors: positive diagonal = spacing (Bohr), zero off-diagonal.
    out << nx << " " << spacing_bohr << " 0.0 0.0\n";
    out << ny << " 0.0 " << spacing_bohr << " 0.0\n";
    out << nz << " 0.0 0.0 " << spacing_bohr << "\n";

    // Atoms: atomic number, charge (use atomic number as nuclear charge), x,y,z (Bohr).
    for (OESystem::OEIter<const OEChem::OEAtomBase> ai = mol.GetAtoms(); ai; ++ai) {
        float xyz[3];
        mol.GetCoords(&*ai, xyz);
        const int z = ai->GetAtomicNum();
        out << z << " " << static_cast<double>(z) << " "
            << xyz[0] * inv << " " << xyz[1] * inv << " " << xyz[2] * inv << "\n";
    }

    // MO orbital header line for multi-grid.
    if (ngrid > 1) {
        out << ngrid;
        for (int g = 1; g <= ngrid; ++g) out << " " << g;
        out << "\n";
    }

    // Volumetric block: orbital-fastest then z,y,x.
    const std::size_t voxels = static_cast<std::size_t>(nx) * ny * nz;
    std::vector<const float*> data(ngrid);
    for (int g = 0; g < ngrid; ++g) data[g] = grids[g]->GetValues();
    for (std::size_t vx = 0; vx < voxels; ++vx) {
        for (int g = 0; g < ngrid; ++g) {
            out << " " << data[g][vx];
        }
        out << "\n";
    }

    return static_cast<bool>(out);
}

void CubeMolSink::close() {}

}  // namespace builtin
}  // namespace oeio
```

Add `src/cube_writer.cpp` to `OEIO_SOURCES` in `CMakeLists.txt`.

Note: confirm `mol.GetCoords(const OEAtomBase*, float[3])` and `OESystem::OEIter<...> mol.GetAtoms()` signatures against `<oechem.h>` during implementation; adjust the atom-iteration idiom to match the codebase's existing usage (see `src/oechem_handler.cpp` and tests for the canonical pattern) if needed.

- [ ] **Step 4: Run tests to verify they pass**

```bash
cmake --build build-debug --target oeio_tests
cd build-debug && ctest -R 'CubeWriter' --output-on-failure; cd ..
```

Expected: PASS — round-trip preserves derived origin + values, no-grid raises, mismatched geometry raises.

- [ ] **Step 5: Commit**

```bash
git add include/oeio/cube_handler.h src/cube_writer.cpp CMakeLists.txt tests/cpp/test_cube_handler.cpp
git commit -m "feat: add CubeMolSink CUBE serializer"
```

---

## Task 7: CubeHandler registration + force-link

**Files:**
- Modify: `include/oeio/cube_handler.h` (add `CubeHandler`), `src/cube_handler.cpp` (new — handler + registration + force-link)
- Modify: `CMakeLists.txt` (add `src/cube_handler.cpp`), `swig/oeio.i` (force-link call)
- Test: `tests/cpp/test_cube_handler.cpp`

**Interfaces:**
- Consumes: Tasks 5-6 (`CubeMolSource`/`CubeMolSink`), `FormatHandler`, `FormatRegistry`, `OEIO_REGISTER_FORMAT`.
- Produces: `class oeio::builtin::CubeHandler : public FormatHandler` (registered for `.cube`/`.cub`); free function `void oeio::oeio_force_link_cube_handler();`.

- [ ] **Step 1: Write the failing test**

Add to `tests/cpp/test_cube_handler.cpp`:

```cpp
#include "oeio/format_registry.h"

namespace oeio { void oeio_force_link_cube_handler(); }

TEST(CubeHandler, RegistersForCubeExtensions) {
    oeio::oeio_force_link_cube_handler();  // ensure the TU is linked in
    auto* h = oeio::FormatRegistry::instance().lookup("foo.cube");
    ASSERT_NE(h, nullptr);
    EXPECT_EQ(h->info().name, "CUBE");
    EXPECT_NE(oeio::FormatRegistry::instance().lookup("bar.cub"), nullptr);
}

TEST(CubeHandler, MakesWorkingReader) {
    oeio::oeio_force_link_cube_handler();
    auto* h = oeio::FormatRegistry::instance().lookup("x.cube");
    ASSERT_NE(h, nullptr);
    auto src = h->make_reader(std::string(OEIO_TEST_DATA_DIR) + "/single_grid.cube",
                              std::any{});
    ASSERT_NE(src, nullptr);
    OEChem::OEMol mol;
    std::vector<OESystem::OEScalarGrid> grids;
    ASSERT_TRUE(src->next(mol, grids));
    EXPECT_EQ(grids.size(), 1u);
}
```

- [ ] **Step 2: Run test to verify it fails**

```bash
cmake --build build-debug --target oeio_tests 2>&1 | tail -20
```

Expected: FAIL — `oeio_force_link_cube_handler` / `CubeHandler` undefined.

- [ ] **Step 3: Add CubeHandler + registration**

In `include/oeio/cube_handler.h`, add after `CubeMolSink` (inside `namespace builtin`):

```cpp
/// \brief FormatHandler for Gaussian CUBE files.
class CubeHandler : public FormatHandler {
public:
    FormatInfo info() const override;
    std::unique_ptr<MolSource> make_reader(const std::string& path,
                                           const std::any& config) const override;
    std::unique_ptr<MolSink> make_writer(const std::string& path,
                                         const std::any& config) const override;
};
```

Add `#include <any>` to `cube_handler.h`.

Create `src/cube_handler.cpp`:

```cpp
/// \file cube_handler.cpp
/// \brief CubeHandler: registration and factory for the CUBE format.

#include "oeio/cube_handler.h"

#include "oeio/format_registry.h"

namespace oeio {
namespace builtin {

FormatInfo CubeHandler::info() const {
    return {
        "CUBE",
        { ".cube", ".cub" },
        "Gaussian CUBE volumetric format (molecule + scalar grids)",
        true,   // supports_read
        true,   // supports_write
        false,  // supports_threaded_read
        false   // supports_threaded_write
    };
}

std::unique_ptr<MolSource> CubeHandler::make_reader(
    const std::string& path, const std::any&) const {
    return std::make_unique<CubeMolSource>(path);
}

std::unique_ptr<MolSink> CubeHandler::make_writer(
    const std::string& path, const std::any&) const {
    return std::make_unique<CubeMolSink>(path);
}

}  // namespace builtin

/// Force-link function so the CUBE handler's static registration survives
/// static linking (mirrors oeio_force_link_oechem_handler).
void oeio_force_link_cube_handler() {}

}  // namespace oeio

OEIO_REGISTER_FORMAT(oeio::builtin::CubeHandler)
```

Add `src/cube_handler.cpp` to `OEIO_SOURCES` in `CMakeLists.txt`.

In `swig/oeio.i`, next to the existing OEChem force-link (around line 433-436), add the CUBE force-link so the Python module registers it too:

```cpp
namespace oeio { void oeio_force_link_oechem_handler(); void oeio_force_link_cube_handler(); }
static struct _OeioForceLink {
    _OeioForceLink() {
        oeio::oeio_force_link_oechem_handler();
        oeio::oeio_force_link_cube_handler();
    }
} _oeio_force_link;
```

(Match the exact existing structure; add only the new declaration and the new call.)

- [ ] **Step 4: Run tests to verify they pass**

```bash
cmake --build build-debug --target oeio_tests
cd build-debug && ctest -R 'CubeHandler' --output-on-failure; cd ..
```

Expected: PASS — registered for `.cube`/`.cub`, makes a working reader.

- [ ] **Step 5: Commit**

```bash
git add include/oeio/cube_handler.h src/cube_handler.cpp CMakeLists.txt swig/oeio.i tests/cpp/test_cube_handler.cpp
git commit -m "feat: register CubeHandler for CUBE format"
```

---

## Task 8: Python API — __next__, with_grids, read_into(*grids), append(*grids)

**Files:**
- Modify: `swig/oeio.i`
- Test: `tests/python/test_cube.py` (new), `tests/python/conftest.py` (fixtures)

**Interfaces:**
- Consumes: `_ReaderHandle`/`_WriterHandle` (extended below), the registered CubeHandler.
- Produces: `Reader.__next__`, `Reader.with_grids()`, `Reader.read_into(mol, *grids)`, writer `append(mol, *grids)`.

- [ ] **Step 0: De-risk grid marshaling across the SWIG boundary FIRST**

Before building the full Python API, prove the single riskiest mechanic: that a
C++ method taking/returning `OEScalarGrid` across the SWIG-v5 (oeio) / SWIG-v4
(OpenEye) boundary actually round-trips a **native** `openeye.oegrid.OEScalarGrid`.
The `%template` vectors of `OEScalarGrid*`/`OEScalarGrid` are unproven with the
existing cross-runtime typemaps.

Add a **temporary** throwaway probe method on `_ReaderHandle` (or a free
function) exposed to Python that: accepts one `OEScalarGrid*`, calls
`SetValues` on it with `{42.0}`, and returns. In Python, construct
`oegrid.OEScalarGrid(1,1,1,0,0,0,1.0)`, pass it in, and assert
`g.GetValues()[0] == 42.0`. Also add a probe returning a `std::vector<OEScalarGrid>`
(size 2) via a `%template` and assert Python gets a sequence of 2 objects whose
`GetValues()` are readable.

Run this probe (rebuild `oeio_python`, run a one-off pytest). **If the
`%template` vector path does not marshal correctly**, switch the Task-8 glue to
the per-element fallback: expose C++ shims that take grids one at a time (e.g.
`next_grids_1(mol, g0)`, or a builder that accepts grids via repeated calls)
and have the pythoncode extract each grid's pointer individually — do NOT
proceed to Step 1's `%template`-based glue until one of the two paths is proven.
Remove the throwaway probe method before committing; record which path works in
the commit message. This step gates the rest of Task 8.

- [ ] **Step 1: Add the C++ handle methods the Python layer needs**

The `_ReaderHandle`/`_WriterHandle` in `swig/oeio.i` currently expose only molecule methods. Extend them (both the SWIG declaration block near line 510-526 and the `%{ ... %}` definition block near line 534-605) to add grid methods.

In the SWIG **declaration** block, add to `_ReaderHandle`:

```cpp
    // Returns N (>=0) on success, -1 at EOF. Fills min(grids.size(), N).
    int next_grids(OEChem::OEMolBase& mol,
                   const std::vector<OESystem::OEScalarGrid*>& grids);
    // Fills mol + all N grids into the owned vector (for with_grids()).
    bool next_owned_grids(OEChem::OEMolBase& mol,
                          std::vector<OESystem::OEScalarGrid>& grids);
```

and to `_WriterHandle` — **rename** the existing `append(const OEChem::OEMolBase&)` to `append_mol(const OEChem::OEMolBase&)` (so the Python `%extend` `append` in Step 4 can shadow without hiding the mol-only path) and add `append_grids`:

```cpp
    bool append_mol(const OEChem::OEMolBase& mol);   // was: append(mol)
    bool append_grids(const OEChem::OEMolBase& mol,
                      const std::vector<const OESystem::OEScalarGrid*>& grids);
```

In the `%{ ... %}` **definition** block, implement them on the corresponding classes:

```cpp
    // in _ReaderHandle:
    int next_grids(OEChem::OEMolBase& mol,
                   const std::vector<OESystem::OEScalarGrid*>& grids) {
        if (!source_) return -1;
        int n = 0;
        if (!source_->next(mol, grids, &n)) return -1;
        return n;
    }
    bool next_owned_grids(OEChem::OEMolBase& mol,
                          std::vector<OESystem::OEScalarGrid>& grids) {
        return source_ && source_->next(mol, grids);
    }

    // in _WriterHandle:
    bool append_grids(const OEChem::OEMolBase& mol,
                      const std::vector<const OESystem::OEScalarGrid*>& grids) {
        return sink_ ? sink_->write(mol, grids) : false;
    }
```

Add near the top `%{ ... %}` includes: `#include <vector>` and `#include <oegrid.h>` if not already present. Add SWIG `%template` instantiations for the grid vectors so Python lists convert — near the other `%template`/typemap declarations:

```cpp
%template(ScalarGridPtrVector) std::vector<OESystem::OEScalarGrid*>;
%template(ConstScalarGridPtrVector) std::vector<const OESystem::OEScalarGrid*>;
%template(ScalarGridVector) std::vector<OESystem::OEScalarGrid>;
```

Note: the cross-runtime `OEScalarGrid*` typemaps already exist; confirm during implementation whether the `%template` vectors interoperate with them, or whether the Python `read_into`/`append`/`with_grids` glue should build the C++ vectors element-by-element from the extracted pointers. If `%template` is problematic across the SWIG-v4/v5 boundary, fall back to per-element extraction in the pythoncode (extract each grid's `this` pointer and pass through a small variadic C++ shim). The pythoncode below assumes the vector templates work; adjust the glue if needed.

- [ ] **Step 2: Write the failing Python tests + fixtures**

Add to `tests/python/conftest.py`:

```python
@pytest.fixture
def cube_file():
    """Path to the single-grid CUBE test file."""
    import pathlib
    return str(pathlib.Path(__file__).parent.parent / "data" / "single_grid.cube")


@pytest.fixture
def mo_cube_file():
    """Path to the 3-orbital MO CUBE test file."""
    import pathlib
    return str(pathlib.Path(__file__).parent.parent / "data" / "mo_3grid.cube")
```

Create `tests/python/test_cube.py`:

```python
"""Tests for oeio Gaussian CUBE support."""

import pytest
from openeye import oechem, oegrid


class TestCubeRead:
    def test_next_returns_oemol(self, cube_file):
        import oeio
        with oeio.read(cube_file) as reader:
            mol = next(reader)
        assert isinstance(mol, oechem.OEMol)
        assert mol.NumAtoms() == 1

    def test_iterate_molecule_only(self, cube_file):
        import oeio
        with oeio.read(cube_file) as reader:
            mols = list(reader)
        assert len(mols) == 1

    def test_with_grids_single(self, cube_file):
        import oeio
        with oeio.read(cube_file) as reader:
            rows = list(reader.with_grids())
        assert len(rows) == 1
        mol, grids = rows[0]
        assert isinstance(mol, oechem.OEMol)
        assert len(grids) == 1
        assert grids[0].GetXDim() == 2
        assert grids[0].GetValues()[7] == 7.0

    def test_with_grids_mo_three(self, mo_cube_file):
        import oeio
        with oeio.read(mo_cube_file) as reader:
            mol, grids = next(iter(reader.with_grids()))
        assert len(grids) == 3
        assert grids[0].GetValues()[0] == 0.0
        assert grids[0].GetValues()[1] == 10.0
        assert grids[2].GetValues()[1] == 12.0

    def test_read_into_mol_only(self, cube_file):
        import oeio
        mol = oechem.OEMol()
        with oeio.read(cube_file) as reader:
            assert reader.read_into(mol) is True
            assert reader.read_into(mol) is False  # EOF

    def test_read_into_grids_returns_n_and_none_at_eof(self, mo_cube_file):
        import oeio
        mol = oechem.OEMol()
        g0 = oegrid.OEScalarGrid()
        with oeio.read(mo_cube_file) as reader:
            n = reader.read_into(mol, g0)   # K=1, file N=3
            assert n == 3
            assert g0.GetValues()[0] == 0.0
            assert reader.read_into(mol, g0) is None  # EOF -> None


class TestCubeWrite:
    def test_write_roundtrip(self, cube_file, tmp_path):
        import oeio
        out = str(tmp_path / "out.cube")
        with oeio.read(cube_file) as reader:
            mol, grids = next(iter(reader.with_grids()))
        with oeio.write(out) as writer:
            writer.append(mol, grids[0])
        with oeio.read(out) as reader:
            mol2, grids2 = next(iter(reader.with_grids()))
        assert grids2[0].GetValues()[5] == 5.0

    def test_append_without_grid_raises(self, cube_file, tmp_path):
        import oeio
        out = str(tmp_path / "nogrid.cube")
        with oeio.read(cube_file) as reader:
            mol = next(reader)
        with oeio.write(out) as writer:
            with pytest.raises(oeio.FormatError):
                writer.append(mol)
```

- [ ] **Step 3: Run tests to verify they fail**

```bash
/Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_cube.py -v
```

Expected: FAIL — `Reader` has no `__next__`/`with_grids`, grid `read_into` unsupported, writer `append(mol, *grids)` missing.

- [ ] **Step 4: Implement the Python glue**

In `swig/oeio.i` `Reader` pythoncode, add `__next__` and `with_grids`, and extend `read_into`. Add `__next__` after `__iter__`:

```python
    def __next__(self):
        from openeye import oechem
        if self._closed:
            raise ValueError("I/O operation on closed reader")
        mol = oechem.OEMol()
        if not self._handle.next(mol):
            raise StopIteration
        return mol
```

Replace the existing `read_into` with a form that dispatches on whether grids were passed:

```python
    def read_into(self, mol, *grids):
        """Read the next molecule (and optionally grids) into caller-owned objects.

        Without grids: returns True while records remain, False at EOF.
        With grids: fills min(len(grids), N) grids and returns N (the file's
        grid count) on success, or None at EOF. N=0 is a valid non-EOF read
        (a molecule with no grids), distinct from end-of-stream.

        :param mol: An oechem molecule to populate.
        :param grids: Zero or more oegrid.OEScalarGrid to fill.
        :returns: bool (no grids) or int/None (with grids).
        :raises ValueError: If the reader is closed.
        """
        if self._closed:
            raise ValueError("I/O operation on closed reader")
        if not grids:
            return self._handle.next(mol)
        vec = ScalarGridPtrVector()
        for g in grids:
            vec.push_back(g)
        n = self._handle.next_grids(mol, vec)
        return None if n < 0 else n

    def with_grids(self):
        """Iterate (molecule, grids) records, where grids is a tuple of all N grids.

        Only valid directly on a read(...) range (not after filter/transform).

        :returns: Generator of (OEMol, tuple-of-OEScalarGrid).
        :raises ValueError: If the reader is closed.
        """
        from openeye import oechem
        if self._closed:
            raise ValueError("I/O operation on closed reader")
        while True:
            if self._closed:
                raise ValueError("I/O operation on closed reader")
            mol = oechem.OEMol()
            grids = ScalarGridVector()
            if not self._handle.next_owned_grids(mol, grids):
                break
            yield mol, tuple(grids[i] for i in range(len(grids)))
```

For the writer, the module-level `write()` returns a `_WriterHandle`. A Python `append` added via `%extend` **shadows** the C++ `_WriterHandle::append(mol)`, so to keep the mol-only path reachable, rename the C++ mol-only method to `append_mol` and let the Python `append` dispatch to `append_mol` (no grids) or `append_grids` (grids).

In the SWIG **declaration** and `%{ ... %}` **definition** blocks, rename the existing `_WriterHandle::append(const OEChem::OEMolBase&)` to `append_mol(const OEChem::OEMolBase&)` (same body: `return sink_ ? sink_->write(mol) : false;`), keep `append_grids` from Step 1, and add the Python `append` via `%extend` (alongside the existing `__enter__`/`__exit__`):

```cpp
%extend oeio::_WriterHandle {
%pythoncode %{
    def append(self, mol, *grids):
        if not grids:
            return self.append_mol(mol)          # CUBE raises here; others write the mol
        vec = ConstScalarGridPtrVector()
        for g in grids:
            vec.push_back(g)
        return self.append_grids(mol, vec)
%}
}
```

Because CUBE's `CubeMolSink::write(mol)` raises `FormatError`, `writer.append(mol)` to a `.cube` raises (the required behavior); for non-grid formats `append_mol` writes the molecule as before. Confirm no other code references the old C++ `append` name (the module-level Python `write()`/tests use the pythoncode `append`, not the raw handle method).

- [ ] **Step 5: Rebuild and run tests**

```bash
cmake --build build-debug --target oeio_python
/Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_cube.py -v
```

Expected: PASS (all tests) — `next(reader)`, `with_grids()` single + MO 3-grid, `read_into(mol)` bool, `read_into(mol, *grids)` returns N / None at EOF, write round-trip, no-grid append raises.

- [ ] **Step 6: Commit**

```bash
git add swig/oeio.i tests/python/test_cube.py tests/python/conftest.py
git commit -m "feat: expose CUBE grid API in Python (__next__, with_grids, read_into, append)"
```

---

## Task 9: Version bump to 0.4.0

**Files:**
- Modify: `pyproject.toml`, `python/pyproject.toml`, `python/oeio/__init__.py`, `CMakeLists.txt`, `include/oeio/version.h`, `swig/oeio.i`, `tests/python/test_oeio.py`

**Interfaces:**
- Consumes: all prior tasks. Produces: consistent `0.4.0` version.

- [ ] **Step 1: Update the version-assertion tests first**

In `tests/python/test_oeio.py`, change the two version assertions:

```python
        assert oeio.__version__ == "0.4.0"
```
```python
        assert oeio.__version_info__ == (0, 4, 0)
```

- [ ] **Step 2: Update every version location to 0.4.0**

- `pyproject.toml`: `version = "0.4.0"`
- `python/pyproject.toml`: `version = "0.4.0"`
- `python/oeio/__init__.py`: `__version__ = "0.4.0"` and `__version_info__ = (0, 4, 0)`
- `CMakeLists.txt`: `project(oeio VERSION 0.4.0 LANGUAGES CXX)`
- `include/oeio/version.h`: `OEIO_VERSION_MINOR 4`, `OEIO_VERSION_PATCH 0` (leave `MAJOR 0`)
- `swig/oeio.i`: the `OEIO_VERSION_MAJOR/MINOR/PATCH` C defines (`MINOR 4`, `PATCH 0`) **and** the `__version__ = "0.4.0"` pythoncode line

Do not hand-edit generated `python/oeio/oeio.py`.

- [ ] **Step 3: Rebuild and verify version consistency**

```bash
cmake --build build-debug --target oeio_python
/Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_oeio.py -k version -v
grep -n 'OEIO_VERSION' swig/oeio.i include/oeio/version.h
/Users/johnss51/Applications/micromamba/envs/main/bin/python -c "import oeio; print(oeio.__version__)"
```

Expected: version tests PASS; grep shows `MINOR 4`/`PATCH 0` in both files; printed version is `0.4.0`.

- [ ] **Step 4: Commit**

```bash
git add pyproject.toml python/pyproject.toml python/oeio/__init__.py CMakeLists.txt include/oeio/version.h swig/oeio.i tests/python/test_oeio.py
git commit -m "chore: bump version to 0.4.0 for CUBE support"
```

---

## Task 10: Documentation — README + CHANGELOG

**Files:**
- Modify: `README.md`, `CHANGELOG.md`

**Interfaces:**
- Consumes: all prior tasks. Produces: docs only.

- [ ] **Step 1: Add CUBE to the README Supported Formats table**

In `README.md`, add a row to the Supported Formats table:

```markdown
| CUBE   | `.cube`, `.cub`                               |
```

- [ ] **Step 2: Add a "Reading grids" example to the README Usage section**

After the Python "Molecule Types" / reading examples, add:

````markdown
**Reading volumetric grids (CUBE):**

```python
import oeio
from openeye import oechem, oegrid

# A CUBE file carries a molecule plus one or more scalar grids.
with oeio.read("density.cube") as reader:
    for mol, grids in reader.with_grids():        # grids is a tuple of OEScalarGrid
        print(mol.GetTitle(), "grids:", len(grids))

# Molecule only (grids skipped) — same as any format
with oeio.read("density.cube") as reader:
    for mol in reader:
        print(mol.GetTitle())

# Zero-copy by-reference: N returned on success, None at EOF
mol = oechem.OEMol()
g0 = oegrid.OEScalarGrid()
with oeio.read("density.cube") as reader:
    while (n := reader.read_into(mol, g0)) is not None:
        print("grid count in record:", n)

# Writing a CUBE requires at least one grid
with oeio.write("out.cube") as writer:
    writer.append(mol, g0)
```

Only axis-aligned CUBE grids with uniform (cubic-voxel) spacing are supported;
rotated, skewed, or anisotropic grids raise `oeio.FormatError`.
````

- [ ] **Step 3: Add a CHANGELOG entry**

In `CHANGELOG.md`, add a new section above the `[0.3.0]` entry:

```markdown
## [0.4.0]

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
```

- [ ] **Step 4: Verify and commit**

```bash
grep -n "with_grids\|CUBE\|0.4.0" README.md CHANGELOG.md | head
git add README.md CHANGELOG.md
git commit -m "docs: document CUBE support in README and CHANGELOG"
```

---

## Task 11: Full regression run

**Files:** none (verification only).

- [ ] **Step 1: Full C++ suite**

```bash
cmake --build build-debug --target oeio_tests
cd build-debug && ctest --output-on-failure; cd ..
```

Expected: all tests pass (44 existing + the new CUBE tests).

- [ ] **Step 2: Full Python suite**

```bash
cmake --build build-debug --target oeio_python
/Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/ -v
```

Expected: all tests pass (51 existing + the new CUBE tests).

- [ ] **Step 3: Lint the Python surface**

```bash
/Users/johnss51/.local/bin/ruff check python/oeio/__init__.py tests/python/test_cube.py tests/python/conftest.py
```

Expected: clean.

- [ ] **Step 4: Final commit if any fixups were needed**

```bash
git status --short   # review; do NOT stage docs/hyperpowers/** or unrelated files
# git add only specific fixup files, then:
git commit -m "test: full regression pass for CUBE support"
```

---

## Notes on Implementation Risks

- **OpenEye API signatures:** the atom-building (`NewAtom`/`SetCoords`), coord-reading (`GetCoords`), atom iteration (`GetAtoms`), and `OEFloatArray` idioms in Tasks 5-6 are written from the probe but must be confirmed against `<oechem.h>` and the codebase's existing usage (`src/oechem_handler.cpp`); adjust to match. This is the first thing to validate when implementing those tasks.
- **SWIG grid-vector marshaling (Task 8):** the `%template` vector-of-grid-pointers approach must interoperate with the existing cross-runtime `OEScalarGrid` typemaps. If it doesn't, fall back to per-element pointer extraction in the pythoncode glue (the design note in Task 8 Step 1 describes this). Validate the `with_grids()`/`read_into(mol, *grids)` round-trip early.
- **Grid ownership across the SWIG boundary:** `with_grids()` yields `OEScalarGrid` objects wrapped as native `openeye.oegrid.OEScalarGrid` via the existing `_oeio_wrap_as_oe_grid` return typemap; confirm the vector-returning path wraps each element correctly (values readable via `GetValues()` in Python).
