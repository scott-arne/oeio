# Molecule Type Selection & By-Reference Reading Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Let users choose the molecule type when reading (`OEMol` default, `OEGraphMol`/`OEQMol`/any wrapper via `.as<T>()` / `.as_type(cls)`), and add a zero-copy by-reference read (`read_into`), consistently in C++ and Python.

**Architecture:** The lower `MolSource::next(OEMolBase&)` path already exists but flattens conformers because `OEReadMolecule` overloads resolve by *static* type. We fix `OEChemMolSource::next(OEMolBase&)` to dispatch on dynamic type (`dynamic_cast` → `OEMCMolBase*`/`OEQMolBase*`), flip the default molecule type to `OEMol`, add a typed `.as<T>()` view and `read_into` on `MolRange`, mirror those on the Python `Reader`, and widen the `transform` callback to `OEMolBase&`. All mechanisms are spike-validated (see spec "Critical Mechanism").

**Tech Stack:** C++17, OpenEye OEChem toolkit 2025.2.1, SWIG 4.4, scikit-build-core, GoogleTest, pytest.

**Source spec:** `docs/hyperpowers/specs/2026-07-03-molecule-type-selection-design.md`

## Global Constraints

- C++ standard: `gnu++17` (matches existing compile flags). No C++20/23 features.
- C++ naming: classes/methods `PascalCase`, free functions `lower_snake_case`, variables `lower_snake_case`, constants `CAPITAL_SNAKE_CASE`. Doxygen-style `///` comments.
- Python docstrings: reStructuredText style (`:param:`, `:returns:`, `:raises:`).
- `OEMol`/`OEGraphMol`/`OEQMol` are wrapper handles: in C++ they are **not** `OEMolBase` subclasses (`is_base_of` false) but convert via non-const `operator OEMolBase&()` (`is_convertible` true). In Python they **are** `issubclass` of `oechem.OEMolBase`.
- `OEReadMolecule` overloads resolve by **static** type; multi-conformer reads require `dynamic_cast` dispatch inside the handler.
- Default molecule type becomes `OEMol` in both languages (breaking change; requires version bump).
- Python API name is `as_type` (not `as` — reserved keyword). C++ is `.as<T>()`.
- Do not commit the spec or this plan file.
- Local build (preset's Python path is stale): configure with
  `-DPython3_EXECUTABLE=/Users/johnss51/Applications/micromamba/envs/main/bin/python`
  and `-DOPENEYE_ROOT=/Users/johnss51/Support/openeye/lib/openeye/toolkits/2025.2.1/macOS-14.8-clang++16-universal`.
- Proxy env for any network step: `HTTP_PROXY`/`HTTPS_PROXY=<corporate proxy URL>`, `NO_PROXY=<corporate NO_PROXY list>`.

## Build & Test Commands (reference)

**One-time C++ test build configure** (tests are OFF in the wheel build, so use a dedicated dir):

```bash
PY=/Users/johnss51/Applications/micromamba/envs/main/bin/python
OE=/Users/johnss51/Support/openeye/lib/openeye/toolkits/2025.2.1/macOS-14.8-clang++16-universal
cmake -S . -B build-debug -DCMAKE_BUILD_TYPE=Debug \
  -DOEIO_BUILD_TESTS=ON -DOEIO_BUILD_PYTHON=ON -DOEIO_BUILD_BENCHMARKS=OFF \
  -DOPENEYE_ROOT=$OE -DPython3_EXECUTABLE=$PY
```

**Rebuild + run one C++ test:**

```bash
cmake --build build-debug --target oeio_tests
cd build-debug && ctest -R '<TestName>' --output-on-failure
```

**Rebuild the Python module (copies _oeio.so into python/oeio/):**

```bash
cmake --build build-debug --target oeio_python
```

**Run Python tests:**

```bash
/Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_oeio.py -v
```

---

## File Structure

- `src/oechem_handler.cpp` — add dynamic-dispatch to `OEChemMolSource::next(OEMolBase&)` (Task 1).
- `include/oeio/mol_range.h` — flip iterator buffer to `OEMol`, add `read_into`, add `TypedMolRange<T>` + `as<T>()` (Tasks 2, 4, 5).
- `src/mol_range.cpp` — implement `read_into` (Task 4).
- `include/oeio/pipeline.h` + `src/pipeline.cpp` — widen `transform` to `OEMolBase&`, add `TransformedMolSource::next(OEMolBase&)` (Task 3).
- `swig/oeio.i` — `Reader.__iter__` default `OEMol`, add `read_into`/`as_type`, preserve type in `filter`/`transform` (Tasks 6, 7, 8).
- `python/oeio/__init__.py` — document plugin-reader scope boundary (Task 9).
- `tests/cpp/test_oechem_handler.cpp`, `test_mol_range.cpp`, `test_pipeline.cpp` — C++ tests.
- `tests/python/test_oeio.py` — Python tests + version assertions.
- Version-bump locations per `vrzn.toml` (Task 10).
- `README.md` — docs (Task 11).

---

## Task 1: Dynamic-type dispatch in OEChemMolSource

**Files:**
- Modify: `src/oechem_handler.cpp` (the `next(OEChem::OEMolBase&)` override, currently ~lines 45-48)
- Test: `tests/cpp/test_oechem_handler.cpp`

**Interfaces:**
- Consumes: nothing new.
- Produces: `OEChemMolSource::next(OEChem::OEMolBase&)` now reads multi-conformer into an `OEMol`/`OEMCMolBase`, query into `OEQMol`/`OEQMolBase`, single-conformer otherwise. This is the foundation every later task relies on.

- [ ] **Step 1: Write the failing test**

Add to `tests/cpp/test_oechem_handler.cpp` inside `namespace oeio { namespace test {`. First add a helper that writes a 3-conformer OEB, then the test. Place after the existing `ReadIntoOEMolBase` test.

```cpp
TEST_F(OEChemHandlerTest, NextOEMolReadsMultiConformer) {
    // Write a genuine 3-conformer molecule to an OEB file.
    std::string path = (tmpdir_ / "multiconf.oeb").string();
    {
        OEChem::OEMol mc;
        OEChem::OESmilesToMol(mc, "CCO");
        mc.SetTitle("ethanol_mc");
        OEChem::OEAddExplicitHydrogens(mc);
        std::vector<float> coords(mc.NumAtoms() * 3);
        mc.GetCoords(coords.data());
        mc.NewConf(coords.data());
        mc.NewConf(coords.data());
        ASSERT_EQ(mc.NumConfs(), 3u);
        OEChem::oemolostream ofs;
        ASSERT_TRUE(ofs.open(path));
        OEChem::OEWriteMolecule(ofs, mc);
        ofs.close();
    }

    auto* handler = oeio::FormatRegistry::instance().lookup(path);
    ASSERT_NE(handler, nullptr);
    auto source = handler->make_reader(path, std::any{});
    ASSERT_NE(source, nullptr);

    // Read into an OEMol bound as OEMolBase& — must preserve all 3 conformers.
    OEChem::OEMol mol;
    OEChem::OEMolBase& ref = mol;
    ASSERT_TRUE(source->next(ref));
    EXPECT_EQ(mol.NumConfs(), 3u);
}

TEST_F(OEChemHandlerTest, NextOEGraphMolFlattensMultiConformer) {
    // Same 3-conformer OEB as above: through an OEGraphMol path each conformer
    // surfaces as its own single-conformer record (3 records), confirming the
    // dispatch does NOT route OEGraphMol through the multi-conformer overload.
    std::string path = (tmpdir_ / "multiconf.oeb").string();
    {
        OEChem::OEMol mc;
        OEChem::OESmilesToMol(mc, "CCO");
        mc.SetTitle("ethanol_mc");
        OEChem::OEAddExplicitHydrogens(mc);
        std::vector<float> coords(mc.NumAtoms() * 3);
        mc.GetCoords(coords.data());
        mc.NewConf(coords.data());
        mc.NewConf(coords.data());
        ASSERT_EQ(mc.NumConfs(), 3u);
        OEChem::oemolostream ofs;
        ASSERT_TRUE(ofs.open(path));
        OEChem::OEWriteMolecule(ofs, mc);
        ofs.close();
    }
    auto* handler = oeio::FormatRegistry::instance().lookup(path);
    ASSERT_NE(handler, nullptr);
    auto source = handler->make_reader(path, std::any{});
    ASSERT_NE(source, nullptr);

    OEChem::OEGraphMol mol;
    OEChem::OEMolBase& ref = mol;
    int count = 0;
    while (source->next(ref)) { ++count; }
    EXPECT_EQ(count, 3);  // one single-conformer record per conformer
}
```

Note: confirm `write_temp_smi()` exists in this fixture; if the helper has a different name, use the existing SMI-writing helper in this file (see `ReadIntoOEMolBase`). Ensure `#include <vector>` is present at the top of the file (add it if missing).

- [ ] **Step 2: Run test to verify it fails**

```bash
cmake --build build-debug --target oeio_tests
cd build-debug && ctest -R 'NextOEMolReadsMultiConformer' --output-on-failure
```

Expected: FAIL — `NumConfs()` is `1`, not `3` (the current static-`OEMolBase&` overload flattens).

- [ ] **Step 3: Implement the dynamic dispatch**

In `src/oechem_handler.cpp`, replace the body of the `next(OEChem::OEMolBase& mol)` override:

```cpp
    bool next(OEChem::OEMolBase& mol) override {
        mol.Clear();
        // OEReadMolecule overloads resolve by static type; the OEMolBase&
        // overload flattens conformers. Dispatch on the dynamic type so an
        // OEMol (OEMCMolBase) assembles multi-conformer records and an OEQMol
        // (OEQMolBase) reads as a query.
        if (auto* mc = dynamic_cast<OEChem::OEMCMolBase*>(&mol)) {
            return OEChem::OEReadMolecule(ifs_, *mc);
        }
        if (auto* q = dynamic_cast<OEChem::OEQMolBase*>(&mol)) {
            return OEChem::OEReadMolecule(ifs_, *q);
        }
        return OEChem::OEReadMolecule(ifs_, mol);
    }
```

Leave the `next(OEChem::OEGraphMol&)` override unchanged.

- [ ] **Step 4: Run tests to verify they pass**

```bash
cmake --build build-debug --target oeio_tests
cd build-debug && ctest -R 'OEChemHandlerTest' --output-on-failure
```

Expected: PASS — `NextOEMolReadsMultiConformer` reports 3 confs; `NextOEGraphMolStaysSingleConformer` reports 2 records; existing handler tests still pass.

- [ ] **Step 5: Commit**

```bash
git add src/oechem_handler.cpp tests/cpp/test_oechem_handler.cpp
git commit -m "fix: dispatch OEChemMolSource::next(OEMolBase&) on dynamic type for multi-conformer reads"
```

---

## Task 2: Flip MolRange iterator buffer to OEMol

**Files:**
- Modify: `include/oeio/mol_range.h` (Iterator typedefs + buffer member, lines 42-44, 63)
- Test: `tests/cpp/test_mol_range.cpp`

**Interfaces:**
- Consumes: Task 1's dynamic-dispatch `next(OEMolBase&)`.
- Produces: `MolRange::Iterator::value_type == OEChem::OEMol`; `operator*()` returns `OEChem::OEMol&`. Bare `for (auto& mol : oeio::read(...))` now yields `OEMol`.

- [ ] **Step 1: Write the failing test**

Add to `tests/cpp/test_mol_range.cpp` inside the `namespace oeio { namespace test {` block. Reuse the fixture's `write_temp_file` for single-conf; add a 2-conformer OEB writer inline.

```cpp
TEST_F(MolRangeTest, DefaultIterationYieldsOEMol) {
    std::string path = write_temp_file(2);
    auto range = oeio::read(path);
    auto it = range.begin();
    ASSERT_NE(it, range.end());
    // value_type must be OEMol now, so this reference binds without a cast.
    OEChem::OEMol& mol = *it;
    EXPECT_GT(mol.NumAtoms(), 0u);
}

TEST_F(MolRangeTest, DefaultIterationPreservesConformers) {
    std::string path = (tmpdir_ / "mc.oeb").string();
    {
        OEChem::OEMol mc;
        OEChem::OESmilesToMol(mc, "CCO");
        OEChem::OEAddExplicitHydrogens(mc);
        std::vector<float> c(mc.NumAtoms() * 3);
        mc.GetCoords(c.data());
        mc.NewConf(c.data());  // 2 confs total
        OEChem::oemolostream ofs;
        ASSERT_TRUE(ofs.open(path));
        OEChem::OEWriteMolecule(ofs, mc);
        ofs.close();
    }
    auto range = oeio::read(path);
    auto it = range.begin();
    ASSERT_NE(it, range.end());
    EXPECT_EQ((*it).NumConfs(), 2u);
}
```

Add `#include <vector>` to the file top if not present.

- [ ] **Step 2: Run test to verify it fails**

```bash
cmake --build build-debug --target oeio_tests 2>&1 | tail -20
```

Expected: FAIL to compile — `OEChem::OEMol& mol = *it;` cannot bind because `operator*` still returns `OEGraphMol&`.

- [ ] **Step 3: Implement the buffer flip**

In `include/oeio/mol_range.h`, change the Iterator typedefs (lines 42-44):

```cpp
        using value_type = OEChem::OEMol;
        using reference = OEChem::OEMol&;
        using pointer = OEChem::OEMol*;
```

And the buffer member (line 63):

```cpp
        OEChem::OEMol mol_;
```

- [ ] **Step 4: Run tests to verify they pass**

```bash
cmake --build build-debug --target oeio_tests
cd build-debug && ctest -R 'MolRangeTest' --output-on-failure
```

Expected: PASS — default iteration yields `OEMol`, conformers preserved. Existing `MolRangeTest` cases (which use `auto& mol` and call `GetTitle()`/`NumAtoms()`) still pass because `OEMol` provides those methods.

- [ ] **Step 5: Commit**

```bash
git add include/oeio/mol_range.h tests/cpp/test_mol_range.cpp
git commit -m "feat: default MolRange iteration to OEMol (breaking change)"
```

---

## Task 3: Widen transform to OEMolBase& and add TransformedMolSource::next(OEMolBase&)

**Files:**
- Modify: `include/oeio/pipeline.h` (transform declaration, line ~58)
- Modify: `include/oeio/mol_range.h` (friend declaration for `transform`, line 81)
- Modify: `src/pipeline.cpp` (`TransformedMolSource` class + `transform` definition, lines 62-125)
- Test: `tests/cpp/test_pipeline.cpp`

**Interfaces:**
- Consumes: Task 1 (`next(OEMolBase&)` dispatch), Task 2 (`OEMol` iterator buffer).
- Produces: `oeio::transform(MolRange&&, std::function<void(OEChem::OEMolBase&)>)`. `TransformedMolSource` overrides both `next(OEGraphMol&)` and `next(OEMolBase&)`.

- [ ] **Step 1: Write the failing test**

Add to `tests/cpp/test_pipeline.cpp`:

```cpp
TEST_F(PipelineTest, TransformAcceptsOEMolBaseCallback) {
    std::string in_path = write_test_molecules();
    std::string out_path = (tmpdir_ / "xform.sdf").string();

    // Callback now takes OEMolBase& (widened from OEGraphMol&).
    oeio::transform(oeio::read(in_path), [](OEChem::OEMolBase& mol) {
        mol.SetTitle("x_" + std::string(mol.GetTitle()));
    }) | oeio::write(out_path);

    auto range = oeio::read(out_path);
    std::vector<std::string> titles;
    for (auto& mol : range) titles.push_back(mol.GetTitle());
    ASSERT_EQ(titles.size(), 4u);
    EXPECT_EQ(titles[0].rfind("x_", 0), 0u);  // starts with "x_"
}

TEST_F(PipelineTest, TransformPreservesConformers) {
    std::string in_path = (tmpdir_ / "mc.oeb").string();
    {
        OEChem::OEMol mc;
        OEChem::OESmilesToMol(mc, "CCO");
        OEChem::OEAddExplicitHydrogens(mc);
        std::vector<float> c(mc.NumAtoms() * 3);
        mc.GetCoords(c.data());
        mc.NewConf(c.data());  // 2 confs
        OEChem::oemolostream ofs;
        ASSERT_TRUE(ofs.open(in_path));
        OEChem::OEWriteMolecule(ofs, mc);
        ofs.close();
    }
    auto range = oeio::transform(oeio::read(in_path),
                                 [](OEChem::OEMolBase&) { /* no-op */ });
    auto it = range.begin();
    ASSERT_NE(it, range.end());
    EXPECT_EQ((*it).NumConfs(), 2u);
}
```

- [ ] **Step 2: Run tests to verify they fail (at runtime, not compile)**

Important: an `[](OEChem::OEMolBase&)` lambda *does* compile against the current `std::function<void(OEChem::OEGraphMol&)>` signature, because `OEGraphMol&` converts to `OEMolBase&`. So the code builds. The real failure is at runtime: with Task 2's `OEMol` iterator buffer, iteration calls `TransformedMolSource::next(OEMolBase&)`, which the current class does **not** override — it falls back to the base `MolSource::next(OEMolBase&)` (reads through a temp `OEGraphMol`, copies via `OECopyMol`, and never calls `fn_`). That both flattens conformers and skips the transform.

```bash
cmake --build build-debug --target oeio_tests
cd build-debug && ctest -R 'PipelineTest.Transform' --output-on-failure
cd ..
```

Expected: build SUCCEEDS; `TransformPreservesConformers` FAILS at runtime — `NumConfs()==1` (expected 2), because the base fallback reads through a temp `OEGraphMol` and flattens conformers. (Note: `TransformAcceptsOEMolBaseCallback` uses a single-conformer SDF, so the fallback still applies the transform via its copy and that test may PASS at RED — the conformer test is the reliable red signal for the flattening bug.)

- [ ] **Step 3: Implement the widening**

In `include/oeio/pipeline.h`, change the `transform` declaration:

```cpp
OEIO_HOT MolRange transform(MolRange&& range, std::function<void(OEChem::OEMolBase&)> fn);
```

In `include/oeio/mol_range.h`, change the friend declaration (line 81):

```cpp
    friend MolRange transform(MolRange&&, std::function<void(OEChem::OEMolBase&)>);
```

In `src/pipeline.cpp`, rewrite `TransformedMolSource` (lines ~62-83) to store an `OEMolBase&` function and override both `next` overloads:

```cpp
/// \brief MolSource adapter that transforms molecules in-place.
class TransformedMolSource : public MolSource {
public:
    /// \brief Construct a transformed source.
    ///
    /// \param upstream The upstream source to read from.
    /// \param fn Transformation function applied to each molecule.
    TransformedMolSource(std::unique_ptr<MolSource> upstream,
                         std::function<void(OEChem::OEMolBase&)> fn)
        : upstream_(std::move(upstream)), fn_(std::move(fn)) {}

    OEIO_HOT bool next(OEChem::OEGraphMol& mol) override {
        if (!upstream_->next(mol))
            return false;
        fn_(mol);
        return true;
    }

    OEIO_HOT bool next(OEChem::OEMolBase& mol) override {
        // Forward the caller's OEMolBase& unchanged so the dynamic type reaches
        // the upstream source and multi-conformer records are preserved.
        if (!upstream_->next(mol))
            return false;
        fn_(mol);
        return true;
    }

private:
    std::unique_ptr<MolSource> upstream_;
    std::function<void(OEChem::OEMolBase&)> fn_;
};
```

And change the `transform` definition signature (line ~123):

```cpp
MolRange transform(MolRange&& range, std::function<void(OEChem::OEMolBase&)> fn) {
    auto source = range.release_source();
    return MolRange(std::make_unique<detail::TransformedMolSource>(
        std::move(source), std::move(fn)));
}
```

- [ ] **Step 4: Run tests to verify they pass**

```bash
cmake --build build-debug --target oeio_tests
cd build-debug && ctest -R 'PipelineTest' --output-on-failure
```

Expected: PASS. Two existing tests in `tests/cpp/test_pipeline.cpp` pass `OEGraphMol&` lambdas to `transform`, which no longer compile against `std::function<void(OEMolBase&)>`. Update both as part of this step: in `TransformModifiesMolecules`, change `[](OEChem::OEGraphMol& mol)` to `[](OEChem::OEMolBase& mol)`; in `ChainedFilterTransformWrite`, change the transform lambda's `[](OEChem::OEGraphMol& mol)` to `[](OEChem::OEMolBase& mol)` (leave its `filter` lambda's `const OEChem::OEMolBase&` unchanged). `SetTitle`/`GetTitle` are available on `OEMolBase`, so no other edits are needed.

- [ ] **Step 5: Commit**

```bash
git add include/oeio/pipeline.h include/oeio/mol_range.h src/pipeline.cpp tests/cpp/test_pipeline.cpp
git commit -m "feat: widen transform callback to OEMolBase& and preserve conformers in pipeline"
```

---

## Task 4: Add MolRange::read_into

**Files:**
- Modify: `include/oeio/mol_range.h` (add public method declaration after `end()`, ~line 75)
- Modify: `src/mol_range.cpp` (add implementation)
- Test: `tests/cpp/test_mol_range.cpp`

**Interfaces:**
- Consumes: Task 1 (`next(OEMolBase&)` dispatch).
- Produces: `bool MolRange::read_into(OEChem::OEMolBase& mol)` — reads the next record into the caller's molecule; returns `false` if the source is null or exhausted.

- [ ] **Step 1: Write the failing test**

Add to `tests/cpp/test_mol_range.cpp`:

```cpp
TEST_F(MolRangeTest, ReadIntoStreamsIntoCallerMolecule) {
    std::string path = write_temp_file(3);
    auto range = oeio::read(path);

    OEChem::OEMol mol;
    int count = 0;
    while (range.read_into(mol)) {
        EXPECT_GT(mol.NumAtoms(), 0u);
        ++count;
    }
    EXPECT_EQ(count, 3);
    // Exhausted range returns false again.
    EXPECT_FALSE(range.read_into(mol));
}

TEST_F(MolRangeTest, ReadIntoOEMolPreservesConformers) {
    std::string path = (tmpdir_ / "mc.oeb").string();
    {
        OEChem::OEMol mc;
        OEChem::OESmilesToMol(mc, "CCO");
        OEChem::OEAddExplicitHydrogens(mc);
        std::vector<float> c(mc.NumAtoms() * 3);
        mc.GetCoords(c.data());
        mc.NewConf(c.data());  // 2 confs
        OEChem::oemolostream ofs;
        ASSERT_TRUE(ofs.open(path));
        OEChem::OEWriteMolecule(ofs, mc);
        ofs.close();
    }
    auto range = oeio::read(path);
    OEChem::OEMol mol;
    ASSERT_TRUE(range.read_into(mol));
    EXPECT_EQ(mol.NumConfs(), 2u);
}
```

- [ ] **Step 2: Run test to verify it fails**

```bash
cmake --build build-debug --target oeio_tests 2>&1 | tail -20
```

Expected: FAIL to compile — `MolRange` has no `read_into` member.

- [ ] **Step 3: Implement read_into**

In `include/oeio/mol_range.h`, add a public declaration after `Sentinel end() const;` (line 75):

```cpp
    /// \brief Read the next molecule into a caller-owned molecule (zero-copy).
    ///
    /// Forwards the caller's reference to the underlying source, so the
    /// dynamic type selects the correct read behavior (an OEMol reads
    /// multi-conformer, an OEGraphMol single-conformer).
    ///
    /// \param mol The molecule to populate.
    /// \returns true if a molecule was read, false if the source is exhausted or null.
    bool read_into(OEChem::OEMolBase& mol);
```

In `src/mol_range.cpp`, add after the `end()` / `release_source()` definitions:

```cpp
bool MolRange::read_into(OEChem::OEMolBase& mol) {
    return source_ && source_->next(mol);
}
```

- [ ] **Step 4: Run tests to verify they pass**

```bash
cmake --build build-debug --target oeio_tests
cd build-debug && ctest -R 'MolRangeTest.ReadInto' --output-on-failure
```

Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add include/oeio/mol_range.h src/mol_range.cpp tests/cpp/test_mol_range.cpp
git commit -m "feat: add MolRange::read_into for zero-copy by-reference reads"
```

---

## Task 5: Add TypedMolRange<T> and MolRange::as<T>()

**Files:**
- Modify: `include/oeio/mol_range.h` (add `TypedMolRange<T>` template class + `MolRange::as<T>()` template method; needs access to `release_source()`)
- Test: `tests/cpp/test_mol_range.cpp`

**Interfaces:**
- Consumes: Task 1 (`next(OEMolBase&)` dispatch), `MolRange::release_source()`.
- Produces: `template <typename T> TypedMolRange<T> MolRange::as();` returning a view whose iterator yields `T&`. `TypedMolRange<T>` has `begin()`/`end()` mirroring `MolRange`.

- [ ] **Step 1: Write the failing test**

Add to `tests/cpp/test_mol_range.cpp`:

```cpp
TEST_F(MolRangeTest, AsOEGraphMolYieldsGraphMol) {
    std::string path = write_temp_file(2);
    int count = 0;
    for (auto& mol : oeio::read(path).as<OEChem::OEGraphMol>()) {
        // Binds to OEGraphMol& only if value_type is OEGraphMol.
        OEChem::OEGraphMol& g = mol;
        EXPECT_GT(g.NumAtoms(), 0u);
        ++count;
    }
    EXPECT_EQ(count, 2);
}

TEST_F(MolRangeTest, AsOEMolPreservesConformers) {
    std::string path = (tmpdir_ / "mc.oeb").string();
    {
        OEChem::OEMol mc;
        OEChem::OESmilesToMol(mc, "CCO");
        OEChem::OEAddExplicitHydrogens(mc);
        std::vector<float> c(mc.NumAtoms() * 3);
        mc.GetCoords(c.data());
        mc.NewConf(c.data());  // 2 confs
        OEChem::oemolostream ofs;
        ASSERT_TRUE(ofs.open(path));
        OEChem::OEWriteMolecule(ofs, mc);
        ofs.close();
    }
    auto typed = oeio::read(path).as<OEChem::OEMol>();
    auto it = typed.begin();
    ASSERT_NE(it, typed.end());
    EXPECT_EQ((*it).NumConfs(), 2u);
}

TEST_F(MolRangeTest, AsOEQMolReads) {
    std::string path = write_temp_file(2);  // 2 single-conf mols
    int count = 0;
    for (auto& mol : oeio::read(path).as<OEChem::OEQMol>()) {
        OEChem::OEQMol& q = mol;  // binds only if value_type is OEQMol
        EXPECT_GT(q.NumAtoms(), 0u);
        ++count;
    }
    EXPECT_EQ(count, 2);
}
```

- [ ] **Step 2: Run test to verify it fails**

```bash
cmake --build build-debug --target oeio_tests 2>&1 | tail -20
```

Expected: FAIL to compile — no `as` member on `MolRange`.

- [ ] **Step 3: Implement TypedMolRange and as<T>()**

Make three edits to `include/oeio/mol_range.h`, in this order.

**(a)** At the header top, add includes (after the existing `#include <memory>`):

```cpp
#include <iterator>
#include <type_traits>
```

**(b)** Immediately after `namespace oeio {` (before `class MolRange`), add a forward declaration so `MolRange::as`'s return type is known:

```cpp
template <typename T>
class TypedMolRange;
```

**(c)** Inside `class MolRange`'s `public:` section, after the `read_into` declaration, add the `as<T>()` member declaration:

```cpp
    /// \brief Return a typed view that yields molecules of type T.
    ///
    /// Moves the underlying MolSource into the returned view, leaving this
    /// MolRange empty (safe for the read("x").as<OEMol>() temporary idiom).
    /// T must be convertible to OEChem::OEMolBase& (e.g. OEMol, OEGraphMol,
    /// OEQMol).
    ///
    /// \tparam T The molecule type to read into.
    /// \returns A TypedMolRange<T> over the moved source.
    template <typename T>
    TypedMolRange<T> as();
```

`MolRange::release_source()` is already private; `as` is a member so it can call it directly — no friendship needed.

**(d)** After the `MolRange` class body closes (after its `};`, still inside `namespace oeio`), add the `TypedMolRange<T>` definition and the out-of-line `as` definition:

```cpp
/// \brief A typed view over a MolSource that yields molecules of type T.
///
/// T must be convertible to OEChem::OEMolBase& (verified via static_assert).
/// The iterator reuses a single T buffer, mirroring MolRange::Iterator.
template <typename T>
class TypedMolRange {
    static_assert(std::is_convertible<T&, OEChem::OEMolBase&>::value,
                  "TypedMolRange<T>: T must be convertible to OEChem::OEMolBase&");
    static_assert(std::is_default_constructible<T>::value,
                  "TypedMolRange<T>: T must be default-constructible");

public:
    explicit TypedMolRange(std::unique_ptr<MolSource> source)
        : source_(std::move(source)) {}

    TypedMolRange(TypedMolRange&&) noexcept = default;
    TypedMolRange& operator=(TypedMolRange&&) noexcept = default;
    TypedMolRange(const TypedMolRange&) = delete;
    TypedMolRange& operator=(const TypedMolRange&) = delete;

    struct Sentinel {};

    class Iterator {
    public:
        using value_type = T;
        using reference = T&;
        using pointer = T*;
        using difference_type = std::ptrdiff_t;
        using iterator_category = std::input_iterator_tag;

        Iterator() = default;
        explicit Iterator(MolSource* source) : source_(source), done_(false) {
            ++(*this);
        }

        reference operator*() { return mol_; }
        pointer operator->() { return &mol_; }
        Iterator& operator++() {
            OEChem::OEMolBase& ref = mol_;  // rely on operator OEMolBase&()
            done_ = !source_ || !source_->next(ref);
            return *this;
        }
        bool operator==(const Sentinel&) const { return done_; }
        bool operator!=(const Sentinel& s) const { return !(*this == s); }

    private:
        MolSource* source_ = nullptr;
        T mol_;
        bool done_ = true;
    };

    Iterator begin() { return Iterator(source_.get()); }
    Sentinel end() const { return Sentinel{}; }

private:
    std::unique_ptr<MolSource> source_;
};

template <typename T>
TypedMolRange<T> MolRange::as() {
    return TypedMolRange<T>(release_source());
}
```

- [ ] **Step 4: Run tests to verify they pass**

```bash
cmake --build build-debug --target oeio_tests
cd build-debug && ctest -R 'MolRangeTest.As' --output-on-failure
```

Expected: PASS — `.as<OEGraphMol>()` yields `OEGraphMol`, `.as<OEMol>()` preserves conformers.

- [ ] **Step 5: Add a static_assert rejection test (compile-fail is hard to unit-test; use a positive proxy)**

The project has no compile-fail test harness, so the `static_assert` rejection cannot be an automated test (an active `.as<int>()` would break the build). Manually verify during development that `oeio::read(path).as<int>()` fails to compile with the static_assert message, then remove it. As an automated proxy that guards the *intent*, assert the underlying trait in a runtime test:

```cpp
TEST_F(MolRangeTest, AsTypeConstraintTraits) {
    EXPECT_TRUE((std::is_convertible<OEChem::OEMol&, OEChem::OEMolBase&>::value));
    EXPECT_TRUE((std::is_convertible<OEChem::OEGraphMol&, OEChem::OEMolBase&>::value));
    EXPECT_TRUE((std::is_convertible<OEChem::OEQMol&, OEChem::OEMolBase&>::value));
    EXPECT_FALSE((std::is_convertible<int&, OEChem::OEMolBase&>::value));
}
```

Add `#include <type_traits>` to the test file top.

- [ ] **Step 6: Run and commit**

```bash
cmake --build build-debug --target oeio_tests
cd build-debug && ctest -R 'MolRangeTest' --output-on-failure
cd ..
git add include/oeio/mol_range.h tests/cpp/test_mol_range.cpp
git commit -m "feat: add MolRange::as<T>() typed iteration view"
```

---

## Task 6: Python — default Reader.__iter__ to OEMol

**Files:**
- Modify: `swig/oeio.i` (the `Reader.__iter__` pythoncode, ~lines 659-668)
- Test: `tests/python/test_oeio.py`

**Interfaces:**
- Consumes: Task 1 (handler dispatch, already compiled into the module the Python build links).
- Produces: `for mol in oeio.read(path)` yields `oechem.OEMol`.

- [ ] **Step 1: Write the failing test**

In `tests/python/test_oeio.py`, update `TestRead`. Change `test_read_returns_oegraphmol` to assert `OEMol` and rename it; add a conformer-preservation test. Also add a multi-conformer OEB fixture to `conftest.py`.

Add to `tests/python/conftest.py`:

```python
@pytest.fixture
def multiconf_oeb(tmp_path):
    """Write a temp OEB with one 3-conformer molecule; return the path."""
    from openeye import oechem

    path = str(tmp_path / "multiconf.oeb")
    mc = oechem.OEMol()
    oechem.OESmilesToMol(mc, "CCO")
    mc.SetTitle("ethanol_mc")
    oechem.OEAddExplicitHydrogens(mc)
    coords = oechem.OEFloatArray(mc.NumAtoms() * 3)
    mc.GetCoords(coords)
    mc.NewConf(coords)
    mc.NewConf(coords)
    ofs = oechem.oemolostream()
    ofs.open(path)
    oechem.OEWriteMolecule(ofs, mc)
    ofs.close()
    return path
```

Replace `test_read_returns_oegraphmol` in `test_oeio.py` with:

```python
    def test_read_returns_oemol(self, sdf_file):
        """Default iteration yields oechem.OEMol instances."""
        import oeio

        for mol in oeio.read(sdf_file):
            assert isinstance(mol, oechem.OEMol)

    def test_read_preserves_conformers(self, multiconf_oeb):
        """Default OEMol iteration preserves multi-conformer records."""
        import oeio

        mols = list(oeio.read(multiconf_oeb))
        assert len(mols) == 1
        assert mols[0].NumConfs() == 3
```

- [ ] **Step 2: Run test to verify it fails**

```bash
/Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_oeio.py::TestRead -v
```

Expected: FAIL — molecules are still `OEGraphMol` (module not yet changed), and `NumConfs() == 3` fails.

- [ ] **Step 3: Implement the default flip**

In `swig/oeio.i`, change `Reader.__iter__`:

```python
    def __iter__(self):
        from openeye import oechem

        if self._closed:
            raise ValueError("I/O operation on closed reader")
        mol = oechem.OEMol()
        while self._handle.next(mol):
            yield mol
            mol = oechem.OEMol()
```

- [ ] **Step 4: Rebuild the module and run tests**

```bash
cmake --build build-debug --target oeio_python
/Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_oeio.py::TestRead -v
```

Expected: PASS. Note: `test_read_preserves_atoms` asserts heavy-atom counts `[3, 6]`; `OEMol` from SDF also reports heavy atoms, so it should still pass. If reading an SDF into `OEMol` adds implicit Hs or changes counts, update that assertion to match observed values (verify by running).

- [ ] **Step 5: Commit**

```bash
git add swig/oeio.i tests/python/test_oeio.py tests/python/conftest.py
git commit -m "feat: default Python Reader iteration to OEMol (breaking change)"
```

---

## Task 7: Python — Reader.read_into and Reader.as_type

**Files:**
- Modify: `swig/oeio.i` (add methods to the `Reader` class pythoncode)
- Test: `tests/python/test_oeio.py`

**Interfaces:**
- Consumes: `_ReaderHandle.next(OEMolBase&)` (already bound), Task 6.
- Produces: `Reader.read_into(mol) -> bool` and `Reader.as_type(cls) -> generator`.

- [ ] **Step 1: Write the failing test**

Add a `TestReadInto` and `TestAsType` class to `tests/python/test_oeio.py`:

```python
class TestReadInto:
    """Test Reader.read_into() zero-copy reads."""

    def test_read_into_populates_caller_mol(self, sdf_file):
        import oeio

        mol = oechem.OEMol()
        count = 0
        with oeio.read(sdf_file) as reader:
            while reader.read_into(mol):
                assert mol.NumAtoms() > 0
                count += 1
        assert count == 2

    def test_read_into_preserves_conformers(self, multiconf_oeb):
        import oeio

        mol = oechem.OEMol()
        with oeio.read(multiconf_oeb) as reader:
            assert reader.read_into(mol)
            assert mol.NumConfs() == 3

    def test_read_into_reuses_buffer(self, sdf_file):
        """read_into does not allocate a new object per molecule."""
        import oeio

        mol = oechem.OEMol()
        ids = set()
        with oeio.read(sdf_file) as reader:
            while reader.read_into(mol):
                ids.add(id(mol))
        assert len(ids) == 1  # same object reused

    def test_read_into_closed_raises(self, sdf_file):
        import oeio

        reader = oeio.read(sdf_file)
        reader.close()
        with pytest.raises(ValueError):
            reader.read_into(oechem.OEMol())


class TestAsType:
    """Test Reader.as_type() typed iteration."""

    def test_as_type_oegraphmol(self, sdf_file):
        import oeio

        with oeio.read(sdf_file) as reader:
            for mol in reader.as_type(oechem.OEGraphMol):
                assert isinstance(mol, oechem.OEGraphMol)

    def test_as_type_oemol_preserves_conformers(self, multiconf_oeb):
        import oeio

        with oeio.read(multiconf_oeb) as reader:
            mols = list(reader.as_type(oechem.OEMol))
        assert len(mols) == 1
        assert mols[0].NumConfs() == 3

    def test_as_type_oeqmol(self, sdf_file):
        import oeio

        with oeio.read(sdf_file) as reader:
            mols = list(reader.as_type(oechem.OEQMol))
        assert len(mols) == 2
        assert all(isinstance(m, oechem.OEQMol) for m in mols)

    def test_as_type_rejects_non_molecule(self, sdf_file):
        import oeio

        with oeio.read(sdf_file) as reader:
            with pytest.raises(TypeError):
                list(reader.as_type(int))

    def test_as_type_closed_raises(self, sdf_file):
        import oeio

        reader = oeio.read(sdf_file)
        reader.close()
        with pytest.raises(ValueError):
            list(reader.as_type(oechem.OEGraphMol))
```

- [ ] **Step 2: Run test to verify it fails**

```bash
/Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_oeio.py::TestReadInto tests/python/test_oeio.py::TestAsType -v
```

Expected: FAIL — `Reader` has no `read_into`/`as_type`.

- [ ] **Step 3: Implement the methods**

In `swig/oeio.i`, add to the `Reader` class (after `__iter__`, before `__enter__`):

```python
    def read_into(self, mol):
        """Read the next molecule into a caller-owned molecule (zero-copy).

        Reuses ``mol`` as the buffer — no per-molecule allocation. The
        molecule's type determines the read behavior (an ``OEMol`` reads
        multi-conformer, an ``OEGraphMol`` single-conformer).

        :param mol: An ``oechem`` molecule to populate.
        :returns: ``True`` if a molecule was read, ``False`` at end-of-stream.
        :raises ValueError: If the reader is closed.
        """
        if self._closed:
            raise ValueError("I/O operation on closed reader")
        return self._handle.next(mol)

    def as_type(self, cls):
        """Iterate molecules as instances of ``cls``.

        :param cls: An ``oechem`` molecule class (``OEMol``, ``OEGraphMol``,
            or ``OEQMol``).
        :returns: A generator yielding fresh ``cls`` instances.
        :raises ValueError: If the reader is closed.
        :raises TypeError: If ``cls`` is not an ``OEMolBase`` subclass.
        """
        from openeye import oechem

        if self._closed:
            raise ValueError("I/O operation on closed reader")
        if not (isinstance(cls, type) and issubclass(cls, oechem.OEMolBase)):
            raise TypeError(
                "as_type() requires an oechem OEMolBase subclass, "
                "got {!r}".format(cls))
        mol = cls()
        while self._handle.next(mol):
            yield mol
            mol = cls()
```

- [ ] **Step 4: Rebuild and run tests**

```bash
cmake --build build-debug --target oeio_python
/Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_oeio.py::TestReadInto tests/python/test_oeio.py::TestAsType -v
```

Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add swig/oeio.i tests/python/test_oeio.py
git commit -m "feat: add Reader.read_into and Reader.as_type to Python API"
```

---

## Task 8: Python — filter/transform preserve molecule type

**Files:**
- Modify: `swig/oeio.i` (the `filter` and `transform` pythoncode functions)
- Test: `tests/python/test_oeio.py`

**Interfaces:**
- Consumes: Task 6 (OEMol default).
- Produces: `oeio.filter`/`oeio.transform` yield the same molecule type as their input, instead of hardcoding `OEGraphMol`.

- [ ] **Step 1: Write the failing test**

Add to `tests/python/test_oeio.py` (in `TestFilter` / `TestTransform` or a new class):

```python
class TestHelperTypePreservation:
    """filter/transform preserve the input molecule type."""

    def test_filter_preserves_oemol_type(self, sdf_file):
        import oeio

        result = list(oeio.filter(oeio.read(sdf_file),
                                  lambda m: m.NumAtoms() > 1))
        assert all(isinstance(m, oechem.OEMol) for m in result)

    def test_transform_preserves_oemol_type(self, sdf_file):
        import oeio

        result = list(oeio.transform(oeio.read(sdf_file),
                                     lambda m: m.SetTitle("t")))
        assert all(isinstance(m, oechem.OEMol) for m in result)

    def test_filter_preserves_conformers(self, multiconf_oeb):
        """filter over a multi-conformer stream retains all conformers."""
        import oeio

        result = list(oeio.filter(oeio.read(multiconf_oeb), lambda _: True))
        assert len(result) == 1
        assert isinstance(result[0], oechem.OEMol)
        assert result[0].NumConfs() == 3

    def test_transform_preserves_conformers(self, multiconf_oeb):
        """no-op transform over a multi-conformer stream retains all conformers."""
        import oeio

        result = list(oeio.transform(oeio.read(multiconf_oeb), lambda _: None))
        assert len(result) == 1
        assert isinstance(result[0], oechem.OEMol)
        assert result[0].NumConfs() == 3
```

- [ ] **Step 2: Run test to verify it fails**

```bash
/Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_oeio.py::TestHelperTypePreservation -v
```

Expected: FAIL — `filter`/`transform` yield `OEGraphMol` copies.

- [ ] **Step 3: Implement type preservation**

In `swig/oeio.i`, change `filter`'s yield:

```python
    for mol in iterable:
        if predicate(mol):
            yield type(mol)(mol)
```

And `transform`'s yield:

```python
    for mol in iterable:
        func(mol)
        yield type(mol)(mol)
```

Remove the now-unused `from openeye import oechem` import lines in both functions only if they are otherwise unused (verify — leave if referenced elsewhere in the function).

- [ ] **Step 4: Rebuild and run tests**

```bash
cmake --build build-debug --target oeio_python
/Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_oeio.py::TestHelperTypePreservation tests/python/test_oeio.py::TestFilter tests/python/test_oeio.py::TestTransform -v
```

Expected: PASS. (Existing `TestFilter`/`TestTransform` assert titles/counts, which still hold.)

- [ ] **Step 5: Commit**

```bash
git add swig/oeio.i tests/python/test_oeio.py
git commit -m "feat: preserve input molecule type in Python filter/transform"
```

---

## Task 9: Document plugin-reader scope boundary

**Files:**
- Modify: `python/oeio/__init__.py` (docstrings of `read` and `register_handler`)

**Interfaces:**
- Consumes: nothing.
- Produces: documentation only — no behavior change.

- [ ] **Step 1: Update the `read` docstring**

In `python/oeio/__init__.py`, extend the module-level `read` function docstring to note the scope boundary:

```python
def read(path, config=None):
    """Open a molecule reader for ``path``.

    Checks Python-registered plugin handlers first, then falls back to the
    C++ FormatRegistry.

    .. note::
        The default ``OEMol`` iteration, :meth:`Reader.as_type`, and
        :meth:`Reader.read_into` apply to the built-in SWIG-backed
        :class:`Reader`. When a registered plugin handler matches ``path``,
        this returns the plugin's ``reader_factory`` result instead, which is
        governed by that plugin's own contract and may not expose ``as_type``/
        ``read_into`` or default to ``OEMol``.

    :param path: Path to a molecular file.
    :param config: Optional handler-specific configuration.
    :returns: A :class:`Reader` (built-in formats) or a plugin-specific iterable.
    """
```

Keep the existing body unchanged.

- [ ] **Step 2: Update the plugin-handler docstrings that mention `OEGraphMol`**

Two existing docstrings claim plugin readers yield `OEGraphMol`, which conflicts with the arbitrary-iterable scope boundary. Update both `:param reader_factory:` lines.

In `python/oeio/__init__.py`, in `class _PluginHandler` (~line 587):

```python
    :param reader_factory: Callable(path) -> iterable of oechem molecules
        (any type; not required to be OEGraphMol), or None.
```

In the module-level `register_handler` (~line 679):

```python
    :param reader_factory: Callable(path) -> iterable of oechem molecules
        (any type; the iterable is returned to the caller as-is and is not
        required to expose as_type/read_into), or None.
```

- [ ] **Step 3: Verify import still works**

```bash
/Users/johnss51/Applications/micromamba/envs/main/bin/python -c "import oeio; help(oeio.read)"
```

Expected: docstring shows the note; no errors.

- [ ] **Step 4: Commit**

```bash
git add python/oeio/__init__.py
git commit -m "docs: document plugin-reader scope boundary for molecule-type selection"
```

---

## Task 10: Version bump (breaking change)

**Files:**
- Modify (via version locations in `vrzn.toml`): `pyproject.toml`, `python/pyproject.toml`, `python/oeio/__init__.py`, `CMakeLists.txt`, `include/oeio/version.h`, `swig/oeio.i`, `tests/python/test_oeio.py`.

**Interfaces:**
- Consumes: all prior tasks.
- Produces: consistent version string across the repo. Target: `0.3.0` (minor bump for a breaking API/behavior change on a 0.x project; confirm with maintainer before running).

- [ ] **Step 1: Update the version assertions test first**

In `tests/python/test_oeio.py`, update the two version assertions:

```python
        assert oeio.__version__ == "0.3.0"
```
```python
        assert oeio.__version_info__ == (0, 3, 0)
```

- [ ] **Step 2: Update each version location**

Set version to `0.3.0` in:
- `pyproject.toml`: `version = "0.3.0"`
- `python/pyproject.toml`: matching `version`
- `python/oeio/__init__.py`: `__version__ = "0.3.0"` and `__version_info__ = (0, 3, 0)`
- `CMakeLists.txt`: the `project(... VERSION 0.3.0)` field
- `include/oeio/version.h`: `OEIO_VERSION_MINOR 3`, `OEIO_VERSION_PATCH 0` (leave `OEIO_VERSION_MAJOR 0`)
- `swig/oeio.i`: **two** locations tracked by `vrzn.toml` — (a) the `OEIO_VERSION_MAJOR/MINOR/PATCH` C defines near line 417 (set `MINOR 3`, `PATCH 0`, `MAJOR 0`), and (b) the `__version__ = "0.3.0"` pythoncode near line 764.

Note: `python/oeio/oeio.py` and `python/oeio/_oeio.so` are generated by the SWIG build (gitignored); do not hand-edit them. If `vrzn` is available on PATH, `vrzn set 0.3.0` updates all locations from `vrzn.toml` at once and is preferred over editing by hand; verify afterward with `git diff` that every location above changed.

- [ ] **Step 3: Rebuild and verify version consistency**

```bash
cmake --build build-debug --target oeio_python
/Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/test_oeio.py -k version -v
# Confirm the generated SWIG module reports the bumped version (not stale 0.2.5/0.1.0):
grep -n 'OEIO_VERSION' swig/oeio.i
/Users/johnss51/Applications/micromamba/envs/main/bin/python -c "import oeio; print(oeio.__version__)"
```

Expected: PASS — both version assertions pass; `grep` shows `MINOR 3`/`PATCH 0`; the printed version is `0.3.0`.

- [ ] **Step 4: Commit**

```bash
git add pyproject.toml python/pyproject.toml python/oeio/__init__.py CMakeLists.txt include/oeio/version.h swig/oeio.i tests/python/test_oeio.py
git commit -m "chore: bump version to 0.3.0 (OEMol default is a breaking change)"
```

---

## Task 11: Update README documentation

**Files:**
- Modify: `README.md` (Python and C++ reading sections)

**Interfaces:**
- Consumes: all prior tasks.
- Produces: documentation only.

- [ ] **Step 1: Update the Python reading example**

Replace the Python "Reading molecules" block in `README.md` to show the default, `as_type`, and `read_into`:

````markdown
**Reading molecules:**

```python
import oeio
from openeye import oechem

# Default: multi-conformer OEMol (aligns with Orion's default molecule type)
for mol in oeio.read("molecules.oeb"):
    print(mol.GetTitle(), mol.NumConfs())

# Choose a different type for iteration
with oeio.read("ligands.sdf") as reader:
    for mol in reader.as_type(oechem.OEGraphMol):
        print(mol.GetTitle(), mol.NumAtoms())

# Zero-copy by-reference read for large files (reuses one buffer)
mol = oechem.OEMol()
with oeio.read("big.oeb") as reader:
    while reader.read_into(mol):
        print(mol.GetTitle())
```
````

- [ ] **Step 2: Update the C++ reading example**

Replace the C++ "Reading molecules" block:

````markdown
**Reading molecules:**

```cpp
// Default: multi-conformer OEMol
for (auto& mol : oeio::read("molecules.oeb")) {
    std::cout << mol.GetTitle() << " " << mol.NumConfs() << "\n";
}

// Choose a different type for iteration
for (auto& mol : oeio::read("ligands.sdf").as<OEChem::OEGraphMol>()) {
    std::cout << mol.GetTitle() << "\n";
}

// Zero-copy by-reference read
OEChem::OEMol mol;
auto range = oeio::read("big.oeb");
while (range.read_into(mol)) {
    std::cout << mol.GetTitle() << "\n";
}
```
````

Also update the C++ pipeline `transform` example's lambda parameter from `OEChem::OEGraphMol& mol` to `OEChem::OEMolBase& mol` to match the widened signature.

- [ ] **Step 3: Verify markdown renders (visual check)**

```bash
grep -n "as_type\|read_into\|NumConfs\|as<OEChem" README.md
```

Expected: the new lines appear.

- [ ] **Step 4: Commit**

```bash
git add README.md
git commit -m "docs: document molecule-type selection and read_into in README"
```

---

## Task 12: Full regression run

**Files:** none (verification only).

- [ ] **Step 1: Run the full C++ suite**

```bash
cmake --build build-debug --target oeio_tests
cd build-debug && ctest --output-on-failure
cd ..
```

Expected: all tests pass (31 existing + new ones).

- [ ] **Step 2: Run the full Python suite**

```bash
cmake --build build-debug --target oeio_python
/Users/johnss51/Applications/micromamba/envs/main/bin/python -m pytest tests/python/ -v
```

Expected: all tests pass.

- [ ] **Step 3: Lint the Python surface**

```bash
/Users/johnss51/.local/bin/ruff check python/oeio/__init__.py tests/python/test_oeio.py tests/python/conftest.py
```

Expected: no new violations (note `python/oeio/__init__.py` has E402/F401 ignored per pyproject).

- [ ] **Step 4: Final commit if any fixups were needed**

Do NOT use `git add -A` — it would stage the uncommitted spec/plan under `docs/hyperpowers/` (which must never be committed) and any unrelated working-tree changes. Inspect first, then add only intended implementation/test/doc files:

```bash
git status --short   # review; must NOT stage docs/hyperpowers/** or unrelated files
# Then add only the specific files touched by fixups, e.g.:
# git add include/oeio/... src/... swig/oeio.i tests/... README.md
git commit -m "test: full regression pass for molecule-type selection"
```

---

## Notes on Breaking Change

The `OEMol` default flips behavior for existing consumers (C++ `for (auto& mol : oeio::read(...))` and Python `for mol in oeio.read(...)` now yield `OEMol`, not `OEGraphMol`; `transform` C++ callbacks must take `OEMolBase&`). This is intentional (Orion alignment) and gated by the 0.3.0 version bump. Call it out prominently in the release notes when releasing.
