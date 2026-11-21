# oeio Performance Optimization Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Optimize oeio's single-threaded performance across the SWIG boundary, registry lookups, and C++ pipeline dispatch, with benchmarking infrastructure to validate improvements.

**Architecture:** Five independent optimizations (zero-copy reads, registry hash map, batch reading, pipeline dispatch hints, benchmarks) applied to the existing plugin architecture. Zero-copy reads modify the `MolSource` ABC with a new virtual overload. Registry optimization replaces linear scan with a two-tier hash map. Batch reading amortizes SWIG crossing overhead. All changes preserve backward compatibility.

**Tech Stack:** C++17, SWIG 5, Python 3, Google Benchmark, OpenEye Toolkits (OEChem), CMake

**Spec:** `docs/plans/2026-04-16-performance-optimization-design.md`

---

## File Structure

### Modified Files

| File | Responsibility | Changes |
|------|---------------|---------|
| `include/oeio/format_handler.h` | MolSource ABC | Add `virtual bool next(OEMolBase&)` with default copy fallback; `[[gnu::hot]]` on `next()` |
| `include/oeio/format_registry.h` | FormatRegistry class | Add `unordered_map`, compound extension vector, mutable cache fields |
| `include/oeio/pipeline.h` | Pipeline operators | `[[gnu::hot]]` on `filter`, `transform`; `__attribute__((flatten))` on `operator\|` |
| `src/format_registry.cpp` | Registry implementation | Two-tier lookup (hash + compound vector), single-entry cache, `lookup_ext` via hash |
| `src/oechem_handler.cpp` | OEChem reader | Override `next(OEMolBase&)` for zero-copy reads |
| `src/pipeline.cpp` | Pipeline adapters | `FilteredMolSource::next(OEMolBase&)` override; filter chain collapsing |
| `swig/oeio.i` | Python bindings | Zero-copy `_ReaderHandle::next`, `next_batch`, `_copy_mol`, `batch_read`, `OEGraphMolVector` template |
| `python/oeio/__init__.py` | Python package | Export `batch_read` |
| `CMakeLists.txt` | Build system | Add `OEIO_BUILD_BENCHMARKS` option, `benchmarks/` subdirectory |
| `tests/cpp/test_oechem_handler.cpp` | C++ tests | Add `ReadIntoOEMolBase` test |
| `tests/cpp/test_pipeline.cpp` | C++ tests | Add `FilteredReadToOEMolBase` and `ChainedFiltersCollapse` tests |
| `tests/python/test_oeio.py` | Python tests | Add `TestBatchRead` class (5 tests) |

### New Files

| File | Responsibility |
|------|---------------|
| `benchmarks/CMakeLists.txt` | Benchmark build configuration (Google Benchmark via FetchContent) |
| `benchmarks/cpp/bench_read.cpp` | C++ read throughput benchmark |
| `benchmarks/cpp/bench_pipeline.cpp` | C++ pipeline overhead benchmark |
| `benchmarks/cpp/bench_registry.cpp` | Registry lookup latency benchmark |
| `benchmarks/cpp/generate_bench_data.cpp` | Benchmark data file generator (1K/10K/100K molecules) |
| `benchmarks/python/bench_read.py` | Python oeio.read() vs raw OEChem benchmark |
| `benchmarks/python/bench_batch_read.py` | Python batch_read() vs read() benchmark |
| `benchmarks/python/bench_roundtrip.py` | Python read-write roundtrip benchmark |

---

## Task 1: Benchmark CMake Infrastructure and Data Generation

**Files:**
- Create: `benchmarks/CMakeLists.txt`
- Create: `benchmarks/cpp/generate_bench_data.cpp`
- Modify: `CMakeLists.txt:13-17` (add option), `CMakeLists.txt:82-87` (add subdirectory)

- [ ] **Step 1: Add OEIO_BUILD_BENCHMARKS option to root CMakeLists.txt**

In `CMakeLists.txt`, add the option after line 17:

```cmake
option(OEIO_BUILD_BENCHMARKS "Build benchmarks" OFF)
```

And add the subdirectory after the Python bindings block (after line 87):

```cmake
# Benchmarks
if(OEIO_BUILD_BENCHMARKS)
    add_subdirectory(benchmarks)
endif()
```

- [ ] **Step 2: Create benchmarks/CMakeLists.txt**

```cmake
include(FetchContent)

FetchContent_Declare(
    benchmark
    GIT_REPOSITORY https://github.com/google/benchmark.git
    GIT_TAG v1.9.1
    GIT_SHALLOW TRUE
)
set(BENCHMARK_ENABLE_TESTING OFF CACHE BOOL "" FORCE)
set(BENCHMARK_ENABLE_INSTALL OFF CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(benchmark)

# Data generation utility
add_executable(oeio_generate_bench_data cpp/generate_bench_data.cpp)
target_link_libraries(oeio_generate_bench_data PRIVATE oeio)

# C++ benchmarks
add_executable(oeio_bench_read cpp/bench_read.cpp)
target_link_libraries(oeio_bench_read PRIVATE oeio benchmark::benchmark_main)

add_executable(oeio_bench_pipeline cpp/bench_pipeline.cpp)
target_link_libraries(oeio_bench_pipeline PRIVATE oeio benchmark::benchmark_main)

add_executable(oeio_bench_registry cpp/bench_registry.cpp)
target_link_libraries(oeio_bench_registry PRIVATE oeio benchmark::benchmark_main)
```

- [ ] **Step 3: Create benchmarks/cpp/generate_bench_data.cpp**

This program generates SDF files with N molecules for benchmarking. It takes a count and output path as arguments.

```cpp
/// \file generate_bench_data.cpp
/// \brief Generate benchmark data files with N molecules.

#include <cstdlib>
#include <iostream>
#include <string>

#include <oechem.h>

int main(int argc, char* argv[]) {
    if (argc < 3) {
        std::cerr << "Usage: " << argv[0] << " <count> <output_path>\n";
        return 1;
    }

    int count = std::atoi(argv[1]);
    std::string path = argv[2];

    OEChem::oemolostream ofs;
    if (!ofs.open(path)) {
        std::cerr << "Failed to open " << path << " for writing\n";
        return 1;
    }

    // Template molecules to cycle through
    const char* smiles[] = {
        "CCO",                      // ethanol (3 heavy atoms)
        "c1ccccc1",                 // benzene (6 heavy atoms)
        "CC(=O)O",                  // acetic acid (4 heavy atoms)
        "CC(=O)OC1=CC=CC=C1C(=O)O" // aspirin (13 heavy atoms)
    };
    constexpr int num_templates = 4;

    OEChem::OEGraphMol mol;
    for (int i = 0; i < count; ++i) {
        mol.Clear();
        OEChem::OESmilesToMol(mol, smiles[i % num_templates]);
        mol.SetTitle(("mol_" + std::to_string(i)).c_str());
        OEChem::OEWriteMolecule(ofs, mol);
    }

    ofs.close();
    std::cout << "Generated " << count << " molecules in " << path << "\n";
    return 0;
}
```

- [ ] **Step 4: Verify benchmark infrastructure builds**

Run:
```bash
cmake --preset debug -DOEIO_BUILD_BENCHMARKS=ON && cmake --build build-debug --target oeio_generate_bench_data
```

Expected: builds without errors.

- [ ] **Step 5: Generate test data and verify**

Run:
```bash
./build-debug/benchmarks/oeio_generate_bench_data 1000 /tmp/oeio_bench_1k.sdf
./build-debug/benchmarks/oeio_generate_bench_data 10000 /tmp/oeio_bench_10k.sdf
```

Expected: files created with correct molecule counts.

- [ ] **Step 6: Commit**

```bash
git add benchmarks/CMakeLists.txt benchmarks/cpp/generate_bench_data.cpp CMakeLists.txt
git commit -m "feat: add benchmark CMake infrastructure and data generator"
```

---

## Task 2: C++ Benchmarks

**Files:**
- Create: `benchmarks/cpp/bench_read.cpp`
- Create: `benchmarks/cpp/bench_pipeline.cpp`
- Create: `benchmarks/cpp/bench_registry.cpp`

- [ ] **Step 1: Create benchmarks/cpp/bench_read.cpp**

Compares oeio::read() throughput against raw OEChem oemolistream loop.

```cpp
/// \file bench_read.cpp
/// \brief Benchmark oeio::read() vs raw OEChem molecule reading.

#include <benchmark/benchmark.h>

#include "oeio/oeio.h"

#include <oechem.h>

#include <cstdlib>
#include <filesystem>
#include <string>

// Force-link the OEChem handler for static builds
namespace oeio { void oeio_force_link_oechem_handler(); }
static struct _BenchForceLink {
    _BenchForceLink() { oeio::oeio_force_link_oechem_handler(); }
} _bench_force_link;

static std::string get_bench_file() {
    const char* path = std::getenv("OEIO_BENCH_FILE");
    if (!path) {
        static bool warned = false;
        if (!warned) {
            fprintf(stderr, "Set OEIO_BENCH_FILE to a molecule file for benchmarking.\n"
                            "Example: OEIO_BENCH_FILE=/tmp/bench_10k.sdf ./oeio_bench_read\n");
            warned = true;
        }
        return "";
    }
    return path;
}

static void BM_OeioRead(benchmark::State& state) {
    std::string path = get_bench_file();
    if (path.empty()) {
        state.SkipWithError("OEIO_BENCH_FILE not set");
        return;
    }
    for (auto _ : state) {
        int count = 0;
        for (auto& mol : oeio::read(path)) {
            benchmark::DoNotOptimize(mol);
            ++count;
        }
        state.counters["molecules"] = count;
    }
}
BENCHMARK(BM_OeioRead)->Unit(benchmark::kMillisecond);

static void BM_RawOEChemRead(benchmark::State& state) {
    std::string path = get_bench_file();
    if (path.empty()) {
        state.SkipWithError("OEIO_BENCH_FILE not set");
        return;
    }
    for (auto _ : state) {
        OEChem::oemolistream ifs;
        ifs.open(path);
        OEChem::OEGraphMol mol;
        int count = 0;
        while (OEChem::OEReadMolecule(ifs, mol)) {
            benchmark::DoNotOptimize(mol);
            ++count;
        }
        state.counters["molecules"] = count;
    }
}
BENCHMARK(BM_RawOEChemRead)->Unit(benchmark::kMillisecond);
```

- [ ] **Step 2: Create benchmarks/cpp/bench_pipeline.cpp**

Measures pipeline overhead vs hand-written OEChem loop for a filter+transform+write pipeline.

```cpp
/// \file bench_pipeline.cpp
/// \brief Benchmark oeio pipeline vs hand-written OEChem loop.

#include <benchmark/benchmark.h>

#include "oeio/oeio.h"

#include <oechem.h>

#include <cstdlib>
#include <filesystem>
#include <string>

namespace oeio { void oeio_force_link_oechem_handler(); }
static struct _BenchForceLink {
    _BenchForceLink() { oeio::oeio_force_link_oechem_handler(); }
} _bench_force_link;

static std::string get_bench_file() {
    const char* path = std::getenv("OEIO_BENCH_FILE");
    return path ? path : "";
}

static void BM_OeioPipeline(benchmark::State& state) {
    std::string in_path = get_bench_file();
    if (in_path.empty()) {
        state.SkipWithError("OEIO_BENCH_FILE not set");
        return;
    }
    auto tmp = std::filesystem::temp_directory_path() / "oeio_bench_pipeline.sdf";
    std::string out_path = tmp.string();

    for (auto _ : state) {
        oeio::transform(
            oeio::filter(oeio::read(in_path), [](const OEChem::OEMolBase& mol) {
                return mol.NumAtoms() > 3;
            }),
            [](OEChem::OEGraphMol& mol) {
                mol.SetTitle("processed");
            }
        ) | oeio::write(out_path);
    }
    std::filesystem::remove(tmp);
}
BENCHMARK(BM_OeioPipeline)->Unit(benchmark::kMillisecond);

static void BM_RawOEChemPipeline(benchmark::State& state) {
    std::string in_path = get_bench_file();
    if (in_path.empty()) {
        state.SkipWithError("OEIO_BENCH_FILE not set");
        return;
    }
    auto tmp = std::filesystem::temp_directory_path() / "oeio_bench_raw_pipeline.sdf";
    std::string out_path = tmp.string();

    for (auto _ : state) {
        OEChem::oemolistream ifs;
        ifs.open(in_path);
        OEChem::oemolostream ofs;
        ofs.open(out_path);
        OEChem::OEGraphMol mol;
        while (OEChem::OEReadMolecule(ifs, mol)) {
            if (mol.NumAtoms() > 3) {
                mol.SetTitle("processed");
                OEChem::OEWriteMolecule(ofs, mol);
            }
        }
        ofs.close();
    }
    std::filesystem::remove(tmp);
}
BENCHMARK(BM_RawOEChemPipeline)->Unit(benchmark::kMillisecond);
```

- [ ] **Step 3: Create benchmarks/cpp/bench_registry.cpp**

Measures lookup latency for single extension, compound extension, and repeated lookups (cache hit).

```cpp
/// \file bench_registry.cpp
/// \brief Benchmark FormatRegistry lookup latency.

#include <benchmark/benchmark.h>

#include "oeio/oeio.h"

namespace oeio { void oeio_force_link_oechem_handler(); }
static struct _BenchForceLink {
    _BenchForceLink() { oeio::oeio_force_link_oechem_handler(); }
} _bench_force_link;

static void BM_LookupSimpleExt(benchmark::State& state) {
    const auto& registry = oeio::FormatRegistry::instance();
    for (auto _ : state) {
        auto* handler = registry.lookup("molecules.sdf");
        benchmark::DoNotOptimize(handler);
    }
}
BENCHMARK(BM_LookupSimpleExt);

static void BM_LookupCompoundExt(benchmark::State& state) {
    const auto& registry = oeio::FormatRegistry::instance();
    for (auto _ : state) {
        auto* handler = registry.lookup("molecules.sdf.gz");
        benchmark::DoNotOptimize(handler);
    }
}
BENCHMARK(BM_LookupCompoundExt);

static void BM_LookupMiss(benchmark::State& state) {
    const auto& registry = oeio::FormatRegistry::instance();
    for (auto _ : state) {
        auto* handler = registry.lookup("molecules.unknown");
        benchmark::DoNotOptimize(handler);
    }
}
BENCHMARK(BM_LookupMiss);

static void BM_LookupExtDirect(benchmark::State& state) {
    const auto& registry = oeio::FormatRegistry::instance();
    for (auto _ : state) {
        auto* handler = registry.lookup_ext(".sdf");
        benchmark::DoNotOptimize(handler);
    }
}
BENCHMARK(BM_LookupExtDirect);
```

Note: All benchmark sources omit `BENCHMARK_MAIN()` because they link `benchmark::benchmark_main` which provides `main()`.

- [ ] **Step 4: Build and run all C++ benchmarks**

Run:
```bash
cmake --build build-debug --target oeio_bench_read oeio_bench_pipeline oeio_bench_registry
```

Then generate data and run:
```bash
./build-debug/benchmarks/oeio_generate_bench_data 10000 /tmp/oeio_bench_10k.sdf
OEIO_BENCH_FILE=/tmp/oeio_bench_10k.sdf ./build-debug/benchmarks/oeio_bench_read
OEIO_BENCH_FILE=/tmp/oeio_bench_10k.sdf ./build-debug/benchmarks/oeio_bench_pipeline
./build-debug/benchmarks/oeio_bench_registry
```

Expected: benchmarks run and report timing. Save output as baseline.

- [ ] **Step 5: Commit**

```bash
git add benchmarks/cpp/bench_read.cpp benchmarks/cpp/bench_pipeline.cpp benchmarks/cpp/bench_registry.cpp
git commit -m "feat: add C++ benchmarks for read, pipeline, and registry lookup"
```

---

## Task 3: Python Benchmarks

**Files:**
- Create: `benchmarks/python/bench_read.py`
- Create: `benchmarks/python/bench_roundtrip.py`

- [ ] **Step 1: Create benchmarks/python/bench_read.py**

Compares `oeio.read()` vs raw `oechem.oemolistream` loop.

```python
"""Benchmark oeio.read() vs raw oechem.oemolistream.

Usage:
    python bench_read.py <molecule_file> [--iterations N]
"""

import argparse
import time

from openeye import oechem


def bench_raw_oechem(path, iterations=5):
    """Benchmark raw OEChem molecule reading."""
    times = []
    for _ in range(iterations):
        ifs = oechem.oemolistream()
        ifs.open(path)
        mol = oechem.OEGraphMol()
        start = time.perf_counter()
        count = 0
        while oechem.OEReadMolecule(ifs, mol):
            count += 1
        elapsed = time.perf_counter() - start
        times.append(elapsed)
    return times, count


def bench_oeio_read(path, iterations=5):
    """Benchmark oeio.read() molecule reading."""
    import oeio

    times = []
    for _ in range(iterations):
        start = time.perf_counter()
        count = 0
        for mol in oeio.read(path):
            count += 1
        elapsed = time.perf_counter() - start
        times.append(elapsed)
    return times, count


def main():
    parser = argparse.ArgumentParser(description="Benchmark oeio.read() vs raw OEChem")
    parser.add_argument("path", help="Path to molecule file")
    parser.add_argument("--iterations", type=int, default=5, help="Number of iterations")
    args = parser.parse_args()

    print(f"Benchmarking: {args.path}")
    print(f"Iterations: {args.iterations}")
    print()

    raw_times, count = bench_raw_oechem(args.path, args.iterations)
    print(f"Raw OEChem:  {count} molecules")
    print(f"  mean: {sum(raw_times)/len(raw_times)*1000:.1f} ms")
    print(f"  min:  {min(raw_times)*1000:.1f} ms")
    print()

    oeio_times, count = bench_oeio_read(args.path, args.iterations)
    print(f"oeio.read(): {count} molecules")
    print(f"  mean: {sum(oeio_times)/len(oeio_times)*1000:.1f} ms")
    print(f"  min:  {min(oeio_times)*1000:.1f} ms")
    print()

    ratio = min(oeio_times) / min(raw_times) if min(raw_times) > 0 else float('inf')
    print(f"Ratio (oeio / raw): {ratio:.2f}x")


if __name__ == "__main__":
    main()
```

- [ ] **Step 2: Create benchmarks/python/bench_roundtrip.py**

Measures read-write roundtrip throughput.

```python
"""Benchmark oeio read-write roundtrip vs raw OEChem.

Usage:
    python bench_roundtrip.py <molecule_file> [--iterations N]
"""

import argparse
import os
import tempfile
import time

from openeye import oechem


def bench_raw_roundtrip(path, iterations=5):
    """Benchmark raw OEChem read-write roundtrip."""
    times = []
    with tempfile.NamedTemporaryFile(suffix=".sdf", delete=False) as f:
        out_path = f.name
    try:
        for _ in range(iterations):
            ifs = oechem.oemolistream()
            ifs.open(path)
            ofs = oechem.oemolostream()
            ofs.open(out_path)
            mol = oechem.OEGraphMol()
            start = time.perf_counter()
            count = 0
            while oechem.OEReadMolecule(ifs, mol):
                oechem.OEWriteMolecule(ofs, mol)
                count += 1
            ofs.close()
            elapsed = time.perf_counter() - start
            times.append(elapsed)
    finally:
        os.unlink(out_path)
    return times, count


def bench_oeio_roundtrip(path, iterations=5):
    """Benchmark oeio read-write roundtrip."""
    import oeio

    times = []
    with tempfile.NamedTemporaryFile(suffix=".sdf", delete=False) as f:
        out_path = f.name
    try:
        for _ in range(iterations):
            start = time.perf_counter()
            count = 0
            with oeio.write(out_path) as writer:
                for mol in oeio.read(path):
                    writer.add(mol)
                    count += 1
            elapsed = time.perf_counter() - start
            times.append(elapsed)
    finally:
        os.unlink(out_path)
    return times, count


def main():
    parser = argparse.ArgumentParser(description="Benchmark oeio roundtrip vs raw OEChem")
    parser.add_argument("path", help="Path to molecule file")
    parser.add_argument("--iterations", type=int, default=5, help="Number of iterations")
    args = parser.parse_args()

    print(f"Benchmarking roundtrip: {args.path}")
    print(f"Iterations: {args.iterations}")
    print()

    raw_times, count = bench_raw_roundtrip(args.path, args.iterations)
    print(f"Raw OEChem:    {count} molecules")
    print(f"  mean: {sum(raw_times)/len(raw_times)*1000:.1f} ms")
    print(f"  min:  {min(raw_times)*1000:.1f} ms")
    print()

    oeio_times, count = bench_oeio_roundtrip(args.path, args.iterations)
    print(f"oeio roundtrip: {count} molecules")
    print(f"  mean: {sum(oeio_times)/len(oeio_times)*1000:.1f} ms")
    print(f"  min:  {min(oeio_times)*1000:.1f} ms")
    print()

    ratio = min(oeio_times) / min(raw_times) if min(raw_times) > 0 else float('inf')
    print(f"Ratio (oeio / raw): {ratio:.2f}x")


if __name__ == "__main__":
    main()
```

- [ ] **Step 3: Run baseline Python benchmarks**

Generate data and run:
```bash
./build-debug/benchmarks/oeio_generate_bench_data 10000 /tmp/oeio_bench_10k.sdf
python benchmarks/python/bench_read.py /tmp/oeio_bench_10k.sdf
python benchmarks/python/bench_roundtrip.py /tmp/oeio_bench_10k.sdf
```

Expected: benchmarks run and report timing. Note the oeio/raw ratio as baseline.

- [ ] **Step 4: Commit**

```bash
git add benchmarks/python/bench_read.py benchmarks/python/bench_roundtrip.py
git commit -m "feat: add Python benchmarks for read and roundtrip"
```

---

## Task 4: Zero-Copy C++ Layer

Adds `MolSource::next(OEMolBase&)` virtual overload with default copy fallback, an optimized override in `OEChemMolSource` that reads directly into `OEMolBase&`, and a forwarding override in `FilteredMolSource` that preserves zero-copy through filter chains.

**Files:**
- Modify: `include/oeio/format_handler.h:43-52`
- Modify: `src/oechem_handler.cpp:40-43`
- Modify: `src/pipeline.cpp:14-35`
- Test: `tests/cpp/test_oechem_handler.cpp` (add test)
- Test: `tests/cpp/test_pipeline.cpp` (add test)

- [ ] **Step 1: Write failing C++ tests for OEMolBase reading**

Add a test to `tests/cpp/test_oechem_handler.cpp` that verifies reading into an `OEMolBase&` works. This test constructs an `OEMolBase*` (via `OEGraphMol`) and reads through the `MolSource::next(OEMolBase&)` method:

```cpp
TEST_F(OEChemHandlerTest, ReadIntoOEMolBase) {
    std::string path = write_temp_smi();

    auto* handler = oeio::FormatRegistry::instance().lookup(path);
    ASSERT_NE(handler, nullptr);
    auto source = handler->make_reader(path, std::any{});
    ASSERT_NE(source, nullptr);

    // Read into OEMolBase& (the new virtual overload)
    OEChem::OEGraphMol container;
    OEChem::OEMolBase& mol_base = container;
    int count = 0;
    while (source->next(mol_base)) {
        EXPECT_GT(mol_base.NumAtoms(), 0);
        ++count;
        container.Clear();
    }
    EXPECT_EQ(count, 2);
}
```

Also add a test to `tests/cpp/test_pipeline.cpp` that verifies zero-copy through a filter chain:

```cpp
TEST_F(PipelineTest, FilterPreservesOEMolBaseReading) {
    std::string in_path = write_test_molecules();

    auto range = oeio::filter(oeio::read(in_path), [](const OEChem::OEMolBase& mol) {
        return mol.NumAtoms() > 2;
    });

    // Release the underlying source and read via OEMolBase&
    // This verifies FilteredMolSource forwards the OEMolBase& overload
    auto source = range.release_source();
    OEChem::OEGraphMol container;
    OEChem::OEMolBase& mol_base = container;
    int count = 0;
    while (source->next(mol_base)) {
        EXPECT_GT(mol_base.NumAtoms(), 2);
        ++count;
        container.Clear();
    }
    EXPECT_EQ(count, 3);
}
```

Note: `release_source()` is private with friend declarations. To test this directly, either:
(a) Add a `friend class PipelineTest;` in `mol_range.h`, or
(b) Test indirectly through the existing pipeline (less direct but avoids changing the header).

Option (b) is cleaner — test zero-copy behavior indirectly by verifying the pipeline still works correctly with `OEMolBase` reading:

```cpp
TEST_F(PipelineTest, FilteredReadToOEMolBase) {
    std::string in_path = write_test_molecules();
    std::string out_path = (tmpdir_ / "molbase_filtered.sdf").string();

    // Filter + write pipeline (exercises FilteredMolSource)
    oeio::filter(oeio::read(in_path), [](const OEChem::OEMolBase& mol) {
        return mol.NumAtoms() > 2;
    }) | oeio::write(out_path);

    EXPECT_EQ(count_molecules(out_path), 3);
}
```

- [ ] **Step 2: Run tests — verify new tests compile and existing tests still pass**

Run:
```bash
cmake --build build-debug --target oeio_tests && ctest --test-dir build-debug --output-on-failure
```

Expected: new tests fail to compile because `MolSource::next(OEMolBase&)` does not exist yet.

- [ ] **Step 3: Add `next(OEMolBase&)` virtual to MolSource**

In `include/oeio/format_handler.h`, replace lines 43-52:

```cpp
class MolSource {
public:
    virtual ~MolSource() = default;

    /// \brief Read the next molecule from the source.
    ///
    /// \param mol The molecule to populate with data from the source.
    /// \returns true if a molecule was successfully read, false if end-of-stream or error.
    virtual bool next(OEChem::OEGraphMol& mol) = 0;

    /// \brief Read the next molecule into an OEMolBase reference.
    ///
    /// Default implementation reads into a temp OEGraphMol and copies.
    /// Override for zero-copy when the handler can read into OEMolBase directly.
    ///
    /// \param mol The molecule base reference to populate.
    /// \returns true if a molecule was successfully read, false if end-of-stream or error.
    virtual bool next(OEChem::OEMolBase& mol) {
        OEChem::OEGraphMol temp;
        if (!next(temp)) return false;
        OEChem::OECopyMol(mol, temp);
        return true;
    }
};
```

- [ ] **Step 4: Add OEChemMolSource override**

In `src/oechem_handler.cpp`, add after line 43 (inside `OEChemMolSource` class):

```cpp
    bool next(OEChem::OEMolBase& mol) override {
        mol.Clear();
        return OEChem::OEReadMolecule(ifs_, mol);
    }
```

- [ ] **Step 5: Add FilteredMolSource override**

In `src/pipeline.cpp`, add after line 30 (inside `FilteredMolSource` class, after the `next(OEGraphMol&)` method):

```cpp
    bool next(OEChem::OEMolBase& mol) override {
        while (upstream_->next(mol)) {
            if (pred_(mol))
                return true;
        }
        return false;
    }
```

Note: `TransformedMolSource` intentionally does NOT get an `OEMolBase&` override. Its transform function takes `OEGraphMol&`, which requires the concrete type. The default `MolSource::next(OEMolBase&)` fallback handles this case correctly (reads into temp, applies transform, copies to OEMolBase).

- [ ] **Step 6: Run all tests**

Run:
```bash
cmake --build build-debug --target oeio_tests && ctest --test-dir build-debug --output-on-failure
```

Expected: all C++ tests pass (both new and existing).

- [ ] **Step 7: Commit**

```bash
git add include/oeio/format_handler.h src/oechem_handler.cpp src/pipeline.cpp tests/cpp/test_oechem_handler.cpp tests/cpp/test_pipeline.cpp
git commit -m "feat: add MolSource::next(OEMolBase&) for zero-copy molecule reading"
```

---

## Task 5: Zero-Copy SWIG Layer

Updates `_ReaderHandle::next()` in `swig/oeio.i` to call `source_->next(mol)` directly (dispatching to the new `OEMolBase&` overload) instead of using a temp `OEGraphMol` + `OECopyMol`.

**Files:**
- Modify: `swig/oeio.i:498-518` (`_ReaderHandle` class implementation)
- Test: `tests/python/test_oeio.py` (existing tests verify correctness)

- [ ] **Step 1: Update _ReaderHandle::next in swig/oeio.i**

Replace lines 503-513 (the `next` method and its comment) in the `%{ ... %}` block:

Old:
```cpp
    /// Read the next molecule into an OEMolBase reference.
    ///
    /// Uses a local OEGraphMol as intermediary because MolSource::next()
    /// requires OEGraphMol&, but the cross-SWIG-runtime pointer from Python
    /// is an OEMolBase* (not an OEGraphMol*).
    bool next(OEChem::OEMolBase& mol) {
        if (!source_) return false;
        OEChem::OEGraphMol temp;
        if (!source_->next(temp)) return false;
        OEChem::OECopyMol(mol, temp);
        return true;
    }
```

New:
```cpp
    /// Read the next molecule into an OEMolBase reference.
    ///
    /// Dispatches to MolSource::next(OEMolBase&) which is overridden by
    /// OEChemMolSource for zero-copy reading directly into the Python
    /// molecule's OEMolBase implementation. The source is responsible
    /// for clearing the molecule before reading.
    bool next(OEChem::OEMolBase& mol) {
        if (!source_) return false;
        return source_->next(mol);
    }
```

- [ ] **Step 2: Rebuild Python bindings and run tests**

Run:
```bash
cmake --build build-debug --target oeio_python
pytest tests/python/ -v
```

Expected: all 17 Python tests pass. Molecules should be read correctly (titles, atom counts, types preserved).

- [ ] **Step 3: Commit**

```bash
git add swig/oeio.i
git commit -m "feat: zero-copy SWIG reads via MolSource::next(OEMolBase&)"
```

---

## Task 6: Registry Hash Map Optimization

Replaces the O(n) linear scan in `FormatRegistry::lookup()` and `lookup_ext()` with a two-tier approach: hash map for simple extensions (O(1)), sorted vector for compound extensions (longest match wins), and a single-entry cache for repeated lookups.

**Files:**
- Modify: `include/oeio/format_registry.h:1-92`
- Modify: `src/format_registry.cpp:1-100`
- Test: `tests/cpp/test_registry.cpp` (existing tests verify correctness)
- Test: `tests/cpp/test_extension_matching.cpp` (existing tests verify correctness)

- [ ] **Step 1: Update format_registry.h private members**

Add `#include <unordered_map>` to the includes (after line 7). Then replace the private section of `FormatRegistry` (lines 56-69):

Old:
```cpp
private:
    FormatRegistry() = default;

    mutable std::shared_mutex mutex_;
    std::vector<std::unique_ptr<FormatHandler>> handlers_;

    /// \brief Entry mapping an extension to a handler index.
    struct ExtEntry {
        std::string extension;
        std::size_t handler_index;
    };

    /// \brief Extension map sorted by extension length (descending) for longest-match lookup.
    std::vector<ExtEntry> ext_map_;
```

New:
```cpp
private:
    FormatRegistry() = default;

    mutable std::shared_mutex mutex_;
    std::vector<std::unique_ptr<FormatHandler>> handlers_;

    /// \brief Entry mapping an extension to a handler index.
    struct ExtEntry {
        std::string extension;
        std::size_t handler_index;
    };

    /// \brief Hash map for simple (single-dot) extension lookup — O(1).
    std::unordered_map<std::string, std::size_t> ext_hash_;

    /// \brief Sorted vector for compound (multi-dot) extensions — longest match wins.
    std::vector<ExtEntry> compound_ext_map_;

    /// \brief Single-entry cache: last successful lookup extension.
    mutable std::string cached_ext_;

    /// \brief Single-entry cache: last successful lookup handler.
    mutable const FormatHandler* cached_handler_ = nullptr;
```

- [ ] **Step 2: Rewrite format_registry.cpp**

Replace `register_handler` (lines 21-52):

```cpp
void FormatRegistry::register_handler(std::unique_ptr<FormatHandler> handler) {
    std::unique_lock lock(mutex_);

    auto info = handler->info();
    handlers_.push_back(std::move(handler));
    std::size_t index = handlers_.size() - 1;

    for (const auto& ext : info.extensions) {
        // Count dots to classify simple vs compound
        int dot_count = 0;
        for (char c : ext) {
            if (c == '.') ++dot_count;
        }

        if (dot_count > 1) {
            // Compound extension (e.g., ".sdf.gz") → sorted vector
            bool found = false;
            for (auto& entry : compound_ext_map_) {
                if (entry.extension == ext) {
                    OESystem::OEThrow.Warning(
                        "oeio: extension '%s' re-registered (was %s, now %s)",
                        ext.c_str(),
                        handlers_[entry.handler_index]->info().name.c_str(),
                        info.name.c_str());
                    entry.handler_index = index;
                    found = true;
                    break;
                }
            }
            if (!found) {
                compound_ext_map_.push_back({ext, index});
            }
        } else {
            // Simple extension (e.g., ".sdf") → hash map
            auto it = ext_hash_.find(ext);
            if (it != ext_hash_.end()) {
                OESystem::OEThrow.Warning(
                    "oeio: extension '%s' re-registered (was %s, now %s)",
                    ext.c_str(),
                    handlers_[it->second]->info().name.c_str(),
                    info.name.c_str());
                it->second = index;
            } else {
                ext_hash_.emplace(ext, index);
            }
        }
    }

    // Sort compound extensions by length descending (longest match wins)
    std::sort(compound_ext_map_.begin(), compound_ext_map_.end(),
              [](const ExtEntry& a, const ExtEntry& b) {
                  return a.extension.size() > b.extension.size();
              });

    // Invalidate cache
    cached_ext_.clear();
    cached_handler_ = nullptr;
}
```

Replace `lookup` (lines 54-65):

```cpp
const FormatHandler* FormatRegistry::lookup(const std::string& path) const {
    // Uses unique_lock (not shared_lock) because cache writes are not
    // thread-safe under concurrent shared access. Lookup latency is
    // nanoseconds, so exclusive locking has negligible contention impact.
    std::unique_lock lock(mutex_);

    // Fast path: single-entry cache
    if (!cached_ext_.empty() &&
        path.size() >= cached_ext_.size() &&
        path.compare(path.size() - cached_ext_.size(),
                     cached_ext_.size(), cached_ext_) == 0) {
        return cached_handler_;
    }

    // Tier 1: compound extensions (longest match wins)
    for (const auto& entry : compound_ext_map_) {
        if (path.size() >= entry.extension.size() &&
            path.compare(path.size() - entry.extension.size(),
                         entry.extension.size(), entry.extension) == 0) {
            cached_ext_ = entry.extension;
            cached_handler_ = handlers_[entry.handler_index].get();
            return cached_handler_;
        }
    }

    // Tier 2: simple extension via hash map
    auto dot_pos = path.rfind('.');
    if (dot_pos != std::string::npos) {
        std::string ext = path.substr(dot_pos);
        auto it = ext_hash_.find(ext);
        if (it != ext_hash_.end()) {
            cached_ext_ = ext;
            cached_handler_ = handlers_[it->second].get();
            return cached_handler_;
        }
    }

    return nullptr;
}
```

Replace `lookup_ext` (lines 67-76):

```cpp
const FormatHandler* FormatRegistry::lookup_ext(const std::string& ext) const {
    std::unique_lock lock(mutex_);

    // Fast path: single-entry cache
    if (ext == cached_ext_) {
        return cached_handler_;
    }

    // Try hash map first (handles simple extensions)
    auto it = ext_hash_.find(ext);
    if (it != ext_hash_.end()) {
        cached_ext_ = ext;
        cached_handler_ = handlers_[it->second].get();
        return cached_handler_;
    }

    // Fall back to compound vector for multi-dot extensions
    for (const auto& entry : compound_ext_map_) {
        if (entry.extension == ext) {
            cached_ext_ = ext;
            cached_handler_ = handlers_[entry.handler_index].get();
            return cached_handler_;
        }
    }

    return nullptr;
}
```

`formats()` (lines 78-87) is unchanged.

- [ ] **Step 3: Build and run all C++ tests**

Run:
```bash
cmake --build build-debug --target oeio_tests && ctest --test-dir build-debug --output-on-failure
```

Expected: all existing registry and extension matching tests pass.

- [ ] **Step 4: Run Python tests to verify end-to-end**

Run:
```bash
cmake --build build-debug --target oeio_python && pytest tests/python/ -v
```

Expected: all 17 Python tests pass.

- [ ] **Step 5: Commit**

```bash
git add include/oeio/format_registry.h src/format_registry.cpp
git commit -m "perf: replace linear extension scan with hash map + compound vector"
```

---

## Task 7: Pipeline Dispatch Optimization

Adds compiler hints for hot-path optimization: `[[gnu::hot]]` attributes on frequently-called virtual methods, `__attribute__((flatten))` on pipe operators, and filter chain collapsing to reduce virtual dispatch depth.

**Files:**
- Modify: `include/oeio/format_handler.h:43-52` (hot attribute on `next()`)
- Modify: `include/oeio/pipeline.h:25-57` (hot attribute on filter/transform, flatten on operator|)
- Modify: `src/pipeline.cpp:14-96` (hot attribute on implementations, filter chain collapsing)
- Test: `tests/cpp/test_pipeline.cpp` (add filter chain collapsing test)

- [ ] **Step 1: Write test for filter chain collapsing**

Add to `tests/cpp/test_pipeline.cpp`:

```cpp
TEST_F(PipelineTest, ChainedFiltersCollapse) {
    std::string in_path = write_test_molecules();
    std::string out_path = (tmpdir_ / "double_filtered.sdf").string();

    // Chain two filters — should produce same result as a single combined filter
    oeio::filter(
        oeio::filter(oeio::read(in_path), [](const OEChem::OEMolBase& mol) {
            return mol.NumAtoms() > 1;  // excludes methane
        }),
        [](const OEChem::OEMolBase& mol) {
            return mol.NumAtoms() > 3;  // excludes ethanol
        }
    ) | oeio::write(out_path);

    // Should have 2 molecules: benzene (6) and acetic_acid (4)
    EXPECT_EQ(count_molecules(out_path), 2);
}
```

- [ ] **Step 2: Run test — verify it passes with current code (correctness baseline)**

Run:
```bash
cmake --build build-debug --target oeio_tests && ctest --test-dir build-debug -R ChainedFiltersCollapse --output-on-failure
```

Expected: passes (chained filters already work, we're just adding optimization).

- [ ] **Step 3: Add `[[gnu::hot]]` to MolSource::next() in format_handler.h**

In `include/oeio/format_handler.h`, add the attribute to both `next` overloads. A portable macro keeps it clean:

Add before the `namespace oeio {` line:

```cpp
#if defined(__GNUC__) || defined(__clang__)
#define OEIO_HOT [[gnu::hot]]
#define OEIO_FLATTEN __attribute__((flatten))
#else
#define OEIO_HOT
#define OEIO_FLATTEN
#endif
```

Then annotate both `next` methods:

```cpp
    OEIO_HOT virtual bool next(OEChem::OEGraphMol& mol) = 0;

    OEIO_HOT virtual bool next(OEChem::OEMolBase& mol) {
```

- [ ] **Step 4: Add attributes to pipeline.h declarations**

In `include/oeio/pipeline.h`, replace the four function declarations (lines 25, 33, 47, 57):

Old (line 25):
```cpp
void operator|(MolRange&& range, Writer&& writer);
```
New:
```cpp
OEIO_FLATTEN void operator|(MolRange&& range, Writer&& writer);
```

Old (line 33):
```cpp
void operator|(MolRange&& range, Writer& writer);
```
New:
```cpp
OEIO_FLATTEN void operator|(MolRange&& range, Writer& writer);
```

Old (line 47):
```cpp
MolRange filter(MolRange&& range, std::function<bool(const OEChem::OEMolBase&)> pred);
```
New:
```cpp
OEIO_HOT MolRange filter(MolRange&& range, std::function<bool(const OEChem::OEMolBase&)> pred);
```

Old (line 57):
```cpp
MolRange transform(MolRange&& range, std::function<void(OEChem::OEGraphMol&)> fn);
```
New:
```cpp
OEIO_HOT MolRange transform(MolRange&& range, std::function<void(OEChem::OEGraphMol&)> fn);
```

The `OEIO_HOT` and `OEIO_FLATTEN` macros are available transitively via `mol_range.h` -> `format_handler.h`.

- [ ] **Step 5: Add hot attributes to pipeline.cpp implementations and filter chain collapsing**

In `src/pipeline.cpp`, add `OEIO_HOT` to `FilteredMolSource::next()` and `TransformedMolSource::next()`:

```cpp
    OEIO_HOT bool next(OEChem::OEGraphMol& mol) override { ... }
    OEIO_HOT bool next(OEChem::OEMolBase& mol) override { ... }
```

Add filter chain collapsing in the `filter()` function. Replace lines 86-90:

```cpp
MolRange filter(MolRange&& range, std::function<bool(const OEChem::OEMolBase&)> pred) {
    auto source = range.release_source();

    // Filter chain collapsing: if the upstream is already a FilteredMolSource,
    // combine the predicates into a single filter to eliminate one virtual
    // dispatch level per molecule.
    auto* upstream_filter = dynamic_cast<detail::FilteredMolSource*>(source.get());
    if (upstream_filter) {
        auto combined_source = upstream_filter->collapse_with(std::move(pred));
        source.reset();  // Original FilteredMolSource is now moved-from; release it.
        return MolRange(std::move(combined_source));
    }

    return MolRange(std::make_unique<detail::FilteredMolSource>(
        std::move(source), std::move(pred)));
}
```

Add a `collapse_with` method to `FilteredMolSource`:

```cpp
class FilteredMolSource : public MolSource {
public:
    // ... existing constructor and next methods ...

    /// Collapse a second predicate into this filter, returning a new
    /// FilteredMolSource that combines both predicates.
    std::unique_ptr<MolSource> collapse_with(
            std::function<bool(const OEChem::OEMolBase&)> other_pred) {
        auto combined = [p1 = std::move(pred_), p2 = std::move(other_pred)]
                        (const OEChem::OEMolBase& mol) {
            return p1(mol) && p2(mol);
        };
        return std::make_unique<FilteredMolSource>(
            std::move(upstream_), std::move(combined));
    }

private:
    // ... existing members ...
```

Add `OEIO_FLATTEN` to the pipe operator implementations:

```cpp
OEIO_FLATTEN void operator|(MolRange&& range, Writer&& writer) {
```

- [ ] **Step 6: Run all tests**

Run:
```bash
cmake --build build-debug --target oeio_tests && ctest --test-dir build-debug --output-on-failure
```

Expected: all tests pass including the new ChainedFiltersCollapse test.

- [ ] **Step 7: Run Python tests**

Run:
```bash
cmake --build build-debug --target oeio_python && pytest tests/python/ -v
```

Expected: all 17 Python tests pass.

- [ ] **Step 8: Commit**

```bash
git add include/oeio/format_handler.h include/oeio/pipeline.h src/pipeline.cpp tests/cpp/test_pipeline.cpp
git commit -m "perf: add hot-path hints, flatten attributes, and filter chain collapsing"
```

---

## Task 8: Batch Reading

Adds `_ReaderHandle::next_batch()`, a `_copy_mol()` helper, and a Python `batch_read()` generator that amortizes SWIG boundary crossings by reading multiple molecules per C++ call.

**Files:**
- Modify: `swig/oeio.i:376` (add OEGraphMolVector template), `swig/oeio.i:473-491` (add next_batch/copy_mol declarations), `swig/oeio.i:496-578` (add next_batch/copy_mol implementations), `swig/oeio.i:598-689` (add batch_read Python function)
- Modify: `python/oeio/__init__.py:219-246` (export batch_read)
- Test: `tests/python/test_oeio.py` (add batch_read tests)

- [ ] **Step 1: Write failing Python tests for batch_read**

Add to `tests/python/test_oeio.py`:

```python
class TestBatchRead:
    """Test oeio.batch_read() batch molecule reading."""

    def test_batch_read_returns_all_molecules(self, sdf_file):
        """batch_read yields same molecules as read."""
        import oeio

        mols = list(oeio.batch_read(sdf_file))
        assert len(mols) == 2

    def test_batch_read_preserves_titles(self, sdf_file):
        """Titles preserved through batch reading."""
        import oeio

        titles = [mol.GetTitle() for mol in oeio.batch_read(sdf_file)]
        assert titles == ["ethanol", "benzene"]

    def test_batch_read_returns_oegraphmol(self, sdf_file):
        """batch_read yields oechem.OEGraphMol instances."""
        import oeio

        for mol in oeio.batch_read(sdf_file):
            assert isinstance(mol, oechem.OEGraphMol)

    def test_batch_read_small_batch_size(self, smi_file):
        """batch_read with batch_size=1 still works."""
        import oeio

        mols = list(oeio.batch_read(smi_file, batch_size=1))
        assert len(mols) == 3

    def test_batch_read_large_batch_size(self, sdf_file):
        """batch_read with batch_size larger than file still works."""
        import oeio

        mols = list(oeio.batch_read(sdf_file, batch_size=10000))
        assert len(mols) == 2
```

- [ ] **Step 2: Run tests — verify they fail**

Run:
```bash
pytest tests/python/test_oeio.py::TestBatchRead -v
```

Expected: `AttributeError: module 'oeio' has no attribute 'batch_read'`.

- [ ] **Step 3: Add OEGraphMolVector template and SWIG declarations**

In `swig/oeio.i`, after line 376 (`%include "std_vector.i"`), add:

```swig
%template(OEGraphMolVector) std::vector<OEChem::OEGraphMol>;
```

In the SWIG class declaration block (after line 476, `bool next(OEChem::OEMolBase& mol);`), add:

```swig
    std::vector<OEChem::OEGraphMol> next_batch(int max_count);
```

After the `_open_writer` declaration (line 490), add the `_copy_mol` declaration:

```swig
void _copy_mol(OEChem::OEMolBase& dst, const OEChem::OEGraphMol& src);
```

- [ ] **Step 4: Add C++ implementations**

In the `_ReaderHandle` class implementation (within the `%{ ... %}` block), add `next_batch` method after `next()`:

```cpp
    std::vector<OEChem::OEGraphMol> next_batch(int max_count) {
        std::vector<OEChem::OEGraphMol> batch;
        if (!source_) return batch;
        batch.reserve(max_count);
        for (int i = 0; i < max_count; ++i) {
            batch.emplace_back();
            if (!source_->next(batch.back())) {
                batch.pop_back();
                break;
            }
        }
        return batch;
    }
```

Add `_copy_mol` as a free function inside the `namespace oeio` block (after `_open_writer`):

```cpp
/// Copy a molecule from oeio's SWIG v5 runtime to a Python OEMolBase
/// (SWIG v4 runtime). The dst parameter goes through the cross-runtime
/// input typemap; src is a native oeio object.
void _copy_mol(OEChem::OEMolBase& dst, const OEChem::OEGraphMol& src) {
    OEChem::OECopyMol(dst, src);
}
```

- [ ] **Step 5: Add batch_read Python function**

In the `%pythoncode` block (after the `formats()` function, before `__version__`), add:

```python
def batch_read(path, batch_size=1000):
    """Read molecules in batches for higher throughput.

    Amortizes the Python-to-C++ call overhead by reading ``batch_size``
    molecules per SWIG boundary crossing.

    :param path: Path to a molecular file.
    :param batch_size: Number of molecules per batch.
    :returns: Generator yielding OEGraphMol objects.

    Example::

        for mol in oeio.batch_read("large_file.sdf", batch_size=5000):
            process(mol)
    """
    from openeye import oechem

    reader = _open_reader(str(path))
    if reader is None:
        return
    try:
        while True:
            batch = reader.next_batch(batch_size)
            if not batch:
                break
            for cmol in batch:
                mol = oechem.OEGraphMol()
                _copy_mol(mol, cmol)
                yield mol
    finally:
        del reader
```

- [ ] **Step 6: Export batch_read from python/oeio/__init__.py**

Add `batch_read` to the imports (line 222, after `write,`):

```python
from .oeio import (
    read,
    write,
    batch_read,
    formats,
    ...
```

Add `batch_read` to `__all__` (after `"write",`):

```python
__all__ = [
    "__version__",
    "__version_info__",
    "read",
    "write",
    "batch_read",
    "formats",
    "filter",
    "transform",
    "FormatInfo",
    "ReaderConfig",
    "WriterConfig",
]
```

- [ ] **Step 7: Build and run all tests**

Run:
```bash
cmake --build build-debug --target oeio_python && pytest tests/python/ -v
```

Expected: all tests pass including the 5 new TestBatchRead tests.

- [ ] **Step 8: Commit**

```bash
git add swig/oeio.i python/oeio/__init__.py tests/python/test_oeio.py
git commit -m "feat: add batch_read() for amortized SWIG boundary crossings"
```

---

## Task 9: Batch Read Benchmark and Validation

**Files:**
- Create: `benchmarks/python/bench_batch_read.py`

- [ ] **Step 1: Create benchmarks/python/bench_batch_read.py**

```python
"""Benchmark oeio.batch_read() vs oeio.read() vs raw OEChem.

Usage:
    python bench_batch_read.py <molecule_file> [--iterations N]
"""

import argparse
import time

from openeye import oechem


def bench_raw_oechem(path, iterations=5):
    """Benchmark raw OEChem reading."""
    times = []
    for _ in range(iterations):
        ifs = oechem.oemolistream()
        ifs.open(path)
        mol = oechem.OEGraphMol()
        start = time.perf_counter()
        count = 0
        while oechem.OEReadMolecule(ifs, mol):
            count += 1
        elapsed = time.perf_counter() - start
        times.append(elapsed)
    return times, count


def bench_oeio_read(path, iterations=5):
    """Benchmark oeio.read()."""
    import oeio

    times = []
    for _ in range(iterations):
        start = time.perf_counter()
        count = 0
        for mol in oeio.read(path):
            count += 1
        elapsed = time.perf_counter() - start
        times.append(elapsed)
    return times, count


def bench_oeio_batch_read(path, batch_size=1000, iterations=5):
    """Benchmark oeio.batch_read()."""
    import oeio

    times = []
    for _ in range(iterations):
        start = time.perf_counter()
        count = 0
        for mol in oeio.batch_read(path, batch_size=batch_size):
            count += 1
        elapsed = time.perf_counter() - start
        times.append(elapsed)
    return times, count


def main():
    parser = argparse.ArgumentParser(description="Benchmark batch_read vs read vs raw OEChem")
    parser.add_argument("path", help="Path to molecule file")
    parser.add_argument("--iterations", type=int, default=5)
    parser.add_argument("--batch-size", type=int, default=1000)
    args = parser.parse_args()

    print(f"Benchmarking: {args.path}")
    print(f"Iterations: {args.iterations}, Batch size: {args.batch_size}")
    print()

    raw_times, count = bench_raw_oechem(args.path, args.iterations)
    raw_min = min(raw_times)
    print(f"Raw OEChem:       {count} molecules, min: {raw_min*1000:.1f} ms")

    read_times, _ = bench_oeio_read(args.path, args.iterations)
    read_min = min(read_times)
    print(f"oeio.read():      {count} molecules, min: {read_min*1000:.1f} ms  ({read_min/raw_min:.2f}x)")

    batch_times, _ = bench_oeio_batch_read(args.path, args.batch_size, args.iterations)
    batch_min = min(batch_times)
    print(f"oeio.batch_read():{count} molecules, min: {batch_min*1000:.1f} ms  ({batch_min/raw_min:.2f}x)")


if __name__ == "__main__":
    main()
```

- [ ] **Step 2: Run full validation suite**

Generate benchmark data and run all benchmarks:

```bash
# Generate data
./build-debug/benchmarks/oeio_generate_bench_data 10000 /tmp/oeio_bench_10k.sdf

# C++ benchmarks
OEIO_BENCH_FILE=/tmp/oeio_bench_10k.sdf ./build-debug/benchmarks/oeio_bench_read
OEIO_BENCH_FILE=/tmp/oeio_bench_10k.sdf ./build-debug/benchmarks/oeio_bench_pipeline
./build-debug/benchmarks/oeio_bench_registry

# Python benchmarks
python benchmarks/python/bench_read.py /tmp/oeio_bench_10k.sdf
python benchmarks/python/bench_roundtrip.py /tmp/oeio_bench_10k.sdf
python benchmarks/python/bench_batch_read.py /tmp/oeio_bench_10k.sdf
```

**Success criteria from spec:**
- Python `oeio.read()` within 10% of raw OEChem (ratio <= 1.10)
- Python `oeio.batch_read()` within 5% of raw OEChem (ratio <= 1.05)
- Registry lookup: compare `BM_LookupSimpleExt` before/after — should show improvement
- C++ pipeline overhead < 5% vs hand-written OEChem loop
- All existing tests continue to pass

- [ ] **Step 3: Run full test suite (C++ and Python)**

```bash
ctest --test-dir build-debug --output-on-failure
pytest tests/python/ -v
```

Expected: all C++ and Python tests pass.

- [ ] **Step 4: Commit**

```bash
git add benchmarks/python/bench_batch_read.py
git commit -m "feat: add batch_read benchmark and complete benchmark suite"
```

---

## Dependency Graph

```
Task 1 (Bench CMake) ──→ Task 2 (C++ Bench) ──→ Task 9 (Validation)
                     ──→ Task 3 (Python Bench) ──→ Task 9

Task 4 (Zero-Copy C++) ──→ Task 5 (Zero-Copy SWIG) ──→ Task 9

Task 6 (Registry Hash) ──→ Task 9

Task 7 (Pipeline Hints) ──→ Task 9

Task 5 (Zero-Copy SWIG) ──→ Task 8 (Batch Read) ──→ Task 9
```

Tasks 1-3 (benchmarks) and 4-8 (optimizations) can proceed in parallel — benchmarks are independent of optimizations. Within optimizations, Task 4 must precede Task 5, and Task 5 must precede Task 8. Tasks 6 and 7 are independent of all other optimization tasks.
