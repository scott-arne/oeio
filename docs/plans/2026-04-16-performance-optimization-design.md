# oeio Performance Optimization Design

## Context

oeio is a C++17 molecular I/O library with Python bindings (via SWIG) that provides a plugin-based architecture for reading and writing molecules using OpenEye Toolkits. The initial implementation is functionally complete (23 C++ tests, 17 Python tests passing) but has not been optimized for performance.

The library processes millions of molecules in production workloads. The primary usage profile, in priority order:

1. **Python-dominant**: Most usage is through `oeio.read()` / `oeio.write()` in Python
2. **Interactive/streaming**: Per-molecule latency matters
3. **Batch processing**: Throughput for large file processing
4. **Multi-threaded**: Concurrent I/O (deferred to a separate spec)

This spec covers single-threaded performance optimizations. Multi-threaded read/write support (oemolithread/oemolothread) is out of scope and will be addressed in a follow-up design.

## Performance Assessment Summary

A thorough analysis of the codebase identified these issues, ranked by impact:

| Rank | Issue | Severity | Per-molecule? |
|------|-------|----------|---------------|
| 1 | SWIG boundary: full molecule copy on every Python read | Critical | Yes |
| 2 | SWIG boundary: per-call crossing overhead | High | Yes |
| 3 | Registry: O(n) linear scan for extension lookup | Medium | No (per-file) |
| 4 | Pipeline: virtual dispatch chain depth | Medium | Yes |
| 5 | No benchmarking infrastructure | — | — |

Issues analyzed and deprioritized:
- `std::any` config passing: cost is per-file-open, not per-molecule. Not worth changing.
- `std::function` in filter/transform: per-molecule cost is one indirect call (~2 cycles), equivalent to a virtual call. Not worth templating given Python filter/transform are pure-Python generators.
- Mutex lock scope in registry: shared_lock is appropriate; contention is minimal since registrations happen at startup.

## Design

### 1. Zero-Copy Python Reads

#### Problem

Every `oeio.read()` call in Python performs two molecule operations per molecule:

```
OEReadMolecule(ifs_, temp)  -->  OECopyMol(mol, temp)
```

The `_ReaderHandle.next()` reads into a local `OEGraphMol`, then copies to the Python molecule's `OEMolBase&`. This copy exists because the cross-SWIG-runtime pointer extracted from Python `oechem.OEGraphMol` objects is an `OEMolBase*`, not an `OEGraphMol*` (OpenEye's `OEGraphMol` is an 8-byte pimpl handle; the SwigPyObject.ptr points to the internal `OEMolBase` implementation).

#### Solution

Add a `next(OEMolBase&)` virtual method to `MolSource` with a default implementation that preserves the current copy behavior. Handlers that can read directly into `OEMolBase&` override it for zero-copy.

**`MolSource` ABC change** (`format_handler.h`):

```cpp
class MolSource {
public:
    virtual ~MolSource() = default;
    virtual bool next(OEChem::OEGraphMol& mol) = 0;

    /// Read next molecule into an OEMolBase reference.
    /// Default implementation reads into a temp OEGraphMol and copies.
    /// Override for zero-copy when the handler can read into OEMolBase directly.
    virtual bool next(OEChem::OEMolBase& mol) {
        OEChem::OEGraphMol temp;
        if (!next(temp)) return false;
        OEChem::OECopyMol(mol, temp);
        return true;
    }
};
```

**`OEChemMolSource` override** (`oechem_handler.cpp`):

```cpp
bool next(OEChem::OEMolBase& mol) override {
    mol.Clear();
    return OEChem::OEReadMolecule(ifs_, mol);
}
```

**Pipeline adapters** (`pipeline.cpp`):

- `FilteredMolSource` gains a `next(OEMolBase&)` override that delegates to its upstream's `OEMolBase&` overload, preserving zero-copy through filter chains. The predicate receives a `const OEMolBase&`, which is compatible since filters only inspect molecules.

- `TransformedMolSource` does **not** get an `OEMolBase&` override. The transform function signature is `std::function<void(OEGraphMol&)>`, which requires a concrete `OEGraphMol` reference. Transforms therefore break zero-copy: the default `MolSource::next(OEMolBase&)` implementation reads into a temp `OEGraphMol` (applying the transform), then copies to `OEMolBase&`. This is acceptable because transforms mutate the molecule and need the concrete type.

**SWIG `_ReaderHandle`** (`swig/oeio.i`): Replace the current implementation (which creates a temp `OEGraphMol` and copies via `OECopyMol`) with a direct call to `source_->next(mol)` where `mol` is the `OEMolBase&` parameter. This dispatches to the new virtual overload, eliminating both the temp variable and the `OECopyMol` call:

```cpp
bool next(OEChem::OEMolBase& mol) {
    if (!source_) return false;
    mol.Clear();
    return source_->next(mol);
}
```

**Impact**: Eliminates one full molecule copy per read for OEChem-native formats when no transforms are in the pipeline. Filters preserve zero-copy. Transforms fall back to copy (unavoidable given `OEGraphMol&` signature). Third-party handlers get the copy fallback automatically and can override when ready.

**Files**: `format_handler.h`, `oechem_handler.cpp`, `pipeline.cpp`, `swig/oeio.i`

### 2. Registry Lookup Optimization

#### Problem

`FormatRegistry::lookup(path)` performs a linear scan over all registered extensions (~25 for OEChem alone), comparing string suffixes under a shared lock. This scales linearly with the number of registered handlers.

#### Solution

Replace the linear scan with a two-tier lookup:

**Tier 1 — Hash map for simple extensions**: Extract the file extension from the path, look it up in an `std::unordered_map<std::string, size_t>`. O(1) average case.

**Tier 2 — Sorted vector for compound extensions**: Extensions like `.sdf.gz` and `.oeb.gz` require longest-suffix-wins semantics. Keep the existing sorted vector as a fallback, tried only when the hash misses.

**Single-entry cache**: Store the last successful lookup as a `std::pair<std::string, const FormatHandler*>` checked under the existing `shared_lock` as a fast-path before the hash lookup. This is a simple string comparison (no separate atomic or memory management concern). Most workflows process many files with the same extension — the cache turns repeated lookups into a single string comparison under a shared lock.

**Narrowed lock scope**: With the hash map, the critical section shrinks to a cache check + map read (nanoseconds).

**`lookup_ext` optimization**: `lookup_ext(ext)` (used for stream-based reads) also benefits from the hash map — it is a direct extension key lookup and should use the same map.

**`register_handler` update**: On registration, populate both the hash map (keyed by extension) and the compound extension vector. Sort only the compound vector.

**Files**: `format_registry.h`, `format_registry.cpp`

### 3. Python Batch Reading

#### Problem

Each molecule read from Python crosses the SWIG boundary: Python calls `_ReaderHandle.next(mol)`, the cross-runtime typemap runs (isinstance check + pointer extraction), C++ reads one molecule, control returns to Python. For millions of molecules, the per-call overhead accumulates.

#### Solution

Add a batch reading API that reads multiple molecules per SWIG boundary crossing.

**SWIG declarations** (`swig/oeio.i`): Add a `%template` instantiation for `std::vector<OEChem::OEGraphMol>`:

```swig
%include "std_vector.i"
%template(OEGraphMolVector) std::vector<OEChem::OEGraphMol>;
```

The `_ReaderHandle` class declaration must be extended with `next_batch` so SWIG generates the Python wrapper.

**C++ side** (`swig/oeio.i` `%inline`):

```cpp
class _ReaderHandle {
public:
    // Existing single-read method
    bool next(OEChem::OEMolBase& mol);

    // Batch read: returns molecules as a vector of OEGraphMol
    std::vector<OEChem::OEGraphMol> next_batch(int max_count) {
        std::vector<OEChem::OEGraphMol> batch;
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
};
```

Note: `next_batch` returns `OEGraphMol` objects owned by C++ (within our SWIG v5 runtime). Python cannot use these directly as `openeye.oechem.OEGraphMol` objects because of the cross-SWIG-runtime boundary. The Python `batch_read()` generator must copy each molecule into a Python-owned `oechem.OEGraphMol`:

**Python side** (`swig/oeio.i` `%pythoncode`):

```python
def batch_read(path, batch_size=1000):
    """Read molecules in batches for higher throughput.

    :param path: Path to a molecular file.
    :param batch_size: Number of molecules per batch.
    :returns: Generator yielding OEGraphMol objects.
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
                # Copy from C++ molecule to Python molecule via OEMolBase
                _copy_mol(mol, cmol)
                yield mol
    finally:
        del reader
```

A `_copy_mol` C++ helper function is needed in the SWIG `%inline` block:

```cpp
void _copy_mol(OEChem::OEMolBase& dst, const OEChem::OEGraphMol& src) {
    OEChem::OECopyMol(dst, src);
}
```

When called from Python as `_copy_mol(python_mol, cpp_mol)`:
- `dst` (`OEMolBase&`): The Python `oechem.OEGraphMol` goes through the cross-runtime input typemap, extracting the `OEMolBase*` from the SWIG v4 `SwigPyObject`.
- `src` (`const OEGraphMol&`): The C++ `OEGraphMol` from `next_batch` is a native oeio SWIG v5 object — `SWIG_ConvertPtr` succeeds directly without cross-runtime extraction.

This asymmetry is correct: the typemap only needs to activate on the destination parameter.

The batch benefit comes from amortizing the Python-to-C++ call overhead: one SWIG crossing reads `batch_size` molecules in C++, instead of one crossing per molecule.

**Existing `read()` unchanged**: The simple one-at-a-time API remains for interactive use. `batch_read()` is the throughput-oriented alternative.

**Python exports**: `batch_read` must be added to `python/oeio/__init__.py` imports and `__all__`.

**Files**: `swig/oeio.i`, `python/oeio/__init__.py`

### 4. C++ Pipeline Dispatch Optimization

#### Problem

Each molecule in a C++ pipeline traverses a chain of virtual `next()` calls — one per stage. A 3-stage pipeline means 3 virtual calls per molecule. Virtual calls prevent inlining and cross-stage optimization.

#### Solution

Three low-risk, incremental improvements:

**Hot-path attributes**: Mark `MolSource::next()`, `FilteredMolSource::next()`, `TransformedMolSource::next()`, and `operator|` with `[[gnu::hot]]` (GCC/Clang) to encourage the compiler to optimize these methods for the taken-branch case and place them in hot code sections.

**Filter chain collapsing**: When constructing `filter(filter(source, pred1), pred2)`, detect that the inner source is a `FilteredMolSource` and combine predicates into a single `FilteredMolSource` with `[=](auto& m) { return pred1(m) && pred2(m); }`. This eliminates one virtual dispatch level per collapsed filter. Same pattern for adjacent transforms.

**Flatten attribute on `operator|`**: Mark the pipe operator with `__attribute__((flatten))` to encourage inlining of the entire read-write loop body, giving the compiler visibility into the concrete types for potential devirtualization.

**Files**: `pipeline.h`, `pipeline.cpp`, `format_handler.h`

### 5. Benchmarking Infrastructure

#### Problem

Without benchmarks, optimizations cannot be validated and regressions cannot be detected.

#### Solution

**C++ benchmarks** using Google Benchmark (FetchContent, same pattern as GoogleTest):

- `bench_read.cpp`: Read N molecules from a pre-generated file. Measures per-molecule C++ throughput.
- `bench_pipeline.cpp`: Read -> filter -> transform -> write pipeline. Measures pipeline overhead vs. raw OEChem.
- `bench_registry.cpp`: Lookup latency with varying handler counts. Validates hash optimization.

**Python benchmarks** as scripts in `benchmarks/python/`:

- `bench_read.py`: `oeio.read()` vs. raw `oechem.oemolistream` loop. Measures SWIG overhead.
- `bench_batch_read.py`: `oeio.read()` vs. `oeio.batch_read()`. Quantifies batch improvement.
- `bench_roundtrip.py`: Full read-write roundtrip comparison.

**Benchmark data generation**: CMake target `oeio_generate_bench_data` creates test files (1K, 10K, 100K molecules) via OEChem. Files are build artifacts (gitignored).

**CMake integration**: `OEIO_BUILD_BENCHMARKS` option (OFF by default).

**Files**: New `benchmarks/` directory, `CMakeLists.txt`

## Scope Exclusions

- **Multi-threaded I/O**: oemolithread/oemolothread support deferred to separate spec.
- **Template pipeline**: std::function overhead is negligible; templating adds complexity for minimal gain.
- **std::any replacement**: Cost is per-file-open, not per-molecule. Not worth changing.

## Files Summary

**Modified (9)**: `format_handler.h`, `format_registry.h`, `format_registry.cpp`, `oechem_handler.cpp`, `pipeline.cpp`, `pipeline.h`, `swig/oeio.i`, `python/oeio/__init__.py`, `CMakeLists.txt`

**New (~8)**: `benchmarks/CMakeLists.txt`, `benchmarks/cpp/bench_read.cpp`, `benchmarks/cpp/bench_pipeline.cpp`, `benchmarks/cpp/bench_registry.cpp`, `benchmarks/cpp/generate_bench_data.cpp`, `benchmarks/python/bench_read.py`, `benchmarks/python/bench_batch_read.py`, `benchmarks/python/bench_roundtrip.py`

## Success Criteria

- Python `oeio.read()` throughput within 10% of raw `oechem.oemolistream` loop (currently estimated ~2-3x slower due to copy)
- Python `oeio.batch_read()` throughput within 5% of raw OEChem for batch_size >= 1000
- Registry lookup < 100ns for single-handler case (currently ~500ns with 25-extension linear scan)
- C++ pipeline overhead < 5% vs. hand-written OEChem loop for a 3-stage pipeline
- All existing tests continue to pass
