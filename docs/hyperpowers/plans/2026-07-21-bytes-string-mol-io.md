# In-Memory Molecule bytes/string I/O (Capability A) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Add single-molecule serialize/deserialize to/from `bytes` and `str` for OEChem-native formats, in `liboeio` (C++) and the Python bindings, with a fast OEB path and correct handling of the static-build tag-registry split.

**Architecture:** A new pure-C++ module (`oeio::mol_to_bytes`/`mol_from_bytes`/`mol_to_string`/`mol_from_string`) wraps OpenEye's `OEReadMolFromString`/`OEWriteMolToString`, with a guarded conformer dispatch identical to the existing writer. SWIG exposes these with binary-safe `PyBytes` typemaps. Python wrappers add ergonomics (format normalization, `mol_type`, fill-style). On **static** builds only, thin gated bridges preserve named scalar generic data across the Python↔`liboeio` registry split — deserialize by move-rekey, serialize by a no-data fast path plus a data-carrying temp — with **no transient duplication** and **zero cost on shared builds**.

**Tech Stack:** C++17, OpenEye OEChem toolkit (SDK 2025.2.3), SWIG (Python bindings), CMake, GoogleTest (C++), pytest (Python).

## Global Constraints

- **Target version:** bump `0.4.1 → 0.5.0` across all version sources: `python/oeio/__init__.py` (`__version__`, `__version_info__`), `include/oeio/version.h`, `swig/oeio.i` (`OEIO_VERSION_*` macros), and `vrzn.toml`/`pyproject.toml` if they carry a version.
- **Formats:** OEChem-native only. A CUBE/FCHK or otherwise non-readable/writeable format → `oeio::FormatError` (C++) / `oeio.FormatError` (Python).
- **`gzip` lives on the bytes functions only.** `to_string`/`from_string` are uncompressed text.
- **`flavor`:** `0` (C++) / `None` (Python) means the per-format default via `OEGetDefaultIFlavor`/`OEGetDefaultOFlavor`.
- **No transient data duplication** on any live molecule; bridge code must be fully gated out on shared builds (`_build_info.OPENEYE_LIBRARY_TYPE == "SHARED"`).
- **C++ naming:** free functions `lower_snake_case`; classes `PascalCase`. RST/Doxygen comments. Python: reStructuredText docstrings.
- **Do not commit** the spec or this plan (both under gitignored `docs/hyperpowers/`).
- **Source spec:** `docs/hyperpowers/specs/2026-07-21-bytes-string-mol-io-design.md`.

### Build & test commands (from `project_oeio_build` memory)

```bash
PY=/Users/johnss51/Applications/micromamba/envs/main/bin/python
OE=/Users/johnss51/Support/openeye/lib/openeye/toolkits/2025.2.3/macOS-13.7-clang++15-universal
# Configure (first time, or after CMakeLists changes):
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DOEIO_BUILD_TESTS=ON -DOEIO_BUILD_PYTHON=ON \
  -DOPENEYE_ROOT=$OE -DOPENEYE_INCLUDE_DIR=$OE/include -DPython3_EXECUTABLE=$PY
cmake --build build -j                 # liboeio.a, oeio_tests, _oeio.so (auto-copied into python/oeio/)
ctest --test-dir build                 # C++ tests
$PY -m pytest tests/python/ -q         # Python tests
```

Network commands (first configure re-fetches googletest/cmake-openeye) need the corporate proxy:
```bash
export HTTP_PROXY=<corporate proxy URL> HTTPS_PROXY=<corporate proxy URL> NO_PROXY=<corporate NO_PROXY list>
```

---

## File Structure

- **Create** `include/oeio/serialize.h` — public C++ API (4 functions × int/string-format overloads + `resolve_format`).
- **Create** `src/serialize.cpp` — implementation.
- **Create** `tests/cpp/test_serialize.cpp` — C++ unit tests.
- **Create** `tests/python/test_serialize.py` — Python tests.
- **Modify** `CMakeLists.txt` — add `src/serialize.cpp` to `OEIO_SOURCES`.
- **Modify** `tests/cpp/CMakeLists.txt` — add `test_serialize.cpp` to `oeio_tests`.
- **Modify** `include/oeio/oeio.h` — add `#include "oeio/serialize.h"`.
- **Modify** `swig/oeio.i` — expose functions; binary-safe `PyBytes` typemaps for bytes; `_scalar_generic_data` free function + `generic_data_pairs` projection; `_mol_to_bytes_bridged`/`_mol_to_string_bridged`; version macro bump.
- **Modify** `python/oeio/__init__.py` — public wrappers + gated bridges + version bump.
- **Modify** `benchmarks/python/bench_roundtrip.py` — add bytes/string round-trip benchmark.
- **Modify** `CHANGELOG.md`, `README.md` — feature docs.

---

## Task 1: C++ core — `mol_to_string` / `mol_from_string` (text formats, guarded dispatch)

**Files:**
- Create: `include/oeio/serialize.h`
- Create: `src/serialize.cpp`
- Create: `tests/cpp/test_serialize.cpp`
- Modify: `CMakeLists.txt` (add `src/serialize.cpp` after `src/write.cpp`)
- Modify: `tests/cpp/CMakeLists.txt` (add `test_serialize.cpp`)
- Modify: `include/oeio/oeio.h` (add include)

**Interfaces:**
- Produces:
  - `unsigned oeio::resolve_format(const std::string& fmt)` — bare/leading-dot extension or format token → `OEFormat` int; throws `FormatError` on unknown.
  - `std::string oeio::mol_to_string(const OEChem::OEMolBase& mol, unsigned fmt, unsigned flavor = 0)`
  - `std::string oeio::mol_to_string(const OEChem::OEMolBase& mol, const std::string& fmt, unsigned flavor = 0)`
  - `bool oeio::mol_from_string(OEChem::OEMolBase& mol, const std::string& data, unsigned fmt, unsigned flavor = 0)`
  - `bool oeio::mol_from_string(OEChem::OEMolBase& mol, const std::string& data, const std::string& fmt, unsigned flavor = 0)`
  - Internal (in `serialize.cpp`, not header): guarded write dispatch and read dispatch helpers.

- [ ] **Step 1: Write the header**

Create `include/oeio/serialize.h`:

```cpp
#pragma once

/// \file serialize.h
/// \brief In-memory single-molecule serialization to/from bytes and strings.
///
/// Thin wrappers over OpenEye's OEReadMolFromString / OEWriteMolToString for
/// OEChem-native formats. "bytes" is a std::string holding binary data (e.g.
/// OEB). These read/write exactly one record; multi-record buffers are out of
/// scope (see the streaming capability). CUBE/FCHK are not OEChem string
/// formats and raise FormatError.

#include <string>

#include <oechem.h>

namespace oeio {

/// \brief Resolve a format token ("sdf", ".oeb", "smi") to an OEFormat code.
/// \param fmt Extension/format token, with or without a leading dot.
/// \returns The OEChem::OEFormat code.
/// \raises FormatError if the token is not a recognized OEChem format.
unsigned resolve_format(const std::string& fmt);

/// \brief Serialize a molecule to a text string in the given format.
/// \param mol The molecule (single- or multi-conformer; dispatch is internal).
/// \param fmt An OEFormat code.
/// \param flavor Output flavor; 0 uses the per-format default.
/// \returns The serialized text.
/// \raises FormatError if the format is not writeable.
std::string mol_to_string(const OEChem::OEMolBase& mol, unsigned fmt,
                          unsigned flavor = 0);

/// \brief String-format overload of mol_to_string.
std::string mol_to_string(const OEChem::OEMolBase& mol, const std::string& fmt,
                          unsigned flavor = 0);

/// \brief Parse a molecule from a text string in the given format.
/// \param mol The molecule to populate (any OEMolBase subclass).
/// \param data The text to parse (first record only).
/// \param fmt An OEFormat code.
/// \param flavor Input flavor; 0 uses the per-format default.
/// \returns true if a molecule was read, false otherwise.
/// \raises FormatError if the format is not readable.
bool mol_from_string(OEChem::OEMolBase& mol, const std::string& data,
                     unsigned fmt, unsigned flavor = 0);

/// \brief String-format overload of mol_from_string.
bool mol_from_string(OEChem::OEMolBase& mol, const std::string& data,
                     const std::string& fmt, unsigned flavor = 0);

}  // namespace oeio
```

- [ ] **Step 2: Write the implementation (string functions + dispatch)**

Create `src/serialize.cpp`:

```cpp
/// \file serialize.cpp
/// \brief Implementation of in-memory molecule serialization.

#include "oeio/serialize.h"

#include <vector>

#include "oeio/exceptions.h"

namespace oeio {

namespace {

/// Resolve flavor 0 to the per-format default write flavor.
unsigned out_flavor(unsigned fmt, unsigned flavor) {
    return flavor != 0 ? flavor : OEChem::OEGetDefaultOFlavor(fmt);
}

/// Resolve flavor 0 to the per-format default read flavor.
unsigned in_flavor(unsigned fmt, unsigned flavor) {
    return flavor != 0 ? flavor : OEChem::OEGetDefaultIFlavor(fmt);
}

/// Guarded write dispatch mirroring OEChemMolSink::write: only genuinely
/// multi-conformer molecules go through the OEMCMolBase overload (per-conformer
/// records); single-conformer molecules use the OEMolBase overload so
/// molecule-level title/SD data survives; queries use the OEQMolBase overload.
/// NOTE: the installed OpenEye 2025.2.3 flavor overload REQUIRES the gzip arg
/// (OEWriteMolToString(fmt, flavor, gzip, mol)); there is no (fmt, flavor, mol)
/// overload — so gzip is threaded through from the start (text callers pass
/// false).
std::string write_dispatch(const OEChem::OEMolBase& mol, unsigned fmt,
                           unsigned flavor, bool gzip) {
    const unsigned fl = out_flavor(fmt, flavor);
    if (auto* mc = dynamic_cast<const OEChem::OEMCMolBase*>(&mol)) {
        if (mc->NumConfs() > 1) {
            return OEChem::OEWriteMolToString(fmt, fl, gzip, *mc);
        }
    }
    // OEQMolBase and single-conformer molecules both route here; OEQMol is an
    // OEMolBase and serializes via this overload.
    return OEChem::OEWriteMolToString(fmt, fl, gzip, mol);
}

/// Guarded read dispatch mirroring OEChemMolSource::next(OEMolBase&).
bool read_dispatch(OEChem::OEMolBase& mol, const std::string& data,
                   unsigned fmt, unsigned flavor, bool gzip) {
    const unsigned fl = in_flavor(fmt, flavor);
    if (auto* mc = dynamic_cast<OEChem::OEMCMolBase*>(&mol)) {
        return OEChem::OEReadMolFromString(*mc, fmt, fl, gzip, data);
    }
    return OEChem::OEReadMolFromString(mol, fmt, fl, gzip, data);
}

}  // namespace

unsigned resolve_format(const std::string& fmt) {
    std::string ext = fmt;
    if (!ext.empty() && ext.front() == '.') ext.erase(0, 1);
    const unsigned code = OEChem::OEGetFileType(ext.c_str());
    if (code == OEChem::OEFormat::UNDEFINED) {
        throw FormatError("oeio: unknown or unsupported format '" + fmt +
                          "' (not an OEChem string/bytes format)");
    }
    return code;
}

std::string mol_to_string(const OEChem::OEMolBase& mol, unsigned fmt,
                          unsigned flavor) {
    if (!OEChem::OEIsWriteable(fmt)) {
        throw FormatError("oeio: format is not writeable as a string");
    }
    return write_dispatch(mol, fmt, flavor, /*gzip=*/false);
}

std::string mol_to_string(const OEChem::OEMolBase& mol, const std::string& fmt,
                          unsigned flavor) {
    return mol_to_string(mol, resolve_format(fmt), flavor);
}

bool mol_from_string(OEChem::OEMolBase& mol, const std::string& data,
                     unsigned fmt, unsigned flavor) {
    if (!OEChem::OEIsReadable(fmt)) {
        throw FormatError("oeio: format is not readable from a string");
    }
    return read_dispatch(mol, data, fmt, flavor, /*gzip=*/false);
}

bool mol_from_string(OEChem::OEMolBase& mol, const std::string& data,
                     const std::string& fmt, unsigned flavor) {
    return mol_from_string(mol, data, resolve_format(fmt), flavor);
}

}  // namespace oeio
```

> Implementation note to verify while coding: `OEGetFileType` expects the bare
> extension (`"sdf"`), hence the leading-dot strip. If a local check shows it
> wants the dot, adjust `resolve_format` accordingly. `OEFormat::UNDEFINED`,
> `OEGetDefaultIFlavor/OFlavor`, `OEIsReadable/OEIsWriteable`, and the
> `OEReadMolFromString(OEMolBase&, fmt, flavor, gzip, data)` /
> `OEWriteMolToString(fmt, flavor, gzip, mol)` overloads are all in `<oechem.h>`.
> (Note: 2025.2.3 has no `OEWriteMolToString(fmt, flavor, mol)` — the flavor
> overload requires the `gzip` argument, which is why the dispatch threads it.)

- [ ] **Step 3: Wire into the build**

In `CMakeLists.txt`, add `src/serialize.cpp` to the `OEIO_SOURCES` list (right after `src/write.cpp`):

```cmake
    src/read.cpp
    src/write.cpp
    src/serialize.cpp
    src/pipeline.cpp
```

In `include/oeio/oeio.h`, add the include (after `write.h`):

```cpp
#include "oeio/read.h"
#include "oeio/write.h"
#include "oeio/serialize.h"
```

In `tests/cpp/CMakeLists.txt`, add the test source to `oeio_tests`:

```cmake
    test_pipeline.cpp
    test_exceptions.cpp
    test_serialize.cpp
```

- [ ] **Step 4: Write the failing tests (string round-trip, dispatch, errors)**

Create `tests/cpp/test_serialize.cpp`:

```cpp
#include <gtest/gtest.h>

#include <oechem.h>

#include "oeio/serialize.h"
#include "oeio/exceptions.h"

using namespace OEChem;

namespace {

OEGraphMol make_ethanol() {
    OEGraphMol mol;
    OESmilesToMol(mol, "CCO");
    mol.SetTitle("ethanol");
    return mol;
}

}  // namespace

TEST(Serialize, StringRoundTripSmiles) {
    OEGraphMol mol = make_ethanol();
    const std::string s = oeio::mol_to_string(mol, "smi");
    ASSERT_FALSE(s.empty());

    OEGraphMol back;
    ASSERT_TRUE(oeio::mol_from_string(back, s, "smi"));
    EXPECT_EQ(back.NumAtoms(), 3u);
    EXPECT_EQ(back.GetTitle(), "ethanol");
}

TEST(Serialize, StringRoundTripSdfPreservesSdTag) {
    OEGraphMol mol = make_ethanol();
    OESetSDData(mol, "prop", "42");
    const std::string s = oeio::mol_to_string(mol, "sdf");

    OEGraphMol back;
    ASSERT_TRUE(oeio::mol_from_string(back, s, "sdf"));
    EXPECT_TRUE(OEHasSDData(back, "prop"));
    EXPECT_EQ(OEGetSDData(back, "prop"), "42");
}

TEST(Serialize, UnknownFormatThrows) {
    OEGraphMol mol = make_ethanol();
    EXPECT_THROW(oeio::mol_to_string(mol, "cube"), oeio::FormatError);
    EXPECT_THROW(oeio::mol_to_string(mol, "not_a_format"), oeio::FormatError);
}

TEST(Serialize, SingleConfOEMolKeepsMoleculeTitle) {
    // A single-conformer OEMol (OEMCMolBase) must serialize via the OEMolBase
    // path so the molecule-level title survives, not a per-conformer record.
    OEMol mol;
    OESmilesToMol(mol, "CCO");
    mol.SetTitle("mol-level-title");
    const std::string s = oeio::mol_to_string(mol, "sdf");
    OEGraphMol back;
    ASSERT_TRUE(oeio::mol_from_string(back, s, "sdf"));
    EXPECT_EQ(back.GetTitle(), "mol-level-title");
}
```

- [ ] **Step 5: Configure + build, verify tests fail then pass**

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DOEIO_BUILD_TESTS=ON -DOEIO_BUILD_PYTHON=ON \
  -DOPENEYE_ROOT=$OE -DOPENEYE_INCLUDE_DIR=$OE/include -DPython3_EXECUTABLE=$PY
cmake --build build -j
ctest --test-dir build -R Serialize --output-on-failure
```
Expected: the four `Serialize.*` tests build and PASS. (If `OEGetFileType`/`OESetSDData` helper names differ, fix per `<oechem.h>`.)

- [ ] **Step 6: Commit**

```bash
git add include/oeio/serialize.h src/serialize.cpp tests/cpp/test_serialize.cpp \
        CMakeLists.txt tests/cpp/CMakeLists.txt include/oeio/oeio.h
git commit -m "feat: add C++ mol_to_string/mol_from_string with guarded dispatch"
```

---

## Task 2: C++ core — `mol_to_bytes` / `mol_from_bytes` (OEB default, gzip, multi-conf)

**Files:**
- Modify: `include/oeio/serialize.h` (add 4 declarations)
- Modify: `src/serialize.cpp` (add 4 definitions + gzip in dispatch)
- Modify: `tests/cpp/test_serialize.cpp` (add bytes tests)

**Interfaces:**
- Consumes: `write_dispatch`/`read_dispatch` from Task 1 (extended to take `gzip`).
- Produces:
  - `std::string oeio::mol_to_bytes(const OEChem::OEMolBase&, unsigned fmt = OEChem::OEFormat::OEB, unsigned flavor = 0, bool gzip = false)` (+ `std::string`-format overload)
  - `bool oeio::mol_from_bytes(OEChem::OEMolBase&, const std::string& data, unsigned fmt = OEChem::OEFormat::OEB, unsigned flavor = 0, bool gzip = false)` (+ `std::string`-format overload)

- [ ] **Step 1: (No dispatch change needed)**

`write_dispatch`/`read_dispatch` already take `bool gzip` (added in Task 1 so the
string functions compile against the 2025.2.3 signatures). The bytes functions
below simply pass the caller's `gzip` through. Proceed to Step 2.

- [ ] **Step 2: Add the bytes declarations to the header**

In `include/oeio/serialize.h`, after the string functions:

```cpp
/// \brief Serialize a molecule to binary bytes (default OEB).
/// \param mol The molecule (single- or multi-conformer; dispatch is internal).
/// \param fmt An OEFormat code (defaults to OEB).
/// \param flavor Output flavor; 0 uses the per-format default.
/// \param gzip Whether to gzip-compress the output.
/// \returns The serialized bytes as a std::string.
/// \raises FormatError if the format is not writeable.
std::string mol_to_bytes(const OEChem::OEMolBase& mol,
                         unsigned fmt = OEChem::OEFormat::OEB,
                         unsigned flavor = 0, bool gzip = false);

/// \brief String-format overload of mol_to_bytes.
std::string mol_to_bytes(const OEChem::OEMolBase& mol, const std::string& fmt,
                         unsigned flavor = 0, bool gzip = false);

/// \brief Parse a molecule from binary bytes (default OEB).
/// \returns true if a molecule was read, false otherwise.
/// \raises FormatError if the format is not readable.
bool mol_from_bytes(OEChem::OEMolBase& mol, const std::string& data,
                    unsigned fmt = OEChem::OEFormat::OEB,
                    unsigned flavor = 0, bool gzip = false);

/// \brief String-format overload of mol_from_bytes.
bool mol_from_bytes(OEChem::OEMolBase& mol, const std::string& data,
                    const std::string& fmt, unsigned flavor = 0,
                    bool gzip = false);
```

- [ ] **Step 3: Add the bytes definitions**

In `src/serialize.cpp`:

```cpp
std::string mol_to_bytes(const OEChem::OEMolBase& mol, unsigned fmt,
                         unsigned flavor, bool gzip) {
    if (!OEChem::OEIsWriteable(fmt)) {
        throw FormatError("oeio: format is not writeable as bytes");
    }
    return write_dispatch(mol, fmt, flavor, gzip);
}

std::string mol_to_bytes(const OEChem::OEMolBase& mol, const std::string& fmt,
                         unsigned flavor, bool gzip) {
    return mol_to_bytes(mol, resolve_format(fmt), flavor, gzip);
}

bool mol_from_bytes(OEChem::OEMolBase& mol, const std::string& data,
                    unsigned fmt, unsigned flavor, bool gzip) {
    if (!OEChem::OEIsReadable(fmt)) {
        throw FormatError("oeio: format is not readable from bytes");
    }
    return read_dispatch(mol, data, fmt, flavor, gzip);
}

bool mol_from_bytes(OEChem::OEMolBase& mol, const std::string& data,
                    const std::string& fmt, unsigned flavor, bool gzip) {
    return mol_from_bytes(mol, data, resolve_format(fmt), flavor, gzip);
}
```

- [ ] **Step 4: Add failing bytes tests**

Append to `tests/cpp/test_serialize.cpp`:

```cpp
TEST(Serialize, OebBytesRoundTrip) {
    OEGraphMol mol = make_ethanol();
    const std::string b = oeio::mol_to_bytes(mol);  // default OEB
    ASSERT_FALSE(b.empty());
    OEGraphMol back;
    ASSERT_TRUE(oeio::mol_from_bytes(back, b));
    EXPECT_EQ(back.NumAtoms(), 3u);
    EXPECT_EQ(back.GetTitle(), "ethanol");
}

TEST(Serialize, GzipSdfBytesRoundTrip) {
    OEGraphMol mol = make_ethanol();
    const std::string b = oeio::mol_to_bytes(mol, "sdf", /*flavor=*/0, /*gzip=*/true);
    OEGraphMol back;
    ASSERT_TRUE(oeio::mol_from_bytes(back, b, "sdf", /*flavor=*/0, /*gzip=*/true));
    EXPECT_EQ(back.NumAtoms(), 3u);
}

TEST(Serialize, MultiConformerOebPreservesConformers) {
    OEMol mol;
    OESmilesToMol(mol, "CCO");
    // Duplicate the conformer so NumConfs() > 1.
    const float* coords = nullptr;  // real impl: build a second conformer
    OEConfBase* c0 = mol.GetActive();
    (void)coords; (void)c0;
    // Add a copy of the existing conformer.
    OEAddExplicitHydrogens(mol);
    OEMol src(mol);
    for (OEConfBase* conf : src.GetConfs()) { mol.NewConf(conf); }
    ASSERT_GT(mol.NumConfs(), 1u);

    const std::string b = oeio::mol_to_bytes(mol);  // OEB
    OEMol back;
    ASSERT_TRUE(oeio::mol_from_bytes(back, b));
    EXPECT_EQ(back.NumConfs(), mol.NumConfs());
}
```

> If the conformer-construction helpers above are awkward, simplify to: build an
> `OEMol` from a multi-conformer `.oeb`/SMILES fixture already in `tests/data/`,
> or use `OEGenerate2DCoordinates`/`OEAddConfs`. The assertion that matters is
> `NumConfs()` survives the round-trip.

- [ ] **Step 5: Build + run**

```bash
cmake --build build -j
ctest --test-dir build -R Serialize --output-on-failure
```
Expected: all `Serialize.*` tests PASS.

- [ ] **Step 6: Commit**

```bash
git add include/oeio/serialize.h src/serialize.cpp tests/cpp/test_serialize.cpp
git commit -m "feat: add C++ mol_to_bytes/mol_from_bytes (OEB default, gzip)"
```

---

## Task 3: SWIG exposure with binary-safe bytes boundary

**Files:**
- Modify: `swig/oeio.i`

**Interfaces:**
- Consumes: the eight C++ functions from Tasks 1–2.
- Produces (Python `oeio.oeio` C-extension level, imported by `__init__.py`):
  - `_mol_to_string(mol, fmt_int, flavor) -> str`, `_mol_from_string(mol, data_str, fmt_int, flavor) -> bool`
  - `_mol_to_bytes(mol, fmt_int, flavor, gzip) -> bytes`, `_mol_from_bytes(mol, data_bytes, fmt_int, flavor, gzip) -> bool`
  - `_resolve_format(fmt_str) -> int`
- All format resolution from strings happens in Python (via `_resolve_format`), so only the `unsigned`-format C++ overloads are exposed here (avoids SWIG string/format overload ambiguity).

- [ ] **Step 1: Bump the version macros**

In `swig/oeio.i`, change:

```cpp
#define OEIO_VERSION_MAJOR 0
#define OEIO_VERSION_MINOR 5
#define OEIO_VERSION_PATCH 0
```

- [ ] **Step 2: Add binary-safe typemaps + function declarations**

Add a dedicated block in `swig/oeio.i` (after the `%include "std_vector.i"` / exception section, before the `_ReaderHandle` block). The custom typemaps apply **only** to the specially-named typedef so the default `std::string`↔`str` mapping elsewhere is untouched:

```cpp
// ============================================================================
// In-memory serialization (Capability A)
// ============================================================================
%{
#include "oeio/serialize.h"
%}

// Binary-safe payload type: a std::string carrying raw bytes. Distinct typemaps
// convert it to/from Python `bytes`, never `str`.
%typemap(out) oeio::Bytes {
    $result = PyBytes_FromStringAndSize($1.data(), (Py_ssize_t)$1.size());
}
%typemap(in) const oeio::Bytes& (oeio::Bytes tmp) {
    char* buf = nullptr; Py_ssize_t len = 0;
    if (PyBytes_AsStringAndSize($input, &buf, &len) != 0) SWIG_fail;
    tmp.assign(buf, (size_t)len);
    $1 = &tmp;
}

%inline %{
namespace oeio {
// Alias so the typemaps above bind only to the bytes entry points.
using Bytes = std::string;

// --- string (text) entry points: default std::string<->str typemaps apply ---
std::string _mol_to_string(const OEChem::OEMolBase& mol, unsigned fmt,
                           unsigned flavor) {
    return mol_to_string(mol, fmt, flavor);
}
bool _mol_from_string(OEChem::OEMolBase& mol, const std::string& data,
                      unsigned fmt, unsigned flavor) {
    return mol_from_string(mol, data, fmt, flavor);
}

// --- bytes entry points: Bytes typemaps apply (binary-safe) ---
Bytes _mol_to_bytes(const OEChem::OEMolBase& mol, unsigned fmt,
                    unsigned flavor, bool gzip) {
    return mol_to_bytes(mol, fmt, flavor, gzip);
}
bool _mol_from_bytes(OEChem::OEMolBase& mol, const Bytes& data, unsigned fmt,
                     unsigned flavor, bool gzip) {
    return mol_from_bytes(mol, data, fmt, flavor, gzip);
}

unsigned _resolve_format(const std::string& fmt) { return resolve_format(fmt); }
}  // namespace oeio
%}
```

> The `using Bytes = std::string;` must be visible to SWIG before the typemaps
> reference `oeio::Bytes`; declaring it inside the same `%inline` block that
> defines the functions, with the typemaps above, is sufficient because SWIG
> processes typemaps at use sites. If SWIG complains about the alias ordering,
> move `namespace oeio { using Bytes = std::string; }` into a plain `%{ %}` +
> a `namespace oeio { typedef std::string Bytes; }` SWIG-visible declaration
> above the typemaps.

- [ ] **Step 3: Build and smoke-test the extension from Python**

```bash
cmake --build build -j
$PY -c "
import oeio
from openeye import oechem
m = oechem.OEGraphMol(); oechem.OESmilesToMol(m,'CCO'); m.SetTitle('e')
b = oeio.oeio._mol_to_bytes(m, oechem.OEFormat_OEB, 0, False)
print('type', type(b).__name__, 'len', len(b))
assert isinstance(b, bytes)
back = oechem.OEGraphMol()
assert oeio.oeio._mol_from_bytes(back, b, oechem.OEFormat_OEB, 0, False)
print('roundtrip title', back.GetTitle(), 'atoms', back.NumAtoms())
"
```
Expected: `type bytes ...`, `roundtrip title e atoms 3`. This proves the binary boundary.

- [ ] **Step 4: Commit**

```bash
git add swig/oeio.i
git commit -m "feat: expose serialize functions via SWIG with binary-safe bytes typemaps"
```

---

## Task 4: Python public API (shared-build path) + tests

**Files:**
- Modify: `python/oeio/__init__.py`
- Create: `tests/python/test_serialize.py`

**Interfaces:**
- Consumes: `_mol_to_string`/`_mol_from_string`/`_mol_to_bytes`/`_mol_from_bytes`/`_resolve_format` from Task 3; existing `_NEEDS_DATA_REATTACH` flag and `FormatError`.
- Produces (public `oeio` API):
  - `oeio.to_bytes(mol, format="oeb", flavor=None, gzip=False) -> bytes`
  - `oeio.from_bytes(data, format="oeb", flavor=None, gzip=False, mol_type=oechem.OEMol) -> molecule`
  - `oeio.from_bytes_into(mol, data, format="oeb", flavor=None, gzip=False) -> bool`
  - `oeio.to_string(mol, format, flavor=None) -> str`
  - `oeio.from_string(data, format, flavor=None, mol_type=oechem.OEMol) -> molecule`
  - `oeio.from_string_into(mol, data, format, flavor=None) -> bool`

This task wires the **shared-build path only** (calls C++ directly). Task 5 adds the static bridges. On shared builds the functions are already fully correct.

- [ ] **Step 1: Add the format/flavor/type helpers and public functions**

In `python/oeio/__init__.py`, import the new C-extension symbols alongside the existing block:

```python
from .oeio import (
    read as _cpp_read,
    write as _cpp_write,
    formats as _cpp_formats,
    filter,
    transform,
    Reader,
    Error,
    FormatError,
    FileError,
    FormatInfo,
    FormatRegistry,
    ReaderConfig,
    WriterConfig,
    _ReaderHandle,
    _WriterHandle,
    _open_reader,
    _open_writer,
    _mol_to_string,
    _mol_from_string,
    _mol_to_bytes,
    _mol_from_bytes,
    _resolve_format,
)
```

Add helpers and public functions (place after the `write`/`formats` definitions):

```python
def _as_format_code(format):
    """Resolve a format (str token or OEFormat_* int) to an OEFormat int.

    :param format: A format token (``"oeb"``, ``".sdf"``) or an ``OEFormat_*``
        integer.
    :returns: The integer OEFormat code.
    :raises FormatError: If a string token is not a recognized OEChem format.
    """
    if isinstance(format, str):
        return _resolve_format(format)
    return int(format)


def _new_mol(mol_type):
    """Validate ``mol_type`` and return a fresh instance.

    :param mol_type: An ``oechem`` molecule class.
    :returns: A new ``mol_type`` instance.
    :raises TypeError: If ``mol_type`` is not an ``OEMolBase`` subclass.
    """
    from openeye import oechem

    if not (isinstance(mol_type, type) and issubclass(mol_type, oechem.OEMolBase)):
        raise TypeError(
            "mol_type must be an oechem OEMolBase subclass, got {!r}".format(mol_type))
    return mol_type()


def to_bytes(mol, format="oeb", flavor=None, gzip=False):
    """Serialize a single molecule to binary ``bytes`` (default OEB).

    :param mol: The molecule to serialize (single- or multi-conformer).
    :param format: Format token or ``OEFormat_*`` int; defaults to ``"oeb"``.
    :param flavor: Output flavor; ``None`` uses the per-format default.
    :param gzip: Whether to gzip-compress the output.
    :returns: The serialized bytes.
    :raises FormatError: If the format is not writeable.
    """
    fmt = _as_format_code(format)
    fl = 0 if flavor is None else int(flavor)
    return _mol_to_bytes(mol, fmt, fl, bool(gzip))


def from_bytes(data, format="oeb", flavor=None, gzip=False, mol_type=None):
    """Deserialize a single molecule from binary ``bytes`` (default OEB).

    :param data: The bytes to parse (first record only).
    :param format: Format token or ``OEFormat_*`` int; defaults to ``"oeb"``.
    :param flavor: Input flavor; ``None`` uses the per-format default.
    :param gzip: Whether the input is gzip-compressed.
    :param mol_type: Molecule class to return; defaults to ``oechem.OEMol``.
    :returns: A new molecule of ``mol_type``.
    :raises FormatError: If parsing fails or the format is not readable.
    :raises TypeError: If ``mol_type`` is not an ``OEMolBase`` subclass.
    """
    from openeye import oechem

    mol = _new_mol(oechem.OEMol if mol_type is None else mol_type)
    fmt = _as_format_code(format)
    fl = 0 if flavor is None else int(flavor)
    if not _mol_from_bytes(mol, data, fmt, fl, bool(gzip)):
        raise FormatError("oeio: failed to parse molecule from bytes")
    _reattach_after_from(mol)
    return mol


def from_bytes_into(mol, data, format="oeb", flavor=None, gzip=False):
    """Deserialize into a caller-provided molecule (zero-allocation).

    :param mol: The molecule to populate.
    :returns: ``True`` if a molecule was read, ``False`` otherwise.
    """
    fmt = _as_format_code(format)
    fl = 0 if flavor is None else int(flavor)
    ok = _mol_from_bytes(mol, data, fmt, fl, bool(gzip))
    if ok:
        _reattach_after_from(mol)
    return ok


def to_string(mol, format, flavor=None):
    """Serialize a single molecule to a text ``str`` (uncompressed).

    :param mol: The molecule to serialize.
    :param format: Format token or ``OEFormat_*`` int (required).
    :param flavor: Output flavor; ``None`` uses the per-format default.
    :returns: The serialized text.
    :raises FormatError: If the format is not writeable.
    """
    fmt = _as_format_code(format)
    fl = 0 if flavor is None else int(flavor)
    return _mol_to_string(mol, fmt, fl)


def from_string(data, format, flavor=None, mol_type=None):
    """Deserialize a single molecule from a text ``str``.

    :param data: The text to parse (first record only).
    :param format: Format token or ``OEFormat_*`` int (required).
    :param flavor: Input flavor; ``None`` uses the per-format default.
    :param mol_type: Molecule class to return; defaults to ``oechem.OEMol``.
    :returns: A new molecule of ``mol_type``.
    :raises FormatError: If parsing fails or the format is not readable.
    """
    from openeye import oechem

    mol = _new_mol(oechem.OEMol if mol_type is None else mol_type)
    fmt = _as_format_code(format)
    fl = 0 if flavor is None else int(flavor)
    if not _mol_from_string(mol, data, fmt, fl):
        raise FormatError("oeio: failed to parse molecule from string")
    _reattach_after_from(mol)
    return mol


def from_string_into(mol, data, format, flavor=None):
    """Deserialize text into a caller-provided molecule.

    :returns: ``True`` if a molecule was read, ``False`` otherwise.
    """
    fmt = _as_format_code(format)
    fl = 0 if flavor is None else int(flavor)
    ok = _mol_from_string(mol, data, fmt, fl)
    if ok:
        _reattach_after_from(mol)
    return ok
```

Add a placeholder `_reattach_after_from` that is a no-op for now (Task 5 fills the static bridge):

```python
def _reattach_after_from(mol):
    """Re-key C++-set scalar generic data under Python's registry (static builds).

    No-op on shared builds; the static-build implementation is added in the
    serialize-bridge task.
    """
    return
```

- [ ] **Step 2: Export the public names**

Extend `__all__` in `python/oeio/__init__.py`:

```python
__all__ = [
    "__version__",
    "__version_info__",
    "read",
    "write",
    "formats",
    "filter",
    "transform",
    "register_handler",
    "to_bytes",
    "from_bytes",
    "from_bytes_into",
    "to_string",
    "from_string",
    "from_string_into",
    "Reader",
    "Error",
    "FormatError",
    "FileError",
    "FormatInfo",
    "ReaderConfig",
    "WriterConfig",
]
```

- [ ] **Step 3: Write the Python tests**

Create `tests/python/test_serialize.py`:

```python
"""Tests for oeio in-memory bytes/string molecule serialization (Capability A)."""

import pytest
from openeye import oechem

import oeio


def _ethanol():
    m = oechem.OEGraphMol()
    oechem.OESmilesToMol(m, "CCO")
    m.SetTitle("ethanol")
    return m


class TestBytes:
    def test_to_bytes_returns_bytes(self):
        b = oeio.to_bytes(_ethanol())  # default OEB
        assert isinstance(b, bytes)
        assert len(b) > 0

    def test_oeb_bytes_round_trip(self):
        m = _ethanol()
        b = oeio.to_bytes(m)
        back = oeio.from_bytes(b)
        assert isinstance(back, oechem.OEMol)  # default mol_type
        assert back.NumAtoms() == 3
        assert back.GetTitle() == "ethanol"

    def test_from_bytes_mol_type(self):
        b = oeio.to_bytes(_ethanol())
        back = oeio.from_bytes(b, mol_type=oechem.OEGraphMol)
        assert isinstance(back, oechem.OEGraphMol)

    def test_from_bytes_into(self):
        b = oeio.to_bytes(_ethanol())
        dst = oechem.OEGraphMol()
        assert oeio.from_bytes_into(dst, b) is True
        assert dst.NumAtoms() == 3

    def test_gzip_sdf_bytes_round_trip(self):
        m = _ethanol()
        b = oeio.to_bytes(m, format="sdf", gzip=True)
        assert isinstance(b, bytes)
        back = oeio.from_bytes(b, format="sdf", gzip=True)
        assert back.NumAtoms() == 3

    def test_format_int_accepted(self):
        b = oeio.to_bytes(_ethanol(), format=oechem.OEFormat_OEB)
        assert isinstance(b, bytes)


class TestString:
    def test_smiles_round_trip(self):
        s = oeio.to_string(_ethanol(), "smi")
        assert isinstance(s, str)
        back = oeio.from_string(s, "smi")
        assert back.NumAtoms() == 3

    def test_sdf_sd_tag_round_trip(self):
        m = _ethanol()
        oechem.OESetSDData(m, "prop", "42")
        s = oeio.to_string(m, "sdf")
        back = oeio.from_string(s, "sdf")
        assert oechem.OEHasSDData(back, "prop")
        assert oechem.OEGetSDData(back, "prop") == "42"


class TestErrors:
    def test_unknown_format_raises(self):
        with pytest.raises(oeio.FormatError):
            oeio.to_string(_ethanol(), "not_a_format")

    def test_cube_format_raises(self):
        with pytest.raises(oeio.FormatError):
            oeio.to_string(_ethanol(), "cube")

    def test_bad_mol_type_raises(self):
        b = oeio.to_bytes(_ethanol())
        with pytest.raises(TypeError):
            oeio.from_bytes(b, mol_type=str)

    def test_malformed_string_raises(self):
        with pytest.raises(oeio.FormatError):
            oeio.from_string("this is not an sdf", "sdf")
```

- [ ] **Step 4: Build + run the Python tests**

```bash
cmake --build build -j
$PY -m pytest tests/python/test_serialize.py -q
```
Expected: all tests PASS on the shared build.

- [ ] **Step 5: Commit**

```bash
git add python/oeio/__init__.py tests/python/test_serialize.py
git commit -m "feat: add Python to_bytes/from_bytes/to_string/from_string API"
```

---

## Task 5: Static-build registry bridges (SWIG helpers + gated Python)

**Files:**
- Modify: `swig/oeio.i` (add `_scalar_generic_data`; refactor `generic_data_pairs`; add `_mol_to_bytes_bridged`/`_mol_to_string_bridged`)
- Modify: `python/oeio/__init__.py` (fill `_reattach_after_from`; route `to_*` through the bridge on static builds)
- Modify: `tests/python/test_serialize.py` (generic-data preservation tests)

**Interfaces:**
- Consumes: existing `generic_data_pairs` C++ body (the type-switch over scalar data), `_NEEDS_DATA_REATTACH`.
- Produces:
  - `_scalar_generic_data(mol) -> list[(name, value, tag)]` (module-level free function)
  - `_ReaderHandle.generic_data_pairs(mol) -> list[(name, value)]` (unchanged 2-tuple contract, now projecting from the free function)
  - `_mol_to_bytes_bridged(mol, names, values, fmt, flavor, gzip) -> bytes`
  - `_mol_to_string_bridged(mol, names, values, fmt, flavor) -> str`

- [ ] **Step 1: Extract the scalar-data enumerator as a free function**

In `swig/oeio.i`, add a module-level `_scalar_generic_data` that returns
`(name, value, tag)` triples (generalizing the existing `generic_data_pairs`
body which currently returns `(name, value)` pairs). Put it in the `%inline`
serialization block from Task 3:

```cpp
%inline %{
namespace oeio {
// Enumerate molecule-level scalar generic data as (name, value, tag) triples,
// names resolved through THIS module's OpenEye tag registry. Returns a new
// reference to a Python list. Mirrors _ReaderHandle::generic_data_pairs but is
// callable without a reader handle.
PyObject* _scalar_generic_data(OEChem::OEMolBase& mol) {
    PyObject* lst = PyList_New(0);
    if (!lst) return NULL;
    for (OESystem::OEIter<OESystem::OEBaseData> it = mol.GetDataIter(); it; ++it) {
        const unsigned int tag = it->GetTag();
        const char* name = OESystem::OEGetTag(tag);
        if (!name || !name[0]) continue;
        const void* dtype = it->GetDataType();
        PyObject* val = NULL;
        if (dtype == OESystem::OEGetDataType<int>()) {
            val = PyLong_FromLong(mol.GetIntData(tag));
        } else if (dtype == OESystem::OEGetDataType<double>()) {
            val = PyFloat_FromDouble(mol.GetDoubleData(tag));
        } else if (dtype == OESystem::OEGetDataType<float>()) {
            val = PyFloat_FromDouble((double)mol.GetFloatData(tag));
        } else if (dtype == OESystem::OEGetDataType<bool>()) {
            val = PyBool_FromLong(mol.GetBoolData(tag) ? 1 : 0);
        } else if (dtype == OESystem::OEGetDataType<std::string>()) {
            val = PyUnicode_FromString(mol.GetStringData(tag).c_str());
        } else {
            continue;
        }
        if (!val) { Py_DECREF(lst); return NULL; }
        PyObject* pyname = PyUnicode_FromString(name);
        PyObject* pytag = PyLong_FromUnsignedLong(tag);
        if (!pyname || !pytag) { Py_XDECREF(pyname); Py_XDECREF(pytag);
                                 Py_DECREF(val); Py_DECREF(lst); return NULL; }
        PyObject* tup = PyTuple_Pack(3, pyname, val, pytag);
        Py_DECREF(pyname); Py_DECREF(val); Py_DECREF(pytag);
        if (!tup) { Py_DECREF(lst); return NULL; }
        if (PyList_Append(lst, tup) != 0) { Py_DECREF(tup); Py_DECREF(lst); return NULL; }
        Py_DECREF(tup);
    }
    return lst;
}
}  // namespace oeio
%}
```

- [ ] **Step 2: Make `_ReaderHandle::generic_data_pairs` project to 2-tuples**

In `swig/oeio.i`, replace the body of `_ReaderHandle::generic_data_pairs` (the full C++ definition in the `%{ %}` block) so it forwards to `_scalar_generic_data` and drops the tag, preserving its existing 2-tuple `(name, value)` contract (so `Reader._reattach_cpp_data` is unchanged):

```cpp
    PyObject* generic_data_pairs(OEChem::OEMolBase& mol) {
        PyObject* triples = oeio::_scalar_generic_data(mol);
        if (!triples) return NULL;
        Py_ssize_t n = PyList_Size(triples);
        PyObject* out = PyList_New(0);
        if (!out) { Py_DECREF(triples); return NULL; }
        for (Py_ssize_t i = 0; i < n; ++i) {
            PyObject* t = PyList_GetItem(triples, i);           // borrowed
            PyObject* pair = PyTuple_Pack(2, PyTuple_GetItem(t, 0),
                                             PyTuple_GetItem(t, 1));
            if (!pair) { Py_DECREF(triples); Py_DECREF(out); return NULL; }
            if (PyList_Append(out, pair) != 0) { Py_DECREF(pair);
                Py_DECREF(triples); Py_DECREF(out); return NULL; }
            Py_DECREF(pair);
        }
        Py_DECREF(triples);
        return out;
    }
```

> `_scalar_generic_data` must be declared before this method's translation unit
> sees it. Since both live in the same `%{ %}`/`%inline` compilation unit, add a
> forward declaration `namespace oeio { PyObject* _scalar_generic_data(OEChem::OEMolBase&); }`
> above the `_ReaderHandle` class body if ordering requires it.

- [ ] **Step 3: Add the bridged serialize helpers**

Add to the `%inline` serialization block in `swig/oeio.i`:

```cpp
%inline %{
namespace oeio {
// Build a temp molecule carrying the caller-supplied scalar data under THIS
// module's registry, then serialize. Used on static builds where the caller's
// molecule keys its named data under Python's (different) registry.
// `names`/`values` are parallel Python sequences of scalar generic data.
// No transient duplication: the temp's copied (stale-registry) data is cleared
// before the correctly-named pairs are set.
static void _build_bridged_temp(OEChem::OEMol& temp, OEChem::OEMolBase& mol,
                                PyObject* names, PyObject* values) {
    // Type-preserving copy: route a genuine multi-conformer source through the
    // OEMCMolBase overload so all conformers survive; OECopyMol otherwise
    // resolves on the static OEMolBase& type and flattens to one conformer.
    if (auto* mc = dynamic_cast<OEChem::OEMCMolBase*>(&mol)) {
        OEChem::OECopyMol(temp, *mc);             // structure + all conformers
    } else {
        OEChem::OECopyMol(temp, mol);
    }
    // temp now carries structure + stale (caller-registry) data tags.
    // Clear all generic data (collect tags first; cannot delete while iterating).
    std::vector<unsigned int> tags;
    for (OESystem::OEIter<OESystem::OEBaseData> it = temp.GetDataIter(); it; ++it)
        tags.push_back(it->GetTag());
    for (unsigned int t : tags) temp.DeleteData(t);
    // Set the caller-supplied pairs under this module's registry (by name).
    Py_ssize_t n = PySequence_Size(names);
    for (Py_ssize_t i = 0; i < n; ++i) {
        PyObject* nm = PySequence_GetItem(names, i);   // new ref
        PyObject* vv = PySequence_GetItem(values, i);  // new ref
        const char* name = PyUnicode_AsUTF8(nm);
        if (name) {
            if (PyBool_Check(vv)) {
                temp.SetData(name, vv == Py_True);
            } else if (PyLong_Check(vv)) {
                temp.SetData(name, (int)PyLong_AsLong(vv));
            } else if (PyFloat_Check(vv)) {
                temp.SetData(name, PyFloat_AsDouble(vv));
            } else if (PyUnicode_Check(vv)) {
                temp.SetData(name, std::string(PyUnicode_AsUTF8(vv)));
            }
            // Non-scalar values are out of contract and skipped.
        }
        Py_XDECREF(nm); Py_XDECREF(vv);
    }
}

Bytes _mol_to_bytes_bridged(OEChem::OEMolBase& mol, PyObject* names,
                            PyObject* values, unsigned fmt, unsigned flavor,
                            bool gzip) {
    OEChem::OEMol temp;
    _build_bridged_temp(temp, mol, names, values);
    return mol_to_bytes(temp, fmt, flavor, gzip);
}

std::string _mol_to_string_bridged(OEChem::OEMolBase& mol, PyObject* names,
                                   PyObject* values, unsigned fmt,
                                   unsigned flavor) {
    OEChem::OEMol temp;
    _build_bridged_temp(temp, mol, names, values);
    return mol_to_string(temp, fmt, flavor);
}
}  // namespace oeio
%}
```

> `<oechem.h>` provides `OECopyMol`, `OEMolBase::DeleteData(unsigned)`,
> `SetData(const std::string&, T)`, and `GetDataIter()`. Confirm the
> `SetData(name, ...)` overloads accept `int`/`double`/`bool`/`std::string`
> (they do in the current SDK).

- [ ] **Step 4: Fill the Python bridges (gated on static builds)**

In `python/oeio/__init__.py`, import the new symbols and replace the placeholder
`_reattach_after_from`, and route serialization through the bridge on static
builds. Add `_scalar_generic_data`, `_mol_to_bytes_bridged`,
`_mol_to_string_bridged` to the `from .oeio import (...)` block.

```python
def _reattach_after_from(mol):
    """Re-key C++-set scalar generic data under Python's registry (static builds).

    On a static build ``mol_from_*`` sets named scalar data under oeio's tag
    registry, invisible to Python by name. Re-key each item under Python's
    registry and delete the oeio-keyed copy (move, not copy — no duplication).
    No-op on shared builds.
    """
    if not _NEEDS_DATA_REATTACH:
        return
    for name, value, tag in _scalar_generic_data(mol):
        if not mol.HasData(name):
            mol.SetData(name, value)
            mol.DeleteData(tag)


def _scalar_pairs_for_bridge(mol):
    """Return parallel (names, values) lists of the molecule's scalar data.

    Enumerated in Python's registry so names are correct at the caller side.
    """
    from openeye import oechem

    names, values = [], []
    for dp in mol.GetDataIter():
        tag = dp.GetTag()
        name = oechem.OEGetTag(tag)
        if not name:
            continue
        if not mol.HasData(name):
            continue
        values_by_type = mol.GetData(name)
        names.append(name)
        values.append(values_by_type)
    return names, values
```

Then update `to_bytes`/`to_string` to use the bridge only when needed:

```python
def to_bytes(mol, format="oeb", flavor=None, gzip=False):
    fmt = _as_format_code(format)
    fl = 0 if flavor is None else int(flavor)
    if _NEEDS_DATA_REATTACH and _has_scalar_data(mol):
        names, values = _scalar_pairs_for_bridge(mol)
        return _mol_to_bytes_bridged(mol, names, values, fmt, fl, bool(gzip))
    return _mol_to_bytes(mol, fmt, fl, bool(gzip))
```

Apply the analogous change to `to_string` (no `gzip`, call `_mol_to_string_bridged`).
Add the cheap peek:

```python
def _has_scalar_data(mol):
    """Return True if the molecule carries any molecule-level generic data."""
    for _ in mol.GetDataIter():
        return True
    return False
```

> Only enters the bridge on static builds AND when the molecule has generic
> data. Shared builds and data-free molecules take the direct C++ path with zero
> bridge cost. `_scalar_pairs_for_bridge` filters to what `GetData(name)`
> returns as a scalar; non-scalar data (skipped by `_build_bridged_temp`) is out
> of contract per the spec.

- [ ] **Step 5: Add generic-data preservation tests (run on all builds)**

Append to `tests/python/test_serialize.py`:

```python
class TestGenericDataPreservation:
    """SD/generic-data must survive round-trips on both shared and static builds."""

    def test_oeb_bytes_preserves_generic_data(self):
        m = _ethanol()
        m.SetData("energy", -175.46)
        m.SetData("label", "abc")
        m.SetData("count", 7)
        b = oeio.to_bytes(m)             # OEB
        back = oeio.from_bytes(b)
        assert back.GetData("energy") == pytest.approx(-175.46)
        assert back.GetData("label") == "abc"
        assert back.GetData("count") == 7

    def test_sdf_string_preserves_generic_data(self):
        m = _ethanol()
        oechem.OESetSDData(m, "k", "v")
        s = oeio.to_string(m, "sdf")
        back = oeio.from_string(s, "sdf")
        assert oechem.OEGetSDData(back, "k") == "v"

    def test_no_duplicate_data_after_from_bytes(self):
        m = _ethanol()
        m.SetData("energy", 1.5)
        back = oeio.from_bytes(oeio.to_bytes(m))
        # Exactly one generic-data item named "energy" and no stray items.
        names = [oechem.OEGetTag(dp.GetTag()) for dp in back.GetDataIter()]
        assert names.count("energy") == 1

    def test_multiconformer_with_data_round_trip(self):
        # Exercises the type-preserving bridged temp: conformers AND molecule
        # scalar data must both survive (the serialize bridge must not flatten).
        mol = oechem.OEMol()
        oechem.OESmilesToMol(mol, "CCO")
        oechem.OEAddExplicitHydrogens(mol)
        src = oechem.OEMol(mol)
        for conf in src.GetConfs():
            mol.NewConf(conf)
        assert mol.NumConfs() > 1
        mol.SetData("energy", -1.25)
        back = oeio.from_bytes(oeio.to_bytes(mol))   # OEB
        assert back.NumConfs() == mol.NumConfs()
        assert back.GetData("energy") == pytest.approx(-1.25)
```

- [ ] **Step 6: Build + run (shared build — bridges are inert but code paths compile)**

```bash
cmake --build build -j
$PY -m pytest tests/python/test_serialize.py -q
```
Expected: all PASS on the shared build (the bridge branches are gated off but the
preservation tests pass via the direct path).

- [ ] **Step 7: Commit**

```bash
git add swig/oeio.i python/oeio/__init__.py tests/python/test_serialize.py
git commit -m "feat: static-build registry bridges for serialize/deserialize"
```

---

## Task 6: Phase 0 — validate the static path (validation gate)

**Files:** none (validation) — may add a `@pytest.mark.skipif` regression note in `tests/python/test_serialize.py`.

**Interfaces:** none.

This is the spec's Phase-0 validation gate. It confirms empirically which
directions actually lose data on a **static** build and that the bridges fix
them. It does not change the API.

- [ ] **Step 1: Build a static variant (separate build dir)**

```bash
cmake -S . -B build-static -DCMAKE_BUILD_TYPE=Release -DOEIO_BUILD_TESTS=ON \
  -DOEIO_BUILD_PYTHON=ON -DOPENEYE_USE_SHARED=OFF \
  -DOPENEYE_ROOT=$OE -DOPENEYE_INCLUDE_DIR=$OE/include -DPython3_EXECUTABLE=$PY
cmake --build build-static -j
# Point Python at the static extension (per project_generic_data_tag_registry memory):
rm -f python/oeio/_oeio.so && cp build-static/swig/_oeio.so python/oeio/ && \
  cp build-static/swig/_build_info.py python/oeio/ && codesign --force -s - python/oeio/_oeio.so
$PY -c "import oeio; from oeio import _build_info; print(_build_info.OPENEYE_LIBRARY_TYPE)"
```
Expected: prints `STATIC`.

- [ ] **Step 2: Pre-bridge reproduction — prove which directions lose data**

Before trusting the bridge, confirm the raw (bridge-bypassing) C++ path actually
loses named data on this static build, so the bridge is proven necessary:

```bash
$PY -c "
import oeio; from openeye import oechem
m = oechem.OEGraphMol(); oechem.OESmilesToMol(m,'CCO'); m.SetData('energy', 1.5)
# Direct C++ calls, bypassing the Python bridge:
b = oeio.oeio._mol_to_bytes(m, oechem.OEFormat_OEB, 0, False)
back = oechem.OEGraphMol(); oeio.oeio._mol_from_bytes(back, b, oechem.OEFormat_OEB, 0, False)
print('deserialize direct HasData(energy):', back.HasData('energy'))  # expect False on static
"
```
Record the result. The round-trip above conflates the two directions, so isolate
each:

```bash
$PY -c "
import oeio; from openeye import oechem
# --- deserialize-only: build bytes that DO carry data (Python's registry) ---
m = oechem.OEGraphMol(); oechem.OESmilesToMol(m,'CCO'); m.SetData('energy',1.5)
data = oechem.OEWriteMolToBytes(oechem.OEFormat_OEB, False, m)  # names embedded
back = oechem.OEGraphMol()
oeio.oeio._mol_from_bytes(back, data, oechem.OEFormat_OEB, 0, False)  # raw, bridge-bypassed
print('deserialize-only HasData(energy):', back.HasData('energy'))    # expect False on static

# --- serialize-only: raw write, then read back with plain Python oechem ---
raw = oeio.oeio._mol_to_bytes(m, oechem.OEFormat_OEB, 0, False)       # raw, bridge-bypassed
chk = oechem.OEGraphMol(); oechem.OEReadMolFromBytes(chk, oechem.OEFormat_OEB, raw)
print('serialize-only HasData(energy):', chk.HasData('energy'))       # expect False on static
"
```
Note each direction's outcome separately (which direction actually loses data).

- [ ] **Step 3: Post-bridge confirmation — the bridge restores the data**

```bash
$PY -m pytest tests/python/test_serialize.py::TestGenericDataPreservation -q
```
Expected: PASS with the bridges active (public `oeio.to_bytes`/`from_bytes`).

- [ ] **Step 4: Record the outcome**

- If data loss was reproduced and bridges fix it: note it in the commit/PR body;
  the `TestGenericDataPreservation` tests are the regression guard.
- If (unexpectedly) no loss occurred in a direction, add a short comment in
  `tests/python/test_serialize.py` recording the negative result so a future
  regression surfaces.

- [ ] **Step 5: Restore the shared extension for subsequent tasks**

```bash
rm -f python/oeio/_oeio.so && cp build/swig/_oeio.so python/oeio/ && \
  cp build/swig/_build_info.py python/oeio/ && codesign --force -s - python/oeio/_oeio.so
$PY -c "import oeio; from oeio import _build_info; print(_build_info.OPENEYE_LIBRARY_TYPE)"
```
Expected: prints `SHARED`.

- [ ] **Step 6: Commit (validation notes only, if any)**

```bash
git add tests/python/test_serialize.py
git commit -m "test: static-build validation of serialize/deserialize registry bridges"
```

---

## Task 7: Version bump to 0.5.0

**Files:**
- Modify: `python/oeio/__init__.py`, `include/oeio/version.h`, `CMakeLists.txt`, `swig/oeio.i` (`%pythoncode __version__`), `pyproject.toml`, `python/pyproject.toml`, and `vrzn.toml` if it carries a version.

(The SWIG `OEIO_VERSION_*` macros were bumped in Task 3, Step 1.)

- [ ] **Step 1: Bump the Python version**

In `python/oeio/__init__.py`:

```python
__version__ = "0.5.0"
__version_info__ = (0, 5, 0)
```

- [ ] **Step 2: Bump the C++ header + CMake project version**

In `include/oeio/version.h`, set the major/minor/patch to `0`/`5`/`0` (match the
existing macro names in that file). In `CMakeLists.txt` line 7, change
`project(oeio VERSION 0.4.1 LANGUAGES CXX)` to `VERSION 0.5.0`.

- [ ] **Step 3: Bump SWIG `%pythoncode` version + packaging metadata**

In `swig/oeio.i` line ~1103, change the stale `__version__ = "0.4.0"` to
`__version__ = "0.5.0"`. Update the `version = "0.4.1"` in `pyproject.toml:7`
and `python/pyproject.toml:7` to `0.5.0`; update `vrzn.toml` if it pins a
version. Verify no stragglers:

```bash
grep -rn "0\.4\.[01]" CMakeLists.txt swig/oeio.i include/oeio/version.h \
  vrzn.toml pyproject.toml python/pyproject.toml python/oeio/__init__.py 2>/dev/null
```
Expected: no remaining `0.4.0`/`0.4.1` version strings.

- [ ] **Step 4: Rebuild + sanity check**

```bash
cmake --build build -j
$PY -c "import oeio; print(oeio.__version__)"
```
Expected: `0.5.0`.

- [ ] **Step 5: Commit**

```bash
git add python/oeio/__init__.py include/oeio/version.h vrzn.toml pyproject.toml python/pyproject.toml
git commit -m "chore: bump version to 0.5.0"
```

---

## Task 8: Benchmark the bytes/string round-trip

**Files:**
- Modify: `benchmarks/python/bench_roundtrip.py`

**Interfaces:** none (script).

- [ ] **Step 1: Add an in-memory round-trip benchmark**

Add a function to `benchmarks/python/bench_roundtrip.py` that compares
`oeio.to_bytes`/`from_bytes` (OEB) against `oemolostream/oemolistream`
`openstring`, following the existing script's timing style:

```python
def bench_inmemory_roundtrip(mol, n=20000):
    import time
    import oeio
    from openeye import oechem

    def fast():
        b = oeio.to_bytes(mol)          # OEB bytes
        oeio.from_bytes(b)

    def openstring():
        oms = oechem.oemolostream(); oms.SetFormat(oechem.OEFormat_OEB); oms.openstring()
        oechem.OEWriteMolecule(oms, mol); s = oms.GetString()
        ims = oechem.oemolistream(); ims.SetFormat(oechem.OEFormat_OEB); ims.openstring(s)
        d = oechem.OEGraphMol(); oechem.OEReadMolecule(ims, d)

    for label, fn in (("oeio.to/from_bytes (OEB)", fast), ("openstring (OEB)", openstring)):
        fn()  # warmup
        t0 = time.perf_counter()
        for _ in range(n):
            fn()
        print(f"  {label:32s}: {(time.perf_counter()-t0)*1e6/n:7.1f} us/round-trip")
```

Wire it into the script's `__main__`/driver following the existing pattern.

- [ ] **Step 2: Run it**

```bash
$PY benchmarks/python/bench_roundtrip.py
```
Expected: `oeio.to/from_bytes (OEB)` is meaningfully faster than `openstring` (target ~5×).

- [ ] **Step 3: Commit**

```bash
git add benchmarks/python/bench_roundtrip.py
git commit -m "bench: add in-memory bytes round-trip benchmark"
```

---

## Task 9: Documentation (README + CHANGELOG)

**Files:**
- Modify: `README.md`, `CHANGELOG.md`

- [ ] **Step 1: Add a README section**

Add a "In-memory serialization (bytes/string)" section to `README.md` near the
read/write docs, with a runnable example:

```markdown
### In-memory serialization

Convert a single molecule to/from `bytes` or `str` without touching the
filesystem — useful for caching, message queues, and databases. OEB bytes are
the fast path.

```python
import oeio
from openeye import oechem

mol = oechem.OEGraphMol(); oechem.OESmilesToMol(mol, "CCO"); mol.SetTitle("ethanol")

blob = oeio.to_bytes(mol)                 # OEB bytes (default)
same = oeio.from_bytes(blob)              # -> OEMol

text = oeio.to_string(mol, "sdf")         # SDF text
same = oeio.from_string(text, "sdf")

gz   = oeio.to_bytes(mol, "sdf", gzip=True)   # gzip only on the bytes path
```

`format` accepts a token (`"oeb"`, `".sdf"`, `"smi"`) or an `OEFormat_*` int.
`from_*` default to returning `OEMol`; pass `mol_type=oechem.OEGraphMol` (or use
`from_bytes_into(mol, blob)`) to control the type. OEChem-native formats only;
CUBE/FCHK raise `FormatError`. Multi-record buffers read the first record only.
```

- [ ] **Step 2: Add a CHANGELOG entry**

Add under a new `## 0.5.0` heading in `CHANGELOG.md`:

```markdown
## 0.5.0

### Added
- In-memory single-molecule serialization: `oeio.to_bytes`/`from_bytes`,
  `oeio.to_string`/`from_string`, and `from_bytes_into`/`from_string_into`
  (OEChem-native formats). OEB bytes are ~5× faster than stream `openstring`.
  Supports `format` as a token or `OEFormat_*` int, `flavor`, `gzip` (bytes
  only), and `mol_type` selection; preserves scalar generic data across the
  static-build registry split.
```

- [ ] **Step 3: Commit**

```bash
git add README.md CHANGELOG.md
git commit -m "docs: document in-memory bytes/string serialization (0.5.0)"
```

---

## Task 10: Full regression

**Files:** none.

- [ ] **Step 1: C++ tests**

```bash
cmake --build build -j
ctest --test-dir build --output-on-failure
```
Expected: all C++ tests pass (existing + new `Serialize.*`).

- [ ] **Step 2: Python tests**

```bash
$PY -m pytest tests/python/ -q
```
Expected: all Python tests pass (existing + new `test_serialize.py`).

- [ ] **Step 3: Lint the changed Python**

```bash
ruff check python/oeio/__init__.py tests/python/test_serialize.py benchmarks/python/bench_roundtrip.py
```
Expected: clean (or only pre-existing warnings).

- [ ] **Step 4: Update the registry memory (post-implementation)**

Update `project_generic_data_tag_registry` memory to record the new
serialize/deserialize bridges (`_scalar_generic_data`, `_mol_to_*_bridged`,
`_reattach_after_from`) alongside the existing reader re-attach.

- [ ] **Step 5: Final commit (if any residual changes)**

Never `git add -A` (it would stage unrelated user work and the gitignored
spec/plan). Inspect, then stage only this feature's files explicitly:

```bash
git status --short
# stage only implementation/test/doc files this plan touched, e.g.:
git add include/oeio/serialize.h src/serialize.cpp tests/cpp/test_serialize.cpp \
        tests/python/test_serialize.py swig/oeio.i python/oeio/__init__.py \
        CMakeLists.txt tests/cpp/CMakeLists.txt include/oeio/oeio.h \
        include/oeio/version.h pyproject.toml python/pyproject.toml \
        benchmarks/python/bench_roundtrip.py README.md CHANGELOG.md
git commit -m "test: full regression for in-memory bytes/string I/O"
```

---

## Self-Review notes (author)

- **Spec coverage:** §5.1/§5.2 → Tasks 1–4; §5.3 binary boundary → Task 3 + `test_oeb_bytes`/`to_bytes_returns_bytes`; §6.2 gate → Task 5 `_NEEDS_DATA_REATTACH`; §6.4 deserialize move → Task 5 `_reattach_after_from` + `test_no_duplicate_data`; §6.5 serialize temp → Task 5 `_build_bridged_temp` + `_has_scalar_data` fast path; §6.3 Phase 0 → Task 6; §7 errors/gzip/types → Tasks 1–4 tests; §8 tests → Tasks 1/2/4/5; §9 sequencing → A only; §10 version/docs/memory → Tasks 7/9/10.
- **Deferred to implementation-time verification (spec §11):** exact `OEGetFileType` dot handling; `OEFormat::UNDEFINED` constant; `SetData(name, ...)` scalar overloads; the `Bytes` typemap/alias ordering in SWIG; multi-conformer test fixture construction.
```
