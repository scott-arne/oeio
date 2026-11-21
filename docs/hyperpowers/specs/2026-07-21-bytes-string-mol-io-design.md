# Design: In-memory molecule bytes/string I/O (Capability A)

- **Date:** 2026-07-21
- **Status:** Approved (pending spec review)
- **Scope:** Add single-molecule serialize/deserialize to/from `bytes` and
  `str` for OEChem-native formats, in both `liboeio` (C++) and the Python
  bindings.
- **Target version:** 0.5.0

## 1. Summary

`oeio` today reads and writes molecules **only through filesystem paths**
(`oeio.read(path)` / `oeio.write(path)`). This adds an in-memory path: convert
a single molecule to/from `bytes` (binary, e.g. OEB) or `str` (text, e.g. SDF),
for use in caching, message queues, RPC, and DB blobs.

The implementation is a thin, fast wrapper over OpenEye's own
`OEReadMolFromString` / `OEWriteMolToString` (and the `bytes`-returning Python
variants `OEReadMolFromBytes` / `OEWriteMolToBytes`), which are single-record
conversions. It lives in a new C++ module and is surfaced to Python via SWIG so
that `liboeio`'s C++ consumers (`oecluster`, `oemaestro`) and Python callers
share one implementation.

This is **Capability A** of a two-part effort. **Capability B** — streaming
many molecules from/to buffers and Python file-like objects (multi-record
iteration, and possibly an `istream` refactor for the custom CUBE/FCHK
parsers) — is deferred to its own later spec.

### Measured motivation

Single-molecule round-trip (write+read), aspirin+H (21 atoms):

| Path | µs/round-trip |
|---|---:|
| **OEB `OEWriteMolToBytes`/`OEReadMolFromBytes`** | **7.5** |
| SDF `oemolostream`/`oemolistream` `openstring` | 32.9 |
| OEB `openstring` | 42.3 |
| SDF `OEWriteMolToString`/`OEReadMolFromString` | 86.9 |

The performance win is specifically the **binary OEB bytes** path (~5.6× faster
than `openstring`). The text string-function path is *not* faster than
`openstring` for SDF, so this feature is sold on the OEB-bytes path; the string
functions are provided for ergonomics/parity, not as a text fast-path.

## 2. Background: the OpenEye APIs and why they fit

Verified against OpenEye SDK 2025.2.3 headers + runtime:

- `bool OEReadMolFromString(OEMolBase&|OEMCMolBase&, fmt, [flavor,] [gzip,]
  const std::string& input)` — reads exactly **one** record (a multi-record SDF
  string yields only the first molecule).
- `std::string OEWriteMolToString(fmt, [flavor,] [gzip,]
  const OEMolBase&|OEMCMolBase&)` — in C++, "bytes" is just a `std::string`
  holding binary (OEB via `OEWriteMolToString(".oeb", mol)`).
- Python-only SWIG conveniences `OEWriteMolToBytes(...) -> bytes` and
  `OEReadMolFromBytes(mol, fmt, [flavor,] [gzip,] bytes) -> bool` handle `bytes`
  marshalling.
- Helpers: `unsigned OEGetFileType(const char* ext)` (string → format int),
  `OEGetDefaultIFlavor(fmt)`, `OEGetDefaultOFlavor(fmt)`,
  `OEIsReadable(fmt)`, `OEIsWriteable(fmt)`.
- Hierarchy: `OEMCMolBase : public OEMolBase`, `OEQMolBase : public OEMolBase`.
  `OEReadMolFromString` offers `OEMolBase&` and `OEMCMolBase&` overloads;
  `OEQMol` is accepted via the `OEMolBase&` overload.

These functions know **OEChem-native formats only** (SDF, SMILES, MOL2, PDB,
OEB, InChI, …). They do not know `oeio`'s custom CUBE/FCHK formats.

## 3. Non-goals

- **No multi-record streaming** (that is Capability B). Buffers with multiple
  records read only the first molecule; this is documented, not worked around.
- **No CUBE/FCHK support.** Requesting a CUBE/FCHK (or any non-OEChem) format
  raises `FormatError`.
- **No `OERecord`/`OERecordToBytes`.** That is a separate structured-record /
  OEB-dataset abstraction, out of scope.
- **No bespoke flavor handling.** `flavor` is exposed on all functions
  (defaulting per-format via OpenEye), but no oeio-specific flavor tables or
  transformations are introduced — OpenEye's flavor constants are used directly.
- **No Python file-like object or `istream` support** (Capability B).

## 4. Chosen approach — C++ core with symmetric registry bridges

Selected from three candidates (the other two: a build-type split routing the
Python static path through OpenEye's Python API; and an OEB "shuttle" across the
static boundary). An independent Codex pass converged on the same three and on
this one's central risk — the write-direction registry bridge and its potential
for *transient data duplication*, which this design explicitly engineers out.

The serialize/deserialize logic lives in `liboeio` C++ as the single source of
truth; Python routes through it via SWIG. Correctness across the OpenEye
**tag-registry split** (see §6) is handled by lean, gated bridges that fire only
on static builds and only when a molecule actually carries named generic data.

## 5. API surface

### 5.1 C++ (`include/oeio/serialize.h`, `src/serialize.cpp`, namespace `oeio`)

Fill-style is primary; a return-by-value convenience sits on top. `flavor == 0`
is the sentinel for "use the per-format default".

```cpp
// bytes (binary; default OEB) — single public entry per direction on OEMolBase&
std::string mol_to_bytes(const OEChem::OEMolBase& m, unsigned fmt = OEFormat::OEB,
                         unsigned flavor = 0, bool gzip = false);
bool        mol_from_bytes(OEChem::OEMolBase& m, const std::string& data,
                           unsigned fmt = OEFormat::OEB,
                           unsigned flavor = 0, bool gzip = false);

// string (text; format required, no gzip — see §7)
std::string mol_to_string(const OEChem::OEMolBase& m, unsigned fmt, unsigned flavor = 0);
bool        mol_from_string(OEChem::OEMolBase& m, const std::string& data,
                            unsigned fmt, unsigned flavor = 0);

// std::string-format overloads (resolve via OEGetFileType) for each of the above.
```

There are **no public `OEMCMolBase&` overloads.** Every public entry takes
`const OEMolBase&` / `OEMolBase&` and dispatches internally (below), so no C++
caller holding a static `OEMol`/`OEMCMolBase` can bind a multi-conformer
overload that bypasses the guarded rule. The raw `OEMCMolBase` OEChem
write/read calls exist only as **internal helpers**, reached after the guarded
dispatch decides.

- `mol_from_*` perform the read-path `dynamic_cast` dispatch internally
  (`OEMCMolBase*` → multi-conformer overload; else `OEMolBase&`, which also
  serves `OEQMol`), matching `OEChemMolSource::next(OEMolBase&)`.
- `mol_to_*` take `const OEMolBase&` and perform the **write**-path guarded
  dispatch internally, mirroring `OEChemMolSink::write` exactly (this is the
  entry point Python always hits, since a cross-runtime pointer arrives as
  `OEMolBase*`):
  - route through the `OEMCMolBase` overload **only when**
    `dynamic_cast<const OEMCMolBase*>(&m)` succeeds **and** `NumConfs() > 1`
    (genuinely multi-conformer), so per-conformer records are preserved;
  - route `OEQMolBase` through query handling;
  - **otherwise use the `OEMolBase&` path**, so a single-conformer `OEMol`'s
    molecule-level title/SD data survives (the
    `project_oewritemolecule_conformer_title_dispatch` lesson).
  Correctness never depends on static overload resolution — the single
  `const OEMolBase&` entry point decides, and the multi-conformer OEChem call is
  an internal helper reached only after `NumConfs() > 1`.
- Unsupported/non-OEChem format, or unreadable/unwriteable format, or a failed
  parse → `throw oeio::FormatError` (return-style). The `bool` fill-style
  functions return `false` on a failed parse.

### 5.2 Python (via SWIG + `python/oeio/__init__.py`)

Return-style headline + fill-style, mirroring `read` / `read_into` / `as_type`:

```python
data = oeio.to_bytes(mol, format="oeb", flavor=None, gzip=False)     # -> bytes
mol  = oeio.from_bytes(data, format="oeb", flavor=None, gzip=False,
                       mol_type=oechem.OEMol)                        # -> new molecule
ok   = oeio.from_bytes_into(mol_out, data, format="oeb",
                            flavor=None, gzip=False)                 # -> bool (zero-alloc)

s    = oeio.to_string(mol, format, flavor=None)                     # -> str; format required
mol  = oeio.from_string(s, format, flavor=None, mol_type=oechem.OEMol)
ok   = oeio.from_string_into(mol_out, s, format, flavor=None)       # -> bool
```

- `format` accepts a **string** (`"oeb"`, `".sdf"`, `"smi"`) or an
  `OEFormat_*` **int**.
- `flavor=None` → per-format default.
- `mol_type` defaults to `oechem.OEMol`; validated as an `OEMolBase` subclass
  (`TypeError` otherwise), exactly like `as_type`.
- Return-style raises `FormatError` on failure; fill-style returns `False`.

### 5.3 Binary-safe bytes boundary (SWIG)

The bytes functions carry **binary** payloads (OEB, and any gzipped output).
SWIG's default `std_string` typemap maps C++ `std::string` ↔ Python `str`, which
would corrupt binary data. Therefore the bytes functions get **dedicated
binary-safe typemaps / wrappers** in `swig/oeio.i`, independent of the default
`std::string` mapping used elsewhere:

- `to_bytes`: build the Python return via `PyBytes_FromStringAndSize(data.data(),
  data.size())` — never through the `str` typemap.
- `from_bytes`/`from_bytes_into`: accept a Python `bytes` via
  `PyBytes_AsStringAndSize` into a `std::string`.

The string functions (`to_string`/`from_string`) intentionally stay on the `str`
typemap (uncompressed text only; see §7). A byte-for-byte OEB round-trip test
(§8) guards this boundary.

## 6. The registry split and the bridges (the crux)

### 6.1 Background

OpenEye stores named generic data (SDF "SD tags", molecule properties) on a
molecule keyed by an integer **tag**, assigned on demand by a per-process
**tag-registry singleton** inside `liboechem`. `oeio` ships **shared** on
macOS/Linux (one `liboechem`, shared with Python's `oechem` → one registry) but
**static** on Windows (its own statically-linked `liboechem` with a **separate**
registry from the Python `oechem` module's). So an integer tag assigned inside
`liboeio` does not map to the same name in Python, and vice versa. This is the
same split already fixed for the file-read path via
`_ReaderHandle::generic_data_pairs` + `Reader._reattach_cpp_data`.

For this feature the split is relevant in **both directions**, but **only** at
the Python↔static-`liboeio` boundary. Pure-C++ consumers (one registry) and all
shared builds are unaffected and take the direct path with **zero** bridge code.

### 6.2 Foundation: build-type gate

Reuse the existing import-time flag
`_NEEDS_DATA_REATTACH = (_build_info.OPENEYE_LIBRARY_TYPE != "SHARED")`. When
false (shared build), the Python wrappers call the SWIG C++ functions and return
directly — no enumeration, no bridge. Everything in §6.4–6.5 is skipped.

### 6.3 Phase 0 — prove what is necessary before building it

On a local static build (reuse the task-#63 reproduction), empirically confirm
which directions actually lose named data:

- **Deserialize** almost certainly loses it (same mechanism as the known
  file-read bug).
- **Serialize** is asserted but has **never been verified**.

This is a **validation gate, not an optional scope gate** — a weak or
unavailable static repro is *not* license to skip a bridge. For each direction:

- **If data loss is reproduced →** implement that direction's bridge (§6.4/§6.5)
  and add a static-gated regression test proving the bridge restores the data.
- **If data loss is *not* reproduced →** record the exact negative test result in
  the spec/PR and add a static-gated regression test that proves no bridge is
  needed for that direction (so a future OpenEye/registry change that reopens the
  gap fails loudly).

If the static repro cannot be produced at all, the serialize bridge is
implemented anyway (the accepted static-registry risk stands) and validated when
a static build is next available; it is never silently dropped.

### 6.4 Deserialize bridge (`from_bytes`/`from_string`, static only) — move, not copy

1. C++ `mol_from_bytes(mol, …)` calls `OEReadMolFromString` into the target mol
   **directly** — structure correct; named scalar data lands under *oeio's*
   registry integer `K`. No structural copy.
2. Python re-keys each `(name, value, K)` returned by the enumerator:
   `mol.SetData(name, value)` (Python tag), then `mol.DeleteData(K)` (drops the
   oeio-keyed copy). **Net: data present once, under Python's tag — no
   duplication**; only the handful of data items are touched.
3. **Enumerator surface.** The existing `generic_data_pairs` is a
   `_ReaderHandle` *instance method*, so the standalone `from_*` wrappers cannot
   reach it. Extract the enumeration into a **module-level SWIG free function**
   that takes a molecule and returns `(name, value, tag)` triples:

   ```
   oeio._scalar_generic_data(mol) -> list[(name, value, tag)]
   ```

   `from_bytes`/`from_string` call this triple-returning free function directly
   and use the `tag` for the delete-after-rekey move.

   **Backward-compatibility of the existing `Reader` path:**
   `_ReaderHandle.generic_data_pairs` **keeps its current 2-tuple contract**
   `(name, value)` by projecting the triples (dropping `tag`). `Reader.
   _reattach_cpp_data` therefore keeps unpacking 2-tuples and its current
   `SetData`-only (no-delete) behavior — unchanged, no break. Only the new
   `from_*` functions consume the 3-tuple form. This is the C++→Python rekey
   helper Codex flagged as missing.

### 6.5 Serialize bridge (`to_bytes`/`to_string`, static only) — fast no-data path + necessary temp

1. **Cheap peek:** does the molecule carry molecule-level scalar generic data?
   - **No → `OEWriteMolToString(mol)` directly. Zero bridge cost.** (Covers
     plain structures / SMILES caching even on static builds.)
   - **Yes → the temp path below.**
2. **Has-data path — a temp is provably required.** `OEWriteMolToString`
   resolves names from integer keys via *oeio's* registry; the caller's data is
   under *Python's* integers; we must not mutate the caller's molecule.
   Therefore correct output requires a *separate* molecule whose data is keyed
   under oeio's registry. The temp is built **without ever holding two copies of
   the data**: structural copy → **clear** its stale (py-keyed) generic data →
   **set** the Python-supplied `(name, value)` pairs under oeio's registry →
   write → discard. No transient duplication on any live molecule.
   - **Contract:** molecule-level **scalar** generic data (int/double/float/
     bool/string), matching the existing read-side contract. Non-scalar named
     data crossing the static boundary is explicitly out of contract and
     documented.
   - **Rejected default — OEB shuttle:** writing Python→OEB then C++ OEB→target
     preserves all data with no copy, but **double-converts the flagship
     OEB-bytes target**, destroying the 5.6× win on static. Retained in this
     spec only as a fallback should full non-scalar fidelity ever be required.
3. **Serialize-bridge surface.** The Python→C++ pair-passing helper Codex
   flagged as missing is defined explicitly. On static builds, the Python
   wrapper enumerates the caller molecule's scalar generic data **in Python's
   registry** (correct names) and hands the pairs to a dedicated SWIG entry
   point that builds and writes the oeio-keyed temp:

   ```
   oeio._mol_to_bytes_bridged(mol, names, values, fmt, flavor, gzip) -> bytes
   oeio._mol_to_string_bridged(mol, names, values, fmt, flavor)     -> str
   ```

   (`names`/`values` are parallel sequences of the scalar pairs; the C++ side
   performs the copy → clear-data → set-pairs → write from step 2.) The clean
   `mol_to_bytes(mol, …)` / `mol_to_string(mol, …)` entry points remain for C++
   consumers and for the shared-build Python path, which never touch the bridge.

### 6.6 Cost profile

| Path | Bridge cost |
|---|---|
| Shared build (any op) | none — direct C++ call |
| Static, no named data (either direction) | none — direct C++ call |
| Static deserialize with data | re-key N items (no copy) |
| Static serialize with data | one structural temp + set N items (no dup) |

### 6.7 Out of scope (noted): existing `Reader` duplication

The existing `Reader._reattach_cpp_data` does `SetData`-only, leaving an
oeio-keyed duplicate on every molecule on static reads. Applying the same
delete-after-rekey move there would remove that duplication, but it changes
existing tested behavior and is left as a **follow-up**, not part of this spec.

## 7. Error handling, options, edge cases

- **Format resolution:** string → `OEGetFileType`; unknown/undefined →
  `FormatError`. Guard with `OEIsWriteable(fmt)` (serialize) / `OEIsReadable(fmt)`
  (deserialize). A CUBE/FCHK or otherwise non-OEChem format → `FormatError` with
  a clear "not an OEChem string/bytes format" message.
- **`flavor`:** `None`/`0` → `OEGetDefaultIFlavor` / `OEGetDefaultOFlavor(fmt)`.
- **`gzip` lives only on the bytes functions.** OpenEye's gzip output is binary
  and SWIG maps C++ `std::string` → Python `str`, so gzipped bytes must not flow
  through a `str`. `to_string`/`from_string` are uncompressed text only; a
  gzipped SDF is `oeio.to_bytes(mol, "sdf", gzip=True)`.
- **Failure semantics:** return-style `from_*` raise `FormatError` when the
  OpenEye read returns false (malformed/empty input); fill-style return `False`.
- **Multi-record buffers:** only the first record is read (OpenEye semantics),
  documented; multi-record iteration is Capability B.
- **Type validation:** `mol_type` must be an `OEMolBase` subclass or `TypeError`.
- **Types in/out:** `to_bytes`→`bytes`, `from_bytes`←`bytes`; `to_string`→`str`,
  `from_string`←`str`.

## 8. Testing & validation

- **C++ unit tests** (`tests/cpp/test_serialize.cpp`): round-trip
  oeb/sdf/smi/mol2/pdb; single- and multi-conformer; PDB flavor; gzip (bytes);
  error cases (unknown format, CUBE/FCHK → `FormatError`, malformed input).
  **Write-dispatch tests:** a single-conformer `OEMol` preserves molecule-level
  title/SD data (must not go through the per-conformer path), and a genuine
  multi-conformer `OEMol` preserves all conformers.
- **Python tests** (`tests/python/test_serialize.py`): return- and fill-style;
  `mol_type` selection and default `OEMol`; `TypeError`; gzip on bytes;
  **byte-for-byte OEB `bytes` round-trip** (guards the binary SWIG boundary — a
  molecule → `to_bytes` → `from_bytes` yields an equal molecule, and the object
  returned is `bytes`, not `str`); **SD-tag / generic-data round-trip
  preservation** (the correctness crux), gated on build type like
  `tests/python/test_fchk.py`.
- **Phase 0 + static validation:** confirm on a local static build which
  directions lose named data, then verify the bridges restore it both ways.
  Shared-build parity throughout.
- **Benchmarks:** extend `benchmarks/python/bench_roundtrip.py` to confirm the
  ~5.6× OEB-bytes win over `openstring` survives the wrapper.

## 9. Sequencing

- **This spec: Capability A only** (single-molecule bytes/string, OEChem-native).
- **Capability B (future, separate spec):** many-molecule streaming from/to
  in-memory buffers and Python file-like objects; multi-record iteration;
  possible `istream` refactor of CUBE/FCHK parsers to support their buffers.

## 10. Versioning, docs, memory

- Bump `0.4.1 → 0.5.0` (new public API surface): `python/oeio/__init__.py`
  `__version__`/`__version_info__`, and any other version sources
  (`include/oeio/version.h`, `vrzn.toml`, `pyproject.toml` as applicable).
- `CHANGELOG.md` entry; `README.md` section covering `to_bytes`/`from_bytes`/
  `to_string`/`from_string` (+ `_into`).
- Update the `[[project_generic_data_tag_registry]]` memory post-implementation
  to record the serialize/deserialize bridges.
- No new standalone Markdown docs; the spec is not committed.

## 11. Open implementation-detail verifications (resolve during implementation)

- **Cheap scalar-data peek:** confirm the minimal API to detect molecule-level
  scalar generic data (e.g. `mol.GetDataIter()` emptiness / type check) for the
  serialize fast-path.
- **Temp construction without transient duplication:** confirm whether OpenEye
  offers a structure-only copy; if not, use copy → clear generic data → set
  from pairs (clearing before setting so two copies never coexist). Identify the
  bulk data-clear call (iterate `GetDataIter` + `DeleteData`, or a bulk API).
- **`OEReadMolFromBytes` return contract** across SWIG (bool vs consumed bytes)
  when wiring the fill-style Python path.

## 12. Files to touch

- New: `include/oeio/serialize.h`, `src/serialize.cpp`,
  `tests/cpp/test_serialize.cpp`, `tests/python/test_serialize.py`.
- Modified: `include/oeio/oeio.h` (umbrella include), `CMakeLists.txt` /
  `tests/cpp/CMakeLists.txt` (build wiring), `swig/oeio.i` (expose the clean
  functions; **binary-safe `PyBytes` typemaps/wrappers for the bytes functions**
  (§5.3); the module-level `_scalar_generic_data(mol)` free function with
  `_ReaderHandle.generic_data_pairs` forwarding to it; the
  `_mol_to_bytes_bridged`/`_mol_to_string_bridged` static-serialize entry
  points), `python/oeio/__init__.py` (public wrappers + gated bridges +
  `__version__`), `benchmarks/python/bench_roundtrip.py`, `CHANGELOG.md`,
  `README.md`.
