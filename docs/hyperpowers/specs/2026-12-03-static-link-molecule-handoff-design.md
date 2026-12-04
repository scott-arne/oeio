# Design: OEB Hand-off for Molecules on Static OpenEye Builds

- **Date:** 2026-12-03
- **Status:** Approved in brainstorming (pending spec review)
- **Scope:** Make molecule data cross correctly between oeio's C++ code and
  Python's `openeye.oechem` when `_oeio` links OpenEye statically (the Windows
  wheel), replace the three static-only workarounds with one mechanism, and
  add a local and a CI guard so static-build regressions are caught before a
  release tag.
- **Target version:** 0.7.2. The 0.7.0 and 0.7.1 tags exist on GitHub, but
  their release builds failed on Windows, so neither was published to PyPI.

## Decisions

- **Static builds hand molecules across as OEB bytes.** On a static link, C++
  code never reads or writes an `OEMol` or `OEGraphMol` that Python's OEChem
  created, and Python never reads or writes one that `_oeio`'s OEChem created
  (query molecules are the one exception, below). A read fills
  a molecule `_oeio` owns, encodes it as OEB with `_oeio`'s OEChem, and Python
  decodes the bytes with its own OEChem into the caller's molecule; a write and
  the serializers run the same hand-off in reverse. Each molecule then holds
  data under one tag registry only. Rejected: linking Windows shared against
  the OpenEye wheel's DLLs through generated import libraries (unverified: the
  SDK's Windows headers target static linking, exported data such as
  `OEThrow` may not link, and it can only be tried in Windows CI, so it has
  the highest schedule risk); extending the per-kind bridges (the smallest
  diff for today's failures, but every new data kind needs another bridge,
  which is how SD tags, conformer titles and the re-attach collision reached
  a release).
- **The hand-off replaces the static workarounds instead of joining them.**
  The scalar re-attach, the PDB-pair and MMCIF-block bridge, and the static
  branches of the in-memory serializers are removed. OEB carries everything
  they carried, and more (SD tags, conformer titles), and it carries
  non-UTF-8 bytes in PDB pairs byte-exact, which the bridge could only
  approximate through Python's text setters. Rejected: keeping the bridges as
  a fallback (two mechanisms for one problem, and the bridge's collision bug
  would stay reachable).
- **Shared builds are unchanged.** macOS, Linux and development builds keep
  today's zero-copy crossings; the hand-off runs only when
  `_build_info.OPENEYE_LIBRARY_TYPE` is not `"SHARED"`. The cost, about 20 us
  per molecule crossing, falls on Windows alone.
- **The caller's molecule kind travels with the bytes.** C++ sources and
  sinks dispatch on molecule type (`conf_test` applies only to `OEMol`; a
  single-conformer `OEMol` is written through the `OEMCMolBase` overload), so
  every hand-off names the kind of the caller's molecule (`OEMol` or
  `OEGraphMol`) and the C++ side builds a local molecule of that kind.
  Rejected: always handing off an `OEMol` (changes `OEGraphMol` reads and
  `conf_test`).
- **Query reads and query writes keep the direct crossing; the query
  serializers take the hand-off.** OEB does not carry query expressions:
  after an OEB round trip an `OEQMol` built from a SMARTS matches every test
  molecule. Reading into an `OEQMolBase` and `Writer.append` of one therefore
  cross as they do today, because the C++ source and sink build and write the
  query itself (`OEReadMolecule(ifs, OEQMolBase&)`,
  `OEWriteConstMolecule(ofs, const OEQMolBase&)`). On a static build those two
  paths carry the query, its atoms, bonds and title, but not generic data
  (SD tags, typed values): that stays a documented known limit of the Windows
  wheel. The in-memory serializers already write an `OEQMolBase` through the
  `OEMolBase` overload on every build (`src/serialize.cpp`, "OEWriteMolToString
  has no OEQMolBase overload"), so for them a query takes the `"graph"`
  hand-off and loses nothing a shared build keeps. Rejected: rejecting
  data-bearing query writes on static builds (breaks callers who never read
  that data back); building the query in Python from a handed-off graph
  molecule (cannot reproduce what `OEReadMolecule(ifs, OEQMolBase&)` builds
  for query formats). Plan-time probes (section 2) found that oeio's file
  paths carry no query expressions on any build, so the direct crossing is
  kept because it is today's path for queries, not for added fidelity; the
  query test checks the routing instead (section 4).
- **Static-build regressions are caught before a tag.** A local script runs
  the Python suite against a static build on macOS, and the Windows wheel job
  also runs on pull requests and pushes to master. Rejected: relying on the
  tag-triggered release build, which is where these bugs were first seen.

## 1. Summary

The Windows wheel links OpenEye statically, so `_oeio.pyd` carries its own
copy of OEChem and OESystem beside the one inside Python's `openeye` package.
OpenEye keys generic data (SD tags, titles stored as data, typed values, PDB
pairs) by integer tags from a per-copy registry, and the two copies assign
different integers to the same name. Today the SWIG layer passes the raw
`OEMolBase*` of a Python molecule to C++, so one molecule ends up holding data
keyed by both registries. This design hands molecules across as OEB bytes on
static builds, so each molecule is only ever touched by one OEChem copy.

## 2. Background (verified 2026-12-03)

- **Release evidence.** The v0.7.1 build passed on macOS and both Linux
  targets and failed seven Python tests on Windows:
  `test_fchk.py::TestFchkRead::test_typed_qm_scalars`, and in `test_oeio.py`
  `TestToBytesOEMolData::test_molecule_title_wins[oeb|sdf]`,
  `TestToBytesOEMolData::test_title_and_conformer_tag_survive[oeb|sdf]`,
  `TestWriteOEMolData::test_conformer_sd_data_survives_write[oeb]` and
  `TestWriteOEMolData::test_molecule_and_conformer_sd_data_are_both_written`.
- **Local reproduction.** `build-mmcif-static` (`-DOPENEYE_USE_SHARED=OFF`)
  on macOS reproduces the six `test_oeio.py` failures. `test_typed_qm_scalars`
  passes there because the tag integers that collide on Windows do not collide
  on macOS.
- **Mechanism.** After `oeio.read` of a one-record SDF (title `ethanol`, SD tag
  `foo=bar`) on the static build, Python sees the title but
  `OEGetSDData(..., "foo")` returns `""` for both an `OEGraphMol` and an
  `OEMol`'s conformer. The conformer's data map holds entries whose integers
  Python resolves to unrelated names: C++ free functions in the static OEChem
  (the SDF reader's `OESetSDData`) store under the static registry, while
  virtual methods on the Python-created molecule (conformer `SetTitle`) run
  Python's OEChem and store under Python's registry. Writing that `OEMol` to
  `.oeb` through oeio loses the title.
- **The fchk collision.** `Reader._reattach_cpp_data` re-attaches C++-set
  scalars only when `mol.HasData(name)` is false. On Windows, Python's integer
  for `Basis` equals the static registry's integer for `Total Energy`, so the
  energy blocks the re-attach of `Basis` and `GetData("Basis")` returns the
  energy. New tags registered by the 0.7 code shifted the static integers
  into this collision; v0.6.1 passed the same test on Windows.
- **Static serializers.** `to_bytes`/`to_string` on a static build call
  Python's `oechem.OEWriteMolToBytes` directly, so `detail::mcmol_for_write`
  (`src/oechem_handler.cpp`) does not apply: conformer SD tags are dropped and
  a differing molecule title does not win.
- **OEB fidelity (Python OEChem probe).** An OEB round trip keeps the
  molecule title, every conformer title, scalar generic data (float, int,
  string, bool), conformer and molecule SD tags, PDB data pairs, the MMCIF
  block, residue information and multiple conformers. It does not keep an
  `OEQMol`'s query expressions: a query parsed from
  `[#6;X4][C,N]=,:[O;H1]` matches one of seven test molecules before the
  round trip and all seven after it.
- **Query expressions and oeio's file paths (plan-time probe, shared
  build).** Reading SDF into an `OEQMol`, through oeio or through OEChem
  directly, gives a query with no atom expressions (OEChem warns "missing
  query atom expression" and the query matches everything). OEChem's own
  `OEWriteMolecule` of a SMARTS query to `.oeb` or `.sdf` drops the
  expressions too, so `Writer.append` of a query and an OEB-crossed query
  write the same records.
- **Atomless molecules and OEB (plan-time probe).** `OEReadMolFromBytes`
  and `OEReadMolecule` return `false` for an OEB molecule with no atoms, even
  though they decode its title and SD data. Shared builds write atomless
  molecules (`Writer.append` and `to_string` of a titled, atomless
  `OEGraphMol` write a 0-atom SDF record) and refuse to read them (oeio's SDF
  reader and `from_bytes` both treat them as failures).
- **What oeio itself attaches.** oeio's C++ code sets generic data in two
  places only: `src/fchk_reader.cpp` (typed scalars) and
  `src/structure/oemol_to.cpp` (PDB pairs and the MMCIF block). OEChem's own
  readers set titles, SD tags and PDB pairs.
- **Crossing points.** There are no SWIG directors; C++ never calls back into
  Python. Molecules cross only at `_ReaderHandle.next`, `next_grids`,
  `next_grid_tuple`, `_WriterHandle.append_mol`, `append_grids`, and the
  serializers `_mol_to_bytes`, `_mol_from_bytes`, `_mol_to_string`,
  `_mol_from_string` and their mmCIF token variants (`_mol_*_token`).
- **Cost.** An OEB encode plus decode of a 60-atom molecule takes about 20 us
  in Python OEChem; parsing the same molecule from SDF takes about 46 us.

## 3. Design

### 3.1 The gate

`_STATIC_LINK` replaces `_NEEDS_DATA_REATTACH` in the SWIG `%pythoncode`
block (`swig/oeio.i`), computed once at import exactly as today:
`_build_info.OPENEYE_LIBRARY_TYPE != "SHARED"`, and `True` when
`_build_info` cannot be imported. Every hand-off below runs only when it is
true; otherwise each method takes today's path unchanged.

### 3.2 Molecule kinds

The kind is a string, chosen in Python from the caller's molecule: `"mc"`
when it is an `oechem.OEMCMolBase`, and `"graph"` otherwise. The C++ side
builds an `OEChem::OEMol` or an `OEChem::OEGraphMol` from `_oeio`'s OEChem for
these. An unknown kind raises `ValueError` from the C++ function.

An `oechem.OEQMolBase` takes no read or write hand-off: on a static build,
`Reader` methods that fill one and `Writer.append` of one call today's direct
functions (`next`, `next_grids`, `append_mol`, `append_grids`), exactly as on
a shared build, with the limit the Decisions list states. The serializers
hand a query off as `"graph"`.

### 3.3 C++ hand-off functions (`swig/oeio.i`)

Each function touches only molecules built by `_oeio`'s OEChem. The OEB
payload crosses the SWIG boundary as `oeio::Bytes` through the existing
binary-safe typemaps (`swig/oeio.i`, `%typemap(in) const oeio::Bytes&` and
`%typemap(out) oeio::Bytes`).

- "Encode" is `bool OEChem::OEWriteMolToString(std::string& data,
  OEChem::OEFormat::OEB, false, mol)`, using the `const OEMCMolBase&`
  overload for an `OEMol` and the `const OEMolBase&` overload for an
  `OEGraphMol`; a `false` return is an encode failure.
- "Decode" is `OEChem::OEReadMolFromString(mol, OEChem::OEFormat::OEB, false,
  data)`, using the `OEMCMolBase&` overload for an `OEMol` and the
  `OEMolBase&` overload for an `OEGraphMol`; a `false` return is a decode
  failure.
- On the Python side the same pair is Python OEChem's
  `oechem.OEWriteMolToBytes(oechem.OEFormat_OEB, False, mol)` and
  `oechem.OEReadMolFromBytes(mol, oechem.OEFormat_OEB, False, data)`,
  which select the overload from the molecule's class. These are the
  no-flavor forms, matching the C++ calls above; a plan-time probe found the
  flavor-`0` forms accepted too and producing identical bytes.

- `_ReaderHandle.next_oeb(kind)`: read the next record into a local molecule
  through `source_->next(mol)`, encode it, return the bytes; return `None` at
  end of stream.
- `_ReaderHandle.next_grids_oeb(kind, grids)`: as `next_grids`, with a local
  molecule; return `(n, bytes)`, or `None` at end of stream. The grids are
  Python-owned `OEScalarGrid` objects, filled in place as today.
- `_ReaderHandle.next_grid_tuple_oeb(kind)`: as `next_grid_tuple`, returning
  `(bytes, grids)` or `None`.
- `_WriterHandle.append_oeb(data, kind)`: decode into a local molecule, then
  `sink_->write(mol)`, so `mcmol_for_write` dispatches exactly as on a shared
  build.
- `_WriterHandle.append_grids_oeb(data, kind, grids)`: decode, then
  `sink_->write(mol, grids)`.
- `_mol_to_bytes_oeb(data, kind, fmt, flavor, gzip)` and
  `_mol_to_string_oeb(data, kind, fmt, flavor)`: decode, then call the
  existing `mol_to_bytes` / `mol_to_string`.
- `_mol_from_bytes_oeb(kind, payload, fmt, flavor, gzip)` and
  `_mol_from_string_oeb(kind, payload, fmt, flavor)`: parse into a local
  molecule with the existing `mol_from_bytes` / `mol_from_string`, then
  encode; return the bytes, or `None` when parsing fails.
- The four mmCIF token serializers get the same pair of hand-off variants
  (`_mol_to_bytes_token_oeb`, `_mol_to_string_token_oeb`,
  `_mol_from_bytes_token_oeb`, `_mol_from_string_token_oeb`).

### 3.4 Python side

On a static build, each public method wraps its hand-off with Python's own
OEChem (a `Reader` filling an `OEQMolBase` and `Writer.append` of one take
the direct path instead, as 3.2 says):

- `Reader.__iter__`, `__next__`, `as_type(cls)` and `with_grids()` call the
  read hand-off with the kind of the molecule they would have filled and
  decode the bytes into a fresh molecule of that class.
- `Reader.read_into(mol, *grids)` decodes into the caller's own molecule, so
  buffer reuse and the caller's class are kept.
- `Writer.append(mol, *grids)` encodes `mol` with Python's OEChem, choosing
  the overload for its kind, and calls the write hand-off.
- `to_bytes`, `to_string`, `from_bytes`, `from_string`, `from_bytes_into` and
  `from_string_into` call the serializer hand-offs, for OEChem formats and for
  the mmCIF tokens alike, so a static build produces the same bytes as a
  shared one.

### 3.5 Removed

- `_ReaderHandle::generic_data_pairs` and `Reader._reattach_cpp_data`.
- The PDB/MMCIF bridge: C++ `_bridge_pdb_pairs`, `_bridge_mmcif_block`,
  `_bridge_apply`, `_bridge_clear`, `_oeio_bridge_utf8`, and Python
  `_reattach_structure_data`, `_write_bridged`, `_merge_kept_pairs`,
  `_oechem_text`, `_oechem_pairs`.
- The static branches of the six serializers in `python/oeio/__init__.py`.
- `tests/python/test_mmcif.py::TestStaticBridgeState`, which tests bridge
  internals that no longer exist, and the two `static_only` tests in
  `TestNonUtf8Bytes` (`test_colliding_latin1_pairs_never_write_removed_bytes`,
  `test_identical_latin1_pairs_keep_their_bytes_after_a_delete`), whose
  premise is the bridge's lossy copy: Python holding two different non-UTF-8
  bytes as the same U+FFFD text. After the hand-off, Python holds the bytes
  themselves on static builds too, as the comment above those tests says of
  shared builds. The behaviour they protected (non-UTF-8 bytes survive reads,
  edits and writes) stays covered by the other Latin-1 tests in the same
  file, which run in both lanes.

### 3.6 Errors

- Reader exceptions are unchanged: a source raises `FormatError` (or reports
  a record error) inside the hand-off before anything is encoded.
- A failed OEB encode or decode on either side raises
  `FormatError("oeio: static-build molecule hand-off failed")`. It signals an
  internal fault, never end of stream.
- An atomless molecule is not a decode failure. OEChem's OEB reader returns
  `false` for a molecule with no atoms even after decoding its title and data
  (and shared builds write such molecules), so a decode that returns `false`
  succeeds when the decoded molecule has no atoms and re-encodes, with the
  decoding side's OEChem, to exactly the bytes given.
- End of stream stays distinct: the read hand-offs return `None`.
- The serializer hand-offs keep today's error contract: an unwriteable or
  unreadable format raises `FormatError`, and a failed parse returns `False`
  from the `_into` forms and raises `FormatError` from the others.

## 4. Testing

- The seven failing tests are the regression tests. On the macOS static lane
  six fail before the fix and all seven pass after; the Windows CI job is the
  proof for `test_typed_qm_scalars`.
- New tests in `tests/python/test_oeio.py`, run in both lanes:
  - `read_into` into an `OEGraphMol` keeps the caller's object and class,
    with title and SD tags visible from Python.
  - Routing: reading an `OEMol` or `OEGraphMol` and appending one call the
    OEB hand-off functions on a static build and never on a shared one, and
    reading into or appending an `OEQMol` never calls them on either build.
    (A behavioural check is not possible: a query read from SDF or OEB has no
    atom expressions on any build, and OEChem's own `OEWriteMolecule` drops
    a SMARTS query's expressions when it writes `.sdf` or `.oeb`, so a
    direct and an OEB-crossed query give the same results.)
  - Writing an atomless molecule with a title and an SD tag to `.sdf`
    through `Writer.append` and `to_string` writes both, as shared builds
    do today.
  - A file read and written through oeio (`.sdf` to `.oeb` to `.sdf`) keeps
    the title and every SD tag.
- The hand-off functions are compiled into every build, so their contracts
  are tested in both lanes by calling them directly:
  - an unknown kind raises `ValueError` (read, write and serializer forms);
  - `_WriterHandle.append_oeb` and `_mol_to_bytes_oeb` given bytes that are
    not OEB raise `FormatError` with the hand-off message;
  - `next_oeb` returns `None` at end of stream and raises the source's
    `FormatError` on a malformed record (an fchk file with a bad atomic
    number, as `test_malformed_raises_format_error` uses);
  - `from_bytes` and `from_bytes_into` given unparseable SDF raise
    `FormatError` and return `False` respectively, on both lanes.
- Query molecules, in both lanes: `Writer.append(OEQMol)` to `.sdf` writes
  the query's atoms and title, and `from_bytes(to_bytes(q, "sdf"), "sdf")`
  gives back the query's atom count, bond count and title.
- The Latin-1 tests in `tests/python/test_mmcif.py` pass in both lanes
  without the bridge.
- The full shared pytest suite and the C++ GoogleTest suite stay green. The
  C++ library is unchanged; only the SWIG layer and the Python layer change.

## 5. Guards against static-build regressions

### 5.1 Local static lane

- `swig/CMakeLists.txt` gains a cache variable `OEIO_PYTHON_OUTPUT_DIR`
  (default `${CMAKE_SOURCE_DIR}/python/oeio`, today's value) passed as
  `PYTHON_OUTPUT_DIR`. A static build dir can then write its module into its
  own package directory instead of overwriting the shared build's
  `_oeio.so` and `_build_info.py` in `python/oeio/`.
- `scripts/test_static.sh` always runs an idempotent configure of
  `build-mmcif-static` with explicit arguments, so an existing build directory
  picks up the isolated output too: `-S . -B build-mmcif-static
  -DOPENEYE_USE_SHARED=OFF -DOEIO_BUILD_TESTS=OFF
  -DOEIO_PYTHON_OUTPUT_DIR=<repo>/build-mmcif-static/python/oeio
  -DPython3_EXECUTABLE=$PYTHON` plus `OPENEYE_ROOT` from the environment and
  any extra `CMAKE_ARGS` (for example FetchContent source directories). It
  builds the `oeio_python` target, copies the tracked `python/oeio/*.py`
  sources beside the static module, and runs `pytest tests/python` with
  `PYTHONPATH` set to `build-mmcif-static/python`. Before pytest it imports
  `oeio` from that path and fails unless `oeio._build_info.OPENEYE_LIBRARY_TYPE`
  is `STATIC` and the imported `oeio` and `oeio._oeio` files both lie under
  `build-mmcif-static/python/oeio`. It prints its usage when `OPENEYE_ROOT` or
  `PYTHON` is missing.

### 5.2 CI

- `.github/workflows/build-wheels.yml` triggers on `push` to `master`,
  `v*` tags and manual dispatch. It does not trigger on `pull_request`.
- `build-windows` has no condition and runs on every trigger. `build-linux`,
  `build-macos`, `collect-wheels` and `abi3-smoke` keep the tag-or-dispatch
  condition (`if: startsWith(github.ref, 'refs/tags/v') ||
  github.event_name == 'workflow_dispatch'`); `publish` stays tag-only.
- Pull requests are excluded because a pull request runs its own branch's
  copy of the workflow, and the Windows job holds GCP credentials. The plan's
  Task 5 correction to decision 6 records this change (2026-12-04).

## 6. Release

When the static lane passes locally and `build-windows` passes on master:
bump to 0.7.2 with `vrzn`, fold 0.7.1's CHANGELOG entry into a 0.7.2 entry
that states 0.7.0 and 0.7.1 were never published, lists the Windows fixes,
and records the query-molecule known limit of the Windows wheel,
tag `v0.7.2`, push, and watch the release run through `publish`.

## 7. Out of scope

- A shared OpenEye link on Windows (rejected above; it may be revisited if
  OpenEye documents a supported route).
- Faster static crossings (for example, reusing encode buffers). The cost is
  measured, small, and Windows-only.
- Python plugin handlers (for example, oemaestro), which open files in Python
  and never cross into C++.
