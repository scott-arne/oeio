# Static-Link Molecule Hand-off Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. A correction added during execution that alters one of the spec's decisions names it: `Correction (<date>), decision <N> (<title>):`.

**Spec:** docs/hyperpowers/specs/2026-12-03-static-link-molecule-handoff-design.md

**Goal:** On static OpenEye builds (the Windows wheel), molecules cross between oeio's C++ code and Python's `openeye.oechem` as OEB bytes, so SD tags, titles, typed values and PDB data arrive intact; the three static-only workarounds are removed; a local static test lane and a Windows CI job on every push guard against regressions.

**Architecture:** New C++ hand-off functions in `swig/oeio.i` build molecules with `_oeio`'s own OEChem (`HandoffMol`) and exchange them as OEB bytes. The Python layer (SWIG `%pythoncode` in `swig/oeio.i` and `python/oeio/__init__.py`) calls them only when `_STATIC_LINK` is true and decodes or encodes with Python's OEChem. Shared builds keep today's direct calls unchanged.

**Tech Stack:** C++17, OpenEye OEChem C++ SDK 2026.1, SWIG 4.5.1 (stable ABI), Python 3.11+, pytest, CMake (Unix Makefiles), GitHub Actions.

## Global Constraints

- The hand-off runs only when `_build_info.OPENEYE_LIBRARY_TYPE != "SHARED"` (`True` when `_build_info` cannot be imported). Shared builds keep today's zero-copy crossings, byte for byte.
- Kinds are the strings `"mc"` (caller's molecule is an `oechem.OEMCMolBase`) and `"graph"` (anything else). An unknown kind raises `ValueError`.
- `OEQMolBase` molecules take no read or write hand-off: `Reader` methods that fill one and `Writer.append` of one call today's direct functions on every build. The serializers hand a query off as `"graph"`.
- A failed OEB encode or decode raises `FormatError("oeio: static-build molecule hand-off failed")`. End of stream returns `None` from the read hand-offs, never an exception.
- Decode rule: OEChem's OEB reader returns `false` for an atomless molecule even after decoding its title and data. A decode that returns `false` succeeds when the decoded molecule has no atoms and re-encodes, with the decoding side's OEChem, to exactly the bytes given; otherwise it is a hand-off failure. (Probe: a titled atomless `OEGraphMol` decodes with `False` and re-encodes to identical bytes; `b"notoeb"` decodes with `False` to a blank molecule.)
- C++ OEB calls: encode with `bool OEChem::OEWriteMolToString(std::string& data, OEChem::OEFormat::OEB, false, mol)`, decode with `OEChem::OEReadMolFromString(mol, OEChem::OEFormat::OEB, false, data)`, using the `OEMCMolBase` overloads for `"mc"` and the `OEMolBase` overloads for `"graph"`. Python OEB calls: `oechem.OEWriteMolToBytes(oechem.OEFormat_OEB, False, mol)` and `oechem.OEReadMolFromBytes(mol, oechem.OEFormat_OEB, False, data)`.
- No tracked file may contain an absolute home-directory path. The build commands below use three environment variables the controller supplies in each dispatch: `OPENEYE_ROOT` (OpenEye C++ SDK root), `PYTHON` (interpreter with `openeye-toolkits` and `pytest`), and `CMAKE_ARGS` (extra configure arguments, the FetchContent source directories). Never write their values into a file.
- Never stage `examples/01-Introduction.ipynb` (it carries unrelated local edits). Never run `git add -A` or `git add .`; stage named paths only.
- Before every commit, run `git diff --cached | python3 ~/.claude/scripts/realval-scan.py` and expect `hits: 0`.
- Commit messages are plain conventional-commit lines with no trailers: no `Co-Authored-By`, no attribution of any kind.
- C++ naming: classes and methods `PascalCase`, free functions `lower_snake_case`, constants `CAPITAL_SNAKE_CASE`. Existing SWIG handle methods (`next`, `append_mol`) stay lower-case because Python calls them by those names; new handle methods follow them (`next_oeb`, `append_oeb`).
- Python docstrings are reStructuredText (`:param:`, `:returns:`, `:raises:`). Comments explain why, not what.
- Shared lane commands (run from the repository root you work in):
  - configure once if `build-mmcif/CMakeCache.txt` does not exist: `cmake -S . -B build-mmcif -DCMAKE_BUILD_TYPE=Release -DOPENEYE_ROOT="$OPENEYE_ROOT" -DPython3_EXECUTABLE="$PYTHON" -DOEIO_BUILD_TESTS=ON $CMAKE_ARGS`
  - build the module: `cmake --build build-mmcif --target oeio_python -j` (copies `_oeio.so`, `oeio.py`, `_build_info.py` into `python/oeio/`)
  - test: `PYTHONPATH="$PWD/python" "$PYTHON" -m pytest tests/python -q`
- Static lane command (after Task 1): `OPENEYE_ROOT="$OPENEYE_ROOT" PYTHON="$PYTHON" CMAKE_ARGS="$CMAKE_ARGS" scripts/test_static.sh -q` (extra arguments go to pytest).
- Static and shared builds take minutes; run them with a 600000 ms tool timeout.

- **Merge-expected files:** `README.md`

## Grounding

- `swig/oeio.i:457-474`: the `%exception` block mapping C++ exceptions to Python ones (new `HandoffKindError` catch goes before `std::exception`).
- `swig/oeio.i:589-613`: the binary-safe `oeio::Bytes` typemaps the OEB payloads use.
- `swig/oeio.i:634-676`: the `%inline` serializer entry points (`_mol_to_bytes`, `_mol_*_token`); the `_oeb` serializers follow their shape.
- `swig/oeio.i:772-811`: the SWIG-visible `_ReaderHandle`/`_WriterHandle` declarations; `swig/oeio.i:815-956`: their full C++ definitions.
- `swig/oeio.i:855-877`: `next_grid_tuple`, the pattern for returning a new `PyObject*` reference or `None`, with `Py_DECREF` on a throw.
- `swig/oeio.i:1013-1038`: `_WriterHandle.append` in `%extend` `%pythoncode`, the Python write entry point.
- `swig/oeio.i:1203-1360`: the `Reader` class; `read_into` (1281-1307) shows the docstring style and the grids return contract.
- `src/oechem_handler.cpp:46-59`: `detail::mcmol_for_write`, the write dispatch the hand-off must reach for `"mc"` molecules.
- `src/serialize.cpp:146-201`: `mol_to_string`/`mol_from_bytes` and their format checks, which the `_oeb` serializers call.
- `python/oeio/__init__.py:818-982`: the six serializers and their static branches.
- `tests/python/test_oeio.py:132-235`: `_sd_pairs`, `tagged_sdf` and the OEMol data tests (test shape and naming).
- `tests/python/test_cube.py:77-100`: grids `read_into` tests (grid fixtures and assertions).
- `tests/python/test_fchk.py:56-61`: `fchk_bad_z_file` raising `FormatError`.
- `tests/python/test_serialize.py:140-157`: `TestErrors`, the shape for serializer error tests.
- Shell scripts: `none: scripts/ holds only build_python.py; there is no existing shell script to mirror.`
- CI conditions: `.github/workflows/build-wheels.yml:493-498`: `publish`'s tag-only `if:` line, the form the new job conditions take.

---

### Task 1: Static test lane

**Risk tier:** standard — new script plus a CMake cache variable that changes where a build copies its module.

**Depends on:** none

**Files:**
- Modify: `swig/CMakeLists.txt:1-14`
- Create: `scripts/test_static.sh`
- Modify: `README.md` (sections "Running Tests" and "CMake Options")

**Interfaces:**
- Produces: CMake cache variable `OEIO_PYTHON_OUTPUT_DIR` (PATH, default `${CMAKE_SOURCE_DIR}/python/oeio`); script `scripts/test_static.sh [pytest args...]` reading `OPENEYE_ROOT`, `PYTHON`, `CMAKE_ARGS`, building into `build-mmcif-static` and running pytest against `build-mmcif-static/python/oeio`. Tasks 2-4 run their static lane with it.

- [ ] **Step 1: Add the output-directory cache variable**

Replace the whole of `swig/CMakeLists.txt` with:

```cmake
include(OpenEyeSWIG)

# Where the oeio_python target copies the module (_oeio, oeio.py and
# _build_info.py). The default is the package directory that the shared
# development build and editable installs use; scripts/test_static.sh points
# a static build at its own directory so it never overwrites that build.
set(OEIO_PYTHON_OUTPUT_DIR "${CMAKE_SOURCE_DIR}/python/oeio" CACHE PATH
    "Directory the oeio_python target copies the Python module into")

openeye_add_swig_module(
    NAME oeio
    SWIG_FILE oeio.i
    LINK_LIBS oeio
    PYTHON_OUTPUT_DIR ${OEIO_PYTHON_OUTPUT_DIR}
    STABLE_ABI ${OEIO_USE_STABLE_ABI}
    SWIG_FLAGS "-doxygen"
    EXPECTED_LIB_VARS
        OECHEM_LIBRARY OESYSTEM_LIBRARY OEPLATFORM_LIBRARY
        OEMATH_LIBRARY OEZSTD_LIBRARY
    INIT_PY ${CMAKE_SOURCE_DIR}/python/oeio/__init__.py
)
```

- [ ] **Step 2: Write the script**

Create `scripts/test_static.sh` with exactly this content, then `chmod +x scripts/test_static.sh`:

```bash
#!/usr/bin/env bash
# Run the Python test suite against a static OpenEye build of oeio.
#
# The Windows wheel links OpenEye statically, so _oeio carries its own OEChem
# beside the one in Python's openeye package. This lane reproduces that link
# on macOS or Linux in build-mmcif-static, with the module in its own package
# directory so the shared build's module in python/oeio is left alone.
set -euo pipefail

usage() {
    cat >&2 <<'EOF'
usage: OPENEYE_ROOT=<sdk> PYTHON=<python> [CMAKE_ARGS="..."] scripts/test_static.sh [pytest args...]

  OPENEYE_ROOT  OpenEye C++ SDK root (its static libraries are linked)
  PYTHON        interpreter with openeye-toolkits and pytest installed
  CMAKE_ARGS    extra configure arguments, e.g. FetchContent source directories
EOF
    exit 2
}

[[ -n "${OPENEYE_ROOT:-}" && -n "${PYTHON:-}" ]] || usage

repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
build="$repo/build-mmcif-static"
pkg="$build/python/oeio"

# Configure every time with explicit arguments, so an existing build
# directory also picks up the isolated output directory.
# shellcheck disable=SC2086  # CMAKE_ARGS is a word list by design
cmake -S "$repo" -B "$build" \
    -DCMAKE_BUILD_TYPE=Release \
    -DOPENEYE_ROOT="$OPENEYE_ROOT" \
    -DOPENEYE_USE_SHARED=OFF \
    -DOEIO_BUILD_TESTS=OFF \
    -DOEIO_PYTHON_OUTPUT_DIR="$pkg" \
    -DPython3_EXECUTABLE="$PYTHON" \
    ${CMAKE_ARGS:-}

# Makefiles rerun the POST_BUILD copy into $pkg only when the module relinks,
# so remove the built module to make the copy certain.
rm -f "$build"/swig/_oeio*.so
cmake --build "$build" --target oeio_python -j

# The tracked package sources sit beside the static module; the generated
# oeio.py and _build_info.py come from the build.
git -C "$repo" ls-files -z -- 'python/oeio/*.py' |
    while IFS= read -r -d '' src; do
        cp "$repo/$src" "$pkg/"
    done

PYTHONPATH="$build/python" "$PYTHON" - "$pkg" <<'EOF'
import os
import sys

import oeio
import oeio._oeio

pkg = os.path.realpath(sys.argv[1])
kind = oeio._build_info.OPENEYE_LIBRARY_TYPE
if kind != "STATIC":
    sys.exit(f"test_static.sh: expected a STATIC build, got {kind!r}")
for module in (oeio, oeio._oeio):
    where = os.path.dirname(os.path.realpath(module.__file__))
    if where != pkg:
        sys.exit(f"test_static.sh: {module.__name__} imported from {where}, not {pkg}")
print(f"test_static.sh: testing the static oeio in {pkg}")
EOF

cd "$repo"
PYTHONPATH="$build/python" exec "$PYTHON" -m pytest tests/python "$@"
```

- [ ] **Step 3: Check the usage message**

Run: `env -u OPENEYE_ROOT -u PYTHON scripts/test_static.sh; echo "exit=$?"`
Expected: the usage text on stderr and `exit=2`.

- [ ] **Step 4: Run the static lane on the unchanged code (RED baseline)**

Run: `OPENEYE_ROOT="$OPENEYE_ROOT" PYTHON="$PYTHON" CMAKE_ARGS="$CMAKE_ARGS" scripts/test_static.sh -q`
Expected: the line `test_static.sh: testing the static oeio in <repo>/build-mmcif-static/python/oeio`, then pytest reporting exactly these 6 failures and nothing else failing:
`test_oeio.py::TestWriteOEMolData::test_conformer_sd_data_survives_write[oeb]`,
`test_oeio.py::TestWriteOEMolData::test_molecule_and_conformer_sd_data_are_both_written`,
`test_oeio.py::TestToBytesOEMolData::test_title_and_conformer_tag_survive[oeb]`,
`test_oeio.py::TestToBytesOEMolData::test_title_and_conformer_tag_survive[sdf]`,
`test_oeio.py::TestToBytesOEMolData::test_molecule_title_wins[oeb]`,
`test_oeio.py::TestToBytesOEMolData::test_molecule_title_wins[sdf]`.
(`test_fchk.py::TestFchkRead::test_typed_qm_scalars` passes on macOS; its tag collision only happens on Windows.) A different failure set is a finding: report it rather than changing tests.

- [ ] **Step 5: Confirm the shared build is untouched and still green**

Run: `"$PYTHON" -c "import sys; sys.path.insert(0, 'python'); import oeio; print(oeio._build_info.OPENEYE_LIBRARY_TYPE)"`
Expected: `SHARED`.
Then rebuild and test the shared lane (Global Constraints commands). Expected: all tests pass (skips allowed).

- [ ] **Step 6: Document the lane**

In `README.md`, under `## Running Tests`, after the "Python tests:" code block, add:

````markdown
Python tests against a static OpenEye build, which is how the Windows wheel
links, on macOS or Linux:

```bash
OPENEYE_ROOT=/path/to/openeye/sdk PYTHON=/path/to/env/bin/python scripts/test_static.sh
```

The script configures and builds `build-mmcif-static` with
`OPENEYE_USE_SHARED=OFF`, puts the module in `build-mmcif-static/python/oeio`
so the shared build in `python/oeio` is left alone, and runs
`pytest tests/python` against it. Extra configure arguments go in
`CMAKE_ARGS`; arguments to the script go to pytest.
````

In the `## CMake Options` table, add a last row:

```markdown
| `OEIO_PYTHON_OUTPUT_DIR` | `python/oeio` | Directory the Python module is copied into |
```

- [ ] **Step 7: Commit**

```bash
git add swig/CMakeLists.txt scripts/test_static.sh README.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "test: add a static OpenEye test lane"
```

---

### Task 2: C++ hand-off functions

**Risk tier:** standard — new C++ entry points in the SWIG layer and a new exception mapping; nothing calls them yet.

**Depends on:** Task 1

**Files:**
- Modify: `swig/oeio.i` (the `%exception` block at 457-474; a new `%{ %}` block after line 613; the `%inline` block at 634-676; the handle declarations at 772-811 and definitions at 815-956)
- Create: `tests/python/test_handoff.py`

**Interfaces:**
- Consumes: `scripts/test_static.sh` (Task 1).
- Produces (all in the SWIG module `oeio.oeio`):
  - `_ReaderHandle.next_oeb(kind: str) -> bytes | None`
  - `_ReaderHandle.next_grids_oeb(kind: str, grids: list[OEScalarGrid]) -> tuple[int, bytes] | None`
  - `_ReaderHandle.next_grid_tuple_oeb(kind: str) -> tuple[bytes, tuple[OEScalarGrid, ...]] | None`
  - `_WriterHandle.append_oeb(data: bytes, kind: str) -> bool`
  - `_WriterHandle.append_grids_oeb(data: bytes, kind: str, grids: list[OEScalarGrid]) -> bool`
  - `_mol_to_bytes_oeb(data: bytes, kind: str, fmt: int, flavor: int, gzip: bool) -> bytes`
  - `_mol_to_string_oeb(data: bytes, kind: str, fmt: int, flavor: int) -> str`
  - `_mol_to_bytes_token_oeb(data: bytes, kind: str, fmt: str, flavor: int, gzip: bool) -> bytes`
  - `_mol_to_string_token_oeb(data: bytes, kind: str, fmt: str, flavor: int) -> str`
  - `_mol_from_bytes_oeb(kind: str, payload: bytes, fmt: int, flavor: int, gzip: bool) -> bytes | None`
  - `_mol_from_string_oeb(kind: str, payload: str, fmt: int, flavor: int) -> bytes | None`
  - `_mol_from_bytes_token_oeb(kind: str, payload: bytes, fmt: str, flavor: int, gzip: bool) -> bytes | None`
  - `_mol_from_string_token_oeb(kind: str, payload: str, fmt: str, flavor: int) -> bytes | None`
  - Unknown kind: `ValueError` (C++ `oeio::HandoffKindError`). Bad OEB: `oeio.FormatError("oeio: static-build molecule hand-off failed")`.

**Mirror:** `swig/oeio.i:855-877` (`next_grid_tuple`: new-reference `PyObject*` returns and `Py_DECREF` on a throw); `tests/python/test_cube.py:77-100` (grid test shape).

- [ ] **Step 1: Write the failing contract tests**

Create `tests/python/test_handoff.py`:

```python
"""Contracts of the static-build molecule hand-off functions.

The hand-off functions are compiled into every build, so these tests run on
shared and static builds alike; ``scripts/test_static.sh`` runs the static
lane.
"""

import pytest
from openeye import oechem, oegrid

import oeio
from oeio import oeio as swig

HANDOFF_FAILED = "oeio: static-build molecule hand-off failed"

TINY_PDB = (
    "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N\n"
    "END\n"
)


def _encode(mol):
    return oechem.OEWriteMolToBytes(oechem.OEFormat_OEB, False, mol)


def _decode(data, cls):
    mol = cls()
    assert oechem.OEReadMolFromBytes(mol, oechem.OEFormat_OEB, False, data)
    return mol


def _tagged_sdf(tmp_path):
    """Write a one-record SDF titled ethanol with SD tag foo=bar."""
    path = str(tmp_path / "tagged.sdf")
    mol = oechem.OEGraphMol()
    oechem.OESmilesToMol(mol, "CCO")
    mol.SetTitle("ethanol")
    oechem.OESetSDData(mol, "foo", "bar")
    ofs = oechem.oemolostream(path)
    oechem.OEWriteMolecule(ofs, mol)
    ofs.close()
    return path


def _tagged_graph():
    mol = oechem.OEGraphMol()
    oechem.OESmilesToMol(mol, "CCO")
    mol.SetTitle("ethanol")
    oechem.OESetSDData(mol, "foo", "bar")
    return mol


class TestReadHandoff:
    @pytest.mark.parametrize("kind, cls", [("mc", oechem.OEMol), ("graph", oechem.OEGraphMol)])
    def test_next_oeb_carries_title_and_sd_data(self, tmp_path, kind, cls):
        reader = oeio.read(_tagged_sdf(tmp_path))
        mol = _decode(reader._handle.next_oeb(kind), cls)
        assert mol.GetTitle() == "ethanol"
        # An SDF read into an OEMol puts each record's SD tags on the conformer.
        holder = mol.GetActive() if kind == "mc" else mol
        assert oechem.OEGetSDData(holder, "foo") == "bar"

    def test_next_oeb_mc_keeps_every_conformer(self, multiconf_oeb):
        reader = oeio.read(multiconf_oeb)
        mol = _decode(reader._handle.next_oeb("mc"), oechem.OEMol)
        assert (mol.GetTitle(), mol.NumConfs()) == ("ethanol_mc", 3)

    def test_next_oeb_returns_none_at_end_of_stream(self, tmp_path):
        reader = oeio.read(_tagged_sdf(tmp_path))
        assert reader._handle.next_oeb("graph") is not None
        assert reader._handle.next_oeb("graph") is None

    def test_next_oeb_raises_the_source_format_error(self, fchk_bad_z_file):
        reader = oeio.read(fchk_bad_z_file)
        with pytest.raises(oeio.FormatError):
            reader._handle.next_oeb("mc")

    def test_unknown_kind_raises_value_error_without_reading(self, tmp_path):
        reader = oeio.read(_tagged_sdf(tmp_path))
        with pytest.raises(ValueError, match="unknown molecule kind"):
            reader._handle.next_oeb("query")
        assert reader._handle.next_oeb("graph") is not None

    def test_next_grids_oeb_fills_grids_and_reports_n(self, mo_cube_file):
        reader = oeio.read(mo_cube_file)
        g0 = oegrid.OEScalarGrid()
        n, data = reader._handle.next_grids_oeb("mc", [g0])
        assert n == 3
        assert g0.GetValues()[0] == 0.0
        assert _decode(data, oechem.OEMol).NumAtoms() > 0
        assert reader._handle.next_grids_oeb("mc", [g0]) is None

    def test_next_grid_tuple_oeb_returns_bytes_and_grids(self, mo_cube_file):
        reader = oeio.read(mo_cube_file)
        data, grids = reader._handle.next_grid_tuple_oeb("mc")
        assert len(grids) == 3
        assert grids[2].GetValues()[1] == 12.0
        assert _decode(data, oechem.OEMol).NumAtoms() > 0
        assert reader._handle.next_grid_tuple_oeb("mc") is None


class TestWriteHandoff:
    @pytest.mark.parametrize("kind", ["mc", "graph"])
    def test_append_oeb_writes_title_and_sd_data(self, tmp_path, kind):
        mol = oechem.OEMol(_tagged_graph()) if kind == "mc" else _tagged_graph()
        path = str(tmp_path / "out.sdf")
        with oeio.write(path) as writer:
            assert writer.append_oeb(_encode(mol), kind) is True
        with oechem.oemolistream(path) as ifs:
            back = next(iter(ifs.GetOEGraphMols()))
        assert (back.GetTitle(), oechem.OEGetSDData(back, "foo")) == ("ethanol", "bar")

    def test_append_oeb_mc_keeps_every_conformer_and_its_data(self, tmp_path):
        # Built in Python, not read through oeio, so only Python's OEChem has
        # touched it before the hand-off.
        mol = oechem.OEMol()
        oechem.OESmilesToMol(mol, "CCO")
        coords = oechem.OEFloatArray(mol.NumAtoms() * 3)
        mol.GetCoords(coords)
        mol.NewConf(coords)
        mol.NewConf(coords)
        for i, conf in enumerate(mol.GetConfs()):
            conf.SetTitle(f"conf{i}")
            oechem.OESetSDData(conf, "index", str(i))
        out = str(tmp_path / "out.oeb")
        with oeio.write(out) as writer:
            assert writer.append_oeb(_encode(mol), "mc") is True
        with oechem.oemolistream(out) as ifs:
            back = oechem.OEMol()
            assert oechem.OEReadMolecule(ifs, back)
        assert [(c.GetTitle(), oechem.OEGetSDData(c, "index")) for c in back.GetConfs()] == [
            ("conf0", "0"), ("conf1", "1"), ("conf2", "2")]

    def test_append_oeb_rejects_bytes_that_are_not_oeb(self, tmp_path):
        with oeio.write(str(tmp_path / "out.sdf")) as writer:
            with pytest.raises(oeio.FormatError, match=HANDOFF_FAILED):
                writer.append_oeb(b"not oeb", "graph")

    def test_append_oeb_unknown_kind_raises_value_error(self, tmp_path):
        with oeio.write(str(tmp_path / "out.sdf")) as writer:
            with pytest.raises(ValueError, match="unknown molecule kind"):
                writer.append_oeb(_encode(_tagged_graph()), "query")

    def test_append_grids_oeb_writes_a_cube(self, mo_cube_file, tmp_path):
        with oeio.read(mo_cube_file) as reader:
            mol, grids = next(iter(reader.with_grids()))
        out = str(tmp_path / "out.cube")
        with oeio.write(out) as writer:
            assert writer.append_grids_oeb(_encode(mol), "mc", list(grids)) is True
        with oeio.read(out) as reader:
            _, back = next(iter(reader.with_grids()))
        assert len(back) == 3
        assert back[2].GetValues()[1] == 12.0


class TestSerializerHandoff:
    def test_to_bytes_oeb_writes_title_and_sd_data(self):
        sdf = swig._mol_to_bytes_oeb(_encode(_tagged_graph()), "graph",
                                     oechem.OEFormat_SDF, 0, False)
        back = oechem.OEGraphMol()
        assert oechem.OEReadMolFromBytes(back, oechem.OEFormat_SDF, False, sdf)
        assert (back.GetTitle(), oechem.OEGetSDData(back, "foo")) == ("ethanol", "bar")

    def test_to_string_oeb_writes_an_atomless_molecule(self):
        mol = oechem.OEGraphMol()
        mol.SetTitle("x")
        oechem.OESetSDData(mol, "k", "v")
        text = swig._mol_to_string_oeb(_encode(mol), "graph", oechem.OEFormat_SDF, 0)
        assert text.splitlines()[0] == "x"
        assert "<k>\nv\n" in text

    def test_to_bytes_oeb_rejects_bytes_that_are_not_oeb(self):
        with pytest.raises(oeio.FormatError, match=HANDOFF_FAILED):
            swig._mol_to_bytes_oeb(b"not oeb", "graph", oechem.OEFormat_SDF, 0, False)

    def test_from_bytes_oeb_parses_and_returns_oeb(self):
        sdf = oechem.OEWriteMolToBytes(oechem.OEFormat_SDF, False, _tagged_graph())
        mol = _decode(swig._mol_from_bytes_oeb("graph", sdf, oechem.OEFormat_SDF, 0, False),
                      oechem.OEGraphMol)
        assert (mol.GetTitle(), oechem.OEGetSDData(mol, "foo")) == ("ethanol", "bar")

    def test_from_bytes_oeb_returns_none_when_parsing_fails(self):
        assert swig._mol_from_bytes_oeb("graph", b"not a molecule",
                                        oechem.OEFormat_SDF, 0, False) is None

    def test_from_string_oeb_parses_smiles(self):
        mol = _decode(swig._mol_from_string_oeb("mc", "CCO ethanol", oechem.OEFormat_SMI, 0),
                      oechem.OEMol)
        assert (mol.NumAtoms(), mol.GetTitle()) == (3, "ethanol")

    def test_token_forms_round_trip_mmcif(self):
        pdb = oechem.OEGraphMol()
        assert oechem.OEReadMolFromString(pdb, oechem.OEFormat_PDB, False, TINY_PDB)
        text = swig._mol_to_string_token_oeb(_encode(pdb), "graph", "cif", 0)
        assert "_atom_site" in text
        mol = _decode(swig._mol_from_string_token_oeb("graph", text, "cif", 0),
                      oechem.OEGraphMol)
        assert mol.NumAtoms() == 1
        data = swig._mol_to_bytes_token_oeb(_encode(pdb), "graph", "cif", 0, True)
        mol = _decode(swig._mol_from_bytes_token_oeb("graph", data, "cif", 0, True),
                      oechem.OEGraphMol)
        assert mol.NumAtoms() == 1

    @pytest.mark.parametrize("call", [
        lambda: swig._mol_to_bytes_oeb(b"", "query", oechem.OEFormat_SDF, 0, False),
        lambda: swig._mol_to_string_oeb(b"", "query", oechem.OEFormat_SDF, 0),
        lambda: swig._mol_from_bytes_oeb("query", b"", oechem.OEFormat_SDF, 0, False),
        lambda: swig._mol_from_string_oeb("query", "", oechem.OEFormat_SMI, 0),
        lambda: swig._mol_to_bytes_token_oeb(b"", "query", "cif", 0, False),
        lambda: swig._mol_from_string_token_oeb("query", "", "cif", 0),
    ])
    def test_unknown_kind_raises_value_error(self, call):
        with pytest.raises(ValueError, match="unknown molecule kind"):
            call()
```

- [ ] **Step 2: Run the tests on the shared lane to see them fail**

Run: `PYTHONPATH="$PWD/python" "$PYTHON" -m pytest tests/python/test_handoff.py -q`
Expected: every test fails with `AttributeError` (no `next_oeb`, `append_oeb` or `_mol_*_oeb` yet).

- [ ] **Step 3: Map `HandoffKindError` to `ValueError`**

In the `%exception` block (`swig/oeio.i:457-474`), insert these two lines immediately before `    } catch (const std::exception& e) {`:

```cpp
    } catch (const oeio::HandoffKindError& e) {
        SWIG_exception(SWIG_ValueError, e.what());
```

- [ ] **Step 4: Add `HandoffMol`**

Immediately after the line `%typemap(freearg) const oeio::Bytes& "";` (`swig/oeio.i:613`), insert:

```cpp
%{
#include <optional>

namespace oeio {

/// \brief Raised for a hand-off kind other than "mc" or "graph".
///
/// %exception maps it to ValueError; every other std::invalid_argument keeps
/// its RuntimeError mapping.
class HandoffKindError : public std::invalid_argument {
public:
    using std::invalid_argument::invalid_argument;
};

namespace {

const char* const HANDOFF_FAILED = "oeio: static-build molecule hand-off failed";

/// \brief A molecule owned by this module's OEChem, for the static-build
/// hand-off.
///
/// On a static OpenEye link, _oeio and Python's openeye.oechem are separate
/// OEChem copies whose tag registries give the same name different integers,
/// so a molecule touched by both holds data neither side can find. The
/// hand-off keeps each molecule on one side: C++ reads into or writes from a
/// HandoffMol, and the molecule crosses the boundary as OEB bytes. The kind
/// names the caller's molecule class: "mc" builds an OEMol, so the sources'
/// and sinks' OEMCMolBase dispatch (conf_test, conformer titles and data)
/// runs as it does for a Python OEMol on a shared build; "graph" builds an
/// OEGraphMol.
class HandoffMol {
public:
    explicit HandoffMol(const std::string& kind) {
        if (kind == "mc") {
            mc_.emplace();
        } else if (kind == "graph") {
            graph_.emplace();
        } else {
            throw HandoffKindError("oeio: unknown molecule kind '" + kind +
                                   "' (expected \"mc\" or \"graph\")");
        }
    }

    /// \brief The molecule, for sources, sinks and serializers.
    ///
    /// For "mc" this is the OEMCMolBase itself seen through its OEMolBase
    /// base, the same object a Python OEMol hands over on a shared build:
    /// sources and sinks dynamic_cast it back to OEMCMolBase, so conformers
    /// and their titles and data are kept.
    OEChem::OEMolBase& Mol() {
        if (mc_) return static_cast<OEChem::OEMolBase&>(mc_->MCMol());
        return graph_->SCMol();
    }

    /// \brief Encode the molecule as OEB.
    /// \throws FormatError When OEChem cannot encode it.
    std::string Encode() const {
        std::string data;
        const bool ok =
            mc_ ? OEChem::OEWriteMolToString(data, OEChem::OEFormat::OEB, false, mc_->MCMol())
                : OEChem::OEWriteMolToString(data, OEChem::OEFormat::OEB, false, graph_->SCMol());
        if (!ok) throw FormatError(HANDOFF_FAILED);
        return data;
    }

    /// \brief Replace the molecule with one decoded from OEB.
    /// \throws FormatError When `data` is not an OEB molecule.
    void Decode(const std::string& data) {
        const bool ok =
            mc_ ? OEChem::OEReadMolFromString(mc_->MCMol(), OEChem::OEFormat::OEB, false, data)
                : OEChem::OEReadMolFromString(graph_->SCMol(), OEChem::OEFormat::OEB, false, data);
        if (ok) return;
        // OEChem reports an atomless molecule as a failed read even after
        // decoding its title and data, and shared builds write such
        // molecules, so accept one that re-encodes to exactly these bytes.
        if (Mol().NumAtoms() == 0 && Encode() == data) return;
        throw FormatError(HANDOFF_FAILED);
    }

private:
    std::optional<OEChem::OEMol> mc_;
    std::optional<OEChem::OEGraphMol> graph_;
};

/// \brief New reference to a Python bytes object holding `data`.
PyObject* handoff_bytes(const std::string& data) {
    return PyBytes_FromStringAndSize(data.data(), static_cast<Py_ssize_t>(data.size()));
}

}  // namespace
}  // namespace oeio
%}
```

- [ ] **Step 5: Add the serializer hand-offs**

In the `%inline` block, immediately after `_mol_from_bytes_token` (the function ending at `swig/oeio.i:676`) and before the comment `// --- static-build bridge for PDB data pairs and the MMCIF block ---`, insert:

```cpp
// --- static-build hand-off serializers (see HandoffMol): the molecule crosses
// as OEB bytes, so each OEChem copy only touches molecules it built. The
// parsing forms return the parsed molecule as OEB bytes, or None when parsing
// fails.
Bytes _mol_to_bytes_oeb(const Bytes& data, const std::string& kind, unsigned fmt,
                        unsigned flavor, bool gzip) {
    HandoffMol local(kind);
    local.Decode(data);
    return mol_to_bytes(local.Mol(), fmt, flavor, gzip);
}
std::string _mol_to_string_oeb(const Bytes& data, const std::string& kind, unsigned fmt,
                               unsigned flavor) {
    HandoffMol local(kind);
    local.Decode(data);
    return mol_to_string(local.Mol(), fmt, flavor);
}
Bytes _mol_to_bytes_token_oeb(const Bytes& data, const std::string& kind,
                              const std::string& fmt, unsigned flavor, bool gzip) {
    HandoffMol local(kind);
    local.Decode(data);
    return mol_to_bytes(local.Mol(), fmt, flavor, gzip);
}
std::string _mol_to_string_token_oeb(const Bytes& data, const std::string& kind,
                                     const std::string& fmt, unsigned flavor) {
    HandoffMol local(kind);
    local.Decode(data);
    return mol_to_string(local.Mol(), fmt, flavor);
}
PyObject* _mol_from_bytes_oeb(const std::string& kind, const Bytes& payload, unsigned fmt,
                              unsigned flavor, bool gzip) {
    HandoffMol local(kind);
    if (!mol_from_bytes(local.Mol(), payload, fmt, flavor, gzip)) Py_RETURN_NONE;
    return handoff_bytes(local.Encode());
}
PyObject* _mol_from_string_oeb(const std::string& kind, const std::string& payload,
                               unsigned fmt, unsigned flavor) {
    HandoffMol local(kind);
    if (!mol_from_string(local.Mol(), payload, fmt, flavor)) Py_RETURN_NONE;
    return handoff_bytes(local.Encode());
}
PyObject* _mol_from_bytes_token_oeb(const std::string& kind, const Bytes& payload,
                                    const std::string& fmt, unsigned flavor, bool gzip) {
    HandoffMol local(kind);
    if (!mol_from_bytes(local.Mol(), payload, fmt, flavor, gzip)) Py_RETURN_NONE;
    return handoff_bytes(local.Encode());
}
PyObject* _mol_from_string_token_oeb(const std::string& kind, const std::string& payload,
                                     const std::string& fmt, unsigned flavor) {
    HandoffMol local(kind);
    if (!mol_from_string(local.Mol(), payload, fmt, flavor)) Py_RETURN_NONE;
    return handoff_bytes(local.Encode());
}
```

- [ ] **Step 6: Declare the handle hand-offs for SWIG**

In the SWIG-visible `class _ReaderHandle` (`swig/oeio.i:773-792`), immediately after the declaration `PyObject* next_grid_tuple(OEChem::OEMolBase& mol);`, insert:

```cpp
    // Static-build hand-off (see HandoffMol): read the next record into a
    // molecule of `kind` ("mc" or "graph") owned by this module's OEChem and
    // return it as OEB bytes, or None at end of stream.
    PyObject* next_oeb(const std::string& kind);
    // As next_grids, for the hand-off: returns (n, bytes), or None at EOF.
    PyObject* next_grids_oeb(const std::string& kind,
                             const std::vector<OESystem::OEScalarGrid*>& grids);
    // As next_grid_tuple, for the hand-off: returns (bytes, grids), or None.
    PyObject* next_grid_tuple_oeb(const std::string& kind);
```

In the SWIG-visible `class _WriterHandle` (`swig/oeio.i:794-806`), immediately after the declaration of `append_grids`, insert:

```cpp
    // Static-build hand-off (see HandoffMol): decode OEB bytes made by
    // Python's OEChem into a molecule of `kind` owned by this module's
    // OEChem, then write it as append_mol / append_grids would.
    bool append_oeb(const Bytes& data, const std::string& kind);
    bool append_grids_oeb(const Bytes& data, const std::string& kind,
                          const std::vector<const OESystem::OEScalarGrid*>& grids);
```

- [ ] **Step 7: Define the handle hand-offs**

In the full C++ `class _ReaderHandle` definition, immediately after the closing brace of `next_grid_tuple` (`swig/oeio.i:877`), insert:

```cpp
    /// Hand-off read: the next record as OEB bytes, or None at end of stream.
    PyObject* next_oeb(const std::string& kind) {
        HandoffMol local(kind);
        if (!next(local.Mol())) Py_RETURN_NONE;
        return handoff_bytes(local.Encode());
    }

    /// Hand-off read with caller-owned grids: (n, bytes), or None at EOF.
    PyObject* next_grids_oeb(const std::string& kind,
                             const std::vector<OESystem::OEScalarGrid*>& grids) {
        HandoffMol local(kind);
        const int n = next_grids(local.Mol(), grids);
        if (n < 0) Py_RETURN_NONE;
        PyObject* data = handoff_bytes(local.Encode());
        if (!data) return NULL;
        return Py_BuildValue("(iN)", n, data);
    }

    /// Hand-off read with all grids: (bytes, grids), or None at EOF.
    PyObject* next_grid_tuple_oeb(const std::string& kind) {
        HandoffMol local(kind);
        PyObject* grids = next_grid_tuple(local.Mol());
        if (grids == NULL || grids == Py_None) return grids;
        PyObject* data = NULL;
        try {
            data = handoff_bytes(local.Encode());
        } catch (...) {
            Py_DECREF(grids);
            throw;
        }
        if (!data) {
            Py_DECREF(grids);
            return NULL;
        }
        return Py_BuildValue("(NN)", data, grids);
    }
```

In the full C++ `class _WriterHandle` definition, immediately after the `append_grids` member function, insert:

```cpp
    bool append_oeb(const Bytes& data, const std::string& kind) {
        HandoffMol local(kind);
        local.Decode(data);
        return append_mol(local.Mol());
    }

    bool append_grids_oeb(const Bytes& data, const std::string& kind,
                          const std::vector<const OESystem::OEScalarGrid*>& grids) {
        HandoffMol local(kind);
        local.Decode(data);
        return append_grids(local.Mol(), grids);
    }
```

- [ ] **Step 8: Build and run the contract tests on the shared lane**

Run: `cmake --build build-mmcif --target oeio_python -j`
Expected: builds without errors or new warnings from `oeioPYTHON_wrap.cxx`.
Run: `PYTHONPATH="$PWD/python" "$PYTHON" -m pytest tests/python/test_handoff.py -q`
Expected: all pass.

- [ ] **Step 9: Run both full lanes**

Run the shared lane test command (Global Constraints). Expected: all pass.
Run the static lane (Global Constraints). Expected: `test_handoff.py` passes in full; the only failures are the 6 Task 1 baseline failures.

- [ ] **Step 10: Commit**

```bash
git add swig/oeio.i tests/python/test_handoff.py
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "feat: add OEB hand-off functions for static OpenEye builds"
```

---

### Task 3: Reader and Writer hand-off

**Risk tier:** standard — rewires the Python read and write paths on static builds and removes the scalar re-attach.

**Depends on:** Task 2

**Files:**
- Modify: `swig/oeio.i` (`%pythoncode` gate at 1058-1077; `_reattach_structure_data` docstring and `_write_bridged` gate; `_WriterHandle.append` at 1022-1038; `Reader` at 1203-1360; `generic_data_pairs` declaration at 784-789 and definition at 879-922)
- Modify: `python/oeio/__init__.py` (imports at 551-586; `_NEEDS_DATA_REATTACH` uses in the serializers)
- Modify: `tests/python/test_oeio.py` (new classes after `TestToBytesOEMolData`, before `TestConfig`)
- Modify: `tests/python/test_handoff.py` (append `TestPythonDecode`)
- Modify: `tests/python/test_mmcif.py` (`_STATIC` at 177; the two `static_only` tests and `_colliding_remarks_pdb`)

**Interfaces:**
- Consumes: Task 2's `next_oeb`, `next_grids_oeb`, `next_grid_tuple_oeb`, `append_oeb`, `append_grids_oeb`.
- Produces (module `oeio.oeio`): `_STATIC_LINK: bool`, `_HANDOFF_FAILED: str`, `_handoff_kind(mol) -> str`, `_crosses_as_oeb(mol) -> bool`, `_encode_oeb(mol) -> bytes`, `_decode_oeb(mol, data: bytes) -> None` (raises `FormatError`). Task 4 imports `_STATIC_LINK`, `_handoff_kind`, `_encode_oeb`, `_decode_oeb` into `python/oeio/__init__.py`. `_NEEDS_DATA_REATTACH` and `_needs_data_reattach` no longer exist after this task.

**Mirror:** `tests/python/test_oeio.py:155-213` (`TestWriteOEMolData`: read, append, check with `_sd_pairs`).

- [ ] **Step 1: Write the failing tests**

In `tests/python/test_oeio.py`, insert after the `TestToBytesOEMolData` class and before `class TestConfig:`:

```python
class TestReadWriteKinds:
    """Each molecule kind keeps its data through oeio on shared and static builds."""

    def test_read_into_graphmol_keeps_class_title_and_tags(self, tagged_sdf):
        import oeio

        mol = oechem.OEGraphMol()
        with oeio.read(tagged_sdf) as reader:
            assert reader.read_into(mol) is True
        assert type(mol) is oechem.OEGraphMol
        assert (mol.GetTitle(), oechem.OEGetSDData(mol, "foo")) == ("ethanol", "bar")

    def test_sdf_to_oeb_to_sdf_keeps_title_and_every_tag(self, tmp_path):
        import oeio

        src = tmp_path / "in.sdf"
        mol = oechem.OEGraphMol()
        oechem.OESmilesToMol(mol, "CCO")
        mol.SetTitle("ethanol")
        oechem.OESetSDData(mol, "foo", "bar")
        oechem.OESetSDData(mol, "baz", "qux")
        ofs = oechem.oemolostream(str(src))
        oechem.OEWriteMolecule(ofs, mol)
        ofs.close()
        mid, out = tmp_path / "mid.oeb", tmp_path / "out.sdf"
        for source, target in [(src, mid), (mid, out)]:
            with oeio.write(str(target)) as writer:
                for m in oeio.read(str(source)):
                    writer.append(m)
        assert _sd_pairs(out) == [("ethanol", {"foo": "bar", "baz": "qux"})]

    def test_smarts_query_append_writes_atoms_and_title(self, tmp_path):
        import oeio

        query = oechem.OEQMol()
        assert oechem.OEParseSmarts(query, "C~C-[O,N]")
        query.SetTitle("query")
        out = tmp_path / "query.sdf"
        with oeio.write(str(out)) as writer:
            assert writer.append(query) is True
        lines = out.read_text().splitlines()
        assert lines[0] == "query"
        assert lines[3].split()[:2] == ["3", "2"]

    def test_atomless_molecule_append_writes_title_and_tag(self, tmp_path):
        import oeio

        mol = oechem.OEGraphMol()
        mol.SetTitle("x")
        oechem.OESetSDData(mol, "k", "v")
        out = tmp_path / "atomless.sdf"
        with oeio.write(str(out)) as writer:
            assert writer.append(mol) is True
        text = out.read_text()
        assert text.splitlines()[0] == "x"
        assert "<k>\nv\n" in text


class TestHandoffRouting:
    """Molecules cross as OEB only on static builds, and queries never do.

    A behavioural check is not possible for queries: a query read from SDF or
    OEB has no atom expressions on any build, and OEChem's own writers drop a
    SMARTS query's expressions, so the routing is what is checked.
    """

    @pytest.fixture
    def handoff_calls(self, monkeypatch):
        import oeio

        calls = []

        def spy(cls, name):
            original = getattr(cls, name)

            def wrapper(self, *args):
                calls.append(name)
                return original(self, *args)

            monkeypatch.setattr(cls, name, wrapper)

        spy(oeio.oeio._ReaderHandle, "next_oeb")
        spy(oeio.oeio._WriterHandle, "append_oeb")
        return calls

    @pytest.mark.parametrize("cls", [oechem.OEMol, oechem.OEGraphMol])
    def test_molecules_cross_as_oeb_only_on_static_builds(self, handoff_calls, tagged_sdf,
                                                          tmp_path, cls):
        import oeio

        with oeio.read(tagged_sdf) as reader:
            mols = list(reader.as_type(cls))
        with oeio.write(str(tmp_path / "out.sdf")) as writer:
            writer.append(mols[0])
        # One record, one end-of-stream read, one write.
        expected = ["next_oeb", "next_oeb", "append_oeb"] if oeio.oeio._STATIC_LINK else []
        assert handoff_calls == expected

    def test_queries_never_cross_as_oeb(self, handoff_calls, tagged_sdf, tmp_path):
        import oeio

        with oeio.read(tagged_sdf) as reader:
            queries = list(reader.as_type(oechem.OEQMol))
        assert [q.GetTitle() for q in queries] == ["ethanol"]
        with oeio.write(str(tmp_path / "out.sdf")) as writer:
            assert writer.append(queries[0]) is True
        assert handoff_calls == []
        assert _sd_pairs(tmp_path / "out.sdf")[0][0] == "ethanol"
```

At the end of `tests/python/test_handoff.py`, append:

```python
class TestPythonDecode:
    def test_decode_accepts_an_atomless_molecule(self):
        mol = oechem.OEGraphMol()
        mol.SetTitle("x")
        oechem.OESetSDData(mol, "k", "v")
        back = oechem.OEGraphMol()
        swig._decode_oeb(back, _encode(mol))
        assert (back.GetTitle(), oechem.OEGetSDData(back, "k")) == ("x", "v")

    def test_decode_rejects_bytes_that_are_not_oeb(self):
        with pytest.raises(oeio.FormatError, match=HANDOFF_FAILED):
            swig._decode_oeb(oechem.OEGraphMol(), b"not oeb")

    @pytest.mark.parametrize("cls, kind", [(oechem.OEMol, "mc"), (oechem.OEGraphMol, "graph"),
                                           (oechem.OEQMol, "graph")])
    def test_handoff_kind(self, cls, kind):
        assert swig._handoff_kind(cls()) == kind
```

- [ ] **Step 2: Run them to see the expected failures**

Run: `PYTHONPATH="$PWD/python" "$PYTHON" -m pytest tests/python/test_oeio.py::TestReadWriteKinds tests/python/test_oeio.py::TestHandoffRouting tests/python/test_handoff.py::TestPythonDecode -q`
Expected (shared lane): `TestReadWriteKinds` passes (shared builds already behave this way); `TestHandoffRouting` fails with `AttributeError` on `_STATIC_LINK`; `TestPythonDecode` fails with `AttributeError` on `_decode_oeb` / `_handoff_kind`.

- [ ] **Step 3: Replace the gate with `_STATIC_LINK` and add the Python hand-off helpers**

In `swig/oeio.i`, replace the whole of `def _needs_data_reattach(): ...` and the line `_NEEDS_DATA_REATTACH = _needs_data_reattach()` (1058-1077) with:

```python
def _static_link():
    """True when ``_oeio`` links OpenEye statically (the Windows wheel).

    A static link gives ``_oeio`` its own OEChem beside the one in Python's
    ``openeye`` package, and the two key generic data by different integer
    tags. Molecules then cross between them as OEB bytes (see
    :func:`_encode_oeb`); a shared link passes them directly. Unknown builds
    count as static (correctness over speed). Evaluated once at import.
    """
    try:
        from . import _build_info
    except Exception:
        return True
    return getattr(_build_info, "OPENEYE_LIBRARY_TYPE", "STATIC") != "SHARED"


_STATIC_LINK = _static_link()

_HANDOFF_FAILED = "oeio: static-build molecule hand-off failed"


def _handoff_kind(mol):
    """Return the hand-off kind of ``mol``.

    :param mol: An ``oechem`` molecule.
    :returns: ``"mc"`` for an ``OEMCMolBase``, ``"graph"`` otherwise.
    """
    from openeye import oechem

    return "mc" if isinstance(mol, oechem.OEMCMolBase) else "graph"


def _crosses_as_oeb(mol):
    """Whether a read into or a write of ``mol`` takes the OEB hand-off.

    Only on a static link, and never for a query molecule: query reads and
    writes keep the direct path, where the C++ source and sink use OEChem's
    query overloads.

    :param mol: An ``oechem`` molecule.
    :returns: ``True`` when the molecule crosses as OEB bytes.
    """
    if not _STATIC_LINK:
        return False
    from openeye import oechem

    return not isinstance(mol, oechem.OEQMolBase)


def _encode_oeb(mol):
    """Encode ``mol`` as OEB with Python's OEChem for the static-build hand-off.

    :param mol: An ``oechem`` molecule.
    :returns: The OEB bytes.
    :raises FormatError: If OEChem cannot encode the molecule.
    """
    from openeye import oechem

    data = oechem.OEWriteMolToBytes(oechem.OEFormat_OEB, False, mol)
    if not data:
        raise FormatError(_HANDOFF_FAILED)
    return data


def _decode_oeb(mol, data):
    """Decode OEB bytes from ``_oeio``'s OEChem into ``mol`` with Python's OEChem.

    OEChem reports an atomless molecule as a failed read even after decoding
    its title and data, so a molecule that re-encodes to exactly ``data`` is
    accepted.

    :param mol: The molecule to fill; its previous contents are replaced.
    :param data: OEB bytes from a hand-off function.
    :raises FormatError: If ``data`` is not an OEB molecule.
    """
    from openeye import oechem

    if oechem.OEReadMolFromBytes(mol, oechem.OEFormat_OEB, False, data):
        return
    if mol.NumAtoms() == 0 and oechem.OEWriteMolToBytes(oechem.OEFormat_OEB, False, mol) == data:
        return
    raise FormatError(_HANDOFF_FAILED)
```

Then, in the same `%pythoncode` block, rename the two remaining uses of the old gate (the bridge stays until Task 4): in the `_reattach_structure_data` docstring change ``:data:`_NEEDS_DATA_REATTACH` `` to ``:data:`_STATIC_LINK` ``, and in `_write_bridged` change `if not _NEEDS_DATA_REATTACH:` to `if not _STATIC_LINK:`.

- [ ] **Step 4: Route `Writer.append` through the hand-off**

In `%extend oeio::_WriterHandle`, replace the two lines at the end of `append` (after its docstring):

```python
        if not grids:
            return _write_bridged(mol, self.append_mol)
        return _write_bridged(mol, self.append_grids, list(grids))
```

with:

```python
        if _crosses_as_oeb(mol):
            data, kind = _encode_oeb(mol), _handoff_kind(mol)
            if not grids:
                return self.append_oeb(data, kind)
            return self.append_grids_oeb(data, kind, list(grids))
        if not grids:
            return self.append_mol(mol)
        return self.append_grids(mol, list(grids))
```

- [ ] **Step 5: Route `Reader` through the hand-off**

In `class Reader`, delete the method `_reattach_cpp_data` entirely and put these three methods in its place:

```python
    def _next_into(self, mol):
        """Read the next record into ``mol``.

        :param mol: The molecule to fill.
        :returns: ``True`` while records remain, ``False`` at end of stream.
        """
        if not _crosses_as_oeb(mol):
            return self._handle.next(mol)
        data = self._handle.next_oeb(_handoff_kind(mol))
        if data is None:
            return False
        _decode_oeb(mol, data)
        return True

    def _next_grids_into(self, mol, grids):
        """Read the next record into ``mol`` and up to ``len(grids)`` grids.

        :param mol: The molecule to fill.
        :param grids: A list of ``oegrid.OEScalarGrid`` filled in place.
        :returns: The record's grid count, or ``-1`` at end of stream.
        """
        if not _crosses_as_oeb(mol):
            return self._handle.next_grids(mol, grids)
        record = self._handle.next_grids_oeb(_handoff_kind(mol), grids)
        if record is None:
            return -1
        n, data = record
        _decode_oeb(mol, data)
        return n

    def _next_grid_tuple_into(self, mol):
        """Read the next record into ``mol`` and return all of its grids.

        :param mol: The molecule to fill.
        :returns: A tuple of ``oegrid.OEScalarGrid``, or ``None`` at end of
            stream.
        """
        if not _crosses_as_oeb(mol):
            return self._handle.next_grid_tuple(mol)
        record = self._handle.next_grid_tuple_oeb(_handoff_kind(mol))
        if record is None:
            return None
        data, grids = record
        _decode_oeb(mol, data)
        return grids
```

Then change the callers, leaving their docstrings and closed-reader checks as they are:

- `__iter__`: replace
  ```python
              if not self._handle.next(mol):
                  break
              self._reattach_cpp_data(mol)
              yield mol
  ```
  with
  ```python
              if not self._next_into(mol):
                  break
              yield mol
  ```
- `__next__`: replace
  ```python
          if not self._handle.next(mol):
              raise StopIteration
          self._reattach_cpp_data(mol)
          return mol
  ```
  with
  ```python
          if not self._next_into(mol):
              raise StopIteration
          return mol
  ```
- `read_into`: replace everything after the closed-reader check with
  ```python
          if not grids:
              return self._next_into(mol)
          n = self._next_grids_into(mol, list(grids))
          return None if n < 0 else n
  ```
- `with_grids`: replace
  ```python
              grids = self._handle.next_grid_tuple(mol)
              if grids is None:
                  break
              self._reattach_cpp_data(mol)
              yield mol, grids
  ```
  with
  ```python
              grids = self._next_grid_tuple_into(mol)
              if grids is None:
                  break
              yield mol, grids
  ```
- `as_type`: replace
  ```python
              if not self._handle.next(mol):
                  break
              self._reattach_cpp_data(mol)
              yield mol
  ```
  with
  ```python
              if not self._next_into(mol):
                  break
              yield mol
  ```

- [ ] **Step 6: Remove `generic_data_pairs`**

Delete from `swig/oeio.i` the SWIG-visible declaration of `generic_data_pairs` with its five-line comment (784-789), and the full definition in the C++ `_ReaderHandle` with its doc comment (the block starting `/// Enumerate the molecule's scalar generic data as (name, value) tuples.` and ending at the method's closing brace, 879-922).

- [ ] **Step 7: Rename the gate in the package**

In `python/oeio/__init__.py`, in the `from .oeio import (...)` list replace `_NEEDS_DATA_REATTACH,` with `_STATIC_LINK,`, and replace every remaining `_NEEDS_DATA_REATTACH` in the file with `_STATIC_LINK` (only the serializers use it; Task 4 rewrites them).

- [ ] **Step 8: Drop the tests whose premise was the bridge's lossy read**

In `tests/python/test_mmcif.py`:
- change line 177 to `_STATIC = oeio.oeio._STATIC_LINK`;
- delete the comment block starting `# On a static build, Python's oechem holds both REMARKs of` and the two tests `test_colliding_latin1_pairs_never_write_removed_bytes` (with its `@static_only` and `@pytest.mark.parametrize` decorators) and `test_identical_latin1_pairs_keep_their_bytes_after_a_delete` (with its `@static_only` decorator). After the hand-off, Python holds the non-UTF-8 bytes themselves on static builds, so their premise (two bytes held as the same U+FFFD text) no longer holds. Also delete the helper `_colliding_remarks_pdb` (line 193), which only those two tests use.

- [ ] **Step 9: Build and run the shared lane**

Run: `cmake --build build-mmcif --target oeio_python -j`
Run the shared lane test command. Expected: all pass, including `TestReadWriteKinds`, `TestHandoffRouting` and `TestPythonDecode`.

- [ ] **Step 10: Run the static lane**

Run the static lane command. Expected:
- now passing: `TestWriteOEMolData::test_conformer_sd_data_survives_write[oeb]`, `TestWriteOEMolData::test_molecule_and_conformer_sd_data_are_both_written`, `TestReadWriteKinds`, `TestHandoffRouting` (expects the OEB calls here), `TestPythonDecode`, all of `test_fchk.py` and `test_cube.py`.
- any failure left must be in a test that calls `to_bytes`, `to_string`, `from_bytes` or `from_string` (Task 4 rewrites the serializers), or in `TestStaticBridgeState` (Task 4 deletes it). List every remaining failure in your report; do not change those tests or the serializers here.

- [ ] **Step 11: Commit**

```bash
git add swig/oeio.i python/oeio/__init__.py tests/python/test_oeio.py tests/python/test_handoff.py tests/python/test_mmcif.py
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "fix: hand molecules across as OEB in Reader and Writer on static builds"
```

---

### Task 4: Serializer hand-off and bridge removal

**Risk tier:** standard — rewrites the six public serializers' static paths and deletes the PDB/MMCIF bridge across C++, Python and tests.

**Depends on:** Task 3

**Files:**
- Modify: `python/oeio/__init__.py` (imports at 551-586; serializers at 818-982)
- Modify: `swig/oeio.i` (delete the `_oeio_bridge_utf8` block at 615-632, the bridge functions in `%inline` at 678-756, and the Python bridge functions `_oechem_text`, `_oechem_pairs`, `_reattach_structure_data`, `_merge_kept_pairs`, `_write_bridged`)
- Modify: `tests/python/test_mmcif.py` (`_STATIC`, `static_only`, `TestStaticBridgeState`)
- Modify: `tests/python/test_serialize.py` (`TestErrors`; new `TestQueryAndAtomless`)
- Modify: `README.md` (the static-build bullet in the mmCIF list, line 71-72)
- Modify: `CHANGELOG.md` (new `[Unreleased]` section)

**Interfaces:**
- Consumes: Task 2's eight `_mol_*_oeb` serializers; Task 3's `_STATIC_LINK`, `_handoff_kind`, `_encode_oeb`, `_decode_oeb`.
- Produces: `python/oeio/__init__.py` helpers `_decode_payload(mol, payload) -> bool`, `_parse_bytes(mol, data, format, fl, gzip) -> bool`, `_parse_string(mol, data, format, fl) -> bool`. Public signatures of `to_bytes`, `from_bytes`, `from_bytes_into`, `to_string`, `from_string`, `from_string_into` are unchanged.

**Mirror:** `tests/python/test_serialize.py:140-157` (`TestErrors` shape).

- [ ] **Step 1: Write the failing tests**

In `tests/python/test_serialize.py`, add to the end of class `TestErrors`:

```python
    def test_unparseable_sdf_bytes_raise(self):
        with pytest.raises(oeio.FormatError, match="failed to parse"):
            oeio.from_bytes(b"not a molecule", "sdf")

    def test_unparseable_sdf_bytes_into_return_false(self):
        assert oeio.from_bytes_into(oechem.OEGraphMol(), b"not a molecule", "sdf") is False
```

and after class `TestErrors`, add:

```python
class TestQueryAndAtomless:
    def test_query_round_trips_through_sdf_bytes(self):
        query = oechem.OEQMol()
        assert oechem.OEParseSmarts(query, "C~C-[O,N]")
        query.SetTitle("query")
        back = oeio.from_bytes(oeio.to_bytes(query, "sdf"), "sdf")
        assert (back.NumAtoms(), back.NumBonds(), back.GetTitle()) == (3, 2, "query")

    def test_atomless_molecule_to_string_writes_title_and_tag(self):
        mol = oechem.OEGraphMol()
        mol.SetTitle("x")
        oechem.OESetSDData(mol, "k", "v")
        text = oeio.to_string(mol, "sdf")
        assert text.splitlines()[0] == "x"
        assert "<k>\nv\n" in text
```

- [ ] **Step 2: Run the static lane to see the serializer failures**

Run the static lane command.
Expected: the four `TestToBytesOEMolData` cases still fail (static `to_bytes` bypasses `mcmol_for_write`), plus any serializer failures Task 3 reported. The new `TestErrors`/`TestQueryAndAtomless` tests may already pass here, because today's static branches call Python's OEChem directly; they guard the rewrite.

- [ ] **Step 3: Rewrite the serializers**

In `python/oeio/__init__.py`, replace everything from `def to_bytes(` through the end of `def from_string_into(...)` (818-982, ending just before `_load_plugins()`) with:

```python
def _decode_payload(mol, payload):
    """Decode a parsing hand-off's result into ``mol``.

    :param mol: The caller's molecule.
    :param payload: OEB bytes from a ``_mol_from_*_oeb`` function, or ``None``
        when oeio's OEChem could not parse the input.
    :returns: ``False`` when ``payload`` is ``None``, ``True`` otherwise.
    """
    if payload is None:
        return False
    _decode_oeb(mol, payload)
    return True


def _parse_bytes(mol, data, format, fl, gzip):
    """Parse the first record of ``data`` into ``mol``.

    On a static OpenEye link, oeio's own OEChem parses the record and hands it
    to ``mol`` as OEB bytes, so ``mol`` only ever holds data keyed by Python's
    OEChem.

    :param mol: The molecule to fill.
    :param data: The bytes to parse.
    :param format: Format token or ``OEFormat_*`` int.
    :param fl: Input flavor; ``0`` uses the per-format default.
    :param gzip: Whether ``data`` is gzip-compressed.
    :returns: ``True`` if a molecule was read, ``False`` otherwise.
    :raises FormatError: If the format is unknown or not readable.
    """
    if _is_mmcif_token(format):
        if _STATIC_LINK:
            return _decode_payload(
                mol, _mol_from_bytes_token_oeb(_handoff_kind(mol), data, format, fl, gzip))
        return _mol_from_bytes_token(mol, data, format, fl, gzip)
    fmt = _as_format_code(format)
    if _STATIC_LINK:
        return _decode_payload(mol, _mol_from_bytes_oeb(_handoff_kind(mol), data, fmt, fl, gzip))
    return _mol_from_bytes(mol, data, fmt, fl, gzip)


def _parse_string(mol, data, format, fl):
    """Parse the first record of the text ``data`` into ``mol``.

    The static-link hand-off works as in :func:`_parse_bytes`.

    :param mol: The molecule to fill.
    :param data: The text to parse.
    :param format: Format token or ``OEFormat_*`` int.
    :param fl: Input flavor; ``0`` uses the per-format default.
    :returns: ``True`` if a molecule was read, ``False`` otherwise.
    :raises FormatError: If the format is unknown or not readable.
    """
    if _is_mmcif_token(format):
        if _STATIC_LINK:
            return _decode_payload(
                mol, _mol_from_string_token_oeb(_handoff_kind(mol), data, format, fl))
        return _mol_from_string_token(mol, data, format, fl)
    fmt = _as_format_code(format)
    if _STATIC_LINK:
        return _decode_payload(mol, _mol_from_string_oeb(_handoff_kind(mol), data, fmt, fl))
    return _mol_from_string(mol, data, fmt, fl)


def to_bytes(mol, format="oeb", flavor=None, gzip=False):
    """Serialize a single molecule to binary ``bytes`` (default OEB).

    :param mol: The molecule to serialize (single- or multi-conformer).
    :param format: Format token or ``OEFormat_*`` int; defaults to ``"oeb"``.
        The tokens ``"cif"`` and ``"mmcif"`` use oeio's mmCIF converter.
    :param flavor: Output flavor; ``None`` uses the per-format default.
    :param gzip: Whether to gzip-compress the output.
    :returns: The serialized bytes.
    :raises FormatError: If the format is not writeable.
    """
    fl = 0 if flavor is None else int(flavor)
    if _is_mmcif_token(format):
        if _STATIC_LINK:
            return _mol_to_bytes_token_oeb(
                _encode_oeb(mol), _handoff_kind(mol), format, fl, bool(gzip))
        return _mol_to_bytes_token(mol, format, fl, bool(gzip))
    fmt = _as_format_code(format)
    if _STATIC_LINK:
        return _mol_to_bytes_oeb(_encode_oeb(mol), _handoff_kind(mol), fmt, fl, bool(gzip))
    return _mol_to_bytes(mol, fmt, fl, bool(gzip))


def from_bytes(data, format="oeb", flavor=None, gzip=False, mol_type=None):
    """Deserialize a single molecule from binary ``bytes`` (default OEB).

    :param data: The bytes to parse (first record only).
    :param format: Format token or ``OEFormat_*`` int; defaults to ``"oeb"``.
        The tokens ``"cif"`` and ``"mmcif"`` use oeio's mmCIF converter.
    :param flavor: Input flavor; ``None`` uses the per-format default.
    :param gzip: Whether the input is gzip-compressed.
    :param mol_type: Molecule class to return; defaults to ``oechem.OEMol``.
    :returns: A new molecule of ``mol_type``.
    :raises FormatError: If parsing fails or the format is not readable.
    :raises TypeError: If ``mol_type`` is not an ``OEMolBase`` subclass.
    """
    from openeye import oechem

    mol = _new_mol(oechem.OEMol if mol_type is None else mol_type)
    fl = 0 if flavor is None else int(flavor)
    if not _parse_bytes(mol, data, format, fl, bool(gzip)):
        raise FormatError("oeio: failed to parse molecule from bytes")
    return mol


def from_bytes_into(mol, data, format="oeb", flavor=None, gzip=False):
    """Deserialize into a caller-provided molecule (zero-allocation).

    :param mol: The molecule to populate.
    :returns: ``True`` if a molecule was read, ``False`` otherwise.
    """
    fl = 0 if flavor is None else int(flavor)
    return _parse_bytes(mol, data, format, fl, bool(gzip))


def to_string(mol, format, flavor=None):
    """Serialize a single molecule to a text ``str`` (uncompressed).

    :param mol: The molecule to serialize.
    :param format: Format token or ``OEFormat_*`` int (required). The tokens
        ``"cif"`` and ``"mmcif"`` use oeio's mmCIF converter.
    :param flavor: Output flavor; ``None`` uses the per-format default.
    :returns: The serialized text.
    :raises FormatError: If the format is not writeable.
    """
    fl = 0 if flavor is None else int(flavor)
    if _is_mmcif_token(format):
        if _STATIC_LINK:
            return _mol_to_string_token_oeb(_encode_oeb(mol), _handoff_kind(mol), format, fl)
        return _mol_to_string_token(mol, format, fl)
    fmt = _as_format_code(format)
    if _STATIC_LINK:
        return _mol_to_string_oeb(_encode_oeb(mol), _handoff_kind(mol), fmt, fl)
    return _mol_to_string(mol, fmt, fl)


def from_string(data, format, flavor=None, mol_type=None):
    """Deserialize a single molecule from a text ``str``.

    :param data: The text to parse (first record only).
    :param format: Format token or ``OEFormat_*`` int (required). The tokens
        ``"cif"`` and ``"mmcif"`` use oeio's mmCIF converter.
    :param flavor: Input flavor; ``None`` uses the per-format default.
    :param mol_type: Molecule class to return; defaults to ``oechem.OEMol``.
    :returns: A new molecule of ``mol_type``.
    :raises FormatError: If parsing fails or the format is not readable.
    """
    from openeye import oechem

    mol = _new_mol(oechem.OEMol if mol_type is None else mol_type)
    fl = 0 if flavor is None else int(flavor)
    if not _parse_string(mol, data, format, fl):
        raise FormatError("oeio: failed to parse molecule from string")
    return mol


def from_string_into(mol, data, format, flavor=None):
    """Deserialize text into a caller-provided molecule.

    :returns: ``True`` if a molecule was read, ``False`` otherwise.
    """
    fl = 0 if flavor is None else int(flavor)
    return _parse_string(mol, data, format, fl)
```

In the `from .oeio import (...)` list, replace the three lines `_STATIC_LINK,`, `_reattach_structure_data,`, `_write_bridged,` with:

```python
    _mol_to_string_oeb,
    _mol_from_string_oeb,
    _mol_to_bytes_oeb,
    _mol_from_bytes_oeb,
    _mol_to_string_token_oeb,
    _mol_from_string_token_oeb,
    _mol_to_bytes_token_oeb,
    _mol_from_bytes_token_oeb,
    _STATIC_LINK,
    _handoff_kind,
    _encode_oeb,
    _decode_oeb,
```

- [ ] **Step 4: Delete the bridge**

In `swig/oeio.i`, delete:
- the `%{ ... %}` block holding `static std::string _oeio_bridge_utf8(PyObject* item)` (615-632);
- in the `%inline` block, everything from the comment `// --- static-build bridge for PDB data pairs and the MMCIF block ---` through the closing brace of `void _bridge_clear(OEChem::OEMolBase& mol)`, keeping the following line `unsigned _resolve_format(...)`;
- in `%pythoncode`, the functions `_oechem_text`, `_oechem_pairs`, `_reattach_structure_data`, `_merge_kept_pairs` and `_write_bridged`.

In `tests/python/test_mmcif.py`, delete the `_STATIC = ...` and `static_only = pytest.mark.skipif(...)` lines and the whole `TestStaticBridgeState` class.

Then check nothing still names the removed pieces:
Run: `git grep -n -e "_bridge_" -e "_write_bridged" -e "_reattach" -e "_oechem_text" -e "_oechem_pairs" -e "_merge_kept_pairs" -e "_NEEDS_DATA_REATTACH" -e "generic_data_pairs" -e "static_only" -- swig python tests`
Expected: no output.

- [ ] **Step 5: Update the README and CHANGELOG**

In `README.md`, replace the bullet

```markdown
- On static builds (Windows wheels), PDB data pairs and the MMCIF block cross
  between C++ and Python on read and write, for every output format.
```

with

```markdown
- On static builds (the Windows wheel), molecules cross between oeio's C++
  code and Python's `openeye.oechem` as OEB bytes, so titles, SD tags, typed
  values, PDB data pairs and the MMCIF block arrive intact, non-UTF-8 bytes
  included. A query molecule (`OEQMolBase`) read through a `Reader` or
  written with `Writer.append` is the exception: on static builds it keeps
  its atoms, bonds and title but not its SD tags or typed values.
```

In `CHANGELOG.md`, insert above `## [0.7.1] - 2026-12-03`:

```markdown
## [Unreleased]

### Fixed

- **Molecule data crosses intact on the Windows wheel.** The Windows wheel
  links OpenEye statically, so its OEChem keyed SD tags, titles and typed
  values with different integers than Python's `openeye.oechem`. SD tags read
  by `oeio.read` were invisible from Python, `to_bytes`, `to_string` and
  `.oeb` writes lost conformer SD tags and a renamed molecule's title, and an
  FCHK file's `Basis` could read back as its total energy. Static builds now
  hand each molecule across as OEB bytes, so every crossing carries the same
  data as on macOS and Linux, and non-UTF-8 bytes in PDB data arrive
  byte-exact. One limit remains on the Windows wheel: a query molecule
  (`OEQMolBase`) read through a `Reader` or written with `Writer.append`
  keeps its atoms, bonds and title but not its SD tags or typed values.

```

- [ ] **Step 6: Build and run the shared lane**

Run: `cmake --build build-mmcif --target oeio_python -j`
Run the shared lane test command. Expected: all pass.

- [ ] **Step 7: Run the static lane (GREEN)**

Run the static lane command. Expected: all pass, including all six Task 1 baseline failures, every Latin-1 test in `test_mmcif.py`, `test_handoff.py`, and the new serializer tests.

- [ ] **Step 8: Run the C++ suite**

Run: `cmake --build build-mmcif -j`
Then: `ctest --test-dir build-mmcif --output-on-failure`
Expected: all tests pass. (If the first build deletes `oeio_tests` because test discovery timed out, rebuild once; that is a known macOS first-exec stall, not a failure.)

- [ ] **Step 9: Commit**

```bash
git add python/oeio/__init__.py swig/oeio.i tests/python/test_mmcif.py tests/python/test_serialize.py README.md CHANGELOG.md
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "fix: hand molecules across as OEB in the serializers and drop the bridge"
```

---

### Task 5: Windows wheel job on every push

Correction (2026-12-04), decision 6 (**Static-build regressions are caught before a tag.**): the Windows wheel job runs on pushes to `master` (and on tags and manual runs), not on pull requests. The per-task Codex gate found that the `pull_request` trigger lets any branch of this repository run its own workflow with the Windows job's GCP credentials (OpenEye SDK and license); the user chose to drop the trigger rather than accept that risk or add a protected environment. Steps 1-3 below are superseded where they mention `pull_request` or the build-windows `if:`: the `on:` block has no `pull_request:` key, build-windows carries no `if:` (it runs on every remaining trigger), the header comment says master pushes rather than pull requests, the commit subject is `ci: build the Windows wheel on master pushes`, and the Step 3 grep expects the block without the `  pull_request:` line and without the build-windows `if:` line.

**Risk tier:** high — security surface: it lets pull-request code run in a job that holds `id-token: write` and GCP credentials for the OpenEye SDK and license, and a wrong condition could also skip a release job on a tag.

**Depends on:** none

**Files:**
- Modify: `.github/workflows/build-wheels.yml` (triggers at 3-6; job headers of `build-linux` at 29, `build-macos` at 211, `build-windows` at 318, `collect-wheels` at 414, `abi3-smoke` at 446)

**Interfaces:**
- Produces: workflow triggers `pull_request` and `push` to `master`; `build-windows` runs on every trigger except a pull request from a fork; the other build and collection jobs run only on `v*` tags or manual dispatch; `publish` unchanged.

**Mirror:** `.github/workflows/build-wheels.yml:493-498` (`publish`'s `if:` form).

- [ ] **Step 1: Add the triggers**

Replace lines 3-6:

```yaml
on:
  push:
    tags: ['v*']
  workflow_dispatch:
```

with:

```yaml
# Tags and manual runs build and test every wheel. Pull requests and pushes to
# master build only the Windows wheel: it is the one static OpenEye link, so
# it is where static-only bugs show up, and they used to surface only in a
# release build. build-windows authenticates to GCP, so it runs only for
# pull requests from branches of this repository (see its if:).
on:
  push:
    tags: ['v*']
    branches: [master]
  pull_request:
  workflow_dispatch:
```

- [ ] **Step 2: Limit the other jobs to tags and manual runs**

Add this line as the first key under each of `build-linux:`, `build-macos:`, `collect-wheels:` and `abi3-smoke:` (indented four spaces, directly below the job name):

```yaml
    if: startsWith(github.ref, 'refs/tags/v') || github.event_name == 'workflow_dispatch'
```

Under `build-windows:`, add as its first key (indented four spaces, directly below the job name):

```yaml
    # GitHub gives a fork's pull request no secrets and no id-token, so the
    # GCP login would fail; skip the job instead. Pull requests from this
    # repository's own branches run it with the credentials, and only the
    # owner pushes those branches.
    if: github.event_name != 'pull_request' || github.event.pull_request.head.repo.full_name == github.repository
```

Leave `publish`'s `if: startsWith(github.ref, 'refs/tags/v')` as it is.

- [ ] **Step 3: Validate**

Run: `grep -n -e '^on:' -e '^  push:' -e '^    tags:' -e '^    branches:' -e '^  pull_request:' -e '^  workflow_dispatch:' -e '^  [a-z0-9-]*:$' -e '^    if:' .github/workflows/build-wheels.yml`
Expected: exactly these lines, in this order (line numbers omitted here):

```text
on:
  push:
    tags: ['v*']
    branches: [master]
  pull_request:
  workflow_dispatch:
  build-linux:
    if: startsWith(github.ref, 'refs/tags/v') || github.event_name == 'workflow_dispatch'
  build-macos:
    if: startsWith(github.ref, 'refs/tags/v') || github.event_name == 'workflow_dispatch'
  build-windows:
    if: github.event_name != 'pull_request' || github.event.pull_request.head.repo.full_name == github.repository
  collect-wheels:
    if: startsWith(github.ref, 'refs/tags/v') || github.event_name == 'workflow_dispatch'
  abi3-smoke:
    if: startsWith(github.ref, 'refs/tags/v') || github.event_name == 'workflow_dispatch'
  publish:
    if: startsWith(github.ref, 'refs/tags/v')
```

Any extra or missing line is a defect in the edit (or a key this check did not expect; report it).
If `actionlint` is on `PATH`, also run `actionlint .github/workflows/build-wheels.yml` and expect no output.

- [ ] **Step 4: Commit**

```bash
git add .github/workflows/build-wheels.yml
git diff --cached | python3 ~/.claude/scripts/realval-scan.py
git commit -m "ci: build the Windows wheel on pull requests and master pushes"
```

---

## After this plan

The release (spec section 6) follows the branch finish and is not a plan task: once the branch is merged, push master so `build-windows` runs; when it passes, bump to 0.7.2 with `vrzn bump patch -y`, fold the `[Unreleased]` and 0.7.1 CHANGELOG entries into one 0.7.2 entry that says 0.7.0 and 0.7.1 were never published, commit `chore: release 0.7.2`, tag `v0.7.2`, push, and watch the run through `publish`.
