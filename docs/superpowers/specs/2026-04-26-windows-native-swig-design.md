# Windows Native SWIG Support — Phase A Completion Design

**Date:** 2026-04-26
**Scope:** cmake-openeye v1.1.2 + 6 consumer projects (oeselect pilot)
**Status:** Design — not yet implemented

## Goal

Complete Phase A (cross-platform parity) by making Windows work for the
existing C++ -> SWIG -> Python wheel pipeline without changing binding
framework and without statically linking OpenEye.

## Non-Goals

- Migrating off SWIG (pybind11, nanobind, C# .NET etc.)
- Using `delvewheel` to vendor OpenEye DLLs into wheels
- Statically linking OpenEye toolkits
- Phase C: re-tagging broken releases (separate task)

## Background

The original design: ship C++-backed Python wheels usable on Windows, Linux
and macOS with no user configuration. `openeye-toolkits` stays a runtime
dependency (never statically linked) because OpenEye ships regular bug
fixes, version mismatches beyond PATCH already emit warnings, and
statically linking creates bloat without removing the runtime dependency.

At the start of Phase B (migrating 6 consumers to cmake-openeye v1.1.0),
Windows CI failed. Root cause: `FindOpenEye.cmake` was never wired up for
Windows despite a prior `feat: native Windows support` commit. The
previously-set `OPENEYE_LIB_DIR` pointed at the wheel's `openeye/libs/`
directory, which ships DLLs but **no `.lib` import libraries** — so the
MSVC linker had nothing to link against.

On Windows CI we already download the C++ SDK (which ships `.lib` files
for link-time) and install `openeye-toolkits` (which ships DLLs for
runtime). The gap is purely in how CMake uses those two artifacts.

## Variable Model

`FindOpenEyePython.cmake` previously overwrote `OPENEYE_LIB_DIR` with the
wheel's DLL directory. That worked on POSIX (wheel ships `.so`/`.dylib`,
which double as link libraries). On Windows there is no `.lib` in the
wheel, so this conflates link-time and runtime lookup paths.

New split:

| Variable | Purpose | Populated by |
|---|---|---|
| `OPENEYE_ROOT` | C++ SDK root (headers + `lib/*.lib` on Win, `lib/lib*.{dylib,so,a}` on POSIX) | User / env / build script |
| `OPENEYE_LIB_DIR` | Link-time library directory | Derived from `OPENEYE_ROOT/lib` |
| `OPENEYE_RUNTIME_LIB_DIR` | Runtime shared-library directory (wheel's `openeye/libs`) | `FindOpenEyePython.cmake` |

Per-platform behavior:

- **Linux/macOS**: link against SDK (`OPENEYE_ROOT/lib`); RPATH points at
  `OPENEYE_RUNTIME_LIB_DIR` (wheel) so the wheel's versioned libraries are
  loaded at runtime.
- **Windows**: link against SDK (`OPENEYE_ROOT/lib/*.lib`); runtime DLL
  resolution handled at Python import time via `openeye.libs`'s
  `os.add_dll_directory()` side-effect. `OPENEYE_RUNTIME_LIB_DIR` is still
  populated for informational/validation purposes.

Backwards compatibility: `OPENEYE_LIB_DIR` cache variable remains valid.
The semantics change (it is no longer the wheel dir on POSIX) is internal
to cmake-openeye; consumer CMakeLists.txt files don't touch it directly.

## FindOpenEye.cmake Changes

**1. Library-suffix selection** — add Windows branch:

```cmake
if(OPENEYE_USE_SHARED)
    if(APPLE)
        set(CMAKE_FIND_LIBRARY_SUFFIXES .dylib .a)
    elseif(WIN32)
        set(CMAKE_FIND_LIBRARY_SUFFIXES .lib)
    else()
        set(CMAKE_FIND_LIBRARY_SUFFIXES .so .a)
    endif()
endif()
```

**2. `find_openeye_library` versioned-glob branch** becomes POSIX-only.
The Windows SDK ships `oechem.lib` (unversioned), so the `find_library`
fallback handles it via `NAMES ${LIB_NAME}`:

```cmake
if(OPENEYE_LIB_DIR AND OPENEYE_USE_SHARED AND NOT WIN32)
    if(APPLE)
        file(GLOB _VERSIONED_LIB "${OPENEYE_LIB_DIR}/lib${LIB_NAME}-*.dylib")
    else()
        file(GLOB _VERSIONED_LIB "${OPENEYE_LIB_DIR}/lib${LIB_NAME}-*.so")
    endif()
    ...
endif()
```

**3. zstd glob** — same `NOT WIN32` guard; `find_library` fallback
(`NAMES zstd_static zstd`) handles Windows.

**4. Include path** — no change. SDK already ships
`include/openeye/openeye.h` on Windows.

**5. Runtime-lib-dir plumbing** — accept new `OPENEYE_RUNTIME_LIB_DIR`
cache variable; emit status message; do not use for link-time discovery.

## FindOpenEyePython.cmake Changes

- Change output variable: set `OPENEYE_RUNTIME_LIB_DIR` (new) instead of
  overwriting `OPENEYE_LIB_DIR`.
- Keep `OpenEyePython_LIB_DIR`, `OpenEyePython_PLATFORM`,
  `OpenEyePython_VERSION` outputs (consumed by `OpenEyeSWIG.cmake` for
  RPATH derivation on POSIX).
- Windows branch querying `openeye.libs.__file__` already shipped in
  v1.1.1 — keep as is.

## OpenEyeSWIG.cmake Changes

**RPATH section** — add explicit Windows no-op branch for clarity:

```cmake
if(APPLE)
    ...
elseif(UNIX)
    ...
elseif(WIN32)
    # No RPATH on Windows. DLL resolution happens at Python import time
    # via openeye.libs' os.add_dll_directory() side-effect. The package's
    # __init__.py must import openeye.libs before loading the .pyd module.
endif()
```

**RPATH path** — switch RPATH source from `OPENEYE_LIB_DIR` /
`OpenEyePython_PLATFORM` to `OPENEYE_RUNTIME_LIB_DIR` / `OpenEyePython_PLATFORM`.

**Python stable-ABI Windows branch** (python3.lib link-dir) already
exists — no change.

**Link model** — `target_link_libraries(${_TARGET_NAME} PRIVATE ${ARG_LINK_LIBS} Python3::Python)`
already works on Windows: `OpenEye::OEChem` and siblings are `UNKNOWN
IMPORTED` targets with `IMPORTED_LOCATION` pointing at SDK `.lib` files.

## Consumer Project Changes

**1. `python/<name>/__init__.py`** — import `openeye.libs` before the
extension so `os.add_dll_directory()` is called before the `.pyd` loads:

```python
import openeye.libs  # Populates Windows DLL search path
from ._oeselect import *
```

Harmless on Linux/macOS — `openeye.libs` is already a runtime dependency.

**2. `scripts/build_python.py`** — no changes. Windows-safe
`get_openeye_info()` shipped as part of v1.1.1 rollout.

**3. `CMakeLists.txt`** — bump `GIT_TAG v1.1.1` -> `GIT_TAG v1.1.2`. No
other changes needed; `find_package(OpenEyePython REQUIRED)` +
`find_package(OpenEye REQUIRED)` pattern unchanged.

**4. `pyproject.toml` `expected-missing-libs`** — no change. The list is
consumed by delocate/auditwheel; `delvewheel` is not used on Windows.

**5. CI workflow (`.github/workflows/build-wheels.yml`)** — no change
beyond what already exists. Windows job already downloads the SDK,
installs `openeye-toolkits`, runs `build_python.py`, and runs pytest
against the installed wheel.

## Fallback Strategy

If `import openeye.libs` alone doesn't populate the DLL search path
reliably across Python versions, each consumer's `__init__.py` falls back
to explicit:

```python
import os
import openeye.libs
os.add_dll_directory(os.path.dirname(openeye.libs.__file__))
from ._oeselect import *
```

This is a one-line-per-project change, applied only if the simpler
version fails in CI.

## Rollout Order

1. **cmake-openeye**: implement changes; tag **v1.1.2**; push. Verify
   existing `test-cmake` matrix (linux/macos/windows) passes.
2. **oeselect (pilot)**: bump `GIT_TAG v1.1.2`; add `import openeye.libs`
   to `python/oeselect/__init__.py`; push tag; watch `build-wheels.yml`.
3. **Iterate**: if Windows fails, re-tag cmake-openeye v1.1.3 as needed.
4. **Propagate**: once oeselect is green on all 4 platforms, apply the
   `GIT_TAG` bump + `__init__.py` change to: oemaestro, maptitude,
   oecluster, oemmpa, cookiecutter/openeye-swig.
5. Phase C re-tagging of broken releases is a separate task.

## Testing

**cmake-openeye**: `test-cmake` workflow already runs the matrix. May
add an assertion in `test_target_assertions.cmake` that on Windows,
`OPENEYE_LIB_DIR` points at `OPENEYE_ROOT/lib` and not the wheel dir.

**oeselect**: `build-wheels.yml` builds + tests on 4 platforms:
- `wheel-linux-x86_64`
- `wheel-linux-aarch64`
- `wheel-macos-universal2`
- `wheel-windows-x64`

Success = all 4 jobs green, including `pytest tests/python/ -v -s` after
`pip install dist/oeselect-*.whl`.

## Risks

| Risk | Likelihood | Mitigation |
|---|---|---|
| SDK `.lib` names don't match `NAMES oechem` | Low | `find_library` resolves `oechem` -> `oechem.lib` on Windows |
| `openeye.libs` import-side-effect doesn't reliably populate DLL path | Low | Fallback: explicit `os.add_dll_directory()` in `__init__.py` |
| SDK ships zstd as static `.lib` but wheel lacks zstd DLL | Medium | Existing `find_library` NAMES `zstd_static zstd` covers this |
| `expected-missing-libs` list doesn't apply on Windows | Low | List is only consumed by delocate/auditwheel; `delvewheel` is not used |
| Cross-project DLL-resolution drift | Medium | `OpenEyeSWIG.cmake` centralizes logic; all projects inherit from one function |

## Success Criterion

`oeselect build-wheels.yml` green on all 4 platforms after v1.1.2
rollout, including pytest passing against the installed Windows wheel.

## File-Level Impact Summary

**cmake-openeye:**
- `FindOpenEye.cmake` — Windows branches in suffix selection, library
  globs, zstd glob; accept new `OPENEYE_RUNTIME_LIB_DIR` variable
- `FindOpenEyePython.cmake` — set `OPENEYE_RUNTIME_LIB_DIR` instead of
  overwriting `OPENEYE_LIB_DIR`
- `OpenEyeSWIG.cmake` — explicit Windows branch in RPATH section; switch
  RPATH source to `OPENEYE_RUNTIME_LIB_DIR`
- `tests/test_target_assertions.cmake` — (optional) Windows-specific
  `OPENEYE_LIB_DIR` assertion
- Tag **v1.1.2**

**Each of 6 consumers (oeselect, oemaestro, maptitude, oecluster, oemmpa, cookiecutter/openeye-swig):**
- `CMakeLists.txt` — bump `GIT_TAG v1.1.1` -> `GIT_TAG v1.1.2`
- `python/<name>/__init__.py` — add `import openeye.libs` before extension import
