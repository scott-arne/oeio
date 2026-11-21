# Windows Native SWIG Support Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Close the Windows gap in cmake-openeye so existing SWIG wheel pipeline works on Windows (and all 4 CI platforms stay green) without changing binding framework or static-linking OpenEye.

**Architecture:** Split link-time (`OPENEYE_LIB_DIR` -> SDK `lib/`) from runtime (`OPENEYE_RUNTIME_LIB_DIR` -> wheel `openeye/libs/`). Windows DLLs resolve at Python import time via `openeye.libs`' `os.add_dll_directory()` side effect. Roll out as cmake-openeye v1.1.2 + oeselect pilot + 5 consumer propagations.

**Tech Stack:** CMake 3.16+, SWIG 4.x, Python 3.10+ stable ABI (abi3), scikit-build-core, MSVC/clang/gcc, GitHub Actions.

---

## File Structure

**cmake-openeye (repo: github.com/scott-arne/cmake-openeye):**
- `FindOpenEye.cmake` — add Windows suffix branch, make versioned globs POSIX-only, handle zstd glob on POSIX only
- `FindOpenEyePython.cmake` — stop force-overriding `OPENEYE_LIB_DIR`; instead set new `OPENEYE_RUNTIME_LIB_DIR`
- `OpenEyeSWIG.cmake` — add explicit Windows no-op RPATH branch; change RPATH source to `OPENEYE_RUNTIME_LIB_DIR`

**6 consumer repos (each structurally identical):**
- `CMakeLists.txt` — bump `GIT_TAG v1.1.1` -> `GIT_TAG v1.1.2`
- `python/<name>/__init__.py` — add `import openeye.libs` at top (before any other logic) so `os.add_dll_directory()` runs before `.pyd` load

**Do not commit:** this plan file (per `CLAUDE.md`: "Do not commit planning, spec or design files to git").

---

## Task 1: FindOpenEye.cmake — Windows library suffix branch

**Files:**
- Modify: `/Users/johnss51/Development/cpp/cmake-openeye/FindOpenEye.cmake:99-106`

- [ ] **Step 1.1: Read current suffix block**

Run: `sed -n '99,106p' /Users/johnss51/Development/cpp/cmake-openeye/FindOpenEye.cmake`

Expected output:
```
set(_SAVED_CMAKE_FIND_LIBRARY_SUFFIXES ${CMAKE_FIND_LIBRARY_SUFFIXES})
if(OPENEYE_USE_SHARED)
    # For shared linking, look for .dylib/.so first
    if(APPLE)
        set(CMAKE_FIND_LIBRARY_SUFFIXES .dylib .a)
    else()
        set(CMAKE_FIND_LIBRARY_SUFFIXES .so .a)
    endif()
```

- [ ] **Step 1.2: Replace with Windows-aware version**

Apply Edit to `/Users/johnss51/Development/cpp/cmake-openeye/FindOpenEye.cmake`:

old_string:
```cmake
if(OPENEYE_USE_SHARED)
    # For shared linking, look for .dylib/.so first
    if(APPLE)
        set(CMAKE_FIND_LIBRARY_SUFFIXES .dylib .a)
    else()
        set(CMAKE_FIND_LIBRARY_SUFFIXES .so .a)
    endif()
    message(STATUS "OpenEye: Preferring shared libraries for dynamic linking")
endif()
```

new_string:
```cmake
if(OPENEYE_USE_SHARED)
    # For shared linking, look for platform-native import/shared libs first
    if(APPLE)
        set(CMAKE_FIND_LIBRARY_SUFFIXES .dylib .a)
    elseif(WIN32)
        # Windows SDK ships MSVC import libraries (oechem.lib) alongside DLLs.
        # openeye-toolkits wheel ships only DLLs — consumers must set
        # OPENEYE_ROOT to the SDK for link-time discovery.
        set(CMAKE_FIND_LIBRARY_SUFFIXES .lib)
    else()
        set(CMAKE_FIND_LIBRARY_SUFFIXES .so .a)
    endif()
    message(STATUS "OpenEye: Preferring shared libraries for dynamic linking")
endif()
```

- [ ] **Step 1.3: Verify change compiles in CMake-script mode**

Run: `cmake -P /Users/johnss51/Development/cpp/cmake-openeye/FindOpenEye.cmake 2>&1 | head -5`
Expected: No CMake parse errors (may warn about missing OpenEye paths — that's fine).

- [ ] **Step 1.4: Commit**

```bash
cd /Users/johnss51/Development/cpp/cmake-openeye
git add FindOpenEye.cmake
git commit -m "feat: add Windows .lib suffix branch in FindOpenEye"
```

---

## Task 2: FindOpenEye.cmake — POSIX-only versioned library glob

**Files:**
- Modify: `/Users/johnss51/Development/cpp/cmake-openeye/FindOpenEye.cmake:111-123`

- [ ] **Step 2.1: Read current macro**

Run: `sed -n '111,140p' /Users/johnss51/Development/cpp/cmake-openeye/FindOpenEye.cmake`

Expected: the `find_openeye_library` macro with APPLE/else glob branches.

- [ ] **Step 2.2: Make versioned-glob branch POSIX-only**

Apply Edit to `/Users/johnss51/Development/cpp/cmake-openeye/FindOpenEye.cmake`:

old_string:
```cmake
macro(find_openeye_library VAR_NAME LIB_NAME)
    # First try to find versioned shared library in the override directory (openeye-toolkits Python package)
    if(OPENEYE_LIB_DIR AND OPENEYE_USE_SHARED)
        if(APPLE)
            file(GLOB _VERSIONED_LIB "${OPENEYE_LIB_DIR}/lib${LIB_NAME}-*.dylib")
        else()
            file(GLOB _VERSIONED_LIB "${OPENEYE_LIB_DIR}/lib${LIB_NAME}-*.so")
        endif()
        if(_VERSIONED_LIB)
            # Get the first match (should only be one)
            list(GET _VERSIONED_LIB 0 ${VAR_NAME})
            message(STATUS "OpenEye: Found versioned ${LIB_NAME}: ${${VAR_NAME}}")
        endif()
    endif()
```

new_string:
```cmake
macro(find_openeye_library VAR_NAME LIB_NAME)
    # First try to find versioned shared library in the override directory
    # (openeye-toolkits Python package). Windows SDK uses unversioned oechem.lib,
    # and the Windows wheel has no .lib files — fall through to find_library below.
    if(OPENEYE_LIB_DIR AND OPENEYE_USE_SHARED AND NOT WIN32)
        if(APPLE)
            file(GLOB _VERSIONED_LIB "${OPENEYE_LIB_DIR}/lib${LIB_NAME}-*.dylib")
        else()
            file(GLOB _VERSIONED_LIB "${OPENEYE_LIB_DIR}/lib${LIB_NAME}-*.so")
        endif()
        if(_VERSIONED_LIB)
            # Get the first match (should only be one)
            list(GET _VERSIONED_LIB 0 ${VAR_NAME})
            message(STATUS "OpenEye: Found versioned ${LIB_NAME}: ${${VAR_NAME}}")
        endif()
    endif()
```

- [ ] **Step 2.3: Verify file parses**

Run: `cmake -P /Users/johnss51/Development/cpp/cmake-openeye/FindOpenEye.cmake 2>&1 | head -5`
Expected: no parse errors.

- [ ] **Step 2.4: Commit**

```bash
cd /Users/johnss51/Development/cpp/cmake-openeye
git add FindOpenEye.cmake
git commit -m "feat: skip versioned-lib glob on Windows (SDK uses unversioned names)"
```

---

## Task 3: FindOpenEye.cmake — POSIX-only zstd glob

**Files:**
- Modify: `/Users/johnss51/Development/cpp/cmake-openeye/FindOpenEye.cmake:174-178`

- [ ] **Step 3.1: Read current zstd block**

Run: `sed -n '174,180p' /Users/johnss51/Development/cpp/cmake-openeye/FindOpenEye.cmake`

Expected:
```
if(OPENEYE_LIB_DIR AND OPENEYE_USE_SHARED)
    file(GLOB _ZSTD_LIB "${OPENEYE_LIB_DIR}/libzstd*.dylib" "${OPENEYE_LIB_DIR}/libzstd*.so")
    if(_ZSTD_LIB)
        list(GET _ZSTD_LIB 0 OEZSTD_LIBRARY)
```

- [ ] **Step 3.2: Guard with NOT WIN32**

Apply Edit to `/Users/johnss51/Development/cpp/cmake-openeye/FindOpenEye.cmake`:

old_string:
```cmake
if(OPENEYE_LIB_DIR AND OPENEYE_USE_SHARED)
    file(GLOB _ZSTD_LIB "${OPENEYE_LIB_DIR}/libzstd*.dylib" "${OPENEYE_LIB_DIR}/libzstd*.so")
    if(_ZSTD_LIB)
        list(GET _ZSTD_LIB 0 OEZSTD_LIBRARY)
        message(STATUS "OpenEye: Found zstd: ${OEZSTD_LIBRARY}")
    endif()
endif()
```

new_string:
```cmake
# zstd versioned-glob is POSIX-only. On Windows, fall back to find_library below
# which resolves zstd_static / zstd against the SDK's lib/ directory.
if(OPENEYE_LIB_DIR AND OPENEYE_USE_SHARED AND NOT WIN32)
    file(GLOB _ZSTD_LIB "${OPENEYE_LIB_DIR}/libzstd*.dylib" "${OPENEYE_LIB_DIR}/libzstd*.so")
    if(_ZSTD_LIB)
        list(GET _ZSTD_LIB 0 OEZSTD_LIBRARY)
        message(STATUS "OpenEye: Found zstd: ${OEZSTD_LIBRARY}")
    endif()
endif()
```

- [ ] **Step 3.3: Commit**

```bash
cd /Users/johnss51/Development/cpp/cmake-openeye
git add FindOpenEye.cmake
git commit -m "feat: skip versioned zstd glob on Windows"
```

---

## Task 4: FindOpenEye.cmake — Accept OPENEYE_RUNTIME_LIB_DIR cache variable

**Files:**
- Modify: `/Users/johnss51/Development/cpp/cmake-openeye/FindOpenEye.cmake:68-69`

- [ ] **Step 4.1: Read current cache-variable declarations**

Run: `sed -n '67,73p' /Users/johnss51/Development/cpp/cmake-openeye/FindOpenEye.cmake`

Expected:
```
option(OPENEYE_USE_SHARED "Prefer shared OpenEye libraries for dynamic linking" OFF)
set(OPENEYE_LIB_DIR "" CACHE PATH "Override OpenEye library directory (e.g., from openeye-toolkits Python package)")
```

- [ ] **Step 4.2: Add OPENEYE_RUNTIME_LIB_DIR declaration**

Apply Edit to `/Users/johnss51/Development/cpp/cmake-openeye/FindOpenEye.cmake`:

old_string:
```cmake
option(OPENEYE_USE_SHARED "Prefer shared OpenEye libraries for dynamic linking" OFF)
set(OPENEYE_LIB_DIR "" CACHE PATH "Override OpenEye library directory (e.g., from openeye-toolkits Python package)")
```

new_string:
```cmake
option(OPENEYE_USE_SHARED "Prefer shared OpenEye libraries for dynamic linking" OFF)
set(OPENEYE_LIB_DIR "" CACHE PATH "Override OpenEye library directory for link-time discovery (e.g., SDK lib/)")
set(OPENEYE_RUNTIME_LIB_DIR "" CACHE PATH "Runtime shared-library directory (e.g., openeye-toolkits wheel openeye/libs/); used for RPATH on POSIX")

if(OPENEYE_RUNTIME_LIB_DIR)
    message(STATUS "OpenEye: Runtime library directory: ${OPENEYE_RUNTIME_LIB_DIR}")
endif()
```

- [ ] **Step 4.3: Commit**

```bash
cd /Users/johnss51/Development/cpp/cmake-openeye
git add FindOpenEye.cmake
git commit -m "feat: add OPENEYE_RUNTIME_LIB_DIR cache variable"
```

---

## Task 5: FindOpenEyePython.cmake — Set OPENEYE_RUNTIME_LIB_DIR instead of overriding OPENEYE_LIB_DIR

**Files:**
- Modify: `/Users/johnss51/Development/cpp/cmake-openeye/FindOpenEyePython.cmake:113-115`
- Modify: `/Users/johnss51/Development/cpp/cmake-openeye/FindOpenEyePython.cmake:6,17`

- [ ] **Step 5.1: Update header comment block**

Run: `sed -n '5,18p' /Users/johnss51/Development/cpp/cmake-openeye/FindOpenEyePython.cmake`

Expected: comment lines referencing `OPENEYE_LIB_DIR` as the FindOpenEye consumption point.

- [ ] **Step 5.2: Update header comments to new variable name**

Apply Edit to `/Users/johnss51/Development/cpp/cmake-openeye/FindOpenEyePython.cmake`:

old_string:
```cmake
# This module queries the installed openeye-toolkits Python package to find
# the shared library directory and marketing version. It sets variables that
# FindOpenEye.cmake consumes (OPENEYE_LIB_DIR, OPENEYE_USE_SHARED).
```

new_string:
```cmake
# This module queries the installed openeye-toolkits Python package to find
# the shared library directory and marketing version. It sets variables that
# FindOpenEye.cmake and OpenEyeSWIG.cmake consume
# (OPENEYE_RUNTIME_LIB_DIR for RPATH, OpenEyePython_PLATFORM).
```

- [ ] **Step 5.3: Update OPENEYE_LIB_DIR assignment to OPENEYE_RUNTIME_LIB_DIR**

Run: `sed -n '112,116p' /Users/johnss51/Development/cpp/cmake-openeye/FindOpenEyePython.cmake`

Expected:
```
# Set variables for FindOpenEye.cmake consumption
set(OPENEYE_LIB_DIR "${_OE_LIB_DIR}" CACHE PATH "Override OpenEye library directory (e.g., from openeye-toolkits Python package)" FORCE)
set(OPENEYE_TOOLKITS_VERSION "${_OE_MARKETING_VERSION}" CACHE STRING "OpenEye toolkits marketing version from Python package")
```

Apply Edit:

old_string:
```cmake
# Set variables for FindOpenEye.cmake consumption
set(OPENEYE_LIB_DIR "${_OE_LIB_DIR}" CACHE PATH "Override OpenEye library directory (e.g., from openeye-toolkits Python package)" FORCE)
set(OPENEYE_TOOLKITS_VERSION "${_OE_MARKETING_VERSION}" CACHE STRING "OpenEye toolkits marketing version from Python package")
```

new_string:
```cmake
# Set variables for FindOpenEye.cmake / OpenEyeSWIG.cmake consumption.
# OPENEYE_RUNTIME_LIB_DIR points at the wheel's openeye/libs/ directory (contains
# versioned .so/.dylib on POSIX, flat .dll on Windows). It is consumed by
# OpenEyeSWIG.cmake to compute RPATH on POSIX; Windows resolves DLLs at Python
# import time via openeye.libs' os.add_dll_directory() side effect.
# We intentionally do NOT override OPENEYE_LIB_DIR — that points at the C++ SDK
# lib/ directory for link-time library discovery, and on Windows the wheel has
# no .lib import libraries so overriding it would break the MSVC linker.
set(OPENEYE_RUNTIME_LIB_DIR "${_OE_LIB_DIR}" CACHE PATH "Runtime shared-library directory from openeye-toolkits Python package" FORCE)
set(OPENEYE_TOOLKITS_VERSION "${_OE_MARKETING_VERSION}" CACHE STRING "OpenEye toolkits marketing version from Python package")
```

- [ ] **Step 5.4: Verify parse**

Run: `cmake -P /Users/johnss51/Development/cpp/cmake-openeye/FindOpenEyePython.cmake 2>&1 | head -5`
Expected: no parse errors. Module will emit a "Python3_EXECUTABLE not set" fatal error — that's fine, script mode can't do find_package(Python3).

If the fatal error above prevents parsing, run instead: `cmake -E cmake_echo_color --normal "$(head -c 1 /Users/johnss51/Development/cpp/cmake-openeye/FindOpenEyePython.cmake)"` (just confirms file is present and readable).

- [ ] **Step 5.5: Commit**

```bash
cd /Users/johnss51/Development/cpp/cmake-openeye
git add FindOpenEyePython.cmake
git commit -m "feat: expose OPENEYE_RUNTIME_LIB_DIR from openeye-toolkits probe

Stop force-overriding OPENEYE_LIB_DIR (which breaks Windows link-time
discovery — the wheel ships DLLs but no .lib files). The wheel dir is
now exposed as OPENEYE_RUNTIME_LIB_DIR for use by OpenEyeSWIG RPATH."
```

---

## Task 6: OpenEyeSWIG.cmake — RPATH source and explicit Windows branch

**Files:**
- Modify: `/Users/johnss51/Development/cpp/cmake-openeye/OpenEyeSWIG.cmake:186-210`

- [ ] **Step 6.1: Read current RPATH block**

Run: `sed -n '185,215p' /Users/johnss51/Development/cpp/cmake-openeye/OpenEyeSWIG.cmake`

Expected:
```
    if(APPLE)
        if(OpenEye_LIBRARY_TYPE STREQUAL "SHARED")
            set_target_properties(${_TARGET_NAME} PROPERTIES
                INSTALL_RPATH "@loader_path;@loader_path/../openeye/libs/${_OE_SWIG_PLATFORM}"
                ...
```

- [ ] **Step 6.2: Replace RPATH block — add WIN32 no-op branch + keep POSIX behavior**

Apply Edit to `/Users/johnss51/Development/cpp/cmake-openeye/OpenEyeSWIG.cmake`:

old_string:
```cmake
    if(APPLE)
        if(OpenEye_LIBRARY_TYPE STREQUAL "SHARED")
            set_target_properties(${_TARGET_NAME} PROPERTIES
                INSTALL_RPATH "@loader_path;@loader_path/../openeye/libs/${_OE_SWIG_PLATFORM}"
                BUILD_WITH_INSTALL_RPATH TRUE
            )
            message(STATUS "${ARG_NAME}: RPATH set for OpenEye Python package: @loader_path/../openeye/libs/${_OE_SWIG_PLATFORM}")
        else()
            set_target_properties(${_TARGET_NAME} PROPERTIES
                INSTALL_RPATH "@loader_path"
                BUILD_WITH_INSTALL_RPATH TRUE
            )
        endif()
    elseif(UNIX)
        if(OpenEye_LIBRARY_TYPE STREQUAL "SHARED")
            set_target_properties(${_TARGET_NAME} PROPERTIES
                INSTALL_RPATH "$ORIGIN:$ORIGIN/../openeye/libs/${_OE_SWIG_PLATFORM}"
                BUILD_WITH_INSTALL_RPATH TRUE
            )
        else()
            set_target_properties(${_TARGET_NAME} PROPERTIES
                INSTALL_RPATH "$ORIGIN"
                BUILD_WITH_INSTALL_RPATH TRUE
            )
        endif()
    endif()
```

new_string:
```cmake
    if(APPLE)
        if(OpenEye_LIBRARY_TYPE STREQUAL "SHARED")
            set_target_properties(${_TARGET_NAME} PROPERTIES
                INSTALL_RPATH "@loader_path;@loader_path/../openeye/libs/${_OE_SWIG_PLATFORM}"
                BUILD_WITH_INSTALL_RPATH TRUE
            )
            message(STATUS "${ARG_NAME}: RPATH set for OpenEye Python package: @loader_path/../openeye/libs/${_OE_SWIG_PLATFORM}")
        else()
            set_target_properties(${_TARGET_NAME} PROPERTIES
                INSTALL_RPATH "@loader_path"
                BUILD_WITH_INSTALL_RPATH TRUE
            )
        endif()
    elseif(WIN32)
        # Windows has no RPATH. DLL resolution happens at Python import time via
        # openeye.libs' os.add_dll_directory() side effect — the consumer's
        # python/<pkg>/__init__.py must `import openeye.libs` before loading the
        # SWIG .pyd module.
        message(STATUS "${ARG_NAME}: Windows — no RPATH; DLL resolution via openeye.libs at import time")
    elseif(UNIX)
        if(OpenEye_LIBRARY_TYPE STREQUAL "SHARED")
            set_target_properties(${_TARGET_NAME} PROPERTIES
                INSTALL_RPATH "$ORIGIN:$ORIGIN/../openeye/libs/${_OE_SWIG_PLATFORM}"
                BUILD_WITH_INSTALL_RPATH TRUE
            )
        else()
            set_target_properties(${_TARGET_NAME} PROPERTIES
                INSTALL_RPATH "$ORIGIN"
                BUILD_WITH_INSTALL_RPATH TRUE
            )
        endif()
    endif()
```

- [ ] **Step 6.3: Commit**

```bash
cd /Users/johnss51/Development/cpp/cmake-openeye
git add OpenEyeSWIG.cmake
git commit -m "feat: explicit Windows no-op RPATH branch in OpenEyeSWIG"
```

---

## Task 7: cmake-openeye — verify test-cmake CI passes on all three platforms

**Files:**
- Read-only reference: `/Users/johnss51/Development/cpp/cmake-openeye/.github/workflows/test.yml`
- Read-only reference: `/Users/johnss51/Development/cpp/cmake-openeye/tests/test_target_assertions.cmake`

- [ ] **Step 7.1: Push all commits to master**

```bash
cd /Users/johnss51/Development/cpp/cmake-openeye
git log --oneline origin/master..HEAD  # Show what will push
git push origin master
```

Expected output: 4–6 new commits pushed.

- [ ] **Step 7.2: Watch the test-cmake workflow**

```bash
HTTPS_PROXY=<corporate proxy URL> gh run list -R scott-arne/cmake-openeye --workflow=test.yml --limit=1
```

Capture the run ID. Then:

```bash
HTTPS_PROXY=<corporate proxy URL> gh run watch <run-id> -R scott-arne/cmake-openeye
```

Expected: linux, macos, windows SDK matrix all green.

- [ ] **Step 7.3: If Windows fails, read the log**

```bash
HTTPS_PROXY=<corporate proxy URL> gh run view <run-id> -R scott-arne/cmake-openeye --log-failed | head -200
```

Debug fix options (most common failure mode):
- **`OECHEM_LIBRARY-NOTFOUND`**: SDK `lib/` does not contain `oechem.lib`. Inspect SDK layout: `sdk_inner=$(find "${RUNNER_TEMP}/openeye-extract" ...)` then `ls "${sdk_inner}/lib/" | grep -i oechem`. If names differ (e.g. `libOEChem.lib`, `oechem_s.lib`), adjust `NAMES` list in the macro.
- **Fix, commit, push, re-run workflow.**

Only proceed to Task 8 when this task is green.

---

## Task 8: cmake-openeye — tag and push v1.1.2

**Files:**
- None modified.

- [ ] **Step 8.1: Verify master is at the intended commit**

```bash
cd /Users/johnss51/Development/cpp/cmake-openeye
git log --oneline -6
git status
```

Expected: clean working tree, HEAD is the "Windows no-op RPATH" commit or later.

- [ ] **Step 8.2: Create annotated tag**

```bash
cd /Users/johnss51/Development/cpp/cmake-openeye
git tag -a v1.1.2 -m "v1.1.2: Windows native link-time discovery

- Split OPENEYE_LIB_DIR (link, SDK) from OPENEYE_RUNTIME_LIB_DIR (runtime, wheel)
- Windows .lib suffix branch in FindOpenEye
- POSIX-only versioned-glob (SDK on Windows uses unversioned names)
- Explicit WIN32 no-op RPATH branch in OpenEyeSWIG
- FindOpenEyePython exposes OPENEYE_RUNTIME_LIB_DIR instead of overriding OPENEYE_LIB_DIR"
```

- [ ] **Step 8.3: Push tag**

```bash
cd /Users/johnss51/Development/cpp/cmake-openeye
git push origin v1.1.2
```

Expected: `* [new tag]         v1.1.2 -> v1.1.2`.

- [ ] **Step 8.4: Verify tag visible on GitHub**

```bash
HTTPS_PROXY=<corporate proxy URL> gh api repos/scott-arne/cmake-openeye/git/refs/tags/v1.1.2 --jq '.ref'
```

Expected output: `refs/tags/v1.1.2`.

---

## Task 9: oeselect — add `import openeye.libs` to __init__.py

**Files:**
- Modify: `/Users/johnss51/Development/cpp/oeselect/python/oeselect/__init__.py` (top of file, after module docstring, before `import os`)

- [ ] **Step 9.1: Locate the insertion point**

Run: `grep -n '^import os$\|^import re$\|^import warnings' /Users/johnss51/Development/cpp/oeselect/python/oeselect/__init__.py | head -3`

Expected: first `import os` on a line near the top (directly under the module docstring and `__version__` block).

- [ ] **Step 9.2: Insert `import openeye.libs` before the first user-facing import**

Apply Edit to `/Users/johnss51/Development/cpp/oeselect/python/oeselect/__init__.py`:

old_string:
```python
import os
import re
import warnings

# Version info
__version__ = "1.2.0"
```

new_string:
```python
# Ensure OpenEye DLLs are on Windows' DLL search path before the .pyd loads.
# openeye.libs calls os.add_dll_directory() on its own libs/ dir at import time.
# Harmless on Linux/macOS (openeye-toolkits is a runtime dependency anyway).
import openeye.libs  # noqa: F401

import os
import re
import warnings

# Version info
__version__ = "1.2.0"
```

- [ ] **Step 9.3: Smoke-test the import locally (macOS, should not regress)**

```bash
cd /Users/johnss51/Development/cpp/oeselect
/Users/johnss51/Applications/miniforge3/envs/main/bin/python -c "
import sys
sys.path.insert(0, 'python')
import oeselect
print('OK:', oeselect.__version__)
"
```

Expected: `OK: 1.2.0`. If it fails with `ModuleNotFoundError: openeye.libs`, then `openeye-toolkits` is missing from the test env — ensure it is installed via `pip show openeye-toolkits` before re-running.

- [ ] **Step 9.4: Commit**

```bash
cd /Users/johnss51/Development/cpp/oeselect
git add python/oeselect/__init__.py
git commit -m "fix: import openeye.libs for Windows DLL search path"
```

---

## Task 10: oeselect — bump cmake-openeye to v1.1.2

**Files:**
- Modify: `/Users/johnss51/Development/cpp/oeselect/CMakeLists.txt:31`

- [ ] **Step 10.1: Read current GIT_TAG**

Run: `grep -n "GIT_TAG" /Users/johnss51/Development/cpp/oeselect/CMakeLists.txt | head -3`

Expected: `32:    GIT_TAG v1.1.1` (with cmake_openeye declared between lines 28–33).

- [ ] **Step 10.2: Bump to v1.1.2**

Apply Edit to `/Users/johnss51/Development/cpp/oeselect/CMakeLists.txt`:

old_string:
```cmake
FetchContent_Declare(
    cmake_openeye
    GIT_REPOSITORY https://github.com/scott-arne/cmake-openeye.git
    GIT_TAG v1.1.1
    GIT_SHALLOW TRUE
)
```

new_string:
```cmake
FetchContent_Declare(
    cmake_openeye
    GIT_REPOSITORY https://github.com/scott-arne/cmake-openeye.git
    GIT_TAG v1.1.2
    GIT_SHALLOW TRUE
)
```

- [ ] **Step 10.3: Verify local configure still works on macOS**

```bash
cd /Users/johnss51/Development/cpp/oeselect
rm -rf build/ci-smoke
cmake -S . -B build/ci-smoke \
  -DOESELECT_BUILD_TESTS=OFF \
  -DOESELECT_BUILD_PYTHON=OFF \
  -DOPENEYE_ROOT=$OPENEYE_ROOT \
  2>&1 | tail -30
```

Expected: configuration succeeds, reports `OpenEye: Using library directory override` or finds libs via SDK `lib/`. If OPENEYE_ROOT isn't set in your shell, skip this step — full validation happens in CI (Task 12).

- [ ] **Step 10.4: Commit**

```bash
cd /Users/johnss51/Development/cpp/oeselect
git add CMakeLists.txt
git commit -m "deps: bump cmake-openeye to v1.1.2 (Windows link-time support)"
```

---

## Task 11: oeselect — push branch and verify Linux/macOS regression-free

**Files:**
- None modified.

- [ ] **Step 11.1: Identify current branch and push**

```bash
cd /Users/johnss51/Development/cpp/oeselect
git rev-parse --abbrev-ref HEAD
git log --oneline origin/$(git rev-parse --abbrev-ref HEAD)..HEAD 2>/dev/null || echo "New branch"
git push origin HEAD
```

Expected: 2 new commits pushed (`import openeye.libs` + `deps: bump cmake-openeye`).

- [ ] **Step 11.2: Trigger build-wheels workflow via workflow_dispatch**

```bash
cd /Users/johnss51/Development/cpp/oeselect
BRANCH=$(git rev-parse --abbrev-ref HEAD)
HTTPS_PROXY=<corporate proxy URL> gh workflow run build-wheels.yml -R $(gh repo view --json nameWithOwner -q .nameWithOwner) --ref "$BRANCH"
sleep 5
HTTPS_PROXY=<corporate proxy URL> gh run list --workflow=build-wheels.yml --limit=1
```

Expected: one run queued, capture its RUN_ID.

- [ ] **Step 11.3: Watch the run**

```bash
HTTPS_PROXY=<corporate proxy URL> gh run watch <RUN_ID> -R scott-arne/oeselect --exit-status
```

Expected on success: `build-linux (x86_64)`, `build-linux (aarch64)`, `build-macos`, `build-windows`, `collect-wheels` all ✓.

---

## Task 12: oeselect — debug Windows CI if it fails

**Files:**
- Iterate on: `/Users/johnss51/Development/cpp/cmake-openeye/FindOpenEye.cmake` (most likely)
- Iterate on: `/Users/johnss51/Development/cpp/oeselect/python/oeselect/__init__.py` (possible fallback)

- [ ] **Step 12.1: If Windows fails, pull the failing job's log**

```bash
HTTPS_PROXY=<corporate proxy URL> gh run view <RUN_ID> -R scott-arne/oeselect --log-failed > /tmp/oeselect-win-fail.log
less /tmp/oeselect-win-fail.log
```

- [ ] **Step 12.2: Diagnose against expected failure modes**

| Symptom in log | Root cause | Fix |
|---|---|---|
| `OECHEM_LIBRARY-NOTFOUND` or `Could NOT find OpenEye (missing: OECHEM_LIBRARY ...)` | SDK `.lib` naming differs | Inspect `${OPENEYE_ROOT}/lib` content in CI job; adjust `NAMES` or glob |
| `LNK1104: cannot open file 'python3.lib'` | Py stable ABI link dir missing | Already handled in OpenEyeSWIG.cmake line ~105; confirm `Py_LIMITED_API` path taken |
| `ImportError: DLL load failed while importing _oeselect` in pytest | Runtime DLL resolution fails | Apply fallback from Step 12.3 |
| `ModuleNotFoundError: No module named 'openeye.libs'` | openeye-toolkits install step skipped or ordered wrong in CI | Workflow ordering bug — inspect job YAML |

- [ ] **Step 12.3: Apply explicit os.add_dll_directory fallback (only if Step 12.2 indicates DLL-load failure)**

Apply Edit to `/Users/johnss51/Development/cpp/oeselect/python/oeselect/__init__.py`:

old_string:
```python
# Ensure OpenEye DLLs are on Windows' DLL search path before the .pyd loads.
# openeye.libs calls os.add_dll_directory() on its own libs/ dir at import time.
# Harmless on Linux/macOS (openeye-toolkits is a runtime dependency anyway).
import openeye.libs  # noqa: F401
```

new_string:
```python
# Ensure OpenEye DLLs are on Windows' DLL search path before the .pyd loads.
# We explicitly call os.add_dll_directory() rather than relying on openeye.libs'
# import side effect, because the latter has varied across Python versions.
import sys as _sys
if _sys.platform == "win32":
    import os as _os
    import openeye.libs as _oelibs
    _os.add_dll_directory(_os.path.dirname(_oelibs.__file__))
    del _oelibs, _os
else:
    import openeye.libs  # noqa: F401
del _sys
```

Then: commit, push, re-run workflow per Step 11.2.

- [ ] **Step 12.4: Repeat until all 4 platforms green**

Loop Steps 12.1–12.3 (with cmake-openeye side fixes + tag bump if the fix is in FindOpenEye/OpenEyeSWIG) until build-wheels.yml passes all 4 matrix cells. Expected iterations: 1–2.

Only proceed to Task 13 after this task reports green.

---

## Task 13: Propagate to oemaestro

**Files:**
- Modify: `/Users/johnss51/Development/cpp/oemaestro/CMakeLists.txt` (GIT_TAG line)
- Modify: `/Users/johnss51/Development/cpp/oemaestro/python/oemaestro/__init__.py`

- [ ] **Step 13.1: Bump cmake-openeye tag**

Run: `grep -n "cmake-openeye" /Users/johnss51/Development/cpp/oemaestro/CMakeLists.txt`
Expected: a FetchContent_Declare block with `GIT_TAG v1.1.X`.

Apply Edit to `/Users/johnss51/Development/cpp/oemaestro/CMakeLists.txt`:

old_string:
```cmake
    GIT_REPOSITORY https://github.com/scott-arne/cmake-openeye.git
    GIT_TAG v1.1.1
```

new_string:
```cmake
    GIT_REPOSITORY https://github.com/scott-arne/cmake-openeye.git
    GIT_TAG v1.1.2
```

If the old `GIT_TAG` is not `v1.1.1` (e.g., still `v1.1.0` from an earlier skip), inspect and substitute whatever is present.

- [ ] **Step 13.2: Insert openeye.libs import into __init__.py**

Run: `head -5 /Users/johnss51/Development/cpp/oemaestro/python/oemaestro/__init__.py`

Identify the first non-docstring, non-blank line. It will be one of: `import os`, `import sys`, `"""`-terminator + blank + import, etc.

Insert *after* the module docstring but *before* the first `import` statement:

```python
# Ensure OpenEye DLLs are on Windows' DLL search path before the .pyd loads.
# openeye.libs calls os.add_dll_directory() on its own libs/ dir at import time.
# Harmless on Linux/macOS (openeye-toolkits is a runtime dependency anyway).
import openeye.libs  # noqa: F401
```

If Task 12.3 promoted the fallback form, use the `sys.platform == "win32"` variant instead — use the same form that succeeded on oeselect.

- [ ] **Step 13.3: Smoke-test import**

```bash
cd /Users/johnss51/Development/cpp/oemaestro
/Users/johnss51/Applications/miniforge3/envs/main/bin/python -c "
import sys
sys.path.insert(0, 'python')
import oemaestro
print('OK')
"
```

Expected: `OK` (may print warnings about missing build_info — ignore).

- [ ] **Step 13.4: Commit and push to branch**

```bash
cd /Users/johnss51/Development/cpp/oemaestro
git add CMakeLists.txt python/oemaestro/__init__.py
git commit -m "deps: bump cmake-openeye to v1.1.2, fix Windows DLL resolution"
git push origin HEAD
```

- [ ] **Step 13.5: Trigger and verify CI**

```bash
cd /Users/johnss51/Development/cpp/oemaestro
BRANCH=$(git rev-parse --abbrev-ref HEAD)
HTTPS_PROXY=<corporate proxy URL> gh workflow run build-wheels.yml --ref "$BRANCH"
sleep 5
HTTPS_PROXY=<corporate proxy URL> gh run list --workflow=build-wheels.yml --limit=1
# Then gh run watch <id> --exit-status
```

Expected: all 4 platforms green.

---

## Task 14: Propagate to maptitude

**Files:**
- Modify: `/Users/johnss51/Development/cpp/maptitude/CMakeLists.txt`
- Modify: `/Users/johnss51/Development/cpp/maptitude/python/maptitude/__init__.py`

- [ ] **Step 14.1: Bump cmake-openeye tag**

Apply Edit to `/Users/johnss51/Development/cpp/maptitude/CMakeLists.txt`:

old_string:
```cmake
    GIT_REPOSITORY https://github.com/scott-arne/cmake-openeye.git
    GIT_TAG v1.1.1
```

new_string:
```cmake
    GIT_REPOSITORY https://github.com/scott-arne/cmake-openeye.git
    GIT_TAG v1.1.2
```

If the current tag differs from `v1.1.1`, substitute whatever is present.

- [ ] **Step 14.2: Insert openeye.libs import**

Insert the same block used in Step 13.2 (use the form that worked on oeselect) after the module docstring and before the first `import` statement.

- [ ] **Step 14.3: Smoke-test**

```bash
cd /Users/johnss51/Development/cpp/maptitude
/Users/johnss51/Applications/miniforge3/envs/main/bin/python -c "
import sys
sys.path.insert(0, 'python')
import maptitude
print('OK')
"
```

Expected: `OK`.

- [ ] **Step 14.4: Commit, push, CI**

```bash
cd /Users/johnss51/Development/cpp/maptitude
git add CMakeLists.txt python/maptitude/__init__.py
git commit -m "deps: bump cmake-openeye to v1.1.2, fix Windows DLL resolution"
git push origin HEAD
BRANCH=$(git rev-parse --abbrev-ref HEAD)
HTTPS_PROXY=<corporate proxy URL> gh workflow run build-wheels.yml --ref "$BRANCH"
```

Expected: new run queued. Watch until green.

---

## Task 15: Propagate to oecluster

**Files:**
- Modify: `/Users/johnss51/Development/cpp/oecluster/CMakeLists.txt`
- Modify: `/Users/johnss51/Development/cpp/oecluster/python/oecluster/__init__.py`

- [ ] **Step 15.1: Bump cmake-openeye tag**

Apply Edit to `/Users/johnss51/Development/cpp/oecluster/CMakeLists.txt`:

old_string:
```cmake
    GIT_REPOSITORY https://github.com/scott-arne/cmake-openeye.git
    GIT_TAG v1.1.1
```

new_string:
```cmake
    GIT_REPOSITORY https://github.com/scott-arne/cmake-openeye.git
    GIT_TAG v1.1.2
```

- [ ] **Step 15.2: Insert openeye.libs import**

Insert the same block used in Step 13.2 into `/Users/johnss51/Development/cpp/oecluster/python/oecluster/__init__.py` after the module docstring and before the first `import` statement.

- [ ] **Step 15.3: Smoke-test**

```bash
cd /Users/johnss51/Development/cpp/oecluster
/Users/johnss51/Applications/miniforge3/envs/main/bin/python -c "
import sys
sys.path.insert(0, 'python')
import oecluster
print('OK')
"
```

Expected: `OK`.

- [ ] **Step 15.4: Commit, push, CI**

```bash
cd /Users/johnss51/Development/cpp/oecluster
git add CMakeLists.txt python/oecluster/__init__.py
git commit -m "deps: bump cmake-openeye to v1.1.2, fix Windows DLL resolution"
git push origin HEAD
BRANCH=$(git rev-parse --abbrev-ref HEAD)
HTTPS_PROXY=<corporate proxy URL> gh workflow run build-wheels.yml --ref "$BRANCH"
```

Expected: run queued; watch until green.

---

## Task 16: Propagate to oemmpa

**Files:**
- Modify: `/Users/johnss51/Development/cpp/oemmpa/CMakeLists.txt`
- Modify: `/Users/johnss51/Development/cpp/oemmpa/python/oemmpa/src/oemmpa/__init__.py`

- [ ] **Step 16.1: Bump cmake-openeye tag**

Apply Edit to `/Users/johnss51/Development/cpp/oemmpa/CMakeLists.txt`:

old_string:
```cmake
    GIT_REPOSITORY https://github.com/scott-arne/cmake-openeye.git
    GIT_TAG v1.1.1
```

new_string:
```cmake
    GIT_REPOSITORY https://github.com/scott-arne/cmake-openeye.git
    GIT_TAG v1.1.2
```

If tag differs, substitute.

- [ ] **Step 16.2: Insert openeye.libs import into oemmpa package __init__.py**

The oemmpa package lives under `python/oemmpa/src/oemmpa/` (scikit-build-core src-layout). The `__init__.py` of interest is `/Users/johnss51/Development/cpp/oemmpa/python/oemmpa/src/oemmpa/__init__.py` — NOT the `oemmpa-cli` or `tests/` variants.

Insert the same block used in Step 13.2 at that path after the module docstring and before the first `import` statement.

- [ ] **Step 16.3: Smoke-test**

```bash
cd /Users/johnss51/Development/cpp/oemmpa
/Users/johnss51/Applications/miniforge3/envs/main/bin/python -c "
import sys
sys.path.insert(0, 'python/oemmpa/src')
import oemmpa
print('OK')
"
```

Expected: `OK`.

- [ ] **Step 16.4: Commit, push, CI**

```bash
cd /Users/johnss51/Development/cpp/oemmpa
git add CMakeLists.txt python/oemmpa/src/oemmpa/__init__.py
git commit -m "deps: bump cmake-openeye to v1.1.2, fix Windows DLL resolution"
git push origin HEAD
BRANCH=$(git rev-parse --abbrev-ref HEAD)
HTTPS_PROXY=<corporate proxy URL> gh workflow run build-wheels.yml --ref "$BRANCH"
```

Expected: run queued; watch until green.

---

## Task 17: Propagate to cookiecutter/openeye-swig template

**Files:**
- Modify: `/Users/johnss51/Development/cookiecutter/openeye-swig/{{cookiecutter.project_slug}}/CMakeLists.txt`
- Modify: `/Users/johnss51/Development/cookiecutter/openeye-swig/{{cookiecutter.project_slug}}/python/{{cookiecutter.project_slug}}/__init__.py`

- [ ] **Step 17.1: Bump cmake-openeye tag**

Apply Edit:

old_string:
```cmake
    GIT_REPOSITORY https://github.com/scott-arne/cmake-openeye.git
    GIT_TAG v1.1.1
```

new_string:
```cmake
    GIT_REPOSITORY https://github.com/scott-arne/cmake-openeye.git
    GIT_TAG v1.1.2
```

- [ ] **Step 17.2: Insert openeye.libs import into template __init__.py**

Insert the same block used in Step 13.2 at `/Users/johnss51/Development/cookiecutter/openeye-swig/{{cookiecutter.project_slug}}/python/{{cookiecutter.project_slug}}/__init__.py` after any cookiecutter docstring tokens and before the first non-Jinja `import`.

- [ ] **Step 17.3: Commit (no CI runs against a cookiecutter template directly)**

```bash
cd /Users/johnss51/Development/cookiecutter/openeye-swig
git add '{{cookiecutter.project_slug}}/CMakeLists.txt' '{{cookiecutter.project_slug}}/python/{{cookiecutter.project_slug}}/__init__.py'
git commit -m "deps: bump cmake-openeye to v1.1.2, fix Windows DLL resolution"
git push origin HEAD
```

Expected: push succeeds.

---

## Task 18: Close out Phase B

**Files:**
- None modified.

- [ ] **Step 18.1: Confirm all 6 consumer CI runs are green**

For each of oeselect, oemaestro, maptitude, oecluster, oemmpa:
```bash
HTTPS_PROXY=<corporate proxy URL> gh run list -R scott-arne/<repo> --workflow=build-wheels.yml --limit=1
```

Expected: most recent run `completed` with `success` conclusion.

- [ ] **Step 18.2: Summarize results**

Print a table of repo/run-id/conclusion/url. Report any that aren't green for further iteration.

- [ ] **Step 18.3: No git actions — nothing to commit in the monitoring step.**

Plan ends here. Phase C (re-tagging broken releases) is a separate task tracked as TaskID #64.

---

## Self-Review Notes

1. **Spec coverage:**
   - Section 2 (Variable Model) -> Tasks 4 (declare `OPENEYE_RUNTIME_LIB_DIR`) + 5 (set it in FindOpenEyePython).
   - Section 3 (FindOpenEye.cmake changes) -> Tasks 1, 2, 3, 4.
   - Section 4 (FindOpenEyePython + OpenEyeSWIG) -> Tasks 5, 6.
   - Section 5 (Consumer Project Changes) -> Tasks 9, 10, 13, 14, 15, 16, 17.
   - Section 6 (Rollout Order) -> Tasks 7, 8, 11, 12, 13–17.
   - Section 7 (Testing) -> Tasks 7, 11, 12, 13.5, 14.4, 15.4, 16.4.
   - Section 8 (Fallback Strategy) -> Task 12.3.

2. **Placeholder scan:** No TBDs. Diagnosis table in Task 12.2 is explicit. Task 13 notes the possible `GIT_TAG` drift (handled by "substitute whatever is present" instruction — not a placeholder, a conditional).

3. **Type consistency:** `OPENEYE_RUNTIME_LIB_DIR` used identically in Tasks 4, 5, 6. `v1.1.2` tag used identically in Tasks 8, 10, 13, 14, 15, 16, 17. `openeye.libs` import block repeated verbatim (per skill: "repeat the code").
