# Gaussian FCHK Reader Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Add a read-only Gaussian formatted-checkpoint (`.fchk`, `.fch`) format handler that parses one `OEChem::OEMol` per file (atoms + Bohr→Ångström coordinates) plus a small set of QM scalars attached as typed generic data.

**Architecture:** A built-in `FchkMolSource` (a `MolSource`) parses the self-describing labeled-record format with an order-independent scan (Approach A): each record's fixed-column header is classified, consumed sections are read, and unconsumed arrays are skipped by declared `N=` line count. A `FchkHandler` (a `FormatHandler`) registers the format via `OEIO_REGISTER_FORMAT` and is force-linked into the SWIG module, exactly like the existing CUBE handler. A new neutral internal header `include/oeio/detail/parse_util.h` holds parse/validation primitives shared with the CUBE reader (behavior-preserving refactor). No writer, no new public API — FCHK reuses `oeio.read(path)` and normal iteration.

**Tech Stack:** C++17, OpenEye Toolkits (`OEChem::OEMol`, typed generic data), SWIG-Python, GoogleTest (C++), pytest (Python), CMake.

## Global Constraints

- **Target version:** 0.5.0 (bump from 0.4.0) in `include/oeio/version.h`, `pyproject.toml`, `python/pyproject.toml`.
- **C++ standard:** C++17 (match existing sources).
- **Exceptions:** all parse failures raise `oeio::FormatError`; file-open failures raise `oeio::FileError` (from `include/oeio/exceptions.h`).
- **Naming (per repo convention):** classes `PascalCase`, methods `PascalCase`, free functions `lower_snake_case`, constants `CAPITAL_SNAKE_CASE`, variables `lower_snake_case`. Doxygen/reST comments; comments justify *why*.
- **No AI-attribution** in any commit message, comment, or file content. No `Co-Authored-By`.
- **Do not commit** this plan or the spec (both under gitignored `docs/hyperpowers/`).
- **Coordinates** in FCHK are atomic units (Bohr); convert to Ångström with the shared `BOHR_TO_ANGSTROM` constant.
- **Local build/test commands** (interpreter + OpenEye root must be passed explicitly; the committed CMake preset points at a defunct interpreter):
  ```bash
  PY=/Users/johnss51/Applications/micromamba/envs/main/bin/python
  OE=/Users/johnss51/Support/openeye/lib/openeye/toolkits/2025.2.1/macOS-14.8-clang++16-universal
  cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DOEIO_BUILD_TESTS=ON \
    -DOEIO_BUILD_PYTHON=ON -DOEIO_BUILD_BENCHMARKS=OFF \
    -DOPENEYE_ROOT=$OE -DPython3_EXECUTABLE=$PY
  cmake --build build --target oeio_tests oeio_python -j8
  (cd build && ctest --output-on-failure)      # C++
  $PY -m pytest -q                              # Python (run from repo root)
  ```

---

## File Structure

**New files:**
- `include/oeio/detail/parse_util.h` — shared parse/validation primitives in `namespace oeio::detail` (Task 1).
- `include/oeio/fchk_handler.h` — `FchkMolSource` + `FchkHandler` declarations (Task 2).
- `src/fchk_reader.cpp` — the parser (Task 2).
- `src/fchk_handler.cpp` — handler factory + `OEIO_REGISTER_FORMAT` + force-link (Task 3).
- `tests/cpp/test_fchk_handler.cpp` — C++ tests (Tasks 2–3).
- `tests/python/test_fchk.py` — Python tests (Task 4).
- Malformed fixtures under `tests/data/` (Tasks 2–4).

**Modified files:**
- `include/oeio/cube_grid.h`, `src/cube_reader.cpp` — consume the shared header (Task 1).
- `CMakeLists.txt` (lib sources), `tests/cpp/CMakeLists.txt` (test source) (Tasks 2–3).
- `swig/oeio.i` — force-link line (Task 3).
- `README.md`, `CHANGELOG.md`, version files, `examples/01-Introduction.ipynb` (Task 5).

**Fixtures:** the real `tests/data/example.fchk` is present in the working tree
but is **not yet git-tracked** (`git status` shows it as untracked). It is a new
fixture the C++ tests, Python fixtures, and notebook all depend on, so the plan
must `git add` it (in Task 2, alongside the parser tests that first use it). Do
not modify its contents.

---

## Task 1: Shared parse-util header + CUBE refactor (behavior-preserving)

Move the small parse/validation primitives out of `cube_reader.cpp`/`cube_grid.h` into a neutral internal header so the FCHK reader can reuse them. This is a pure refactor: **no behavior change**, and the entire existing CUBE suite must still pass. (Verified: no CUBE test asserts on exact error-message text, so keeping the messages byte-identical is sufficient and lowest-risk.)

**Files:**
- Create: `include/oeio/detail/parse_util.h`
- Modify: `include/oeio/cube_grid.h:10-12` (BOHR constant), `include/oeio/cube_grid.h:38-43` (Z / atom-count constants)
- Modify: `src/cube_reader.cpp:60-121` (remove the three helper definitions), `src/cube_reader.cpp:17-29` (using-declarations)

**Interfaces:**
- Produces (all in `namespace oeio::detail`):
  - `constexpr double BOHR_TO_ANGSTROM = 0.52917721067;`
  - `constexpr int MAX_ATOMIC_NUMBER = 118;`
  - `constexpr long MAX_ATOM_COUNT = 100000000L;`
  - `long checked_abs(long value, const char* what);`
  - `long parse_int_token(std::istream& line, const char* what);`
  - `float to_finite_float(double value, const char* what);`
  - Messages are **format-neutral**: `"oeio: " + what + " ..."`. Each caller
    passes a context-carrying `what` (e.g. `"CUBE atom coordinate"`,
    `"FCHK atomic number"`), so the diagnostic names the right format. CUBE call
    sites are updated to prepend `"CUBE "` to their `what` strings (Step 3b) so
    CUBE error text stays equally specific.
- Consumes: nothing (base layer).

- [ ] **Step 1: Create the shared header with the three helpers and constants**

Create `include/oeio/detail/parse_util.h` (copy the helper bodies verbatim from `src/cube_reader.cpp:67-121`, and the constant values from `cube_grid.h`):

```cpp
#pragma once

/// \file parse_util.h
/// \brief Shared parse/validation primitives for text-based molecular formats
/// (CUBE, FCHK). Diagnostics are format-neutral ("oeio: " + what); each caller
/// passes a context-carrying `what` (e.g. "CUBE atom coordinate",
/// "FCHK atomic number") so the message names the right format.

#include <cmath>
#include <cstdlib>   // std::labs
#include <istream>
#include <limits>
#include <stdexcept>
#include <string>

#include "oeio/exceptions.h"

namespace oeio {
namespace detail {

/// CODATA Bohr radius in Angstrom (1 Bohr = 0.52917721067 A). Single numeric
/// source of truth for every reader/writer that converts atomic-unit lengths.
constexpr double BOHR_TO_ANGSTROM = 0.52917721067;

/// Highest supported atomic number (Oganesson, Z=118). Atom records outside
/// [1, MAX_ATOMIC_NUMBER] are rejected.
constexpr int MAX_ATOMIC_NUMBER = 118;

/// Maximum atom count. Bounds atom loops so an absurd count fails cleanly.
constexpr long MAX_ATOM_COUNT = 100000000L;

/// Absolute value of an untrusted signed count, guarding the one input whose
/// magnitude is not representable. std::labs(LONG_MIN) is undefined behavior
/// because -LONG_MIN overflows; reject that value before taking the magnitude.
inline long checked_abs(long value, const char* what) {
    if (value == std::numeric_limits<long>::min()) {
        throw FormatError(std::string("oeio: ") + what + " out of range");
    }
    return std::labs(value);
}

/// Extract a whole integer token from a record line as a long. operator>> would
/// accept an integer prefix and leave a suffix behind (so "1.25" parses as 1 and
/// splices ".25" into the next field). Pull the next whitespace-delimited token,
/// require an optional sign then digits only, and range-check the conversion.
inline long parse_int_token(std::istream& line, const char* what) {
    std::string tok;
    if (!(line >> tok)) {
        throw FormatError(std::string("oeio: missing ") + what);
    }
    std::size_t i = 0;
    if (i < tok.size() && (tok[i] == '+' || tok[i] == '-')) ++i;
    if (i == tok.size()) {  // sign with no digits
        throw FormatError(std::string("oeio: malformed ") + what);
    }
    for (std::size_t j = i; j < tok.size(); ++j) {
        if (tok[j] < '0' || tok[j] > '9') {
            throw FormatError(std::string("oeio: malformed ") + what);
        }
    }
    try {
        std::size_t consumed = 0;
        const long value = std::stol(tok, &consumed);
        if (consumed != tok.size()) {
            throw FormatError(std::string("oeio: malformed ") + what);
        }
        return value;
    } catch (const std::out_of_range&) {
        throw FormatError(std::string("oeio: ") + what + " out of range");
    } catch (const std::invalid_argument&) {
        throw FormatError(std::string("oeio: malformed ") + what);
    }
}

/// Narrow an untrusted double to float, rejecting values that are non-finite or
/// whose magnitude exceeds the float range. A finite double such as 1e308 passes
/// isfinite() yet becomes +/-inf once cast; validate after any unit conversion.
inline float to_finite_float(double value, const char* what) {
    if (!std::isfinite(value) ||
        std::fabs(value) > static_cast<double>(std::numeric_limits<float>::max())) {
        throw FormatError(std::string("oeio: CUBE: ") + what +
                          " is non-finite or out of range");
    }
    return static_cast<float>(value);
}

}  // namespace detail
}  // namespace oeio
```

- [ ] **Step 2: Alias the moved constants in `cube_grid.h` so CUBE call sites are unchanged**

In `include/oeio/cube_grid.h`, add the include and replace the three moved constant definitions with aliases. Change the top of the file:

```cpp
#include <cstddef>

#include "oeio/detail/parse_util.h"

namespace oeio {
namespace cube {

/// CODATA Bohr radius in Angstrom. Single source of truth in oeio::detail.
constexpr double BOHR_TO_ANGSTROM = detail::BOHR_TO_ANGSTROM;
```

Then, further down, replace the `MAX_ATOMIC_NUMBER` and `MAX_ATOM_COUNT` definitions (currently `cube_grid.h:40` and `:43`) with:

```cpp
/// Highest supported atomic number (Oganesson, Z=118). Single source of truth
/// in oeio::detail.
constexpr int MAX_ATOMIC_NUMBER = detail::MAX_ATOMIC_NUMBER;
```
and
```cpp
/// Maximum atom count. Single source of truth in oeio::detail.
constexpr long MAX_ATOM_COUNT = detail::MAX_ATOM_COUNT;
```

Leave the other CUBE-only constants (`AXIS_TOL`, `MAX_VOXELS_PER_DIM`, `MAX_TOTAL_BYTES`, `MAX_TOTAL_ELEMENTS`, `MAX_ORBITAL_COUNT`) exactly as they are.

- [ ] **Step 3: Remove the three helper definitions from `cube_reader.cpp` and add using-declarations**

In `src/cube_reader.cpp`: add the include near the other includes (after `#include "oeio/exceptions.h"`):

```cpp
#include "oeio/detail/parse_util.h"
```

Delete the three function definitions `checked_abs` (lines ~64-73), `parse_int_token` (lines ~80-108), and `to_finite_float` (lines ~114-121) from the anonymous namespace. In that same anonymous namespace, next to the existing `using cube::...` lines (around line 24-29), add:

```cpp
using detail::checked_abs;
using detail::parse_int_token;
using detail::to_finite_float;
```

Keep `next_record_line` and `parse_doubles` where they are (CUBE-specific, not moved). The names resolve via the using-declarations.

- [ ] **Step 3b: Prefix the CUBE call sites' `what` strings with `"CUBE "`**

The moved helpers now emit format-neutral text (`"oeio: <what> ..."`), so each CUBE
call site must carry the format tag in its `what` to keep CUBE diagnostics as
specific as before (option b). In `src/cube_reader.cpp`, prepend `CUBE ` to the
`what` literal at every call to the three moved helpers (the CUBE-local
`next_record_line`/`parse_doubles` still emit `"oeio: CUBE:"` themselves — leave
those untouched):

- line 168: `parse_int_token(atom_count_line, "CUBE atom count")`
- line 170: `checked_abs(natom_raw, "CUBE atom count")`
- line 187: `parse_int_token(axis_line, "CUBE voxel count")`
- line 189: `checked_abs(nv, "CUBE voxel count")`
- lines 231-233: `to_finite_float(..., "CUBE atom coordinate")` (all three)
- line 250: `parse_int_token(orbital_line, "CUBE orbital count")`
- line 257: `parse_int_token(orbital_line, "CUBE orbital id")`
- line 304: `to_finite_float(val, "CUBE volumetric value")`
- lines 315-317: `to_finite_float(..., "CUBE grid midpoint")` (all three)
- line 319: `to_finite_float(spacing_ang, "CUBE grid spacing")`

Net effect: CUBE messages read e.g. `"oeio: CUBE atom coordinate is non-finite or
out of range"` — the word after `oeio:` shifts from `CUBE:` to `CUBE`, and no
CUBE test asserts on message text (verified: all CUBE C++/Python tests assert on
exception *type* only), so this is behavior-preserving for the suite while making
FCHK diagnostics correct.

- [ ] **Step 4: Configure and build**

Run:
```bash
PY=/Users/johnss51/Applications/micromamba/envs/main/bin/python
OE=/Users/johnss51/Support/openeye/lib/openeye/toolkits/2025.2.1/macOS-14.8-clang++16-universal
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DOEIO_BUILD_TESTS=ON -DOEIO_BUILD_PYTHON=ON -DOEIO_BUILD_BENCHMARKS=OFF -DOPENEYE_ROOT=$OE -DPython3_EXECUTABLE=$PY
cmake --build build --target oeio_tests -j8
```
Expected: builds with no errors (parse_util.h is header-only; no CMake source change needed for this task).

- [ ] **Step 5: Run the full CUBE C++ suite to prove no regression**

Run:
```bash
(cd build && ctest --output-on-failure -R Cube)
```
Expected: all CUBE tests PASS (same count as before the refactor).

- [ ] **Step 6: Commit**

```bash
git add include/oeio/detail/parse_util.h include/oeio/cube_grid.h src/cube_reader.cpp
git commit -m "refactor: extract shared parse primitives into detail/parse_util.h"
```

---

## Task 2: FchkMolSource parser + direct C++ tests

Implement the parser and cover it with tests that construct `FchkMolSource` directly on fixture files (no registry yet). This is the core of the feature.

**Files:**
- Create: `include/oeio/fchk_handler.h`
- Create: `src/fchk_reader.cpp`
- Create: `tests/cpp/test_fchk_handler.cpp`
- Create fixtures: `tests/data/fchk_min.fchk`, `tests/data/fchk_no_optional.fchk`, and malformed variants listed in Step 8.
- Modify: `CMakeLists.txt:64` (add `src/fchk_reader.cpp`), `tests/cpp/CMakeLists.txt:15` (add `test_fchk_handler.cpp`)

**Interfaces:**
- Consumes: `oeio::detail::{BOHR_TO_ANGSTROM, MAX_ATOMIC_NUMBER, MAX_ATOM_COUNT, checked_abs, parse_int_token, to_finite_float}` (Task 1); `oeio::MolSource` (`include/oeio/format_handler.h`); `oeio::FormatError`, `oeio::FileError`.
- Produces:
  - `class oeio::builtin::FchkMolSource : public MolSource` with `explicit FchkMolSource(const std::string& path)` and `bool next(OEChem::OEGraphMol& mol) override`.
  - `class oeio::builtin::FchkHandler : public FormatHandler` (declared here, defined in Task 3).
  - Typed generic data tags on the molecule: `"Total Energy"` (double), `"Charge"` / `"Multiplicity"` / `"Number of electrons"` (int), `"Method"` / `"Basis"` (std::string); title via `SetTitle`.

- [ ] **Step 1: Write the header `include/oeio/fchk_handler.h`**

```cpp
#pragma once

/// \file fchk_handler.h
/// \brief Built-in Gaussian formatted-checkpoint (FCHK) format handler (read-only).

#include <any>
#include <memory>
#include <string>

#include <oechem.h>

#include "oeio/format_handler.h"

namespace oeio {
namespace builtin {

/// \brief MolSource that reads a Gaussian formatted checkpoint file into one
/// OEMol (atoms + Bohr->Angstrom coordinates) plus QM scalars as typed data.
///
/// An FCHK file holds exactly one molecule; the second next() returns false.
class FchkMolSource : public MolSource {
public:
    explicit FchkMolSource(const std::string& path);

    bool next(OEChem::OEGraphMol& mol) override;

private:
    /// Parse the single FCHK record from path_ into mol. Returns false once the
    /// record has already been consumed.
    bool read_record(OEChem::OEMolBase& mol);

    std::string path_;
    bool consumed_ = false;  // FCHK holds exactly one record
};

/// \brief FormatHandler for Gaussian FCHK files (read-only; no writer).
class FchkHandler : public FormatHandler {
public:
    FormatInfo info() const override;
    std::unique_ptr<MolSource> make_reader(const std::string& path,
                                           const std::any& config) const override;
    /// Writing FCHK is unsupported (a faithful file needs basis/MO data the
    /// reader does not retain); this raises FormatError.
    std::unique_ptr<MolSink> make_writer(const std::string& path,
                                         const std::any& config) const override;
};

}  // namespace builtin
}  // namespace oeio
```

- [ ] **Step 2: Write the parser `src/fchk_reader.cpp`**

```cpp
/// \file fchk_reader.cpp
/// \brief FCHK parsing: file -> OEMol + typed QM scalars.

#include "oeio/fchk_handler.h"

#include "oeio/detail/parse_util.h"
#include "oeio/exceptions.h"

#include <cctype>
#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace oeio {
namespace builtin {

namespace {
using detail::BOHR_TO_ANGSTROM;
using detail::MAX_ATOM_COUNT;
using detail::MAX_ATOMIC_NUMBER;
using detail::parse_int_token;
using detail::to_finite_float;

/// Values-per-line stride for each FCHK array type code (formchk.txt write
/// formats: 6I12 / 5E16.8 / 5A12 / 72L1 / 9A8). Drives the line-based skip.
int values_per_line(char type) {
    switch (type) {
        case 'I': return 6;
        case 'R': return 5;
        case 'C': return 5;
        case 'L': return 72;
        case 'H': return 9;
        default: return 0;
    }
}

/// Right-trim trailing whitespace.
std::string rtrim(const std::string& s) {
    std::size_t end = s.find_last_not_of(" \t\r\n");
    return end == std::string::npos ? std::string() : s.substr(0, end + 1);
}

/// Trim leading and trailing whitespace. Used for the fixed-width method/basis
/// header fields, which are space-padded on BOTH sides in real files (e.g. the
/// example fixture's basis field is leading-space padded before "6-311+G(2d,p)").
std::string trim(const std::string& s) {
    std::size_t begin = s.find_first_not_of(" \t\r\n");
    if (begin == std::string::npos) return std::string();
    std::size_t end = s.find_last_not_of(" \t\r\n");
    return s.substr(begin, end - begin + 1);
}

/// Upper bound on an array's declared N=. A real FCHK array is at most a few
/// million values; this ceiling (a) rejects absurd/hostile counts cleanly and
/// (b) keeps the payload-line ceiling arithmetic (n + per - 1) well clear of
/// signed-long overflow. It is far above any legitimate array (e.g. a 10k-basis
/// job's MO coefficients are ~1e8, still under this bound only if genuinely
/// present — and such a payload would be bounded by the file's own line count).
constexpr long MAX_ARRAY_COUNT = 1000000000L;  // 1e9

/// A parsed FCHK record header. is_array indicates an "N=" array declaration.
struct Header {
    std::string label;  // columns 1-40, right-trimmed
    char type = ' ';    // column 44 (A40,3X,A1)
    bool is_array = false;
    long count = 0;     // N= for arrays
};

/// Parse a record header line by fixed columns. Throws on an unrecognized type
/// code, a missing/blank label, or an out-of-range array count.
Header parse_header(const std::string& line) {
    if (line.size() < 44) {
        throw FormatError("oeio: FCHK: malformed record header (line too short)");
    }
    Header h;
    h.label = rtrim(line.substr(0, 40));
    if (h.label.empty()) {
        throw FormatError("oeio: FCHK: missing record label");
    }
    h.type = line[43];
    if (h.type != 'I' && h.type != 'R' && h.type != 'C' &&
        h.type != 'L' && h.type != 'H') {
        throw FormatError("oeio: FCHK: unrecognized type code in record '" +
                          h.label + "'");
    }
    std::size_t npos = line.find("N=", 44);
    if (npos != std::string::npos) {
        h.is_array = true;
        std::istringstream cnt(line.substr(npos + 2));
        h.count = parse_int_token(cnt, ("FCHK array count for '" + h.label + "'").c_str());
        // parse_int_token already range-checks against long overflow; bound the
        // magnitude here so the payload-line ceiling arithmetic cannot overflow
        // and an absurd count fails cleanly rather than misbehaving.
        if (h.count < 0 || h.count > MAX_ARRAY_COUNT) {
            throw FormatError("oeio: FCHK: array count out of range [0, " +
                              std::to_string(MAX_ARRAY_COUNT) + "] for '" +
                              h.label + "'");
        }
    }
    return h;
}

/// True if a line is a well-formed record header (used by the resync invariant).
bool looks_like_header(const std::string& line) {
    if (line.size() < 44) return false;
    if (rtrim(line.substr(0, 40)).empty()) return false;
    char t = line[43];
    return t == 'I' || t == 'R' || t == 'C' || t == 'L' || t == 'H';
}

/// Number of continuation lines an array of N values of the given type occupies.
long payload_lines(long n, char type) {
    int per = values_per_line(type);
    if (per <= 0 || n <= 0) return 0;
    return (n + per - 1) / per;  // ceil(n / per)
}

/// Read exactly `n` whitespace-delimited tokens from `nlines` lines of `lines`
/// starting at index `first`, erroring on too few tokens. The caller has already
/// bounds-checked that `first + nlines <= lines.size()`.
std::vector<std::string> read_tokens(const std::vector<std::string>& lines,
                                     std::size_t first, long n, long nlines,
                                     const std::string& label) {
    std::vector<std::string> out;
    out.reserve(static_cast<std::size_t>(n));
    for (long i = 0; i < nlines; ++i) {
        std::istringstream ss(lines[first + static_cast<std::size_t>(i)]);
        std::string tok;
        while (ss >> tok) out.push_back(tok);
    }
    if (static_cast<long>(out.size()) < n) {
        throw FormatError("oeio: FCHK: too few values for '" + label + "'");
    }
    out.resize(static_cast<std::size_t>(n));
    return out;
}

// Message convention (Task 1 option b): the shared parse_util helpers emit
// "oeio: <what>", and every caller passes a `what` that begins with the format
// tag, e.g. "FCHK atomic number". These FCHK wrappers therefore also emit
// neutral "oeio: ..." text (their `what` already carries "FCHK"), so no message
// double-tags the format and none ever says "CUBE" for an FCHK failure.

/// Parse a strict whole-integer token (reusing the shared parse_int_token rule).
long parse_strict_int(const std::string& tok, const char* what) {
    std::istringstream ss(tok);
    long v = parse_int_token(ss, what);
    std::string leftover;
    if (ss >> leftover) {
        throw FormatError(std::string("oeio: malformed ") + what);
    }
    return v;
}

/// Parse a finite double token.
double parse_finite_double(const std::string& tok, const char* what) {
    try {
        std::size_t consumed = 0;
        double v = std::stod(tok, &consumed);
        if (consumed != tok.size() || !std::isfinite(v)) {
            throw FormatError(std::string("oeio: malformed ") + what);
        }
        return v;
    } catch (const std::invalid_argument&) {
        throw FormatError(std::string("oeio: malformed ") + what);
    } catch (const std::out_of_range&) {
        throw FormatError(std::string("oeio: ") + what + " out of range");
    }
}
}  // namespace

FchkMolSource::FchkMolSource(const std::string& path) : path_(path) {}

bool FchkMolSource::next(OEChem::OEGraphMol& mol) {
    return read_record(mol);
}

bool FchkMolSource::read_record(OEChem::OEMolBase& mol) {
    mol.Clear();
    if (consumed_) return false;
    consumed_ = true;

    std::ifstream in(path_);
    if (!in) {
        throw FileError("oeio: unable to open '" + path_ + "' for reading");
    }

    // Read the whole file into a line vector. FCHK files are small (the real
    // fixture is ~230 KB); indexing lines is simpler and safer than interleaving
    // getline() with tellg()/seekg() to implement the resync peek.
    std::vector<std::string> lines;
    std::string raw;
    while (std::getline(in, raw)) {
        if (!raw.empty() && raw.back() == '\r') raw.pop_back();  // tolerate CRLF
        lines.push_back(raw);
    }
    if (lines.empty()) {
        throw FormatError("oeio: FCHK: empty file (missing title line)");
    }
    if (lines.size() < 2) {
        throw FormatError("oeio: FCHK: truncated header (missing calc line)");
    }

    // Header line 1: job title.
    mol.SetTitle(rtrim(lines[0]).c_str());

    // Header line 2: A10 calc type, A30 method, A30 basis.
    const std::string& calc_line = lines[1];
    auto col = [&](std::size_t a, std::size_t len) -> std::string {
        if (a >= calc_line.size()) return std::string();
        return trim(calc_line.substr(a, len));  // both-sides trim: fields are space-padded
    };
    const std::string method = col(10, 30);
    const std::string basis = col(40, 30);
    if (!method.empty()) mol.SetData("Method", method);
    if (!basis.empty()) mol.SetData("Basis", basis);

    // Record scan (order-independent). i walks the line vector; each record
    // advances i past its header and (for arrays) its payload lines.
    bool have_natom = false;
    long natom = 0;
    std::vector<long> atomic_numbers;
    std::vector<double> coords_bohr;

    std::size_t i = 2;
    while (i < lines.size()) {
        if (rtrim(lines[i]).empty()) {
            // A blank line is allowed only as trailing EOF padding: if anything
            // non-blank follows, a header was expected here -> malformed.
            for (std::size_t j = i + 1; j < lines.size(); ++j) {
                if (!rtrim(lines[j]).empty()) {
                    throw FormatError("oeio: FCHK: unexpected blank line where a "
                                      "record header was expected");
                }
            }
            break;  // only trailing blanks remain
        }
        Header h = parse_header(lines[i]);

        if (!h.is_array) {
            // Scalar: value is inline on the header line, after the type code.
            const std::string value =
                lines[i].size() > 44 ? rtrim(lines[i].substr(44)) : std::string();
            if (h.label == "Number of atoms") {
                natom = parse_strict_int(value, "FCHK atom count");
                have_natom = true;
            } else if (h.label == "Charge") {
                mol.SetData("Charge",
                    static_cast<int>(parse_strict_int(value, "FCHK charge")));
            } else if (h.label == "Multiplicity") {
                mol.SetData("Multiplicity",
                    static_cast<int>(parse_strict_int(value, "FCHK multiplicity")));
            } else if (h.label == "Number of electrons") {
                mol.SetData("Number of electrons",
                    static_cast<int>(parse_strict_int(value, "FCHK electron count")));
            } else if (h.label == "Total Energy") {
                mol.SetData("Total Energy",
                    parse_finite_double(value, "FCHK total energy"));
            }
            // Unrecognized scalar: ignore value.
            ++i;
            continue;
        }

        // Array: the payload occupies `plines` lines after the header.
        const long plines = payload_lines(h.count, h.type);
        const std::size_t first = i + 1;
        if (first + static_cast<std::size_t>(plines) > lines.size()) {
            throw FormatError("oeio: FCHK: truncated payload for '" + h.label + "'");
        }
        if (h.label == "Atomic numbers" && h.type == 'I') {
            auto toks = read_tokens(lines, first, h.count, plines, h.label);
            atomic_numbers.reserve(toks.size());
            for (const auto& t : toks) {
                atomic_numbers.push_back(parse_strict_int(t, "FCHK atomic number"));
            }
        } else if (h.label == "Current cartesian coordinates" && h.type == 'R') {
            auto toks = read_tokens(lines, first, h.count, plines, h.label);
            coords_bohr.reserve(toks.size());
            for (const auto& t : toks) {
                coords_bohr.push_back(parse_finite_double(t, "FCHK coordinate"));
            }
        }
        // else: skipped array — advance past its payload without reading.

        // Advance past header + payload.
        i = first + static_cast<std::size_t>(plines);

        // Resync invariant: the next non-blank line (if any) must be a header. A
        // wrong stride for a rare type would otherwise silently misread data.
        std::size_t k = i;
        while (k < lines.size() && rtrim(lines[k]).empty()) ++k;
        if (k < lines.size() && !looks_like_header(lines[k])) {
            throw FormatError("oeio: FCHK: lost record sync after '" + h.label + "'");
        }
    }

    // Validation.
    if (!have_natom) {
        throw FormatError("oeio: FCHK: missing 'Number of atoms'");
    }
    if (natom < 1 || natom > MAX_ATOM_COUNT) {
        throw FormatError("oeio: FCHK: atom count out of range [1, " +
                          std::to_string(MAX_ATOM_COUNT) + "]");
    }
    if (atomic_numbers.empty()) {
        throw FormatError("oeio: FCHK: missing 'Atomic numbers'");
    }
    if (static_cast<long>(atomic_numbers.size()) != natom) {
        throw FormatError("oeio: FCHK: atomic-number count does not match atom count");
    }
    if (coords_bohr.empty()) {
        throw FormatError("oeio: FCHK: missing 'Current cartesian coordinates'");
    }
    if (static_cast<long>(coords_bohr.size()) != 3 * natom) {
        throw FormatError("oeio: FCHK: coordinate count does not match 3 * atom count");
    }

    // Build the molecule.
    for (long a = 0; a < natom; ++a) {
        const long z = atomic_numbers[static_cast<std::size_t>(a)];
        if (z < 1 || z > MAX_ATOMIC_NUMBER) {
            throw FormatError("oeio: FCHK: atomic number out of range [1, " +
                              std::to_string(MAX_ATOMIC_NUMBER) + "]");
        }
        const float xyz[3] = {
            to_finite_float(coords_bohr[static_cast<std::size_t>(3 * a + 0)] * BOHR_TO_ANGSTROM,
                            "FCHK atom coordinate"),
            to_finite_float(coords_bohr[static_cast<std::size_t>(3 * a + 1)] * BOHR_TO_ANGSTROM,
                            "FCHK atom coordinate"),
            to_finite_float(coords_bohr[static_cast<std::size_t>(3 * a + 2)] * BOHR_TO_ANGSTROM,
                            "FCHK atom coordinate")
        };
        OEChem::OEAtomBase* atom = mol.NewAtom(static_cast<unsigned int>(z));
        if (!atom) {
            throw FormatError("oeio: FCHK: failed to create atom");
        }
        mol.SetCoords(atom, xyz);
    }
    return true;
}

}  // namespace builtin
}  // namespace oeio
```

- [ ] **Step 3: Register the source in the build**

In `CMakeLists.txt`, add `src/fchk_reader.cpp` to `OEIO_SOURCES` right after `src/cube_handler.cpp` (line 64):

```cmake
    src/cube_handler.cpp
    src/fchk_reader.cpp
```

In `tests/cpp/CMakeLists.txt`, add the test source after `test_cube_handler.cpp` (line 15):

```cmake
    test_cube_handler.cpp
    test_fchk_handler.cpp
```

(The handler `.cpp` is added in Task 3; `fchk_reader.cpp` alone builds because `FchkHandler::info/make_reader/make_writer` are only referenced starting in Task 3's tests.)

- [ ] **Step 4: Create the minimal well-formed fixture `tests/data/fchk_min.fchk`**

A 2-atom (O, H) hand-authored file with all optional scalars, one skipped `I` array, and one skipped `C` array with an empty payload line. Column-exact (label = 40 chars, then 3 spaces, type at col 44):

```
Min FCHK fixture
SP        RHF                                       STO-3G
Number of atoms                            I                2
Charge                                     I               -1
Multiplicity                               I                1
Number of electrons                        I               10
Total Energy                               R     -7.500000000000000E+01
Atomic numbers                             I   N=           2
           8           1
Nuclear charges                            R   N=           2
  8.00000000E+00  1.00000000E+00
Current cartesian coordinates              R   N=           6
  0.00000000E+00  0.00000000E+00  0.00000000E+00  0.00000000E+00  0.00000000E+00
  1.80000000E+00
Atom Types                                 C   N=           2

Shell types                                I   N=           3
           0           0           1
```

Note: the `Atom Types` payload line is intentionally blank (mirrors the real fixture's empty `C` payload). Coordinates: atom 0 at origin; atom 1 at z = 1.8 Bohr (= 0.9525146 Å).

- [ ] **Step 5: Write the failing happy-path test**

Create `tests/cpp/test_fchk_handler.cpp`:

```cpp
/// \file test_fchk_handler.cpp
/// \brief Tests for the Gaussian FCHK format handler.

#include <gtest/gtest.h>

#include <any>
#include <string>
#include <vector>

#include <oechem.h>
#include <oesystem.h>  // OESystem::OEIter for GetAtoms()

#include "oeio/exceptions.h"
#include "oeio/fchk_handler.h"
#include "oeio/format_registry.h"

namespace {

std::string data_path(const std::string& name) {
    return std::string(OEIO_TEST_DATA_DIR) + "/" + name;
}

TEST(FchkReader, MinFixtureReadsMoleculeAndScalars) {
    oeio::builtin::FchkMolSource src(data_path("fchk_min.fchk"));
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(src.next(mol));
    EXPECT_EQ(mol.NumAtoms(), 2u);

    std::vector<unsigned int> zs;
    // Repo pattern: GetAtoms() returns OESystem::OEIter<const OEChem::OEAtomBase>
    // (see tests/cpp/test_cube_handler.cpp). There is no OEAtomBaseIter alias.
    for (OESystem::OEIter<const OEChem::OEAtomBase> it = mol.GetAtoms(); it; ++it) {
        zs.push_back(it->GetAtomicNum());
    }
    ASSERT_EQ(zs.size(), 2u);
    EXPECT_EQ(zs[0], 8u);
    EXPECT_EQ(zs[1], 1u);

    EXPECT_STREQ(mol.GetTitle(), "Min FCHK fixture");
    EXPECT_TRUE(mol.HasData("Total Energy"));
    EXPECT_NEAR(mol.GetDoubleData("Total Energy"), -75.0, 1e-9);
    EXPECT_EQ(mol.GetIntData("Charge"), -1);
    EXPECT_EQ(mol.GetIntData("Multiplicity"), 1);
    EXPECT_EQ(mol.GetIntData("Number of electrons"), 10);
    EXPECT_EQ(mol.GetStringData("Method"), "RHF");
    EXPECT_EQ(mol.GetStringData("Basis"), "STO-3G");

    // Second read: EOF.
    EXPECT_FALSE(src.next(mol));
}

}  // namespace
```

- [ ] **Step 6: Build and run the happy-path test (expect PASS)**

Run:
```bash
cmake --build build --target oeio_tests -j8
(cd build && ctest --output-on-failure -R FchkReader.MinFixture)
```
Expected: PASS. (If the parser is wrong, this fails first — fix the parser, not the test.)

- [ ] **Step 7: Add the real-fixture test**

Append to `tests/cpp/test_fchk_handler.cpp` (inside the anonymous namespace):

```cpp
TEST(FchkReader, RealExampleReadsHofAndSkipsLargeArrays) {
    // Real Gaussian 16 APFD/6-311+G(2d,p) single point on HOF. Exercises the
    // skip stride over large unconsumed arrays (Alpha MO coefficients N=3600,
    // Total SCF Density N=1830) and the empty-payload C array (Atom Types).
    oeio::builtin::FchkMolSource src(data_path("example.fchk"));
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(src.next(mol));
    EXPECT_EQ(mol.NumAtoms(), 3u);

    std::vector<unsigned int> zs;
    for (OESystem::OEIter<const OEChem::OEAtomBase> it = mol.GetAtoms(); it; ++it) {
        zs.push_back(it->GetAtomicNum());
    }
    ASSERT_EQ(zs.size(), 3u);
    EXPECT_EQ(zs[0], 8u);  // O
    EXPECT_EQ(zs[1], 9u);  // F
    EXPECT_EQ(zs[2], 1u);  // H

    EXPECT_STREQ(mol.GetTitle(), "Example");
    EXPECT_NEAR(mol.GetDoubleData("Total Energy"), -175.4626954507162, 1e-9);
    EXPECT_EQ(mol.GetIntData("Charge"), 0);
    EXPECT_EQ(mol.GetIntData("Multiplicity"), 1);
    EXPECT_EQ(mol.GetIntData("Number of electrons"), 18);
    EXPECT_EQ(mol.GetStringData("Basis"), "6-311+G(2d,p)");
    EXPECT_FALSE(src.next(mol));
}
```

Run:
```bash
cmake --build build --target oeio_tests -j8
(cd build && ctest --output-on-failure -R FchkReader.RealExample)
```
Expected: PASS.

- [ ] **Step 8: Create malformed + optional-absent fixtures**

Create each of these under `tests/data/` (all column-exact; keep them tiny). Where "same as fchk_min but …" is used below, copy `fchk_min.fchk` and make only the stated change:

- `fchk_missing_natom.fchk` — `fchk_min` with the `Number of atoms` line deleted.
- `fchk_missing_atomicnums.fchk` — `fchk_min` with the `Atomic numbers` record (header + payload line) deleted.
- `fchk_missing_coords.fchk` — `fchk_min` with the `Current cartesian coordinates` record deleted.
- `fchk_coord_count_mismatch.fchk` — `fchk_min` with the coordinates `N=` changed from `6` to `9` (payload still 6 values).
- `fchk_atomicnum_count_mismatch.fchk` — `fchk_min` with `Atomic numbers` `N=` changed from `2` to `3`.
- `fchk_bad_z.fchk` — `fchk_min` with the atomic-numbers payload `8 1` changed to `8 200` (Z out of range).
- `fchk_decimal_z.fchk` — `fchk_min` with the atomic-numbers payload changed to `8.0 1` (non-integer token, `8.0`).
- `fchk_exp_z.fchk` — `fchk_min` with the atomic-numbers payload changed to `8e0 1` (exponent-form token, `8e0`).
- `fchk_suffix_z.fchk` — `fchk_min` with the atomic-numbers payload changed to `8x 1` (suffixed token, `8x`).
- `fchk_nonfinite_energy.fchk` — `fchk_min` with `Total Energy` value changed to `NaN`.
- `fchk_decimal_natom.fchk` — `fchk_min` with `Number of atoms` value `2` changed to `2.0`.
- `fchk_bad_charge.fchk` — `fchk_min` with the `Charge` value `-1` changed to `1.5` (malformed strict integer in a consumed optional scalar).
- `fchk_decimal_ncount.fchk` — `fchk_min` with the `Atomic numbers` header `N=` changed from `2` to `2.0` (malformed strict-integer `N=`).
- `fchk_oversized_ncount.fchk` — `fchk_min` with the `Shell types` header `N=` changed to `9999999999` (exceeds `MAX_ARRAY_COUNT`; must fail cleanly, not overflow the payload-line arithmetic).
- `fchk_bad_typecode.fchk` — `fchk_min` with the `Shell types` record's type-column character changed from `I` to `Q` (unrecognized type code).
- `fchk_coord_overflow.fchk` — `fchk_min` with the last coordinate value changed to `1.0E+300` (finite double that overflows float after Bohr→Å conversion; caught by `to_finite_float`).
- `fchk_resync_break.fchk` — `fchk_min` with the final `Shell types` header changed to declare `N=2` (instead of `3`) so its stride ends one line early and the leftover data line (`1`) sits where the next header must be, tripping the resync invariant. (Confirms the resync check fires; make `Shell types` the last record and give it a 2-line payload so the mis-stride lands on a non-header line.)
- `fchk_truncated_skip.fchk` — `fchk_min` truncated so the final `Shell types` array header declares `N=3` but the file ends immediately after the header (no payload line).
- `fchk_interior_blank.fchk` — `fchk_min` with a blank line inserted between two records (e.g. between `Multiplicity` and `Number of electrons`), followed by more non-blank records. A blank line at a header position with data after it is malformed (only trailing EOF blanks are allowed).
- `fchk_unknown_scalar_bad_value.fchk` — `fchk_min` plus an unrecognized scalar with a syntactically odd value, e.g. `Job Status                                 I           garbage`. This must **not** raise (unrecognized scalars are line-skipped without value parsing); it is tested in the "accepts" test below, not the reject list.
- `fchk_no_optional.fchk` — only title, calc line, `Number of atoms`, `Atomic numbers`, `Current cartesian coordinates` (no Charge/Multiplicity/electrons/Total Energy). Same geometry as `fchk_min`.
- `fchk_skip_logical.fchk` — `fchk_min` plus a skipped logical array before `Shell types`:
  ```
  Some logical flags                         L   N=           3
  TTF
  ```
  (3 logicals on one `72L1` line.)
- `fchk_skip_hollerith.fchk` — `fchk_min` plus a skipped `H` array:
  ```
  Some hollerith data                        H   N=           2
  ABCDEFGH12345678
  ```
  (2 values × 8 chars on one `9A8` line.)

- [ ] **Step 9: Write the robustness + skip-type tests**

Append to `tests/cpp/test_fchk_handler.cpp`:

```cpp
class FchkReject : public ::testing::TestWithParam<const char*> {};

TEST_P(FchkReject, MalformedFixtureThrowsFormatError) {
    oeio::builtin::FchkMolSource src(data_path(GetParam()));
    OEChem::OEGraphMol mol;
    EXPECT_THROW(src.next(mol), oeio::FormatError);
}

INSTANTIATE_TEST_SUITE_P(
    Malformed, FchkReject,
    ::testing::Values(
        "fchk_missing_natom.fchk",
        "fchk_missing_atomicnums.fchk",
        "fchk_missing_coords.fchk",
        "fchk_coord_count_mismatch.fchk",
        "fchk_atomicnum_count_mismatch.fchk",
        "fchk_bad_z.fchk",
        "fchk_decimal_z.fchk",
        "fchk_exp_z.fchk",
        "fchk_suffix_z.fchk",
        "fchk_nonfinite_energy.fchk",
        "fchk_decimal_natom.fchk",
        "fchk_bad_charge.fchk",
        "fchk_decimal_ncount.fchk",
        "fchk_oversized_ncount.fchk",
        "fchk_bad_typecode.fchk",
        "fchk_coord_overflow.fchk",
        "fchk_resync_break.fchk",
        "fchk_interior_blank.fchk",
        "fchk_truncated_skip.fchk"));

TEST(FchkReader, OptionalScalarsAbsentStillReadsGeometry) {
    oeio::builtin::FchkMolSource src(data_path("fchk_no_optional.fchk"));
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(src.next(mol));
    EXPECT_EQ(mol.NumAtoms(), 2u);
    EXPECT_FALSE(mol.HasData("Total Energy"));
    EXPECT_FALSE(mol.HasData("Charge"));
}

TEST(FchkReader, UnrecognizedScalarWithOddValueIsIgnored) {
    // An unrecognized scalar is line-skipped without value parsing, so a
    // syntactically odd value must NOT raise; only consumed scalars can.
    oeio::builtin::FchkMolSource src(data_path("fchk_unknown_scalar_bad_value.fchk"));
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(src.next(mol));
    EXPECT_EQ(mol.NumAtoms(), 2u);
    EXPECT_FALSE(mol.HasData("Job Status"));
}

TEST(FchkReader, SkipsLogicalArray) {
    oeio::builtin::FchkMolSource src(data_path("fchk_skip_logical.fchk"));
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(src.next(mol));
    EXPECT_EQ(mol.NumAtoms(), 2u);
}

TEST(FchkReader, SkipsHollerithArray) {
    oeio::builtin::FchkMolSource src(data_path("fchk_skip_hollerith.fchk"));
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(src.next(mol));
    EXPECT_EQ(mol.NumAtoms(), 2u);
}
```

- [ ] **Step 10: Build and run the full FCHK C++ suite**

Run:
```bash
cmake --build build --target oeio_tests -j8
(cd build && ctest --output-on-failure -R Fchk)
```
Expected: all `Fchk*` tests PASS.

- [ ] **Step 11: Commit**

```bash
git add include/oeio/fchk_handler.h src/fchk_reader.cpp tests/cpp/test_fchk_handler.cpp tests/cpp/CMakeLists.txt CMakeLists.txt tests/data/fchk_*.fchk tests/data/example.fchk
git commit -m "feat: add FchkMolSource parser for Gaussian formatted checkpoint files"
```

---

## Task 3: FchkHandler registration + force-link + SWIG wiring + registry tests

Wire the handler into the format registry so `oeio.read("x.fchk")` resolves it, and force-link it into the SWIG module like the CUBE handler.

**Files:**
- Create: `src/fchk_handler.cpp`
- Modify: `CMakeLists.txt` (add `src/fchk_handler.cpp`), `swig/oeio.i:500-504` (force-link)
- Modify: `tests/cpp/test_fchk_handler.cpp` (registry tests)

**Interfaces:**
- Consumes: `oeio::FormatRegistry` (`include/oeio/format_registry.h`), `OEIO_REGISTER_FORMAT` (same header), `oeio::builtin::FchkMolSource` (Task 2), `oeio::builtin::FchkHandler` (Task 2).
- Produces: `void oeio::oeio_force_link_fchk_handler();` (referenced from SWIG and tests); a registered `FchkHandler` for extensions `.fchk`, `.fch`.

- [ ] **Step 1: Write `src/fchk_handler.cpp`**

```cpp
/// \file fchk_handler.cpp
/// \brief FchkHandler: registration and factory for the FCHK format (read-only).

#include "oeio/fchk_handler.h"

#include "oeio/exceptions.h"
#include "oeio/format_registry.h"

namespace oeio {
namespace builtin {

FormatInfo FchkHandler::info() const {
    return {
        "FCHK",
        { ".fchk", ".fch" },
        "Gaussian formatted checkpoint (molecule + QM scalars; read-only)",
        true,   // supports_read
        false,  // supports_write
        false,  // supports_threaded_read
        false   // supports_threaded_write
    };
}

std::unique_ptr<MolSource> FchkHandler::make_reader(
    const std::string& path, const std::any&) const {
    return std::make_unique<FchkMolSource>(path);
}

std::unique_ptr<MolSink> FchkHandler::make_writer(
    const std::string&, const std::any&) const {
    throw FormatError("oeio: FCHK is read-only; writing is not supported");
}

}  // namespace builtin

/// Force-link function so the FCHK handler's static registration survives static
/// linking (mirrors oeio_force_link_cube_handler).
void oeio_force_link_fchk_handler() {
    // Exists solely to be referenced from the SWIG module and tests so the
    // linker does not drop fchk_handler.o (and its OEIO_REGISTER_FORMAT static
    // initializer) from the static library.
}

}  // namespace oeio

OEIO_REGISTER_FORMAT(oeio::builtin::FchkHandler)
```

- [ ] **Step 2: Add the source to the library build**

In `CMakeLists.txt`, add `src/fchk_handler.cpp` right after `src/fchk_reader.cpp`:

```cmake
    src/fchk_reader.cpp
    src/fchk_handler.cpp
```

- [ ] **Step 3: Add the force-link call to the SWIG module**

In `swig/oeio.i` (around lines 500-505), extend the force-link declarations and struct body:

```cpp
namespace oeio { void oeio_force_link_oechem_handler(); void oeio_force_link_cube_handler(); void oeio_force_link_fchk_handler(); }
static struct _OeioForceLink {
    _OeioForceLink() {
        oeio::oeio_force_link_oechem_handler();
        oeio::oeio_force_link_cube_handler();
        oeio::oeio_force_link_fchk_handler();
    }
} _oeio_force_link;
```

- [ ] **Step 4: Write the failing registry test**

Append to `tests/cpp/test_fchk_handler.cpp`. Add the force-link declaration near the top (after the includes, before the anonymous namespace):

```cpp
namespace oeio { void oeio_force_link_fchk_handler(); }
```

Then append these tests inside the anonymous namespace (the needed includes
`<any>`, `<oesystem.h>`, and `"oeio/format_registry.h"` are already at the top of
the file from Task 2 Step 5):

```cpp
TEST(FchkRegistry, ResolvesExtensionsAndIsReadOnly) {
    oeio::oeio_force_link_fchk_handler();  // ensure the TU is linked in
    const oeio::FormatHandler* h = oeio::FormatRegistry::instance().lookup("mol.fchk");
    ASSERT_NE(h, nullptr);
    EXPECT_EQ(h->info().name, "FCHK");
    EXPECT_FALSE(h->info().supports_write);

    const oeio::FormatHandler* h2 = oeio::FormatRegistry::instance().lookup("mol.fch");
    ASSERT_NE(h2, nullptr);
    EXPECT_EQ(h2->info().name, "FCHK");
}

TEST(FchkRegistry, MakeWriterThrows) {
    oeio::builtin::FchkHandler handler;
    EXPECT_THROW(handler.make_writer("out.fchk", std::any{}), oeio::FormatError);
}
```

- [ ] **Step 5: Build and run the registry tests**

Run:
```bash
cmake --build build --target oeio_tests -j8
(cd build && ctest --output-on-failure -R FchkRegistry)
```
Expected: both PASS.

- [ ] **Step 6: Rebuild the Python module and smoke-test resolution**

Run:
```bash
cmake --build build --target oeio_python -j8
$PY -c "import oeio; print([f.name for f in oeio.formats() if f.name=='FCHK'])"
```
Expected: prints `['FCHK']`.

- [ ] **Step 7: Commit**

```bash
git add src/fchk_handler.cpp CMakeLists.txt swig/oeio.i tests/cpp/test_fchk_handler.cpp
git commit -m "feat: register FchkHandler and force-link it into the SWIG module"
```

---

## Task 4: Python tests

Verify FCHK reading through the Python API (`oeio.read`), including the typed generic data round-trip.

**Files:**
- Create: `tests/python/test_fchk.py`
- Modify: `tests/python/conftest.py` (add fixtures)

**Interfaces:**
- Consumes: `oeio.read(path)` → reader with `__next__` and iteration (existing public API); `oechem.OEMol`; `mol.GetData(tag)` typed accessor; `oeio.FormatError`.
- Produces: nothing (test-only).

- [ ] **Step 1: Add fixtures to `tests/python/conftest.py`**

Append after the existing `mo_cube_file` fixture:

```python
@pytest.fixture
def fchk_file():
    """Path to the real-world Gaussian FCHK test file (HOF, 3 atoms)."""
    import pathlib
    return str(pathlib.Path(__file__).parent.parent / "data" / "example.fchk")


@pytest.fixture
def fchk_min_file():
    """Path to the minimal hand-authored FCHK test file (2 atoms)."""
    import pathlib
    return str(pathlib.Path(__file__).parent.parent / "data" / "fchk_min.fchk")


@pytest.fixture
def fchk_bad_z_file():
    """Path to a malformed FCHK file (atomic number out of range)."""
    import pathlib
    return str(pathlib.Path(__file__).parent.parent / "data" / "fchk_bad_z.fchk")
```

- [ ] **Step 2: Write `tests/python/test_fchk.py`**

```python
"""Tests for oeio Gaussian FCHK support (read-only, molecule + QM scalars)."""

import pytest
from openeye import oechem


class TestFchkRead:
    def test_next_returns_oemol(self, fchk_file):
        import oeio
        with oeio.read(fchk_file) as reader:
            mol = next(reader)
        assert isinstance(mol, oechem.OEMol)
        assert mol.NumAtoms() == 3

    def test_next_raises_stopiteration_at_eof(self, fchk_file):
        import oeio
        with oeio.read(fchk_file) as reader:
            next(reader)  # the single record
            with pytest.raises(StopIteration):
                next(reader)

    def test_iterate_yields_single_molecule(self, fchk_file):
        import oeio
        with oeio.read(fchk_file) as reader:
            mols = list(reader)
        assert len(mols) == 1

    def test_elements_and_title(self, fchk_file):
        import oeio
        with oeio.read(fchk_file) as reader:
            mol = next(reader)
        zs = sorted(a.GetAtomicNum() for a in mol.GetAtoms())
        assert zs == [1, 8, 9]  # H, O, F
        assert mol.GetTitle() == "Example"

    def test_typed_qm_scalars(self, fchk_file):
        import oeio
        with oeio.read(fchk_file) as reader:
            mol = next(reader)
        assert mol.HasData("Total Energy")
        energy = mol.GetData("Total Energy")
        assert isinstance(energy, float)
        assert energy == pytest.approx(-175.4626954507162, abs=1e-9)
        assert mol.GetData("Charge") == 0
        assert isinstance(mol.GetData("Charge"), int)
        assert mol.GetData("Multiplicity") == 1
        assert mol.GetData("Number of electrons") == 18
        assert mol.GetData("Basis") == "6-311+G(2d,p)"

    def test_min_fixture(self, fchk_min_file):
        import oeio
        with oeio.read(fchk_min_file) as reader:
            mol = next(reader)
        assert mol.NumAtoms() == 2
        assert mol.GetData("Total Energy") == pytest.approx(-75.0, abs=1e-9)

    def test_malformed_raises_format_error(self, fchk_bad_z_file):
        import oeio
        with oeio.read(fchk_bad_z_file) as reader:
            with pytest.raises(oeio.FormatError):
                next(reader)
```

- [ ] **Step 3: Run the FCHK Python tests**

Run (from repo root):
```bash
$PY -m pytest tests/python/test_fchk.py -q
```
Expected: all PASS.

- [ ] **Step 4: Commit**

```bash
git add tests/python/test_fchk.py tests/python/conftest.py
git commit -m "test: add Python coverage for FCHK reading and typed QM scalars"
```

---

## Task 5: Docs, version bump, and notebook

Document the new format, bump the version, and add a notebook example.

**Files:**
- Modify (version — all 7 surfaces tracked in `vrzn.toml`): `include/oeio/version.h`, `pyproject.toml`, `python/pyproject.toml`, `CMakeLists.txt`, `swig/oeio.i`, `python/oeio/__init__.py`, `tests/python/test_oeio.py`
- Modify: `README.md:24-25` (formats table + new snippet section)
- Modify: `CHANGELOG.md` (new `[0.5.0]` entry)
- Modify: `examples/01-Introduction.ipynb`

**Interfaces:**
- Consumes: the public reading API from Tasks 2–4.
- Produces: nothing (docs).

- [ ] **Step 1: Bump the version across all 7 tracked surfaces**

This repo tracks the version in **seven** files (see `vrzn.toml`); the CUBE bump
commit `a0d6a95` touched exactly these. Missing any one leaves the Python
`test_oeio.py` version assertions failing or ships inconsistent metadata. There
is no `vrzn` CLI on PATH, so edit each file directly. Change every `0.4.0`/`(0, 4, 0)`
/`MINOR 4` occurrence to the `0.5.0` form:

- `include/oeio/version.h`: `#define OEIO_VERSION_MINOR 5` (major/patch stay 0).
- `swig/oeio.i`: the mirrored `#define OEIO_VERSION_MINOR 5` (around line 485) **and** the `__version__ = "0.5.0"` line (around line 999).
- `pyproject.toml` (line 7): `version = "0.5.0"`.
- `python/pyproject.toml` (line 7): `version = "0.5.0"`.
- `CMakeLists.txt` (line 7): `project(oeio VERSION 0.5.0 LANGUAGES CXX)`.
- `python/oeio/__init__.py` (lines 16-17): `__version__ = "0.5.0"` and `__version_info__ = (0, 5, 0)`.
- `tests/python/test_oeio.py` (lines 254, 261): `assert oeio.__version__ == "0.5.0"` and `assert oeio.__version_info__ == (0, 5, 0)`.

Verify none were missed:
```bash
grep -rnE "0\.4\.0|VERSION_MINOR 4|\(0, 4, 0\)" \
  include/oeio/version.h swig/oeio.i pyproject.toml python/pyproject.toml \
  CMakeLists.txt python/oeio/__init__.py tests/python/test_oeio.py
```
Expected: no matches.

- [ ] **Step 2: Update the README formats table**

In `README.md`, add an FCHK row after the CUBE row (line 24):
```
| FCHK   | `.fchk`, `.fch`                              |
```

- [ ] **Step 3: Add a README usage snippet**

In `README.md`, after the CUBE section (the block ending near line 149), add:

````markdown
**Reading Gaussian formatted checkpoint files (FCHK):**

```python
import oeio
from openeye import oechem

# An FCHK carries one molecule (atoms + coordinates) plus QM scalars.
with oeio.read("job.fchk") as reader:
    mol = next(reader)
    print(mol.GetTitle(), mol.NumAtoms(), "atoms")
    if mol.HasData("Total Energy"):
        print("energy:", mol.GetData("Total Energy"))   # native float
        print("charge:", mol.GetData("Charge"))          # native int
```

FCHK is read-only: it stores geometry and QM scalars (energy, charge,
multiplicity, electron count, method, basis) but no bonds or evaluated grids.
````

- [ ] **Step 4: Add a CHANGELOG entry**

In `CHANGELOG.md`, add above the `[0.4.0]` entry:

```markdown
## [0.5.0] - 2026-07-08

### Added

- **Gaussian formatted checkpoint (FCHK) read support** (`.fchk`, `.fch`) — a
  read-only built-in handler that parses one molecule (atoms + Bohr→Ångström
  coordinates) from a formatted checkpoint file.
  - QM scalars are attached as typed generic data on the molecule:
    `Total Energy` (C++ `double`, seen as a Python `float`), `Charge` /
    `Multiplicity` / `Number of electrons` (int), and `Method` / `Basis` (str);
    the job title becomes the molecule title. Read them via `mol.GetData("<tag>")`.
  - The parser is order-independent and skips sections it does not consume
    (basis set, MO coefficients, densities, etc.).

### Limitations

- FCHK is read-only (no writer); a faithful file needs basis/MO data the reader
  does not retain.
- No bond perception — the molecule has atoms and coordinates but no bonds.
```

- [ ] **Step 5: Add a notebook cell**

Add a markdown + code cell pair to `examples/01-Introduction.ipynb`, before the "Listing available formats" section, mirroring the existing CUBE example cell. Use a Python snippet that reads a shipped fixture and prints the molecule + a scalar. Since the notebook references files under `examples/assets/`, first copy the fixture:

```bash
cp tests/data/example.fchk examples/assets/example.fchk
```

Markdown cell source:
```markdown
## Reading Gaussian formatted checkpoint files (FCHK)

A Gaussian formatted checkpoint (`.fchk`) file stores a molecule together with
quantum-chemistry results. `oeio` reads the geometry into an `OEMol` and attaches
scalars (total energy, charge, multiplicity, …) as typed data you can read back
with `mol.GetData(...)`.
```

Code cell source:
```python
with oeio.read("assets/example.fchk") as reader:
    mol = next(reader)

symbols = "".join(oechem.OEGetAtomicSymbol(a.GetAtomicNum()) for a in mol.GetAtoms())
print("molecule:", symbols, "|", mol.NumAtoms(), "atoms")
print("title:", mol.GetTitle())
print("total energy:", mol.GetData("Total Energy"))
print("charge / multiplicity:", mol.GetData("Charge"), "/", mol.GetData("Multiplicity"))
```

Insert the two cells with unique cell ids and execute the code cell live to embed real output (do not hand-fabricate output). Preserve the notebook's JSON formatting (`json.dump(..., indent=1, ensure_ascii=False)` + trailing newline) so the diff is a pure addition, and validate with `nbformat`.

- [ ] **Step 6: Commit**

```bash
git add include/oeio/version.h swig/oeio.i pyproject.toml python/pyproject.toml CMakeLists.txt python/oeio/__init__.py tests/python/test_oeio.py README.md CHANGELOG.md examples/01-Introduction.ipynb examples/assets/example.fchk
git commit -m "docs: document FCHK read support and bump version to 0.5.0"
```

---

## Task 6: Full regression

Confirm the whole suite is green after the feature is complete.

**Files:** none (verification only).

- [ ] **Step 1: Clean rebuild**

Run:
```bash
PY=/Users/johnss51/Applications/micromamba/envs/main/bin/python
OE=/Users/johnss51/Support/openeye/lib/openeye/toolkits/2025.2.1/macOS-14.8-clang++16-universal
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DOEIO_BUILD_TESTS=ON -DOEIO_BUILD_PYTHON=ON -DOEIO_BUILD_BENCHMARKS=OFF -DOPENEYE_ROOT=$OE -DPython3_EXECUTABLE=$PY
cmake --build build --target oeio_tests oeio_python -j8
```
Expected: clean build, no warnings from the new files.

- [ ] **Step 2: Run the full C++ suite**

Run:
```bash
(cd build && ctest --output-on-failure)
```
Expected: 100% pass (existing CUBE/oechem/registry tests + all new `Fchk*` tests).

- [ ] **Step 3: Run the full Python suite**

Run (from repo root):
```bash
$PY -m pytest -q
```
Expected: all pass (existing + new `test_fchk.py`).

- [ ] **Step 4: Lint the changed Python**

Run:
```bash
/Users/johnss51/.local/bin/ruff check tests/python/test_fchk.py tests/python/conftest.py
```
Expected: `All checks passed!`

- [ ] **Step 5: Final commit (only if any fixups were needed)**

```bash
git add -A
git commit -m "chore: FCHK reader regression fixups"
```
(Skip if steps 1-4 required no changes.)
