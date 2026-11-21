# Design: Gaussian Formatted Checkpoint (FCHK) Reader

- **Date:** 2026-07-08
- **Status:** Approved (pending spec review)
- **Scope:** Read-only support for Gaussian formatted checkpoint files
  (`.fchk`, `.fch`) in `oeio`.
- **Target version:** 0.5.0

## 1. Summary

Add a built-in, read-only format handler that parses a Gaussian formatted
checkpoint file into a single `OEChem::OEMol`: atoms (atomic number +
Cartesian coordinates, converted Bohr → Angstrom) plus a small set of
quantum-chemistry scalars attached as **typed generic data** on the molecule.

FCHK files carry no evaluated volumetric grids (only geometry, basis-set
definitions, and MO coefficients as flat numeric arrays), so — unlike the CUBE
handler — this reader plugs into the **plain-molecule** path (`next(mol)`),
not the grid API. There is **no writer**: a faithful FCHK requires basis/MO
data the reader does not retain, so writing would be lossy and
non-round-trippable.

OpenEye's toolkit has no native FCHK reader (`OEFormat_FCHK` does not exist),
so this is a hand-written parser, following the structure established by the
CUBE handler.

## 2. Background: the FCHK format

An FCHK file is a self-describing text format:

- **Two header lines:**
  - Line 1: job title (free text). → molecule title.
  - Line 2: `A10,A30,A30` — calculation type (cols 1–10), method (cols 11–40),
    basis set (cols 41–70).
- **Labeled records** thereafter. Each record is either:
  - a **scalar**: `A40,3X,A1,5X,<value>` — a 40-char label, a one-char type
    code, then the value on the same line.
  - an **array**: header `A40,3X,A1,3X,'N=',I12` (label, type, `N=<count>`),
    with the `count` values on the following lines.

  The one-char type code and its scalar/array Fortran write formats are given
  authoritatively in §5 (*Authoritative type-code → layout table*): `I` integer,
  `R` real, `C` character, `L` logical, `H` Hollerith. That table is the single
  source of truth used by the parser; it is not restated here to avoid drift.

All physical quantities are in atomic units; coordinates are in **Bohr**.

Records may appear in any order and a valid file may include or omit optional
sections. Consequently the parser must be **order-independent** and must skip
sections it does not consume using the declared `N=` count (Approach A, below).

### Reference fixture (`tests/data/example.fchk`)

A real Gaussian APFD/6-311+G(2d,p) single-point on HOF (hypofluorous acid):

- Line 1: `Example` (title).
- Line 2: `SP` / `RAPFD` / `6-311+G(2d,p)`.
- `Number of atoms   I   3`
- `Atomic numbers  I  N=3` → `8 9 1` (O, F, H).
- `Current cartesian coordinates  R  N=9` (Bohr).
- `Charge 0`, `Multiplicity 1`, `Number of electrons 18`.
- `Total Energy  R  -1.754626954507162E+02`.
- Large arrays that must be skipped: `Alpha MO coefficients` (N=3600),
  `Total SCF Density` (N=1830), etc. — 2902 lines total.

Note: array *payload* values are whitespace-separated on their continuation
lines (E16.8 with leading spaces, or I12), so the payload is tokenized by
whitespace. Only the record *header* (label / type / `N=`) is column-oriented.

## 3. Non-goals

- No writer (`supports_write = false`; `make_writer` throws `FormatError`).
- No bond/connectivity perception — the molecule has atoms and coordinates but
  no bonds (FCHK has no connectivity; matches how a raw-geometry format behaves).
- No basis-set / MO / density interpretation — those arrays are skipped.
- No multi-record iteration — an FCHK file holds exactly one molecule.

## 4. Architecture and file layout

Mirrors the CUBE handler, on the plain-molecule path.

### New files

| File | Purpose |
|------|---------|
| `include/oeio/fchk_handler.h` | `FchkMolSource` (`MolSource`) + `FchkHandler` (`FormatHandler`) declarations. |
| `src/fchk_reader.cpp` | The parser: file → `OEMol` + typed generic data. |
| `src/fchk_handler.cpp` | `FchkHandler::info()`, `make_reader`, `make_writer` (throws), `OEIO_REGISTER_FORMAT`, `oeio_force_link_fchk_handler()`. |
| `include/oeio/detail/parse_util.h` | New neutral internal header holding shared parse/validation primitives (see §6). |
| `tests/cpp/test_fchk_handler.cpp` | GoogleTest coverage. |
| `tests/python/test_fchk.py` | Python-side tests. |
| `tests/data/*.fchk` | `example.fchk` (real) + small hand-authored malformed fixtures. |

### Modified files

- `CMakeLists.txt` — add `src/fchk_reader.cpp`, `src/fchk_handler.cpp` to the
  library and `tests/cpp/test_fchk_handler.cpp` to the test target.
- `swig/oeio.i` — add `oeio_force_link_fchk_handler()` to the force-link struct
  (alongside the CUBE/oechem force-links) so static registration survives
  static linking.
- `src/cube_reader.cpp`, `include/oeio/cube_grid.h` — refactor to consume the
  shared primitives from `detail/parse_util.h` (behavior-preserving; see §6).
- README, CHANGELOG, `include/oeio/version.h`, `pyproject.toml`,
  `python/pyproject.toml` — docs and version bump (§7).
- `examples/01-Introduction.ipynb` — add a short FCHK example cell.

### Public API

No new public API surface. FCHK reuses `oeio.read(path)` and normal iteration
(`for mol in reader`, `next(reader)`). QM scalars ride on the molecule as
generic data, read via `mol.GetData("<tag>")`.

## 5. The parser (`fchk_reader.cpp`, Approach A)

`FchkMolSource` holds `path_` and a `consumed_` flag (one molecule per file,
like `CubeMolSource`). `next(OEChem::OEGraphMol&)` reads the single record; the
base-class `next(OEMolBase&)` default handles `OEMol` via copy. A second call
returns `false` (EOF).

### Header (2 lines)

- Line 1 → `mol.SetTitle(trim(line1))`.
- Line 2 → method = `trim(cols 11–40)`, basis = `trim(cols 41–70)`. If
  non-empty, attach as generic data `"Method"` / `"Basis"` (strings). (Calc
  type in cols 1–10 is not currently exposed.)

### Record classification

Each record begins with a **header line** whose layout is fixed columns
(`A40,3X,A1,...`), so classification is column-based, not token-based:

- `label = rtrim(header.substr(0, 40))`. A record header requires a non-blank
  label in columns 1–40 (a blank or too-short line where a header is expected is
  a `FormatError`, except the single optional trailing blank line at EOF).
- `type = header[43]` (the `A1` type code after `A40,3X`), one of
  `I R C L H`. Any other character in the type column → `FormatError`.
- **Array vs scalar:** the record is an **array** iff the header contains the
  `N=` marker (`A40,3X,A1,3X,'N=',I12`); otherwise it is a **scalar**. The
  count is parsed from the `I12` field after `N=` with the strict whole-token
  integer rule (below) and must be `>= 0`.

### Authoritative type-code → layout table

This is the single source of truth for both the value kind and the continuation
layout. `values_per_line` drives the line-based skip stride.

| Type code | Meaning | Scalar format | Array format | `values_per_line` |
|-----------|---------|---------------|--------------|-------------------|
| `I` | integer | `I12` | `6I12` | 6 |
| `R` | real (double) | `E22.15` | `5E16.8` | 5 |
| `C` | character | `A12` | `5A12` | 5 |
| `L` | logical | `L1` | `72L1` | 72 |
| `H` | Hollerith / char | `A12` | `9A8` | 9 |

Only `I`, `R`, `C` occur in the reference fixture and in the scalar/array
sections this reader consumes. `L` and `H` are documented from the Gaussian
`formchk` format spec; the reader must skip them correctly but the widths are
guarded by the resync invariant below rather than trusted blindly.

### Scalars

- **Consumed scalar** (exact label in the table below): parse the single inline
  value by type.
  - Integer scalars (`Number of atoms`, `Charge`, `Multiplicity`,
    `Number of electrons`): parsed with the **strict whole-token integer rule**
    (reuse CUBE's `parse_int_token`) — an optional sign then digits only, no
    decimal point or trailing suffix, range-checked; otherwise `FormatError`.
  - Real scalar (`Total Energy`): parsed as a double and required **finite**
    (reject `NaN`/`Inf`); otherwise `FormatError`.
- **Unrecognized scalar** (any label not consumed): the value is inline on the
  header line, so the record occupies exactly one line — advance by one line and
  ignore it. No value parsing is attempted, so a malformed value in an
  unconsumed scalar never fails the read.

### Arrays — read vs. skip

After parsing `N` from the header, the payload occupies
`payload_lines = ceil(N / values_per_line[type])` continuation lines (a
zero-length array occupies 0 lines; note a non-empty array whose values are all
blank-padded, e.g. `Atom Types` with empty entries, still occupies its full
`payload_lines`).

- **Read** — only the two numeric sections consumed (`Atomic numbers` = `I`,
  `Current cartesian coordinates` = `R`). Read exactly `payload_lines` lines and
  extract `N` whitespace-delimited tokens from them (integer and real payloads
  are whitespace-separated — `6I12` / `5E16.8` with leading spaces — so token
  splitting is safe). Each token is then parsed **by the array's type code**,
  not leniently:
  - `I` array (`Atomic numbers`): every token is parsed with the **strict
    whole-token integer rule** (the same `parse_int_token` used for integer
    scalars and `N=`) — optional sign then digits only, no decimal point,
    exponent, or trailing suffix. A token like `8.0`, `8e0`, or `8x` →
    `FormatError`. The resulting integer is then range-checked against
    `[1, MAX_ATOMIC_NUMBER]`.
  - `R` array (`Current cartesian coordinates`): every token is parsed as a
    double and passed through `to_finite_float` after Bohr → Angstrom
    conversion (rejects `NaN`/`Inf`/float overflow).

  If fewer than `payload_lines` lines are available (EOF), or fewer than `N`
  tokens are present on them, → `FormatError`.
- **Skip** — every other array, any type. Advance by **line count**, not token
  count: consume exactly `payload_lines` lines. Line-based skipping is mandatory
  because character (`5A12`/`9A8`) and logical (`72L1`) fields can contain or
  omit interior spaces (the fixture's `Atom Types` has an empty payload line —
  zero tokens, one physical line), so whitespace-tokenizing them would desync
  the scan. **Reaching EOF before `payload_lines` lines are consumed — for a
  skipped array as much as a read one — is a truncated file and raises
  `FormatError`.**

### Resync invariant (self-check against unverified widths)

Because a wrong `values_per_line` for a rarely-seen type (`L`, `H`) would
desync every subsequent record, after skipping each array the parser asserts
that the **next** non-consumed line either is a well-formed record header
(label + valid type code, per *Record classification*) or is the single
optional trailing blank line at EOF. If the line after a skip is neither, the
stride was wrong (or the file is malformed) → `FormatError` naming the record
that failed to resync, rather than silently misreading downstream data. This
turns an incorrect documented width into a clean, localized failure instead of
corrupt output.

### Sections consumed (recognized by exact label; all others skipped)

| Label | Type | Use |
|-------|------|-----|
| `Number of atoms` | I scalar | `natom` (drives validation) |
| `Charge` | I scalar | data `"Charge"` (int) |
| `Multiplicity` | I scalar | data `"Multiplicity"` (int) |
| `Number of electrons` | I scalar | data `"Number of electrons"` (int) |
| `Total Energy` | R scalar | data `"Total Energy"` (double) |
| `Atomic numbers` | I array (N = natom) | element per atom |
| `Current cartesian coordinates` | R array (N = 3·natom) | coordinates, Bohr → Angstrom |

### Building the molecule

After the scan completes and validation passes: for each atom,
`mol.NewAtom(Z)` and `mol.SetCoords(atom, xyz)` with the Bohr → Angstrom
converted triplet, narrowed via `to_finite_float`. Optional scalars present in
the file are attached via typed `SetData`; optional scalars absent are silently
skipped.

### Typed generic data

Attached with the templated `OEMolBase::SetData(const std::string&, const T&)`:
`"Total Energy"` (double, full precision, no string round-trip), `"Charge"` /
`"Multiplicity"` / `"Number of electrons"` (int), `"Method"` / `"Basis"`
(string). Python reads them back as native `float` / `int` / `str` via
`mol.GetData("<tag>")`.

## 6. Shared helpers (`detail/parse_util.h`) and CUBE refactor

Introduce `namespace oeio::detail` with primitives currently private to
`cube_reader.cpp` / `cube_grid.h`, generalized so their diagnostics are
format-neutral (the caller's `what` string already carries context, e.g.
`"CUBE atom coordinate"` vs `"FCHK atom coordinate"`):

- `float to_finite_float(double value, const char* what)` — moved from
  `cube_reader.cpp`; message becomes `"oeio: " + what + " is non-finite or out
  of range"`.
- `long checked_abs(long value, const char* what)` — moved from
  `cube_reader.cpp`; guards `LONG_MIN` UB. (FCHK's `Number of atoms` is an
  untrusted signed count.)
- `constexpr double BOHR_TO_ANGSTROM` — moved here as the single numeric source
  of truth; `cube::BOHR_TO_ANGSTROM` becomes an alias
  (`constexpr double BOHR_TO_ANGSTROM = detail::BOHR_TO_ANGSTROM;`) so no CUBE
  call site changes.
- `constexpr int MAX_ATOMIC_NUMBER` (118) and `constexpr long MAX_ATOM_COUNT` —
  moved here as general chemistry limits; aliased in `cube::` for
  compatibility.

FCHK's column-oriented header parsing and per-type payload striding stay in
`fchk_reader.cpp` (they do not overlap with CUBE's whitespace-token parsing).
The CUBE refactor is behavior-preserving: existing CUBE C++ and Python tests
must pass unchanged.

## 7. Validation and error handling

Matches the CUBE reader's robustness bar. All failures raise `oeio::FormatError`
(file-open failures raise `oeio::FileError`), consistent with the rest of the
library.

**Required sections** — missing any raises `FormatError` naming the section:

- `Number of atoms`, parsed with the strict whole-token integer rule, with
  `1 ≤ natom ≤ MAX_ATOM_COUNT`.
- `Atomic numbers`, exactly `natom` values, each a finite integer in
  `[1, MAX_ATOMIC_NUMBER]`.
- `Current cartesian coordinates`, exactly `3·natom` values; each converted
  coordinate passes `to_finite_float` (rejects `NaN`/`Inf`/float overflow).

**Consumed-value parsing (matches CUBE's robustness bar):**

- Every consumed **integer** value uses the strict whole-token integer rule
  (`parse_int_token`): optional sign + digits only, range-checked; a decimal
  point, exponent, integer suffix, or non-digit → `FormatError`. This covers the
  integer scalars (`Number of atoms`, `Charge`, `Multiplicity`,
  `Number of electrons`), the `N=` counts, **and every token of the consumed
  `Atomic numbers` `I` array** (each then range-checked to `[1,
  MAX_ATOMIC_NUMBER]`).
- Every consumed **real** value (`Total Energy` scalar and each
  `Current cartesian coordinates` token) is parsed as a double and required
  finite via `to_finite_float`; `NaN`/`Inf`/float overflow → `FormatError`.

**Structural checks:**

- Array `N=` must parse cleanly (strict integer) and be `>= 0`; a malformed
  `N=` header → `FormatError`.
- A **read** array whose payload ends before `payload_lines` lines / `N` tokens
  are consumed (truncated) → `FormatError`.
- A **skipped** array that reaches EOF before `payload_lines` lines are consumed
  (truncated) → `FormatError` — a truncated trailing array is malformed even
  when unconsumed.
- After skipping an array, the resync invariant (§5) must hold: the next line is
  a well-formed record header or the single optional EOF blank line, else
  `FormatError`.
- A header line with an unrecognized type-column character, or a missing/blank
  label where a header is expected (other than the optional EOF blank line) →
  `FormatError`.

**Optional scalars** (`Total Energy`, `Charge`, `Multiplicity`,
`Number of electrons`, method, basis):

- Absent → silently skipped (no error); many valid FCHK files omit some.
- Present but malformed (e.g. `Total Energy` non-finite or non-numeric,
  `Charge` not a strict integer) → `FormatError`. (Note: an *unrecognized*
  scalar is line-skipped without value parsing, so only the optional scalars we
  actually consume can raise on a malformed value.)

## 8. Testing

### C++ (`tests/cpp/test_fchk_handler.cpp`)

Force-links the handler (like CUBE). Uses a `data_path("...")` helper.

- **Happy path** (`example.fchk`): 3 atoms; elements O, F, H; coordinates
  Bohr → Angstrom within tolerance; typed data present with correct
  values/types — `Total Energy ≈ -175.4626954507`, `Charge == 0`,
  `Multiplicity == 1`, `Number of electrons == 18`, title `"Example"`,
  method `"RAPFD"`, basis `"6-311+G(2d,p)"`.
- **Skipping**: `example.fchk` proves large unconsumed arrays
  (`Alpha MO coefficients` N=3600, `Total SCF Density` N=1830) are strided over
  correctly and a following consumed section is still read. Also includes an
  unconsumed `C` array with an empty payload line (as `Atom Types` in the
  fixture) and hand-authored fixtures exercising a skipped `L` (`72L1`) and `H`
  (`9A8`) array, to confirm the stride table and resync invariant on the
  documented-but-not-in-fixture types.
- **Registry**: `.fchk` and `.fch` resolve to the handler; `info()` reports
  `supports_write == false`.
- **Robustness** (each → `FormatError`): missing `Number of atoms`; missing
  `Atomic numbers`; missing `Current cartesian coordinates`; coordinate count
  ≠ 3·natom; atomic-number count ≠ natom; out-of-range Z; non-finite/overflow
  coordinate; a decimal or suffixed value where a strict integer is required
  (`Number of atoms`/`N=`/`Charge`, **and a token in the `Atomic numbers` array**
  such as `8.0`/`8e0`/`8x`); non-finite `Total Energy`; truncated
  **consumed** array payload (fewer than `N=`); truncated **skipped** trailing
  array (EOF mid-payload); malformed `N=` header; unrecognized type-column
  character; a resync failure after a skip (stride mismatch).
- **Optional-absent**: a file lacking all optional scalars still reads geometry,
  attaches no optional data, and does not error. An **unrecognized scalar with a
  malformed value** is line-skipped without error (only consumed scalars can
  raise).
- **Writer**: `make_writer` throws.

### Python (`tests/python/test_fchk.py` + `conftest.py` fixture)

- `oeio.read(path)` → `next(reader)` yields an `OEMol` with 3 atoms; a second
  `next` raises `StopIteration`.
- Iteration (`for mol in reader`) yields exactly one molecule.
- Typed data readable off the molecule: `mol.GetData("Total Energy")` is a
  `float` with the right value; `mol.GetData("Charge")` an `int`; title correct.
- A malformed fixture raises `oeio.FormatError`.

### Fixtures

- `tests/data/example.fchk` — the provided real file (primary happy-path).
- Small hand-authored `.fchk` files for the robustness cases (a few atoms each,
  human-readable), including one with a large skipped array to exercise striding
  in isolation.

## 9. Documentation and versioning

- **README**: add `FCHK | .fchk, .fch` to the formats table and a short
  "Reading Gaussian formatted checkpoint files" snippet (read → iterate →
  `mol.GetData("Total Energy")`).
- **CHANGELOG**: new `[0.5.0]` entry documenting FCHK read support and the
  typed-data fields.
- **Version bump**: `0.4.0 → 0.5.0` in `include/oeio/version.h`,
  `pyproject.toml`, `python/pyproject.toml`.
- **Notebook**: add a short FCHK cell to `examples/01-Introduction.ipynb`
  (read the file, print the molecule and a couple of QM scalars).

## 10. Implementation task sequence

Each step is a TDD unit following the CUBE cadence:

1. Add `detail/parse_util.h`; refactor CUBE (`cube_reader.cpp`, `cube_grid.h`)
   to use it. CUBE tests stay green.
2. `FchkMolSource` parser (`fchk_handler.h`, `fchk_reader.cpp`, Approach A) with
   **direct parser/source** C++ tests (construct `FchkMolSource` on a
   `data_path` fixture): happy path, skip/stride + resync, and the robustness
   cases. No registry lookup yet.
3. `FchkHandler` registration + force-link + SWIG wiring, plus the **registry**
   C++ tests (`.fchk`/`.fch` resolve, `info().supports_write == false`,
   `make_writer` throws). These depend on step 3's wiring, so they live here.
4. Python tests (`test_fchk.py` + fixture).
5. Version bump + README + CHANGELOG + notebook cell.
6. Full regression (C++ + Python + ruff).

## 11. Risks and mitigations

- **Column vs. token ambiguity in payloads** — the record *header* is parsed by
  fixed columns; *consumed* numeric payloads (`I`/`R`) are whitespace-tokenized
  (safe, validated against the real `example.fchk`); *skipped* payloads of any
  type advance by line count so character/logical fields with interior blanks
  cannot desync the scan.
- **Wrong documented width for a rare type (`L`/`H`)** — the reference fixture
  contains no `L`/`H` array, so those `values_per_line` values are taken from
  the format spec, not observed. Mitigated by the **resync invariant** (§5):
  after each skip the parser verifies the next line is a valid header (or EOF
  blank), turning any stride error into a localized `FormatError` rather than
  silent corruption; hand-authored `L`/`H` skip fixtures test this explicitly.
- **CUBE refactor regression** — mitigated by keeping the move behavior-
  preserving and re-running the full CUBE suite.
- **Unknown/new FCHK sections** — mitigated by Approach A: any unrecognized
  record is skipped by its declared `N=` count, so future Gaussian additions do
  not break the parser.

## 12. References

- Gaussian formatted checkpoint format, section layout and Fortran write
  formats (`6I12`, `5E16.8`, `5A12`/`9A8`, `72L1`): the primary reference is
  Gaussian's `formchk.txt` (ships in `g16/doc/`; not present in the local
  gauopen checkout), plus the interfacing documentation
  (gaussian.com/interfacing). The type-code → layout table in §5 is the
  authoritative restatement used by this design.
- Gaussian `gauopen_v2` interface code (`/Users/johnss51/Support/gaussian/
  gauopen_v2`, esp. `QCMatEl.py` and `interface.txt`) — confirms Gaussian's
  canonical data model and the field/units mapping used here: atom count
  (`natoms`), atomic number (`IAn`, distinct from atom type `IAtTyp` and nuclear
  charge `AtmChg`/`AtZNuc`), coordinates (`C`, float64, atomic units / Bohr),
  charge (`icharg`), multiplicity (`multip`), electron count (`ne`), SCF energy
  (`ESCF`). Note this library targets the binary *matrix-element* file
  (`unfdat.txt`), a different format from FCHK, so it does not itself define the
  FCHK `L`/`H` array widths — those come from `formchk.txt` and are guarded by
  the §5 resync invariant.
- Reference fixture `tests/data/example.fchk` — real Gaussian 16
  (ES64L-G16RevA.03+) APFD/6-311+G(2d,p) single point on HOF; exercises `I`,
  `R`, `C` scalars and arrays including an empty-payload `C` array.
