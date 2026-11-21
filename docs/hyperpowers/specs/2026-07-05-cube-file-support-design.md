# Gaussian CUBE File Support

**Date:** 2026-07-05
**Status:** Approved design (pending spec review)
**Scope:** `oeio` C++ core and Python (SWIG) bindings — read and write Gaussian CUBE files

## Problem

`oeio` supports the OEChem-native molecular formats but not Gaussian CUBE
files. A CUBE file pairs an atomic structure with **one or more volumetric
scalar grids** (electron density, electrostatic potential, molecular orbitals).
OpenEye's toolkits do **not** read or write CUBE natively (`oegrid` handles
Ascii/CCP4/GRD/Grasp/XPLOR only), so oeio must parse and serialize the format
itself.

The architectural challenge: oeio's I/O interface is **molecule-only**
(`MolSource::next(OEMolBase&)`, `MolSink::write(const OEMolBase&)`), with no
slot for a grid. CUBE support must add grid transport without disturbing the
molecule-stream model that the rest of the library (iteration, `read_into`,
`as<T>`, `filter`/`transform`, pipelines) depends on.

## Goals

1. Read `.cube`/`.cub` files into an `OEMol` plus N `OEScalarGrid` objects
   (N≥1; N>1 for multi-orbital "MO cubes").
2. Write an `OEMol` + grids back to a valid CUBE file.
3. C++-first, high-performance parser/serializer (this is a C++-first repo).
4. Preserve the existing uniform iteration contract: bare iteration and
   `read_into(mol)` always yield molecules, in every format. Grids are an
   explicit opt-in.
5. Reflect the same API shape in both C++ and Python.

## Non-Goals

- Gaussian formatted checkpoint (`.fchk`) files. Deferred; a `.fchk` carries a
  wavefunction, not grids, and will most likely be represented as tags/data on
  the molecule rather than through this grid API. No `.fchk` API is designed
  here.
- **Rotated, skewed (non-orthogonal), or anisotropic CUBE grids.** v1 supports
  only axis-aligned grids with a single uniform (cubic-voxel) spacing, because
  `OEScalarGrid` cannot represent full axis vectors. Such files are rejected
  with a `FormatError`, not silently mangled. `OESkewGrid`-based support is a
  future extension.
- Grid file formats other than CUBE (CCP4, XPLOR, etc.).
- Computing grids from wavefunctions.
- **Gzip-compressed CUBE** (`.cube.gz`/`.cub.gz`). v1 uses plain text streams;
  transparent gzip support is a future extension.
- Changing any existing molecule-only behavior.

## Background: the CUBE format (from the VMD cubeplugin spec)

Confirmed against
<https://www.ks.uiuc.edu/Research/vmd/plugins/molfile/cubeplugin.html>:

- Lines 1-2: comment lines.
- Line 3: **atom count** + grid **origin** (x, y, z). A **negative** atom count
  signals an **MO (orbital) cube** with multiple datasets.
- Lines 4-6: voxel counts (nx, ny, nz) and the axis vectors. A **negative**
  voxel count means the coordinates are in **Ångström**; positive means
  **Bohr** (CUBE's native unit).
- Next: one line per atom — atomic number, nuclear charge, x, y, z.
- MO cubes only: **one additional line after the atoms** giving the number of
  orbitals M and their orbital IDs. This yields N = M grids.
- Volumetric block: nx·ny·nz·N float values. Spec: *"THE ORBITAL NUMBER WILL BE
  THE FASTEST MOVING INCREMENT"* — i.e. the N dataset values are interleaved
  per voxel, then z, then y, then x (x slowest).

So one CUBE file = **one molecule + N grids**, all sharing the same geometry
(origin, dimensions, spacing).

## Current State (verified)

- `include/oeio/format_handler.h`: `MolSource`/`MolSink`/`FormatHandler` are
  molecule-only. `MolSource::next` has `OEGraphMol&` and `OEMolBase&` overloads.
- `include/oeio/mol_range.h`: `MolRange` has `read_into(OEMolBase&)`, bare
  iteration (yields `OEMol`), and `as<T>()`; `TypedMolRange<T>` mirrors it.
- `swig/oeio.i`: **already contains** `OEScalarGrid` cross-runtime typemaps
  (`OE_CROSS_RUNTIME_REF_TYPEMAPS(OESystem::OEScalarGrid, ...)`) and a
  return-wrapper `_oeio_wrap_as_oe_grid` — latent scaffolding not yet wired to
  any oeio API. This design puts it to use.
- Python `Reader` (`%pythoncode` in `swig/oeio.i`) defines `__iter__`,
  `read_into(mol)`, `as_type(cls)` — but **not** `__next__` (so `next(reader)`
  currently raises `TypeError`; the intro notebook's `next(reader)` is a latent
  bug this change fixes).
- `FormatRegistry` dispatches by extension; handlers self-register via
  `OEIO_REGISTER_FORMAT`. `OEScalarGrid` supports `SetValues`/`GetValues`,
  `GetXDim`/`GetYDim`/`GetZDim`, origin/spacing accessors.
- Regression baseline: 44 C++ tests, 51 Python tests, all passing.

## Design

### Unifying principle

Carried forward from 0.3.0: **bare iteration and `read_into(mol)` always yield
molecules, in every format.** Grids are an explicit opt-in via `.with_grids()`
(iteration) and the `read_into(mol, *grids)` overload (by-reference). No
existing behavior changes.

### File extensions

`.cube`, `.cub`. Gzip variants (`.cube.gz`/`.cub.gz`) are **deferred to a
future version** — the reader/writer use plain text streams; transparent gzip
decompression/compression is out of scope for v1 (see Non-Goals).

### Python API

```python
# Molecule only — a CUBE behaves like any other format (grids skipped)
with oeio.read("x.cube") as reader:
    for mol in reader:                 # OEMol, no grids
        ...
    mol = next(reader)                 # __next__ added (also fixes the notebook)

# Molecule + grids — explicit opt-in; grids is a tuple of N OEScalarGrid
with oeio.read("x.cube") as reader:
    for mol, grids in reader.with_grids():
        ...

# Zero-copy by-reference — two distinct overloads (separate intentions)
from openeye import oechem, oegrid
mol = oechem.OEGraphMol()
g0, g1 = oegrid.OEScalarGrid(), oegrid.OEScalarGrid()   # OEScalarGrid lives in openeye.oegrid
with oeio.read("x.cube") as reader:
    while reader.read_into(mol):                   # molecule only; True until EOF
        ...
    # grid form: returns N (file's grid count) on success, None at EOF —
    # so a walrus loop terminates cleanly and N is never confused with EOF
    while (n := reader.read_into(mol, g0, g1)) is not None:
        ...                                        # fills min(K, N) grids

# Writing — grids required for CUBE
with oeio.write("x.cube") as writer:
    writer.append(mol, g0, g1)         # >=1 grid; append(mol) to a .cube raises
```

Behavior:

- `__next__` is added to `Reader`, making `next(reader)` work (and fixing the
  notebook's existing `next(reader)` call). `next(reader)` returns a molecule.
- `read_into(mol)` and `read_into(mol, *grids)` are **distinct overloads**, not
  one call with a defaulted grid — separate intentions. `read_into(mol)` reads
  just the molecule even from a CUBE.
- `read_into(mol, *grids)` fills `min(K, N)` grids (K = grids provided, N =
  grids in the record) and **returns N** on a successful read (so the caller
  learns the file's grid count without a pre-read), or **`None` at EOF**.
  Returning `None` (not `0`/`-1`) keeps EOF unambiguous — `N=0` is a valid
  successful read (a molecule with no grids), distinct from end-of-stream.
  Extra provided grids (K>N) are left untouched.
- `with_grids()` yields `(mol, grids)` where `grids` is a tuple of exactly N
  freshly-allocated `OEScalarGrid` — the reader allocates because it knows N
  from the header.

### C++ API

```cpp
// Molecule only (unchanged)
for (auto& mol : oeio::read("x.cube")) { /* OEMol, no grids */ }

OEChem::OEMol mol;
auto range = oeio::read("x.cube");
range.read_into(mol);                                  // molecule only

// Molecule + grids, by-reference (caller owns the grids)
std::vector<OESystem::OEScalarGrid*> grids = { &g0, &g1 };
int n = 0;
while (range.read_into(mol, grids, &n)) {              // true until EOF; n = N filled
    // use mol + min(n, grids.size()) grids
}

// Molecule + grids, iteration (view allocates N grids per row)
for (auto& [mol, grids] : oeio::read("x.cube").with_grids()) {
    // grids is a std::vector<OESystem::OEScalarGrid>
}

// Writing: molecule + grids (grids required for CUBE)
auto writer = oeio::write("x.cube");
std::vector<const OESystem::OEScalarGrid*> out_grids = { &g0, &g1 };
writer.append(mol, out_grids);                         // >=1 grid; else FormatError
```

The Python `reader.read_into(mol, g0, g1)` unpacks `*grids` into the
`std::vector<OEScalarGrid*>` the C++ overload expects, and Python
`writer.append(mol, g0, g1)` unpacks into the `std::vector<const OEScalarGrid*>`
of the C++ writer overload — so Python users write the natural variadic form.

### Core interface changes (`include/oeio/format_handler.h`)

Additive, non-breaking overloads. Existing handlers inherit molecule-only
defaults and need no change:

```cpp
class MolSource {
public:
    virtual bool next(OEChem::OEGraphMol& mol) = 0;                 // unchanged
    virtual bool next(OEChem::OEMolBase& mol) { /* existing default */ }

    // NEW (by-reference, caller-owned grids): fill the molecule and up to
    // grids.size() scalar grids. Returns true if a record was read, false at
    // end-of-stream — preserving the existing `while (next(mol))` truthiness
    // contract. When non-null, *num_grids receives N, the number of grids the
    // record contains (regardless of how many the caller supplied). Default
    // reads the molecule only and reports N=0, so non-CUBE handlers ignore
    // grids for free.
    virtual bool next(OEChem::OEMolBase& mol,
                      const std::vector<OESystem::OEScalarGrid*>& grids,
                      int* num_grids = nullptr) {
        if (num_grids) *num_grids = 0;
        return next(mol);
    }

    // NEW (owned grids, for the iterator path): fill the molecule and RESIZE
    // `grids` to exactly N, filling all N. The source owns allocation, so the
    // consumer does not need to know N in advance — this resolves the
    // with_grids() "peek N then allocate" problem (there is no separate
    // non-consuming peek; one call reads the record and produces all N grids).
    // Default reads the molecule only and clears grids (N=0).
    virtual bool next(OEChem::OEMolBase& mol,
                      std::vector<OESystem::OEScalarGrid>& grids) {
        grids.clear();
        return next(mol);
    }
};

class MolSink {
public:
    virtual bool write(const OEChem::OEMolBase& mol) = 0;           // unchanged

    // NEW: write a molecule plus grids. Default rejects grids (no support);
    // with an empty grid list, delegates to the molecule-only write.
    virtual bool write(const OEChem::OEMolBase& mol,
                       const std::vector<const OESystem::OEScalarGrid*>& grids) {
        return grids.empty() ? write(mol) : false;
    }
};
```

Only the new `CubeHandler`/`CubeMolSource`/`CubeMolSink` override the grid
overloads. The return is a **`bool`** — `true` = a record was read, `false` =
end-of-stream — so the established `while (next(mol, ...))` /
`while (read_into(mol, ...))` loop idiom works unchanged. The grid count **N**
is delivered through the `int* num_grids` out-parameter (ignored when null):

- On a successful read, the handler fills `min(K, N)` of the caller's grids
  (K = `grids.size()`), leaves any extras (K > N) untouched, skips any surplus
  file grids (K < N), and sets `*num_grids = N`.
- At EOF, returns `false` and does not touch `*num_grids`.

This keeps the success/EOF signal (bool) separate from the count (out-param),
avoiding the trap where a numeric return like `-1` or `0` is misread by a
truthiness-based loop.

The public `Writer` (`include/oeio/write.h`, `src/write.cpp`) gains a matching
grid overload that forwards to `MolSink::write(mol, grids)`:

```cpp
class Writer {
public:
    bool append(const OEChem::OEMolBase& mol);                     // unchanged
    // NEW: write a molecule plus grids. Forwards to the sink's grid overload.
    // Returns false (and the CubeMolSink raises FormatError) if the format
    // requires grids but none/incompatible grids are supplied.
    bool append(const OEChem::OEMolBase& mol,
                const std::vector<const OESystem::OEScalarGrid*>& grids);
};
```

This is the public C++ entry point behind Python `writer.append(mol, *grids)`.
Writing to a non-grid format (e.g. `.sdf`) with a non-empty grid list falls
through to the `MolSink` default, which returns `false`.

### MolRange / Reader grid mode (`include/oeio/mol_range.h`, `src/mol_range.cpp`)

- `bool MolRange::read_into(OEChem::OEMolBase&, const std::vector<OESystem::OEScalarGrid*>&, int* num_grids = nullptr)`
  — thin forwarder to `source_->next(mol, grids, num_grids)`; returns `true`
  while records remain, `false` at EOF (same truthiness as the molecule-only
  `read_into`), and writes N through `num_grids`. The existing
  `bool read_into(OEChem::OEMolBase&)` is untouched.
- `MolRange::with_grids()` returns a `GridMolRange` view whose iterator yields
  `std::pair<OEChem::OEMol, std::vector<OESystem::OEScalarGrid>>`. Each
  `operator++` calls the owned-grid source method
  `next(OEMolBase&, std::vector<OEScalarGrid>&)`, which resizes the vector to
  the record's N and fills all N — so the view never needs to know N in
  advance and there is no separate peek. Like `as<T>()`, `.with_grids()`
  **moves** the underlying `MolSource` out of the `MolRange`.
- Bare iteration, `read_into(mol)`, `as<T>()`, `filter`, `transform` are
  **unchanged** — they never touch grids.
- **`with_grids()` is only valid directly on a `read(...)` range.** `filter`
  and `transform` return molecule-only ranges (their adapter sources implement
  only the molecule `next` overloads), so calling `.with_grids()` after them
  would report N=0 for every record (no grids). This is documented as
  unsupported: apply grid iteration before filtering/transforming, or filter
  in the consuming loop.

### CubeHandler (`src/cube_handler.cpp`, `include/oeio/cube_config.h`)

Self-contained, single-responsibility unit — the only code that knows the CUBE
byte format. Registered with `OEIO_REGISTER_FORMAT(oeio::builtin::CubeHandler)`
exactly like `OEChemHandler`.

- `CubeMolSource` (implements `MolSource`): parse header → build `OEMol` (atoms,
  coords in Å); parse the volumetric block → de-interleave N `OEScalarGrid`.
- `CubeMolSink` (implements `MolSink`): validate all grids share geometry →
  emit header (negative atom count + orbital line when N>1), atoms, then
  interleaved values.
- `cube_config.h`: a `CubeConfig` struct if any format options emerge (e.g.
  output precision); otherwise minimal, mirroring `oechem_config.h`.

### SWIG layer (`swig/oeio.i`)

- Reuse the existing `OEScalarGrid` cross-runtime typemaps and
  `_oeio_wrap_as_oe_grid`.
- Add to the `Reader` `%pythoncode`: `__next__`; `with_grids()` generator
  yielding `(mol, tuple_of_grids)`; and `read_into(*args)` dispatching to the
  molecule-only or grid overload based on argument count, unpacking `*grids`
  into the C++ `std::vector<OEScalarGrid*>`. `read_into(mol)` returns `bool`
  (unchanged); the grid form returns the count `N` on success and `None` at
  EOF (the C++ bool return maps to `None` when false, else the out-param count).
- Add `append(mol, *grids)` to the writer handle, unpacking to the grid write
  overload.

## CUBE parsing and serialization details

### Reading (`.cube` → OEMol + N OEScalarGrid)

- Line 3 atom count: if **negative**, it is an MO cube — read the extra orbital
  header line after the atoms to get M (= N grids) and their IDs; take
  |atom count| as the atom count.
- Voxel counts (lines 4-6): **negative** ⇒ coordinates in Ångström, **positive**
  ⇒ Bohr.
- Atoms → `OEMol` atoms with coordinates converted to **Ångström**.
- Volumetric block: nx·ny·nz·N floats, orbital-fastest then z, y, x.
  De-interleave into N `OEScalarGrid`, each nx×ny×nz. The header **origin**
  (corner) is converted to the grid **midpoint** via the formula in Grid
  geometry constraints; spacing is the (equal) axis length. Origin/midpoint and
  spacing are also converted to **Ångström** (see Units).

### Grid geometry constraints (v1 scope)

A CUBE header (lines 4-6) gives **three axis vectors** — one per grid
dimension — which in the general case may be rotated relative to the Cartesian
axes, non-orthogonal (skewed), or of unequal magnitude (anisotropic voxels).
`OESystem::OEScalarGrid` cannot represent that: it exposes only per-axis
dimensions, a midpoint, and a **single scalar spacing** — i.e. an
axis-aligned grid with cubic voxels. Verified against
`oesystem/grid.h` and `oegrid/scalargrid.h`.

**v1 therefore supports only axis-aligned CUBE grids with a single uniform
spacing.** Each of the three axis vectors must be:
1. **parallel to its Cartesian axis** — off-diagonal components zero within a
   tolerance (no rotation/skew); and
2. **positively oriented** — the diagonal component is `> 0` (no reflected or
   permuted axes such as `(-s,0,0)`); and
3. **equal in length** across all three axes (cubic voxels), giving the single
   scalar `spacing`.

On read, a CUBE whose axis vectors are **rotated, skewed, reflected/negative,
permuted, or anisotropic** is rejected with a `FormatError` naming the
offending geometry — never silently misrepresented (`OEScalarGrid` cannot store
axis orientation, so a reflected axis would otherwise flip spatial meaning on
write). `OESkewGrid` (which carries full axis vectors) is the future path for
lifting this restriction; out of scope here.

**Origin ↔ midpoint mapping.** CUBE stores the grid **origin** (the corner —
the center of voxel (0,0,0)); `OEScalarGrid` stores the **midpoint**. With
`nx,ny,nz` voxels and uniform `spacing s`, the exact conversions are:

```
mid    = origin + s * ((nx-1)/2, (ny-1)/2, (nz-1)/2)     # on read
origin = mid    - s * ((nx-1)/2, (ny-1)/2, (nz-1)/2)     # on write
```

Geometry equality checks (for multi-grid CUBEs and write validation) compare
the **derived origin**, dims, and spacing — not the raw midpoint alone — so a
spatial shift cannot pass validation.

### Writing (OEMol + grids → .cube)

- All grids must share the same geometry — **dimensions, origin, and spacing**
  — else `FormatError`.
- Emit comment lines, atom count (negative if N>1) + **origin** (derived from
  the grid midpoint via the write formula in Grid geometry constraints), voxel
  counts + axis vectors (positive diagonal = the scalar spacing on each axis,
  zero off-diagonal), atom lines, orbital header line if N>1, then interleaved
  values (orbital-fastest). Convert Å back to Bohr for the file. Because
  `OEScalarGrid` is axis-aligned/cubic/positively-oriented, written CUBEs are
  always axis-aligned with equal positive spacing (consistent with the v1 read
  constraint).

### Units

**Everything is converted to Ångström** on read — both the molecule's atom
coordinates and each grid's origin/spacing — so the molecule matches oeio's Å
convention and the grid is spatially consistent with it. On write, Å is
converted back to Bohr (CUBE's native unit). A Bohr→Å→Bohr round-trip incurs
double-precision conversion (not bit-identical, but numerically negligible).

## Data Flow

```
.cube ─▶ CubeMolSource::next(mol, grids) ─▶ parse header ─▶ fill OEMol (atoms, Å)
                                          └▶ de-interleave ─▶ fill N OEScalarGrid (Å)

OEMol + grids ─▶ CubeMolSink::write(mol, grids) ─▶ validate shared geometry
                                                 └▶ serialize header+atoms+values (Bohr)
```

## Error Handling

Uses the existing `oeio::FormatError` / `oeio::FileError`:

- Malformed header, non-numeric atom/voxel counts, or a truncated volumetric
  block (fewer than nx·ny·nz·N values) → `FormatError` with line context.
- **Non-axis-aligned, reflected, or anisotropic axis vectors** on read
  (rotated, skewed, negative/reflected diagonal, permuted, or unequal axis
  lengths beyond tolerance) → `FormatError` (v1 scope limit; see Grid geometry
  constraints).
- `write(mol)` with **zero grids** to a `.cube` → `FormatError`
  ("CUBE requires at least one grid").
- `write(mol, grids)` where grids do **not all share the same geometry**
  (dimensions **and** origin **and** spacing) → `FormatError`. A single CUBE
  header describes one geometry for all N datasets, so any divergence in dims,
  origin, or spacing is unrepresentable.
- `read_into(mol, ...)` with **K < N**: fills K grids, returns N — **not** an
  error (per the caller-owns-buffers decision); the return value signals the
  under-provisioning.

## Testing

### C++ (`tests/cpp/test_cube_handler.cpp`, gtest)

- Round-trip, single grid: write OEMol + 1 grid → read back → assert atom
  count/elements/coords (Å) and grid dims/spacing/values, plus the **derived
  origin** (a known non-zero CUBE origin must survive origin→midpoint→origin,
  proving the mapping formula, not just the raw midpoint).
- Round-trip, multi-grid MO cube (3 grids): negative atom count + orbital
  header emitted, values interleaved orbital-fastest; read back → 3 correctly
  de-interleaved grids.
- `read_into(mol, grids, &n)` count/EOF semantics on a 3-grid file: K=1 → true,
  n=3, fills grid 0; K=3 → true, n=3, fills all; K=0 (`read_into(mol)`) →
  molecule only. **EOF test:** looping `while (range.read_into(mol, grids, &n))`
  terminates after the last record (returns `false` at EOF — verifies the bool
  contract, not a truthy `-1`).
- **Axis-vector rejection:** CUBEs with (a) rotated/skewed axis vectors, (b)
  anisotropic (unequal) axis lengths, and (c) a **reflected/negative diagonal**
  axis (e.g. `(-s,0,0)`) each → `FormatError` on read.
- Unit conversion: positive (Bohr) vs negative (Å) voxel-count headers both
  yield correct Å coordinates.
- Error paths: truncated volumetric block, malformed header, `write(mol)` with
  no grid, and grids with mismatched geometry — separate cases for mismatched
  **dimensions**, mismatched **origin**, and mismatched **spacing** → each
  `FormatError`.
- Registry: `.cube`/`.cub` dispatch to `CubeHandler`.

### Python (`tests/python/test_cube.py`, + `cube_file`/`mo_cube_file` fixtures)

- `next(reader)` returns an `OEMol` (covers the new `__next__`).
- `for mol, grids in reader.with_grids()` → `grids` is a tuple of N
  `OEScalarGrid`; values match via `GetValues()`.
- `reader.read_into(mol)` (mol only, returns bool) and
  `reader.read_into(mol, g0, g1)` (returns N on success, fills min(K,N), and
  returns **`None` at EOF** — a `while (n := reader.read_into(mol, g0, g1)) is
  not None` loop terminates cleanly).
- Axis-vector rejection: reading a skewed or anisotropic CUBE raises
  (`oeio.FormatError`).
- `writer.append(mol, grid)` round-trip; `writer.append(mol)` to a `.cube`
  raises.

### Test data

Small hand-authored CUBE files in `tests/data/` — tiny, human-verifiable, no
OpenEye dependency to generate:
- a single-grid 2×2×2 cube with 1-2 atoms;
- a 3-orbital MO cube (negative atom count) for the multi-grid path;
- a **skewed** cube (non-orthogonal axis vectors) and an **anisotropic** cube
  (unequal axis lengths) for the rejection tests.

### Regression

The existing 44 C++ and 51 Python tests must still pass. The grid overloads are
additive (defaulted), so no existing behavior changes.

## Versioning

New feature (adds a format and additive API) → **minor version bump** on the
current 0.3.0 baseline, i.e. **0.4.0**, updated across all `vrzn.toml`-tracked
locations, with a CHANGELOG entry. (Confirm the exact number at implementation
time.)

## Documentation

- README: add CUBE to the Supported Formats table; add a "Reading grids" example
  (`with_grids()`, `read_into(mol, *grids)`) under Usage.
- CHANGELOG: entry for CUBE read/write support and the new `Reader.__next__`.
- Intro notebook: the new `__next__` fixes the existing `next(reader)` call; a
  CUBE example is optional (kept out of the core plan unless requested).

## Key Risks

- **Large ASCII grids**: CUBE volumetric blocks can be large. The C++ parser
  should stream/parse floats efficiently (avoid per-value allocations); this is
  a primary reason for the C++-first parser rather than Python.
- **Cross-runtime grid marshaling**: returning/accepting `OEScalarGrid` across
  the SWIG-v5 (oeio) / SWIG-v4 (OpenEye) boundary relies on the existing
  typemaps, which are currently unexercised by any live API. First
  implementation step should validate a grid round-trips through the typemaps
  (Python `OEScalarGrid` in → C++ fill → back out) before building the full
  handler.
