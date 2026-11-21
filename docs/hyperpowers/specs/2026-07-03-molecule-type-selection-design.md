# Molecule Type Selection & By-Reference Reading

**Date:** 2026-07-03
**Status:** Approved design (pending spec review)
**Scope:** `oeio` C++ library and Python (SWIG) bindings

## Problem

A downstream client reported that `oeio` provides no way to choose the
molecule type when reading. Iteration is hardcoded to `OEChem::OEGraphMol`
(single-conformer) in both languages, even though the underlying
`MolSource::next(OEMolBase&)` overload already supports any `OEMolBase`
subclass.

This is a functional limitation, not a cosmetic one:

- `OEReadMolecule(ifs, oemol)` — called with a **static** `OEMol&` — assembles
  multi-conformer records into a single `OEMol`, whereas reading into
  `OEGraphMol` flattens each record into a separate single-conformer molecule.
  Because `OEReadMolecule` overloads are resolved by static type (see "Critical
  Mechanism" below), exposing this requires more than passing a different
  object through a single `OEMolBase&` entry point.
- Users cannot read into `OEMol` (multi-conformer), `OEQMol` (query molecules),
  or any other molecule wrapper.

Additionally, the public Python iteration path allocates a fresh molecule per
record, which is inefficient for large files. A zero-copy by-reference read is
desired.

## Goals

1. Let users choose the molecule type when reading, consistently in C++ and
   Python.
2. Provide a zero-copy by-reference read that populates a caller-owned molecule.
3. Keep the two language APIs mirroring each other conceptually.
4. Make `OEMol` the default molecule type in both languages, aligning with
   OpenEye's Orion default.

## Non-Goals

- Changing the writer API (writers already accept `const OEMolBase&`).
- Adding threaded reading or new file formats.
- Changing the plugin registration mechanism.

## Current State (verified)

- **C++**: `MolRange::Iterator` (`include/oeio/mol_range.h`) hardcodes
  `OEChem::OEGraphMol mol_` as its reused buffer and exposes only
  `begin()`/`end()`. There is no public accessor to the underlying
  `MolSource`. The iterator already reuses a single buffer (allocation-free
  iteration), but the type is fixed.
- **C++**: `MolSource` (`include/oeio/format_handler.h`) already declares both
  `next(OEGraphMol&)` and a polymorphic `next(OEMolBase&)`; `OEChemMolSource`
  (`src/oechem_handler.cpp`) overrides both to call `OEReadMolecule` directly.
  However, `next(OEMolBase&)` calls `OEReadMolecule(ifs_, mol)` with a static
  `OEMolBase&`, which binds the single-conformer overload — so it flattens
  conformers even when handed an `OEMol` (see "Critical Mechanism"). This
  override must be rewritten to dispatch on dynamic type.
- **C++**: `pipeline.cpp` — `filter` callback is `bool(const OEMolBase&)`;
  `transform` callback is `void(OEGraphMol&)`; the `|` operator and combinators
  build on the `OEGraphMol` iterator buffer.
- **Python**: `swig/oeio.i` binds `_ReaderHandle.next(OEMolBase&)` (polymorphic,
  zero-copy via the cross-runtime typemap). The public `Reader.__iter__`
  allocates a fresh `oechem.OEGraphMol()` per molecule (required so yielded
  molecules do not alias a shared buffer).
- **Python**: `python/oeio/__init__.py` wraps the SWIG `read`/`write` with a
  plugin-registry layer; `Reader` is re-exported from the SWIG module.

## Design

### Unified model

One mechanism, mirrored across both languages:

- **Bare iteration yields the default type (`OEMol`).**
- **`.as<T>()` (C++) / `.as_type(cls)` (Python) overrides the type** for
  iteration.
- **`read_into(mol)` is the zero-copy by-reference path**, where the
  caller-owned object *is* the type — no separate type argument.

There is no `mol_type` parameter. The type is always expressed either by which
iterator view is taken or by the object handed to `read_into`. This removes any
redundancy between a declared type and an actual object.

| Mode | C++ | Python |
|------|-----|--------|
| Default | `for (auto& m : range)` → `OEMol` | `for m in reader` → `OEMol` |
| Typed | `range.as<OEGraphMol>()` | `reader.as_type(oechem.OEGraphMol)` |
| Typed | `range.as<OEQMol>()` | `reader.as_type(oechem.OEQMol)` |
| By-reference | `range.read_into(mol)` → `bool` | `reader.read_into(mol)` → `bool` |

The Python method is named `as_type` (not `as`) because `as` is a reserved
keyword in Python. C++ uses `.as<T>()` directly. The spellings differ only
because of the Python keyword constraint and C++ template syntax; the concept
mirrors.

### Python API

`Reader` (already a context manager) gains two methods and changes its default:

```python
# Default — OEMol (multi-conformer)
with oeio.read("big.oeb") as reader:
    for mol in reader:              # mol is oechem.OEMol
        process(mol)

# Typed override
with oeio.read("small.sdf") as reader:
    for mol in reader.as_type(oechem.OEGraphMol):
        process(mol)

# Zero-copy by-reference
mol = oechem.OEMol()
with oeio.read("big.oeb") as reader:
    while reader.read_into(mol):    # reuses caller's buffer, no per-mol alloc
        process(mol)
```

Behavior:

- `__iter__` allocates a fresh `oechem.OEMol()` per molecule and yields it.
- `as_type(cls)` returns an iterator that allocates a fresh `cls()` per molecule
  and yields it. In the OpenEye **Python** bindings, `oechem.OEMol`,
  `oechem.OEGraphMol`, and `oechem.OEQMol` all report
  `issubclass(cls, oechem.OEMolBase) is True` (spike-verified — the Python type
  hierarchy differs from the C++ wrapper layout, where these are not
  `OEMolBase` subclasses). `as_type` validates its argument with
  `issubclass(cls, oechem.OEMolBase)` and raises `TypeError` otherwise.
- `read_into(mol)` clears `mol`, reads the next record into it, and returns
  `True` on success / `False` at end-of-stream. It allocates no new public
  molecule object. It is truly zero-copy only when the underlying handler
  overrides `MolSource::next(OEMolBase&)` (the built-in OEChem handler does);
  for handlers that rely on the base fallback, the read routes through a
  temporary `OEGraphMol` and `OECopyMol` (see "Conformer-preservation caveat"
  below).
- All three route through the already-bound `_ReaderHandle.next(OEMolBase&)`.
  The Python molecule object (`OEMol`/`OEGraphMol`/`OEQMol`) reaches
  `OEChemMolSource::next(OEMolBase&)` with its dynamic type intact, where the
  dynamic-dispatch (see "Critical Mechanism") selects the correct
  `OEReadMolecule` overload. This is why an `OEMol` passed to `read_into` reads
  multi-conformer while an `OEGraphMol` reads single-conformer.
- `read_into` and `as_type` raise `ValueError` if called on a closed reader,
  consistent with the existing `__iter__` guard.
- All three modes consume the same underlying stream position; they are
  alternative ways to draw from one `Reader`, not independent cursors. Mixing
  modes on a single reader is not intended usage.

#### Python plugin readers (scope boundary)

`oeio.read()` in `python/oeio/__init__.py` first consults the Python plugin
registry: if a registered plugin handler matches the path, it returns that
plugin's `reader_factory(path)` result — an arbitrary iterable — **instead of**
the SWIG-backed `Reader`. The new default/`as_type`/`read_into` behavior
applies to the built-in SWIG-backed `Reader` only; plugin readers remain
governed by their existing `reader_factory` contract and are **out of scope**
for this change.

Consequence: `as_type` and `read_into` are not guaranteed to exist on a
plugin-supplied iterable, and a plugin may yield any molecule type it chooses.
This limitation is documented rather than fixed here. Recommended follow-up
(separate work): extend the plugin contract so plugin readers can opt into the
same default/`as_type`/`read_into` surface. Until then, code that relies on the
new API should target built-in formats or verify the returned object's
capabilities.

#### Python filter / transform helpers

`oeio.filter` and `oeio.transform` currently hardcode `oechem.OEGraphMol(mol)`
when yielding, which would silently downgrade the new `OEMol` default after a
filter/transform step. They are updated to **preserve the input molecule
type** — yielding `type(mol)(mol)` — so an `OEMol` stream stays `OEMol` through
filtering/transformation. Tests cover type preservation for both helpers.

### C++ API

`MolRange` gains `read_into` and a templated `.as<T>()` view; the base
iterator's buffer type changes to `OEMol`:

```cpp
// Default — OEMol
for (auto& mol : oeio::read("big.oeb")) { /* OEMol */ }

// Typed override
for (auto& mol : oeio::read("small.sdf").as<OEChem::OEGraphMol>()) { /* OEGraphMol */ }

// Zero-copy by-reference
OEChem::OEMol mol;
auto range = oeio::read("big.oeb");
while (range.read_into(mol)) { /* zero-copy */ }
```

Design details:

- `MolRange::read_into(OEChem::OEMolBase&)` is a thin public wrapper over
  `source_->next(mol)`; returns `false` if the source is null or exhausted. It
  forwards the caller's reference unchanged, so the dynamic-dispatch in
  `OEChemMolSource::next(OEMolBase&)` selects the correct `OEReadMolecule`
  overload — an `OEMol` argument reads multi-conformer, an `OEGraphMol`
  single-conformer.
- `.as<T>()` returns a `TypedMolRange<T>` that **moves** the underlying
  `MolSource` out of the `MolRange`, leaving the original empty. Moving
  ownership (rather than borrowing) makes the common
  `read("x").as<OEMol>()` one-liner safe from the pre-C++23 range-for
  dangling-temporary trap.
- `TypedMolRange<T>` provides `begin()`/`end()` with an iterator that reuses a
  single `T` buffer, mirroring the existing `MolRange::Iterator` design.
- `T` must be a molecule type convertible to `OEChem::OEMolBase&` — enforced
  via `static_assert(std::is_convertible_v<T&, OEChem::OEMolBase&>)`, **not**
  `std::is_base_of`. Spike-verified: `OEMol`, `OEGraphMol`, and `OEQMol` are
  wrapper handles that are **not** derived from `OEMolBase` (`is_base_of` is
  false for all three) but each provides a non-const `operator OEMolBase&()`
  (`is_convertible` is true). Using `is_base_of` would wrongly reject every
  valid molecule type. `T` must also be default-constructible (the iterator
  owns a `T` buffer).
- The base `MolRange::Iterator` buffer type changes from `OEGraphMol` to
  `OEMol`, so bare iteration defaults to `OEMol`.

### Pipeline changes

- The pipeline's internal iteration buffer flips to `OEMol`. Consequently
  `read("multi.oeb") | write(...)` will **preserve** multi-conformer records
  rather than flattening them — a correctness improvement that accompanies the
  default change.
- `transform`'s callback signature widens from `void(OEGraphMol&)` to
  **`void(OEMolBase&)`**, matching `filter`'s existing `const OEMolBase&` and
  keeping the pipeline format-agnostic.
- `filter` is unchanged (already `const OEMolBase&`).
- `TransformedMolSource` in `pipeline.cpp` updates its stored function type to
  `std::function<void(OEChem::OEMolBase&)>` and **must override both**
  `next(OEGraphMol&)` and `next(OEMolBase&)`, mirroring `FilteredMolSource`.
  This is required for correctness: today `TransformedMolSource` overrides only
  `next(OEGraphMol&)`. With the iterator buffer flipped to `OEMol`, iteration
  calls `next(OEMolBase&)`; if `TransformedMolSource` did not override it, the
  call would hit the base-class fallback that reads through a temporary
  `OEGraphMol` and `OECopyMol` — flattening multi-conformer records and
  defeating the pipeline-preservation goal. A test asserts that a transformed
  pipeline over a multi-conformer `.oeb` preserves conformers.

#### Conformer-preservation caveat (pipeline and read_into)

Two independent hazards flatten conformers, and both must be avoided:

1. **Static-overload flattening (the source).** `OEChemMolSource::next(OEMolBase&)`
   must use the dynamic-dispatch form from "Critical Mechanism, Finding 2".
   Without it, every path that reaches the source through `OEMolBase&` — bare
   iteration, `read_into`, filter, transform — flattens `OEMol` to one
   conformer.

2. **Base copy-through-temp fallback (the adapters).** The base
   `MolSource::next(OEMolBase&)` reads into a temporary `OEGraphMol` and copies
   via `OECopyMol`. Any adapter in the chain (`FilteredMolSource`,
   `TransformedMolSource`) must **override** `next(OEMolBase&)` and forward the
   caller's `OEMolBase&` to `upstream_->next(mol)` unchanged, so the dynamic
   type reaches `OEChemMolSource` intact and dispatch (hazard 1) fires there.
   An adapter that instead read through the base fallback would both copy and
   flatten.

`FilteredMolSource` already overrides `next(OEMolBase&)` and forwards the
reference (`src/pipeline.cpp:32-38`); it needs no change for this hazard.
`TransformedMolSource` currently overrides only `next(OEGraphMol&)` and must
gain the `next(OEMolBase&)` override (see the pipeline task). Plugin authors
who want conformer-preserving reads must do the same in their `MolSource`.

## Breaking Changes

Making `OEMol` the default is a breaking behavior change:

- `OEMol` is **not** a subclass of `OEGraphMol`; `isinstance` (Python) and
  `dynamic_cast` (C++) checks that assumed `OEGraphMol` will now behave
  differently.
- Existing Python tests assert `isinstance(mol, oechem.OEGraphMol)` and must be
  updated.
- Downstream clients iterating `oeio.read(...)` will receive `OEMol` instead of
  `OEGraphMol`.
- `transform` callbacks typed as `OEGraphMol&` will no longer compile against
  the widened `OEMolBase&` signature.

Mitigation: version bump (minor at minimum; major is defensible), release-note
callout, and `.as<OEGraphMol>()` / `.as_type(oechem.OEGraphMol)` as the
one-line path back to single-conformer objects.

## Critical Mechanism: Static Overload Dispatch (spike-validated 2026-07-03)

A pre-implementation spike (throwaway build against OpenEye 2025.2.1)
established two facts that reshape the design. **Both were verified by building
the change and reading a genuine 3-conformer `.oeb`; they are not
hypotheses.**

### Finding 1 — `OEReadMolecule` dispatches by *static* type, not dynamic type

`OEReadMolecule` is a set of **non-virtual free-function overloads** resolved at
compile time by the *static* argument type (OpenEye `fileformat.h:772-778`):
separate overloads exist for `OEMolBase&`, `OEMCMolBase&`, `OEMol&`,
`OEQMolBase&`, `OEQMol&`, and `OEGraphMol&`. The current
`OEChemMolSource::next(OEMolBase&)` calls `OEReadMolecule(ifs_, mol)` where
`mol` is statically `OEMolBase&`, so it **always** binds the single-conformer
`OEMolBase&` overload regardless of the dynamic object.

Consequence: routing an `OEMol` through the existing `next(OEMolBase&)` returns
only **one** conformer. Measured directly:

| Read path | NumConfs from a 3-conformer `.oeb` |
|-----------|-----------------------------------|
| `OEReadMolecule(ifs, oemol)` with static `OEMol&` | 3 (correct) |
| `next(OEMolBase&)` as written today | 1 (flattened) |

The spec's earlier premise — "route through `next(OEMolBase&)` and `OEMol`
assembles conformers automatically" — is **false**. The default-to-`OEMol`
feature cannot work without an explicit dispatch fix.

### Finding 2 — the fix: dynamic-type dispatch inside the handler

`OEChemMolSource::next(OEMolBase&)` must inspect the dynamic type and call the
matching static overload. This was implemented in the spike and **verified**:
`OEMol` → 3 conformers, `OEGraphMol` → 2 single-conformer records, `OEQMol` →
reads with correct type.

```cpp
bool next(OEChem::OEMolBase& mol) override {
    mol.Clear();
    if (auto* mc = dynamic_cast<OEChem::OEMCMolBase*>(&mol)) {  // OEMol
        return OEChem::OEReadMolecule(ifs_, *mc);
    }
    if (auto* q = dynamic_cast<OEChem::OEQMolBase*>(&mol)) {    // OEQMol
        return OEChem::OEReadMolecule(ifs_, *q);
    }
    return OEChem::OEReadMolecule(ifs_, mol);                   // OEGraphMol
}
```

### Finding 3 — cross-runtime extraction and `dynamic_cast` both work

`OEMol`, `OEGraphMol`, and `OEQMol` are **wrapper handles**, not `OEMolBase`
subclasses: `OEMol` holds an `OEOwnedPtr<OEMCMolBase>`, `OEQMol` holds an
`OEOwnedPtr<OEQMolBase>`, `OEGraphMol` holds an `OEOwnedPtr<OEMolBase>`
(`mol.h`, `qmol.h`, `graphmol.h`; `OEMCMolBase : public OEMolBase`,
`mcmolbase.h:31`). The SWIG cross-runtime typemap extracts the **internal
implementation pointer** (the `OE*Base`), and — verified in the spike — a
`dynamic_cast<OEMCMolBase*>` on that extracted pointer **succeeds**, so the
dispatch above works across the SWIG-runtime boundary. This resolves the
previously-flagged extraction risk: extraction is valid for all three types.

### Residual risk

Low. The mechanism is proven for the built-in OEChem handler and the three
target types. The remaining implementation risk is mechanical: applying the
same dynamic dispatch consistently in `OEChemMolSource`, `FilteredMolSource`,
and `TransformedMolSource`, and threading it through the SWIG `_ReaderHandle`.

## Testing

- **Spike (done, 2026-07-03):** Confirmed — cross-runtime extraction and
  `dynamic_cast<OEMCMolBase*>` both work; the dynamic-dispatch handler reads 3
  conformers into `OEMol`, 2 records into `OEGraphMol`, and reads `OEQMol`
  correctly. See "Critical Mechanism". No longer an open risk.
- **C++ handler dispatch (regression guard):** A dedicated test reads a
  multi-conformer `.oeb` through `OEChemMolSource::next(OEMolBase&)` with a
  dynamic `OEMol` and asserts `NumConfs() > 1`; the same file through a dynamic
  `OEGraphMol` yields one record per conformer. This is the test that would
  have caught the static-dispatch bug.
- **Python:** Default iteration yields `OEMol`; `as_type(OEGraphMol)` yields
  `OEGraphMol`; `as_type(OEMol)`/`as_type(OEQMol)` yield the right types;
  `read_into` populates a caller-owned molecule, returns `False` at EOF, and
  performs no per-molecule allocation (behavioral: same object identity across
  iterations); multi-conformer `.oeb` reads assemble conformers into one
  `OEMol`; closed-reader guards raise `ValueError`. Update existing
  `OEGraphMol` assertions.
- **Python filter/transform:** yielding preserves the input molecule type (an
  `OEMol` input stream stays `OEMol` after `filter`/`transform`).
- **C++:** Default range-for yields `OEMol`; `.as<OEGraphMol>()` yields
  `OEGraphMol`; `read_into(OEMol&)` streams multi-conformer; `.as<T>()`
  `static_assert` (on `is_convertible<T&, OEMolBase&>`) rejects a
  non-molecule type such as `int`; `transform` compiles and runs with an
  `OEMolBase&` callback; pipeline preserves multi-conformer records.
- Follow existing test conventions (`tests/python/test_oeio.py`,
  `tests/cpp/test_mol_range.cpp`, `tests/cpp/test_pipeline.cpp`).

## Documentation

- Update `README.md` reading examples (Python and C++) to show the default,
  `.as<T>()` / `.as_type(...)`, and `read_into` usage, and note the `OEMol`
  default.
- Update the `__all__`/exported symbols only if new public names are added
  (none expected beyond methods on existing `Reader`).
