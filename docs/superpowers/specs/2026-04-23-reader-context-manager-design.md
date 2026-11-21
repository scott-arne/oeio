# Reader Context-Manager Support — Design

**Date:** 2026-04-23
**Status:** Draft
**Scope:** `oeio.read()` Python API

## Motivation

`oeio.write()` returns a `_WriterHandle` that supports `with`, giving the
caller deterministic cleanup of the output stream. `oeio.read()` returns
a plain generator, so it cannot be used with `with`. Two problems follow:

1. **Asymmetry.** Users write `with oeio.write(out) as ofs:` but cannot
   write `with oeio.read(inp) as ifs:` — the reader/writer pair does not
   compose cleanly in a single `with` statement.
2. **Nondeterministic cleanup.** The underlying `MolSource` is released
   only when the generator is garbage-collected. On long-running
   pipelines, when the caller wants to re-read or move a file, or on
   Windows where file handles are held exclusively, this can cause
   surprising failures.

The goal is to support:

```python
with oeio.read("drugs.sdf") as ifs, oeio.write("drugs.mae") as ofs:
    for mol in ifs:
        ofs.add(mol)
```

while preserving every existing `oeio.read()` usage pattern.

## Architecture

Introduce a `Reader` class in `python/oeio/oeio.py` that wraps the
existing `_ReaderHandle` and exposes three protocols:

1. **Iterator protocol** — `__iter__` yields `OEGraphMol` instances with
   the same semantics as today's generator-based `read()`.
2. **Context-manager protocol** — `__enter__` returns `self`; `__exit__`
   calls `close()`.
3. **Explicit close** — `.close()` releases the handle exactly once and
   is idempotent.

`oeio.read(path, config=None)` becomes a thin factory that constructs
`_open_reader(...)`, wraps it in `Reader`, and returns the wrapper. It
no longer returns a generator.

### File-object parallel

The design mirrors Python's built-in file objects: iterable at all
times, usable as a context manager for deterministic close, and
raises `ValueError` on operations against a closed reader.

## Components

### Python — `python/oeio/oeio.py`

```python
class Reader:
    """Iterable, closeable molecule reader.

    Returned by :func:`oeio.read`. Can be iterated directly or used
    as a context manager for deterministic cleanup::

        with oeio.read("mols.sdf") as reader:
            for mol in reader:
                ...
    """

    def __init__(self, handle):
        self._handle = handle
        self._closed = False

    def __iter__(self):
        from openeye import oechem

        if self._closed:
            raise ValueError("I/O operation on closed reader")
        if self._handle is None:
            return
        mol = oechem.OEGraphMol()
        while self._handle.next(mol):
            yield mol
            mol = oechem.OEGraphMol()

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()
        return False

    def close(self):
        """Release the underlying reader. Idempotent."""
        if not self._closed:
            self._handle = None
            self._closed = True
```

`read()` becomes:

```python
def read(path, config=None):
    """Open a molecule reader for ``path``.

    :param path: Path to a molecular file.
    :param config: Optional handler-specific configuration.
    :returns: A :class:`Reader` that is both iterable and a context manager.

    Example::

        with oeio.read("input.sdf") as reader:
            for mol in reader:
                print(mol.GetTitle())
    """
    handle = _open_reader(str(path))
    return Reader(handle)
```

### C++ / SWIG

No structural changes. Releasing the Python reference to
`_ReaderHandle` already destroys the `unique_ptr<MolSource>`, which
closes the underlying stream deterministically. An explicit `close()`
on `_ReaderHandle` is **not** added in this change; it is not needed
and would duplicate destructor behavior.

### Package exports — `python/oeio/__init__.py`

Add `Reader` to the re-exports and to `__all__` so it is a documented,
first-class part of the public API.

## Data Flow

1. `oeio.read(path)` calls `_open_reader(path)` → returns `_ReaderHandle`.
2. Handle is wrapped in `Reader`; `Reader` is returned to caller.
3. Iteration (`for mol in reader` or `iter(reader)`) drives
   `handle.next(mol)` lazily until exhausted.
4. Cleanup:
   - `with` exit → `__exit__` → `close()` → `self._handle = None` →
     last reference to `_ReaderHandle` drops →
     `unique_ptr<MolSource>` destructor → file closed.
   - Explicit `.close()` — same as above.
   - Garbage collection of `Reader` without `close()` — same as above,
     but at a nondeterministic time (today's behavior, preserved as a
     fallback).

## Backward Compatibility

Every existing pattern in the test suite and documentation keeps
working without modification:

| Pattern | Works? |
|---|---|
| `list(oeio.read(path))` | yes — `Reader` is iterable |
| `for mol in oeio.read(path):` | yes |
| `oeio.filter(oeio.read(path), pred)` | yes |
| `oeio.transform(oeio.read(path), fn)` | yes |
| `with oeio.read(path) as r:` | new, works |
| `r = oeio.read(path); ...; r.close()` | new, works |

The return type of `oeio.read()` changes from generator to `Reader`. No
existing caller in the test suite depends on the generator type
(`types.GeneratorType` checks, `.send()`, `.throw()`). This is the only
observable behavioral change.

## Error Handling

- Iterating a closed `Reader` raises
  `ValueError("I/O operation on closed reader")`, matching Python's
  file-object convention.
- `close()` is idempotent: second and subsequent calls are no-ops.
- `__exit__` returns `False`; exceptions raised inside the `with`
  block propagate normally.
- If `_open_reader()` raises (unknown format, fatal OE error), the
  exception propagates from the `oeio.read()` call before any `Reader`
  is constructed. Unchanged from today.

## Testing

Add to `tests/python/test_oeio.py`:

1. `test_read_as_context_manager` — `with oeio.read(sdf) as r: list(r)`
   yields the same molecules as bare iteration.
2. `test_read_write_composed` — `with oeio.read(...) as ifs, oeio.write(...) as ofs`
   round-trips molecules correctly.
3. `test_iterate_after_close_raises` — calling `close()` then iterating
   raises `ValueError`.
4. `test_double_close_is_noop` — `r.close(); r.close()` does not raise.
5. `test_read_without_context_manager` — regression guard that
   `for mol in oeio.read(path):` without `with` still works.
6. `test_reader_is_exported` — `isinstance(oeio.read(p), oeio.Reader)`.

Existing tests in `test_oeio.py` are not modified — they act as
backward-compatibility regression guards.

## Out of Scope

- Adding an explicit `close()` to `_ReaderHandle` on the C++ side.
  Destructor-based cleanup is sufficient and adding a method would
  require SWIG typemap churn with no user-facing benefit.
- Changing the writer API — already supports `with`.
- Changing the C++ reader range (`oeio::read(...)` in C++) — range-based
  iteration there already has RAII semantics.
- A `.closed` property on `Reader`. Can be added later if callers need
  to introspect state; not required for the documented use case.
