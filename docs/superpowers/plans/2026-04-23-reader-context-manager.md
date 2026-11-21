# Reader Context-Manager Support Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Make `oeio.read()` return a `Reader` object that is both iterable and a context manager, so `with oeio.read(path) as ifs:` works symmetrically with `with oeio.write(path) as ofs:`.

**Architecture:** Introduce a `Reader` class defined in the SWIG `%pythoncode` block alongside the existing `read()` helper. `Reader` wraps a `_ReaderHandle`, exposes the iterator protocol (delegating to `handle.next(mol)`), the context-manager protocol (`__enter__`/`__exit__`), and an idempotent `close()`. `oeio.read()` becomes a thin factory that constructs `_ReaderHandle` via `_open_reader` and returns a `Reader`. No C++ or typemap changes are required — RAII on `_ReaderHandle` already closes the underlying `MolSource` when the Python reference is dropped.

**Tech Stack:** Python 3, SWIG 4.x (`swig/oeio.i`, `%pythoncode` block), CMake/scikit-build-core for rebuild, pytest with OpenEye toolkits.

---

## File Structure

**Source of truth is SWIG, not the generated module.**

- `swig/oeio.i` — **edit.** Add `Reader` class to the module-level `%pythoncode %{ ... %}` block (currently around lines 596–688). Replace the generator-based `read()` implementation with a factory that returns `Reader(...)`. This is the only production file that changes.
- `python/oeio/__init__.py` — **edit.** Re-export `Reader` from `.oeio` and add it to `__all__`.
- `python/oeio/oeio.py` — **do not edit.** It is SWIG-generated (listed in `.gitignore` at line 22). It gets overwritten on every rebuild.
- `tests/python/test_oeio.py` — **edit.** Append a new `TestReaderContextManager` class containing the six tests from the spec.
- `docs/superpowers/specs/2026-04-23-reader-context-manager-design.md` — approved spec, do not modify.

## Rebuild Workflow

The package is installed editable, but the Python extension and the generated `oeio.py` must be regenerated whenever `swig/oeio.i` changes. After any edit to `swig/oeio.i`, rebuild with:

```bash
cmake --build build-debug
```

(This regenerates `python/oeio/oeio.py` and the `_oeio.so` extension. The editable install re-imports them on the next test run.)

---

## Task 1: Add `Reader` class to SWIG pythoncode block

**Files:**
- Modify: `swig/oeio.i` (module-level `%pythoncode %{ ... %}` block starting near line 596)

- [ ] **Step 1: Locate the pythoncode block**

Open `swig/oeio.i` and find the `%pythoncode %{` block that defines `read`, `write`, `filter`, `transform`, and `formats`. It starts near line 596 with the comment `// Module-level Python convenience API`.

- [ ] **Step 2: Insert the `Reader` class before the existing `def read(...)` definition**

Replace the current `def read(path, config=None):` block (the generator-based implementation inside the `%pythoncode` block) with the following. This both defines `Reader` and rewrites `read()` as a thin factory:

```python
class Reader:
    """Iterable, closeable molecule reader.

    Returned by :func:`oeio.read`. Can be iterated directly or used as a
    context manager for deterministic cleanup::

        with oeio.read("mols.sdf") as reader:
            for mol in reader:
                ...

    :ivar _handle: Underlying ``_ReaderHandle`` or ``None`` after close.
    :ivar _closed: ``True`` once :meth:`close` has been called.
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

- [ ] **Step 3: Rebuild the extension**

Run:

```bash
cmake --build build-debug
```

Expected: build completes without errors; `python/oeio/oeio.py` is regenerated with the new `Reader` class and factory `read()`.

- [ ] **Step 4: Verify the regenerated module contains `Reader`**

Run:

```bash
grep -n "^class Reader" python/oeio/oeio.py
grep -n "return Reader(handle)" python/oeio/oeio.py
```

Expected: both greps return a line from the generated file.

- [ ] **Step 5: Commit**

```bash
git add swig/oeio.i
git commit -m "feat(python): add Reader class with context-manager support"
```

---

## Task 2: Export `Reader` from the package

**Files:**
- Modify: `python/oeio/__init__.py` (the `from .oeio import (...)` tuple and `__all__` list)

- [ ] **Step 1: Add `Reader` to the re-export tuple**

In `python/oeio/__init__.py`, find:

```python
from .oeio import (
    read,
    write,
    formats,
    filter,
    transform,
    FormatInfo,
    FormatRegistry,
    ReaderConfig,
    WriterConfig,
    _ReaderHandle,
    _WriterHandle,
    _open_reader,
    _open_writer,
)
```

Replace with:

```python
from .oeio import (
    read,
    write,
    formats,
    filter,
    transform,
    Reader,
    FormatInfo,
    FormatRegistry,
    ReaderConfig,
    WriterConfig,
    _ReaderHandle,
    _WriterHandle,
    _open_reader,
    _open_writer,
)
```

- [ ] **Step 2: Add `Reader` to `__all__`**

In the same file, find:

```python
__all__ = [
    "__version__",
    "__version_info__",
    "read",
    "write",
    "formats",
    "filter",
    "transform",
    "FormatInfo",
    "ReaderConfig",
    "WriterConfig",
]
```

Replace with:

```python
__all__ = [
    "__version__",
    "__version_info__",
    "read",
    "write",
    "formats",
    "filter",
    "transform",
    "Reader",
    "FormatInfo",
    "ReaderConfig",
    "WriterConfig",
]
```

- [ ] **Step 3: Verify the export works**

Run:

```bash
python -c "import oeio; assert hasattr(oeio, 'Reader'); print(oeio.Reader)"
```

Expected: prints `<class 'oeio.oeio.Reader'>` (or similar fully-qualified name) without error.

- [ ] **Step 4: Commit**

```bash
git add python/oeio/__init__.py
git commit -m "feat(python): export Reader from package __init__"
```

---

## Task 3: Test — `with oeio.read(...) as r:` iterates correctly

**Files:**
- Test: `tests/python/test_oeio.py` (new class appended at end of file)

- [ ] **Step 1: Append the test class shell with the first test**

Append the following to `tests/python/test_oeio.py`:

```python
class TestReaderContextManager:
    """Test oeio.Reader context-manager and iteration semantics."""

    def test_read_as_context_manager(self, sdf_file):
        """`with oeio.read(...)` yields the same molecules as bare iteration."""
        import oeio

        with oeio.read(sdf_file) as reader:
            titles = [mol.GetTitle() for mol in reader]
        assert titles == ["ethanol", "benzene"]
```

- [ ] **Step 2: Run the test to verify it passes**

Run:

```bash
pytest tests/python/test_oeio.py::TestReaderContextManager::test_read_as_context_manager -v
```

Expected: PASS.

- [ ] **Step 3: Commit**

```bash
git add tests/python/test_oeio.py
git commit -m "test(python): reader usable as context manager"
```

---

## Task 4: Test — composed `with` over read and write

**Files:**
- Test: `tests/python/test_oeio.py` (append method to `TestReaderContextManager`)

- [ ] **Step 1: Append the composed round-trip test**

Add this method inside `TestReaderContextManager`:

```python
    def test_read_write_composed(self, sdf_file, tmp_path):
        """`with oeio.read(...) as ifs, oeio.write(...) as ofs` round-trips mols."""
        import oeio

        out_path = str(tmp_path / "composed.sdf")
        with oeio.read(sdf_file) as ifs, oeio.write(out_path) as ofs:
            for mol in ifs:
                ofs.add(mol)

        with oeio.read(out_path) as reader:
            titles = [mol.GetTitle() for mol in reader]
        assert titles == ["ethanol", "benzene"]
```

- [ ] **Step 2: Run the test to verify it passes**

Run:

```bash
pytest tests/python/test_oeio.py::TestReaderContextManager::test_read_write_composed -v
```

Expected: PASS.

- [ ] **Step 3: Commit**

```bash
git add tests/python/test_oeio.py
git commit -m "test(python): read+write compose in a single with statement"
```

---

## Task 5: Test — iterating a closed reader raises `ValueError`

**Files:**
- Test: `tests/python/test_oeio.py` (append method to `TestReaderContextManager`)

- [ ] **Step 1: Write the failing test**

Add this method inside `TestReaderContextManager`:

```python
    def test_iterate_after_close_raises(self, sdf_file):
        """Iterating a reader after close() raises ValueError."""
        import pytest
        import oeio

        reader = oeio.read(sdf_file)
        reader.close()
        with pytest.raises(ValueError, match="closed reader"):
            list(reader)
```

- [ ] **Step 2: Run the test to verify it passes**

Run:

```bash
pytest tests/python/test_oeio.py::TestReaderContextManager::test_iterate_after_close_raises -v
```

Expected: PASS (the `Reader.__iter__` method already raises `ValueError` when `self._closed`).

- [ ] **Step 3: Commit**

```bash
git add tests/python/test_oeio.py
git commit -m "test(python): iterating closed reader raises ValueError"
```

---

## Task 6: Test — `close()` is idempotent

**Files:**
- Test: `tests/python/test_oeio.py` (append method to `TestReaderContextManager`)

- [ ] **Step 1: Write the idempotency test**

Add this method inside `TestReaderContextManager`:

```python
    def test_double_close_is_noop(self, sdf_file):
        """Calling close() twice is safe and does not raise."""
        import oeio

        reader = oeio.read(sdf_file)
        reader.close()
        reader.close()
```

- [ ] **Step 2: Run the test to verify it passes**

Run:

```bash
pytest tests/python/test_oeio.py::TestReaderContextManager::test_double_close_is_noop -v
```

Expected: PASS.

- [ ] **Step 3: Commit**

```bash
git add tests/python/test_oeio.py
git commit -m "test(python): Reader.close is idempotent"
```

---

## Task 7: Test — backward compatibility for bare iteration

**Files:**
- Test: `tests/python/test_oeio.py` (append method to `TestReaderContextManager`)

- [ ] **Step 1: Write the regression guard**

Add this method inside `TestReaderContextManager`:

```python
    def test_read_without_context_manager(self, sdf_file):
        """`for mol in oeio.read(path):` still works without `with`."""
        import oeio

        titles = [mol.GetTitle() for mol in oeio.read(sdf_file)]
        assert titles == ["ethanol", "benzene"]
```

- [ ] **Step 2: Run the test to verify it passes**

Run:

```bash
pytest tests/python/test_oeio.py::TestReaderContextManager::test_read_without_context_manager -v
```

Expected: PASS. (This is the key backward-compat check: existing callers that do not use `with` must keep working.)

- [ ] **Step 3: Commit**

```bash
git add tests/python/test_oeio.py
git commit -m "test(python): bare iteration still works without with statement"
```

---

## Task 8: Test — `Reader` is a public export

**Files:**
- Test: `tests/python/test_oeio.py` (append method to `TestReaderContextManager`)

- [ ] **Step 1: Write the export test**

Add this method inside `TestReaderContextManager`:

```python
    def test_reader_is_exported(self, sdf_file):
        """oeio.read(...) returns an instance of the exported oeio.Reader."""
        import oeio

        reader = oeio.read(sdf_file)
        try:
            assert isinstance(reader, oeio.Reader)
        finally:
            reader.close()
```

- [ ] **Step 2: Run the test to verify it passes**

Run:

```bash
pytest tests/python/test_oeio.py::TestReaderContextManager::test_reader_is_exported -v
```

Expected: PASS.

- [ ] **Step 3: Commit**

```bash
git add tests/python/test_oeio.py
git commit -m "test(python): Reader is a public, exported class"
```

---

## Task 9: Run the full test suite as a final regression check

**Files:** none

- [ ] **Step 1: Run all Python tests**

Run:

```bash
pytest tests/python/test_oeio.py -v
```

Expected: every existing test in `TestRead`, `TestWrite`, `TestFilter`, `TestTransform`, `TestFormats`, `TestVersion` still passes, plus the six new `TestReaderContextManager` tests. All pass. No skips unrelated to missing OpenEye toolkits.

- [ ] **Step 2: Confirm the read-write-read roundtrip in `TestWrite.test_roundtrip_preserves_titles` still passes**

It exercises the implicit pattern `oeio.read(out_path)` outside a `with` block — the backward-compat path. If this passes, the `Reader` factory does not break any existing caller.

- [ ] **Step 3: No commit needed**

This task only verifies correctness; no new files are changed.

---

## Self-Review

**Spec coverage:**
- Architecture (class `Reader`, iterator + context-manager protocols, idempotent `close`) → Task 1.
- Factory `read()` returns `Reader`, not generator → Task 1.
- Re-export + `__all__` → Task 2.
- `test_read_as_context_manager` → Task 3.
- `test_read_write_composed` → Task 4.
- `test_iterate_after_close_raises` → Task 5.
- `test_double_close_is_noop` → Task 6.
- `test_read_without_context_manager` → Task 7.
- `test_reader_is_exported` → Task 8.
- Backward-compat matrix (`list(...)`, bare `for`, `oeio.filter(...)`, `oeio.transform(...)`) → covered by the unmodified existing tests + Task 9 regression run.
- Out-of-scope items (C++ `close()`, writer changes, C++ range changes, `.closed` property) → intentionally not in the plan.

**Placeholder scan:** no TBDs, no "add appropriate error handling", no "similar to Task N"-style references. Every step contains the exact code or command.

**Type consistency:** `Reader.__init__(handle)`, `Reader._handle`, `Reader._closed`, `Reader.close()`, `Reader.__iter__`, `Reader.__enter__`, `Reader.__exit__` — names are consistent across Tasks 1, 5, 6, 7, 8. `oeio.Reader` (the public alias) is used consistently in Tasks 2 and 8. `_open_reader(str(path))` matches the existing signature referenced in the current SWIG pythoncode block.
