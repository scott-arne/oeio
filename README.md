# oeio

A modular molecule I/O library for the [OpenEye Toolkits](https://www.eyesopen.com/).
oeio provides range-based reading, RAII writing, and pipeline operators for
molecular file formats, with a plugin architecture that lets you register new
format handlers within your own libraries.

Both C++ and Python interfaces are provided (via SWIG)

## Supported Formats

The built-in OEChem handler opens every extension the OpenEye Toolkits read or
write. Its list comes from OEChem's format table, so formats OEChem adds later
open without an oeio change. Extensions match case-insensitively, and each has
a `.gz` variant (`x.SDF.gz` opens like `x.sdf`). Common ones:

| Format | Extensions | Direction |
|--------|------------|-----------|
| SDF / MDL Mol | `.sdf`, `.sd`, `.mol`, `.mdl` | read, write |
| OEBinary | `.oeb`, `.oez` | read, write |
| SMILES | `.smi`, `.ism`, `.can`, `.usm`, `.cxsmiles` | read, write |
| MOL2 | `.mol2`, `.mol2h`, `.syb` | read, write |
| PDB | `.pdb`, `.ent` | read, write |
| mmCIF / CIF | `.cif`, `.mmcif` | read, write (oeio native; small-molecule CIF reads through OEChem) |
| CSV, JSON, XYZ, InChI | `.csv`, `.json`, `.xyz`, `.inchi` | read, write |
| MDL RDF, ISIS sketch | `.rdf`, `.rd`, `.skc` | read only |
| Formula, SLN, InChIKey, MOPAC | `.mf`, `.sln`, `.inchikey`, `.mopac` | write only |

Opening a read-only format for writing, or a write-only format for reading,
raises `FormatError`, and nothing is written. oeio's own handlers add
Gaussian CUBE (`.cube`, `.cub`; read and write) and FCHK (`.fchk`, `.fch`; read
only).

oeio reads and writes mmCIF (`.cif`, `.mmcif`, and `.gz` variants) with its own
handler rather than OEChem's. It reads Schrodinger files, keeps PDB data pairs
and the OEChem MMCIF block on the molecule, and writes private `_oeio_*`
categories for data that the standard categories cannot hold. A PDB file
read by OEChem, written as mmCIF, read back and written as PDB gives the same
records as OEChem's own PDB -> PDB, for wwPDB files and those from other
writers (Maestro, MOE, Phenix, docking programs) alike, except MASTER and END
(OEChem's PDB writer regenerates them), ANISOU (OEChem's PDB reader drops
it) and the first `COMPND MOLECULE` line, which keeps the source's trailing
`;` that OEChem's PDB reader drops. Header records come back in wwPDB order, and free text may wrap
differently. The private categories are written only when needed: a wwPDB
block read and written through `oeio::structure` gains none. A block written
from a molecule carries the molecule's bonds in `_oeio_bond`, so a wwPDB file
read and written with `oeio.read` and `oeio.write` gains that category. A
block written from a molecule read from PDB can also carry `_oeio_pdb_record`
for PDB records no adapter decoded and the `_oeio_structure` flags the reader
cannot derive. Set `format = OEFormat::MMCIF` to use OEChem's reader and
writer instead, and note that `conf_test` is ignored for mmCIF.

- Each model of each data block is one record. Only the first model of a block
  carries the header (title, PDB data pairs, MMCIF block).
- A block that fails to convert makes `next()` return false; `try_next`
  reports a record error and moves on to the next block.
- A model whose atoms all have alternate locations other than ' ', 'A' or '1'
  is skipped, so ligands present only as alt-loc B are dropped by default. The
  ALTLOC input flavor keeps every alternate.
- A syntax error, or a truncated or corrupt gzip file, is a `FormatError` at
  open. OEChem used to read a shortened file silently.
- A file with no `_atom_site` item (small-molecule CIF) is read by OEChem's CIF
  reader.
- Each molecule is written as one data block, and a multi-conformer molecule
  is one block with one model per conformer. A molecule whose values CIF
  cannot hold is not written: `append` returns false with a warning and the
  earlier blocks stay intact. A write or flush failure warns, and every later
  append returns false.
- The serialization tokens `"cif"` and `"mmcif"` (any case, optional leading
  dot) use this handler; the numeric `OEFormat::MMCIF` still uses OEChem.
- On static builds (the Windows wheel), molecules cross between oeio's C++
  code and Python's `openeye.oechem` as OEB bytes, so titles, SD tags, typed
  values, PDB data pairs and the MMCIF block arrive intact, non-UTF-8 bytes
  included. A query molecule (`OEQMolBase`) read through a `Reader` or
  written with `Writer.append` is the exception: on static builds it keeps
  its atoms, bonds and title but not its SD tags or typed values. The
  Windows wheel expects an `openeye-toolkits` of the same version it was
  built against.
- `oeio::structure::Structure` is the format-neutral model behind the handler,
  with PDB-record and OEMol bridges. A Structure marked headerless (made from a
  molecule with no title, PDB data or MMCIF block) keeps that flag when header
  fields are edited afterwards, so clear `meta.headerless` after adding a
  header by hand.

Additional formats can be added through the plugin system (see
[Registering Format Plugins](#registering-format-plugins)).

## Installation

### From a Wheel

```bash
pip install oeio
```

Requires `openeye-toolkits` to be installed separately.

### From Source

Prerequisites:

- OpenEye C++ SDK
- CMake >= 3.16
- SWIG >= 4.4.1. CI builds with SWIG 4.5.1 (`pip install swig==4.5.1`). SWIG
  4.4.0, which Ubuntu 26.04 ships as `/usr/bin/swig`, generates stable-ABI
  wrappers that do not compile against Python 3.13 or newer.
- patchelf (Linux), so editable builds can add the OpenEye
  library directories to the extension's RPATH; without it the
  editable import fails with `cannot open shared object file`.
- Python >= 3.11

Configure and build. The tracked presets carry no machine paths: set
`OPENEYE_ROOT` in the environment and pass the Python interpreter that has
`openeye-toolkits` installed. The default shared build links the libraries
that package ships, and configuring fails with `openeye-toolkits Python
package not found` when CMake finds another interpreter first.

```bash
OPENEYE_ROOT=/path/to/openeye/toolkits cmake --preset debug -DPython3_EXECUTABLE=/path/to/env/bin/python
cmake --build build-debug
```

Or create a `CMakeUserPresets.json` (gitignored) that inherits a tracked
preset:

```json
{
    "version": 6,
    "configurePresets": [
        {
            "name": "local",
            "inherits": "debug",
            "cacheVariables": {
                "OPENEYE_ROOT": "/path/to/openeye/toolkits",
                "Python3_EXECUTABLE": "/path/to/python"
            }
        }
    ]
}
```

Install the Python package for development, with the `pip` of that same
interpreter. The editable install links `python/`, where the CMake build
above places the extension module, so build first; without it `import oeio`
fails with `No module named 'oeio.oeio'`.

```bash
/path/to/env/bin/python -m pip install --config-settings editable_mode=compat -e python/
```

Building a wheel from the repository root needs the OpenEye toolkits at
configure time. The C++ SDK headers always come from
`OPENEYE_ROOT`, set in the environment or passed as
`-C cmake.define.OPENEYE_ROOT=/path/to/openeye/toolkits`. The default shared
build also links the libraries that the `openeye-toolkits` package ships, so
that package has to be installed for the interpreter that runs the build; a
static build (`-C cmake.define.OPENEYE_USE_SHARED=OFF`) links the SDK's own
libraries from `OPENEYE_ROOT` instead and does not need it. `openeye-toolkits`
is deliberately not in `build-system.requires`, so an isolated build
environment does not have it: for the shared build, install it next to the
build requirements and turn isolation off (`pip install --no-build-isolation`,
`uv build --no-build-isolation`), as `scripts/build_python.py` does.

`uv build` also needs `--python` naming a supported interpreter: one that
`openeye-toolkits` ships wheels for (Python 3.11 or newer for 2026.1) and,
without isolation, the one it is installed for, for example
`uv build --python /path/to/env/bin/python --no-build-isolation`.

## Usage

### Molecule Types

`oeio` reads into `OEMol` (multi-conformer) **by default**, in both C++ and
Python, matching OpenEye Orion's default molecule type. You select a different
type either by which iterator view you take or by the object you hand to
`read_into` — the type is never a separate argument:

| Mode | C++ | Python |
|------|-----|--------|
| Default (`OEMol`) | `for (auto& m : oeio::read(path))` | `for m in oeio.read(path)` |
| Typed view | `oeio::read(path).as<OEChem::OEGraphMol>()` | `reader.as_type(oechem.OEGraphMol)` |
| Zero-copy by-reference | `range.read_into(mol)` | `reader.read_into(mol)` |

`.as<T>()` / `.as_type(cls)` accept any OpenEye molecule type — `OEMol`,
`OEGraphMol`, `OEQMol`. With `read_into`, the caller-owned object *is* the type,
and its buffer is reused across the whole read (no per-molecule allocation).

> **Upgrading from 0.2.x?** The default read type changed from `OEGraphMol` to
> `OEMol` in 0.3.0 — a breaking change. See [CHANGELOG.md](CHANGELOG.md) for the
> migration path (`.as_type(oechem.OEGraphMol)` / `.as<OEChem::OEGraphMol>()`
> restores the previous single-conformer behavior).

### Python

**Reading molecules:**

```python
import oeio
from openeye import oechem

# Default: multi-conformer OEMol (aligns with Orion's default molecule type)
for mol in oeio.read("molecules.oeb"):
    print(mol.GetTitle(), mol.NumConfs())

# Choose a different type for iteration
with oeio.read("ligands.sdf") as reader:
    for mol in reader.as_type(oechem.OEGraphMol):
        print(mol.GetTitle(), mol.NumAtoms())

# Zero-copy by-reference read for large files (reuses one buffer)
mol = oechem.OEMol()
with oeio.read("big.oeb") as reader:
    while reader.read_into(mol):
        print(mol.GetTitle())

# Progress: tell() is the byte position of the next record
with oeio.read("big.sdf") as reader:
    for mol in reader:
        print(reader.tell())
```

`Reader.tell()` returns the byte offset of the next record (in the
uncompressed input for `.gz` files), or `None` for formats that do not track a
position, such as CUBE. C++ sources expose the same value as
`MolSource::position()`.

**Writing molecules:**

```python
import oeio

with oeio.write("output.sdf") as writer:
    for mol in oeio.read("input.sdf"):
        writer.append(mol)
```

**Formats and flavors:**

```python
import oeio
from openeye import oechem

# Read PDB with Spruce-style input flavor
rcfg = oeio.ReaderConfig()
rcfg.iflavor_format = oechem.OEFormat_PDB
rcfg.iflavor = oechem.OEIFlavor_PDB_SpruceDefault
for mol in oeio.read("complex.pdb", rcfg):
    ...

# Write Kekulé SMILES
wcfg = oeio.WriterConfig()
wcfg.oflavor_format = oechem.OEFormat_SMI
wcfg.oflavor = oechem.OEOFlavor_SMI_Kekule | oechem.OEOFlavor_SMI_Canonical
with oeio.write("output.smi", wcfg) as writer:
    ...
```

`format` overrides the format the extension implies; the path still needs a
registered extension for oeio to pick a handler.

**In-memory serialization (bytes / string):**

Convert a single molecule to/from `bytes` or `str` without touching the
filesystem — for caching, message queues, RPC, or database blobs. OEB `bytes`
are the fast path (measured several times faster than an `oemolistream`
`openstring` round-trip).

```python
import oeio
from openeye import oechem

mol = oechem.OEGraphMol()
oechem.OESmilesToMol(mol, "CCO")
mol.SetTitle("ethanol")

blob = oeio.to_bytes(mol)                  # OEB bytes (default format)
same = oeio.from_bytes(blob)               # -> OEMol (default type)

text = oeio.to_string(mol, "sdf")          # SDF text
same = oeio.from_string(text, "sdf")

gz = oeio.to_bytes(mol, "sdf", gzip=True)  # gzip is bytes-only (compressed SDF)

# Zero-allocation fill-style, and explicit output type:
dst = oechem.OEGraphMol()
oeio.from_bytes_into(dst, blob)
graph = oeio.from_string(text, "sdf", mol_type=oechem.OEGraphMol)
```

`format` accepts a token (`"oeb"`, `".sdf"`, `"smi"`) or an `OEFormat_*` int;
`flavor` defaults per-format; `gzip` applies only to the `*_bytes` functions
(`to_string`/`from_string` are uncompressed text). Return-style functions raise
`oeio.FormatError` on failure; the `*_into` variants return a bool. These are
OEChem-native formats only — a CUBE/FCHK format raises `oeio.FormatError` — and
they read a **single** record (the first) from a multi-record buffer.

> **Molecule type & metadata:** like `oeio.read`, `from_bytes`/`from_string`
> default to returning `OEMol`. Reading a single molecule's SD tags or other
> molecule-level generic data back is most reliable into an `OEGraphMol`
> (`mol_type=oechem.OEGraphMol`) — the same OpenEye behavior `oeio.read`
> exhibits for `OEMol`.

**Reading volumetric grids (CUBE):**

```python
import oeio
from openeye import oechem, oegrid

# A CUBE file carries a molecule plus one or more scalar grids.
with oeio.read("density.cube") as reader:
    for mol, grids in reader.with_grids():        # grids is a tuple of OEScalarGrid
        print(mol.GetTitle(), "grids:", len(grids))

# Molecule only (grids skipped) — same as any format
with oeio.read("density.cube") as reader:
    for mol in reader:
        print(mol.GetTitle())

# Zero-copy by-reference: N returned on success, None at EOF
mol = oechem.OEMol()
g0 = oegrid.OEScalarGrid()
with oeio.read("density.cube") as reader:
    while (n := reader.read_into(mol, g0)) is not None:
        print("grid count in record:", n)

# Writing a CUBE requires at least one grid
with oeio.write("out.cube") as writer:
    writer.append(mol, g0)
```

Only axis-aligned CUBE grids with uniform (cubic-voxel) spacing are supported;
rotated, skewed, or anisotropic grids raise `oeio.FormatError`.

**Filtering:**

```python
import oeio

large_mols = oeio.filter(
    oeio.read("input.sdf"),
    lambda mol: mol.NumAtoms() > 10
)
for mol in large_mols:
    print(mol.GetTitle())
```

**Transforming:**

```python
import oeio
from openeye import oechem

prepared = oeio.transform(
    oeio.read("input.sdf"),
    lambda mol: oechem.OEAddExplicitHydrogens(mol)
)
with oeio.write("prepared.sdf") as writer:
    for mol in prepared:
        writer.append(mol)
```

**Listing registered formats:**

```python
for fmt in oeio.formats():
    print(f"{fmt.name}: {', '.join(fmt.extensions)}")
```

### C++

Include the umbrella header:

```cpp
#include <oeio/oeio.h>
```

**Reading molecules:**

```cpp
// Default: multi-conformer OEMol
for (auto& mol : oeio::read("molecules.oeb")) {
    std::cout << mol.GetTitle() << " " << mol.NumConfs() << "\n";
}

// Choose a different type for iteration
for (auto& mol : oeio::read("ligands.sdf").as<OEChem::OEGraphMol>()) {
    std::cout << mol.GetTitle() << "\n";
}

// Zero-copy by-reference read
OEChem::OEMol mol;
auto range = oeio::read("big.oeb");
while (range.read_into(mol)) {
    std::cout << mol.GetTitle() << "\n";
}
```

**Pipeline: filter, transform, write:**

```cpp
oeio::transform(
    oeio::filter(oeio::read("input.sdf"), [](const OEChem::OEMolBase& mol) {
        return mol.NumAtoms() > 10;
    }),
    [](OEChem::OEMolBase& mol) {
        OEChem::OEAddExplicitHydrogens(mol);
    }
) | oeio::write("output.sdf");
```

`filter` and `transform` are functions that take a `MolRange` and return a new
`MolRange`, so they compose by nesting. The pipe operator (`|`) then connects
the resulting `MolRange` to a `Writer`, streaming molecules without
intermediate storage.

**Reading with configuration:**

```cpp
oeio::oechem::ReaderConfig cfg;
cfg.iflavor_format = OEChem::OEFormat::SDF;
cfg.iflavor = OEChem::OEIFlavor::SDF::Default;

for (auto& mol : oeio::read("input.sdf", std::any(cfg))) {
    // ...
}
```

## Configuration

Both `ReaderConfig` and `WriterConfig` allow fine-grained control over format
behavior:

| Field | Type | Description |
|-------|------|-------------|
| `format` | `unsigned int` | OEFormat constant (0 = auto-detect from extension) |
| `iflavor_format` / `oflavor_format` | `unsigned int` | Format for flavor setting |
| `iflavor` / `oflavor` | `unsigned int` | OEIFlavor/OEOFlavor value |
| `num_threads` | `unsigned int` | Thread count (0 = single-threaded) |
| `conf_test` (`ReaderConfig` only) | `unsigned int` | How consecutive records group into one multi-conformer molecule: `CONF_TEST_DEFAULT` (0, each record is its own molecule), `CONF_TEST_OMEGA`, `CONF_TEST_ABSOLUTE`, `CONF_TEST_ISOMERIC`, or `CONF_TEST_ABS_CANONICAL`. Applies when reading `OEMol`; `OEGraphMol` reads ignore it. |

In most cases the defaults work -- format is detected from the file extension.

## Running Tests

C++ tests:

```bash
cmake --build build-debug
cd build-debug && ctest --output-on-failure
```

Python tests:

```bash
pytest tests/python/ -v
```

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

## Registering Format Plugins

oeio uses a plugin architecture that allows you to add support for new molecular
file formats. A plugin consists of three parts: a `MolSource` for reading, a
`MolSink` for writing, and a `FormatHandler` that ties them together.

### Step 1: Implement MolSource and MolSink

```cpp
#include <oeio/format_handler.h>

namespace myformat {

class MyReader : public oeio::MolSource {
public:
    MyReader(const std::string& path) {
        // Open file, initialize parser
    }

    bool next(OEChem::OEGraphMol& mol) override {
        // Read next molecule into mol.
        // Return true on success, false at end-of-file.
    }

private:
    // File handle, parser state, etc.
};

class MyWriter : public oeio::MolSink {
public:
    MyWriter(const std::string& path) {
        // Open file for writing
    }

    bool write(const OEChem::OEMolBase& mol) override {
        // Write molecule. Return true on success.
    }

    void close() override {
        // Flush and close.
    }
};

} // namespace myformat
```

### Step 2: Implement FormatHandler

The handler provides metadata and factory methods for creating readers and writers:

```cpp
#include <oeio/format_handler.h>

namespace myformat {

class MyHandler : public oeio::FormatHandler {
public:
    oeio::FormatInfo info() const override {
        return {
            "MyFormat",                      // name
            {".myf", ".myf.gz"},             // extensions
            "My custom molecular format",    // description
            true,                            // supports_read
            true,                            // supports_write
            false,                           // supports_threaded_read
            false                            // supports_threaded_write
        };
    }

    std::unique_ptr<oeio::MolSource> make_reader(
            const std::string& path,
            const std::any& config) const override {
        return std::make_unique<MyReader>(path);
    }

    std::unique_ptr<oeio::MolSink> make_writer(
            const std::string& path,
            const std::any& config) const override {
        return std::make_unique<MyWriter>(path);
    }
};

} // namespace myformat
```

### Step 3: Register the Handler

Use the `OEIO_REGISTER_FORMAT` macro at file scope to register the handler when
the library loads:

```cpp
#include <oeio/format_registry.h>

OEIO_REGISTER_FORMAT(myformat::MyHandler)
```

Once registered, all oeio functions automatically recognize your format:

```cpp
// These just work -- oeio looks up ".myf" in the registry
for (auto& mol : oeio::read("data.myf")) { ... }
oeio::read("data.myf") | oeio::write("output.myf");
```

The `config` parameter in `make_reader` and `make_writer` carries format-specific
options as a type-erased `std::any`. You can define your own config struct and
extract it with `std::any_cast`.

## Building Wheels

```bash
python scripts/build_python.py --openeye-root /path/to/openeye/sdk
```

Options: `--clean`, `--upload`, `--test-upload`, `--verbose`. If `--openeye-root`
is not provided, the script checks `OPENEYE_ROOT`, then `CMakePresets.json` and
`CMakeUserPresets.json`.

## CMake Options

| Option | Default | Description |
|--------|---------|-------------|
| `OEIO_BUILD_TESTS` | ON | Build C++ tests |
| `OEIO_BUILD_PYTHON` | ON | Build Python SWIG bindings |
| `OEIO_BUILD_BENCHMARKS` | OFF | Build performance benchmarks |
| `OEIO_UNIVERSAL2` | OFF | Build macOS universal2 binary |
| `OEIO_USE_STABLE_ABI` | ON | Use Python stable ABI (abi3) |
| `OEIO_PYTHON_OUTPUT_DIR` | `python/oeio` | Directory the Python module is copied into |

## License

MIT
