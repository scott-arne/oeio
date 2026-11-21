# `oeio` Design Document

**Version:** 0.1.0-draft  
**Author:** Scott Johnson  
**Date:** April 2026  
**Status:** Proposal

---

## 1. Purpose

`oeio` is a C++17 library that provides a unified, extensible interface for
reading and writing molecules with the OpenEye Toolkits. It wraps the existing
OEChem I/O layer (`oemolistream`, `oemolostream`, `OEReadMolecule`,
`OEWriteMolecule`) and exposes a plugin system that allows external packages —
starting with OEMaestro — to register new molecular file formats. Users get
modern C++ ergonomics (range-for iteration, RAII writers, pipeline composition)
while retaining full access to OEChem's flavor system (`OEIFlavor`,
`OEOFlavor`) and threading capabilities.

### 1.1 Goals

| ID | Goal | Description |
|----|------|-------------|
| G1 | Zero-surprise UX | Read or write any registered format in ≤3 lines with no knowledge of which package provides it. |
| G2 | Full OEChem compatibility | All built-in formats work through the unified API with native `OEIFlavor`/`OEOFlavor` support. |
| G3 | Decentralized extensibility | Downstream packages register formats at link time via static initializers. No central registry file to edit. |
| G4 | Modern C++17 idioms | Range-for, RAII, `std::optional`, builder-pattern configuration. |
| G5 | Thread safety | Safe concurrent use of the registry. Full support for threaded OEChem and OEMaestro readers/writers. |
| G6 | Pipeline composability | Read → filter → transform → write expressible as chained operations. |
| G7 | SWIG compatibility | API surface designed for eventual SWIG wrapping without heroic workarounds. |

### 1.2 Non-Goals (Initial Release)

- Design unit reading/writing (future work; OEMaestro's `OEMaestroDesignUnitReader` remains available directly).
- Python bindings (deferred; API is designed to be SWIG-friendly).
- Header-only distribution (a small static library is acceptable for the registry singleton and OEChem handler).

---

## 2. Architecture Overview

The architecture follows a two-tier model with a central format registry and
pluggable format handlers.

```
┌────────────────────────────────────────────────────────────────┐
│                          User Code                             │
│                                                                │
│  Tier 1 (simple):    oeio::read("input.mae")                  │
│  Tier 1 (simple):    oeio::write("output.sdf")                │
│  Tier 2 (typed):     oeio::read<oeio::Maestro>(path, config)  │
│  Tier 2 (typed):     oeio::write<oeio::SDF>(path, config)     │
│  Pipeline:           oeio::read(a) | oeio::write(b)           │
│                                                                │
└───────────────────────────────┬────────────────────────────────┘
                                │
                   ┌────────────▼─────────────┐
                   │     FormatRegistry       │
                   │  (thread-safe singleton) │
                   │                          │
                   │  register_handler(...)   │
                   │  lookup(extension)       │
                   │  formats()              │
                   └────────────┬─────────────┘
                                │
          ┌─────────────────────┼─────────────────────┐
          ▼                     ▼                      ▼
 ┌──────────────────┐  ┌──────────────────┐  ┌──────────────────┐
 │  OEChemHandler   │  │  MaestroHandler  │  │  (Future plugin) │
 │                  │  │                  │  │                  │
 │  oemolistream    │  │  OEMaestroReader │  │  Custom impl     │
 │  oemolostream    │  │  OEMaestroWriter │  │                  │
 │  OEIFlavor/      │  │                  │  │                  │
 │  OEOFlavor       │  │  Perception,     │  │                  │
 │                  │  │  Tags, Threads   │  │                  │
 │  .sdf .pdb .mol2 │  │                  │  │                  │
 │  .oeb .smi .csv  │  │  .mae .maegz    │  │  .cif .mmcif     │
 │  .xyz .cif ...   │  │  .mae.gz        │  │                  │
 └──────────────────┘  └──────────────────┘  └──────────────────┘
          │                     │                      │
          └─────────────────────┼──────────────────────┘
                                │
                   ┌────────────▼─────────────┐
                   │   FormatHandler (ABC)    │
                   │                          │
                   │   info()                │
                   │   make_reader(path, any) │
                   │   make_reader(ifs, any)  │
                   │   make_writer(path, any) │
                   └──────────────────────────┘
```

### 2.1 Key Components

**FormatRegistry** — A thread-safe singleton that maps file extensions to
`FormatHandler` instances. Handlers self-register at static initialization
time. Lookup uses longest-match semantics for compound extensions (§4.5).

**FormatHandler** — Abstract base class that plugins implement. Each handler
declares what extensions it supports and provides factory methods for creating
readers (`MolSource`) and writers (`MolSink`).

**MolSource** — Abstract molecule reader. Produces molecules one at a time
via `next(OEGraphMol&)`.

**MolSink** — Abstract molecule writer. Consumes molecules via
`write(const OEMolBase&)` and supports RAII cleanup via `close()`.

**MolRange** — An iterable adapter over `MolSource` that satisfies the C++17
range-for protocol (`begin()`/`end()`).

**Writer** — An RAII wrapper over `MolSink` that calls `close()` on
destruction.

---

## 3. Detailed API

### 3.1 Primary Header — `oeio/oeio.h`

This single include provides the entire user-facing API.

```cpp
#pragma once

#include <oeio/read.h>
#include <oeio/write.h>
#include <oeio/mol_range.h>
#include <oeio/pipeline.h>
#include <oeio/format_registry.h>
```

### 3.2 Reading — `oeio/read.h`

```cpp
#pragma once

#include <any>
#include <string>

#include <oechem.h>
#include <oeplatform.h>

#include <oeio/mol_range.h>

namespace oeio {

// ── Tier 1: Runtime dispatch (format detected from extension) ──

/// Read molecules from a file path. Format is inferred from
/// the file extension using the FormatRegistry.
///
/// @param path  Path to a molecular file.
/// @return      A lazy MolRange for iteration.
/// @throws      OEThrow::Fatal if the extension is unrecognized
///              or the file cannot be opened.
///
/// Example:
///   for (auto& mol : oeio::read("input.mae")) {
///       std::cout << mol.GetTitle() << "\n";
///   }
MolRange read(const std::string& path);

/// Read molecules with a type-erased configuration.
///
/// The config must match the type expected by the handler for
/// the detected format. If it does not match, the handler
/// will use its default configuration and issue a warning
/// via OEThrow.
///
/// @param path    Path to a molecular file.
/// @param config  Handler-specific configuration (type-erased).
/// @return        A lazy MolRange for iteration.
MolRange read(const std::string& path, std::any config);

/// Read molecules from an already-open OEChem input stream.
///
/// The stream must already be opened and positioned. The
/// format_hint is used to select the appropriate handler
/// (e.g., "mae", "sdf"). If empty, the OEChem handler is
/// used with the stream's current format.
///
/// @param stream       An open oeifstream.
/// @param format_hint  Extension string hint (without dot).
/// @return             A lazy MolRange for iteration.
MolRange read(OEPlatform::oeifstream& stream,
              const std::string& format_hint = "");


// ── Tier 2: Compile-time dispatch (typed config) ──

/// Read molecules with a compile-time known format and
/// strongly-typed configuration.
///
/// The Format type must define:
///   - Format::ReaderConfig  (config struct)
///   - Format::handler()     (returns FormatHandler*)
///
/// Example:
///   oeio::maestro::ReaderConfig cfg;
///   cfg.set_perception(oeio::maestro::Perception::Rings);
///   for (auto& mol : oeio::read<oeio::Maestro>("in.mae", cfg)) {
///       ...
///   }
template <typename Format>
MolRange read(const std::string& path,
              const typename Format::ReaderConfig& config = {});

}  // namespace oeio
```

### 3.3 Writing — `oeio/write.h`

```cpp
#pragma once

#include <any>
#include <memory>
#include <string>

#include <oechem.h>

#include <oeio/format_handler.h>

namespace oeio {

/// RAII molecule writer.
///
/// Calls MolSink::close() on destruction. Movable, not copyable.
///
/// Example:
///   {
///       auto writer = oeio::write("output.sdf");
///       for (auto& mol : oeio::read("input.mae")) {
///           writer.add(mol);
///       }
///   }  // file is flushed and closed here
class Writer {
public:
    Writer(std::unique_ptr<MolSink> sink);
    ~Writer();

    Writer(Writer&&) noexcept;
    Writer& operator=(Writer&&) noexcept;

    Writer(const Writer&) = delete;
    Writer& operator=(const Writer&) = delete;

    /// Write a molecule to the output.
    /// @return true on success, false on failure.
    bool add(const OEChem::OEMolBase& mol);

    /// Explicitly close the writer. Called automatically
    /// by the destructor.
    void close();

private:
    std::unique_ptr<MolSink> sink_;
};


// ── Tier 1: Runtime dispatch ──

/// Create a Writer for the given file path.
/// Format is inferred from the extension.
Writer write(const std::string& path);

/// Create a Writer with a type-erased configuration.
Writer write(const std::string& path, std::any config);


// ── Tier 2: Compile-time dispatch ──

/// Create a Writer with a compile-time known format and config.
template <typename Format>
Writer write(const std::string& path,
             const typename Format::WriterConfig& config = {});

}  // namespace oeio
```

### 3.4 MolRange — `oeio/mol_range.h`

```cpp
#pragma once

#include <memory>

#include <oechem.h>

#include <oeio/format_handler.h>

namespace oeio {

/// A lazy, input-only range of molecules.
///
/// Satisfies the C++17 range-for protocol. Each iteration
/// advances the underlying MolSource and populates an
/// internal OEGraphMol. The returned reference is valid
/// until the next iteration or destruction of the range.
///
/// MolRange is movable but not copyable.
class MolRange {
public:
    explicit MolRange(std::unique_ptr<MolSource> source);

    MolRange(MolRange&&) noexcept;
    MolRange& operator=(MolRange&&) noexcept;

    MolRange(const MolRange&) = delete;
    MolRange& operator=(const MolRange&) = delete;

    /// Sentinel type for end-of-range detection.
    struct Sentinel {};

    /// Input iterator over molecules.
    class Iterator {
    public:
        using value_type        = OEChem::OEGraphMol;
        using reference         = OEChem::OEGraphMol&;
        using pointer           = OEChem::OEGraphMol*;
        using difference_type   = std::ptrdiff_t;
        using iterator_category = std::input_iterator_tag;

        Iterator() = default;

        reference operator*();
        pointer   operator->();
        Iterator& operator++();

        /// Comparison with sentinel: true when the source
        /// is exhausted.
        bool operator==(const Sentinel&) const;
        bool operator!=(const Sentinel& s) const;

    private:
        friend class MolRange;
        Iterator(MolSource* source);

        MolSource*            source_ = nullptr;
        OEChem::OEGraphMol    mol_;
        bool                  done_ = true;
    };

    Iterator begin();
    Sentinel end() const;

private:
    std::unique_ptr<MolSource> source_;
};

}  // namespace oeio
```

### 3.5 Pipeline Operators — `oeio/pipeline.h`

```cpp
#pragma once

#include <functional>

#include <oechem.h>

#include <oeio/mol_range.h>
#include <oeio/write.h>

namespace oeio {

/// Pipe all molecules from a range into a writer.
///
/// Usage:
///   oeio::read("input.mae") | oeio::write("output.sdf");
///
/// The range is consumed. The writer is flushed and closed
/// after the range is exhausted.
void operator|(MolRange&& range, Writer&& writer);
void operator|(MolRange&& range, Writer& writer);

/// Filter molecules in a range.
///
/// Returns a new MolRange that yields only molecules for
/// which the predicate returns true.
///
/// Usage:
///   auto heavy = oeio::filter(oeio::read("in.sdf"),
///       [](const OEChem::OEMolBase& m) {
///           return m.NumAtoms() > 10;
///       });
MolRange filter(MolRange&& range,
                std::function<bool(const OEChem::OEMolBase&)> pred);

/// Transform molecules in a range in-place.
///
/// Returns a new MolRange where each molecule has been
/// mutated by the given function before being yielded.
///
/// Usage:
///   auto prepared = oeio::transform(oeio::read("in.sdf"),
///       [](OEChem::OEGraphMol& m) {
///           OEChem::OEAddExplicitHydrogens(m);
///       });
MolRange transform(MolRange&& range,
                    std::function<void(OEChem::OEGraphMol&)> fn);

}  // namespace oeio
```

### 3.6 Format Handler Interface — `oeio/format_handler.h`

This is the interface that plugin authors implement.

```cpp
#pragma once

#include <any>
#include <memory>
#include <string>
#include <vector>

#include <oechem.h>
#include <oeplatform.h>

namespace oeio {

// ── Format metadata ─────────────────────────────────────

/// Describes a registered format.
struct FormatInfo {
    /// Human-readable name, e.g. "Maestro", "SDF".
    std::string name;

    /// Supported file extensions, including the dot.
    /// Ordered from most specific to least specific.
    /// e.g. {".mae.gz", ".maegz", ".mae"}
    std::vector<std::string> extensions;

    /// Brief description of the format.
    std::string description;

    /// Whether this handler supports reading.
    bool supports_read = true;

    /// Whether this handler supports writing.
    bool supports_write = true;

    /// Whether this handler supports threaded reading.
    bool supports_threaded_read = false;

    /// Whether this handler supports threaded writing.
    bool supports_threaded_write = false;
};


// ── MolSource (reader) ──────────────────────────────────

/// Abstract molecule source.
///
/// Implementations read molecules one at a time from an
/// underlying data source. The source owns all resources
/// (file handles, parse state) and releases them on
/// destruction.
///
/// Thread safety: A single MolSource instance is not
/// required to be thread-safe. Concurrent reads from the
/// same source require external synchronization. Handlers
/// that support threaded reading should implement internal
/// parallelism within next() (e.g., OEMaestro's thread
/// pool parser).
class MolSource {
public:
    virtual ~MolSource() = default;

    /// Read the next molecule into mol.
    ///
    /// @param mol  The molecule to populate. The
    ///             implementation must call mol.Clear()
    ///             before populating.
    /// @return     true if a molecule was read, false if
    ///             the source is exhausted.
    virtual bool next(OEChem::OEGraphMol& mol) = 0;
};


// ── MolSink (writer) ────────────────────────────────────

/// Abstract molecule sink.
///
/// Implementations write molecules one at a time to an
/// underlying data sink. The sink owns all resources and
/// flushes/closes on destruction or explicit close().
class MolSink {
public:
    virtual ~MolSink() = default;

    /// Write a molecule to the output.
    ///
    /// @param mol  The molecule to write.
    /// @return     true on success.
    virtual bool write(const OEChem::OEMolBase& mol) = 0;

    /// Flush and close the underlying output.
    /// Safe to call multiple times.
    virtual void close() = 0;
};


// ── FormatHandler (plugin base class) ───────────────────

/// Abstract base class for format plugins.
///
/// Each handler is responsible for one logical format
/// (which may have multiple file extensions). Handlers
/// are registered with the FormatRegistry at static
/// initialization time.
///
/// Plugin authors implement this class and register it
/// using the OEIO_REGISTER_FORMAT macro.
class FormatHandler {
public:
    virtual ~FormatHandler() = default;

    /// Return metadata about this format.
    virtual FormatInfo info() const = 0;

    /// Create a MolSource for reading from a file path.
    ///
    /// @param path    File path to read from.
    /// @param config  Handler-specific config, type-erased.
    ///                Implementations should attempt to
    ///                std::any_cast to their config type.
    ///                If the cast fails or config is empty,
    ///                use defaults. Issue OEThrow::Warning
    ///                on type mismatch (not a fatal error).
    /// @return        A new MolSource, or nullptr on failure
    ///                (after issuing OEThrow::Fatal).
    virtual std::unique_ptr<MolSource> make_reader(
        const std::string& path,
        const std::any& config) = 0;

    /// Create a MolSource for reading from an open stream.
    ///
    /// Not all handlers support stream-based reading.
    /// The default implementation issues OEThrow::Fatal
    /// with a "not supported" message.
    ///
    /// @param stream  An open OEChem input stream.
    /// @param config  Handler-specific config, type-erased.
    /// @return        A new MolSource, or nullptr on failure.
    virtual std::unique_ptr<MolSource> make_reader(
        OEPlatform::oeifstream& stream,
        const std::any& config);

    /// Create a MolSink for writing to a file path.
    ///
    /// @param path    File path to write to.
    /// @param config  Handler-specific config, type-erased.
    /// @return        A new MolSink, or nullptr on failure
    ///                (after issuing OEThrow::Fatal).
    virtual std::unique_ptr<MolSink> make_writer(
        const std::string& path,
        const std::any& config) = 0;
};

}  // namespace oeio
```

### 3.7 Format Registry — `oeio/format_registry.h`

```cpp
#pragma once

#include <memory>
#include <mutex>
#include <string>
#include <vector>

#include <oeio/format_handler.h>

namespace oeio {

/// Thread-safe singleton registry of format handlers.
///
/// Handlers register themselves at static initialization
/// time using the OEIO_REGISTER_FORMAT macro. The registry
/// uses a read-write lock so that lookups (the common case)
/// are concurrent, while registration (rare, happens at
/// startup) takes an exclusive lock.
///
/// Extension matching uses longest-match semantics:
/// ".mae.gz" is preferred over ".gz" when both are
/// registered.
class FormatRegistry {
public:
    /// Access the singleton instance.
    static FormatRegistry& instance();

    // Non-copyable, non-movable.
    FormatRegistry(const FormatRegistry&) = delete;
    FormatRegistry& operator=(const FormatRegistry&) = delete;

    /// Register a format handler.
    ///
    /// Takes ownership of the handler. If any of the
    /// handler's extensions conflict with an already-
    /// registered handler, the new handler takes precedence
    /// and a warning is issued via OEThrow.
    ///
    /// Thread safety: Acquires exclusive lock.
    ///
    /// @param handler  The handler to register.
    void register_handler(std::unique_ptr<FormatHandler> handler);

    /// Look up a handler by file path.
    ///
    /// Extracts the extension(s) from the path and finds
    /// the handler with the longest matching extension.
    ///
    /// Thread safety: Acquires shared lock.
    ///
    /// @param path  A file path (e.g., "structures.mae.gz").
    /// @return      Pointer to the handler, or nullptr if
    ///              no handler matches. The registry retains
    ///              ownership.
    const FormatHandler* lookup(const std::string& path) const;

    /// Look up a handler by bare extension.
    ///
    /// @param ext  Extension including dot (e.g., ".mae").
    /// @return     Pointer to the handler, or nullptr.
    const FormatHandler* lookup_ext(const std::string& ext) const;

    /// Return metadata for all registered formats.
    ///
    /// Thread safety: Acquires shared lock.
    std::vector<FormatInfo> formats() const;

private:
    FormatRegistry() = default;

    mutable std::shared_mutex mutex_;

    /// Handlers, in registration order. Ownership is here.
    std::vector<std::unique_ptr<FormatHandler>> handlers_;

    /// Extension → handler index. Compound extensions
    /// (e.g., ".mae.gz") and simple extensions (e.g.,
    /// ".mae") are both stored. Lookup iterates from
    /// longest to shortest suffix match.
    struct ExtEntry {
        std::string extension;          // e.g. ".mae.gz"
        std::size_t handler_index;      // index into handlers_
    };
    std::vector<ExtEntry> ext_map_;     // sorted by extension
                                        // length descending
};


// ── Self-Registration Macro ─────────────────────────────

/// Register a FormatHandler at static initialization time.
///
/// Place this macro in exactly one .cpp file per handler.
/// Linking against the library containing this translation
/// unit is sufficient to make the format available — no
/// user code changes required.
///
/// Usage:
///   OEIO_REGISTER_FORMAT(MyFormatHandler)
///
/// Expands to a static bool whose initializer calls
/// FormatRegistry::register_handler.
#define OEIO_REGISTER_FORMAT(HandlerClass)                        \
    namespace {                                                    \
    static const bool oeio_reg_##HandlerClass = [] {               \
        ::oeio::FormatRegistry::instance().register_handler(       \
            std::make_unique<HandlerClass>());                     \
        return true;                                               \
    }();                                                           \
    }

}  // namespace oeio
```

---

## 4. Design Decisions

### 4.1 Error Handling

All errors are reported through OpenEye's `OEThrow` mechanism for consistency
with the rest of the OpenEye Toolkit ecosystem.

| Severity | When Used |
|----------|-----------|
| `OEThrow.Fatal(...)` | Unrecognized extension, file cannot be opened, handler returns nullptr from `make_reader`/`make_writer`. |
| `OEThrow.Warning(...)` | Config type mismatch (handler falls back to defaults), extension conflict during registration, recoverable parse errors. |
| `OEThrow.Info(...)` | Format auto-detected, handler selected (verbose/debug mode only). |

Plugin authors should follow the same convention in their `MolSource` and
`MolSink` implementations. For example, if a Maestro file contains a
malformed CT block, the MaestroHandler should issue `OEThrow.Warning` and
skip the block, consistent with how `OEReadMolecule` handles corrupt records
in SDF files.

No exceptions are thrown across the `oeio` API boundary. Handlers that use
exceptions internally must catch them and translate to `OEThrow` calls.

### 4.2 Thread Safety

Thread safety requirements apply at three levels.

**FormatRegistry.** The singleton is protected by a `std::shared_mutex`.
Registration acquires an exclusive (write) lock; lookups acquire a shared
(read) lock. Because registration happens during static initialization
(before `main()`), contention is effectively zero during normal operation.

**MolSource / MolSink instances.** Individual reader or writer instances are
not required to be thread-safe for concurrent external calls. A single
`MolRange` should be consumed from a single thread. However, handlers that
support internal parallelism (e.g., OEMaestro's multi-threaded parser, or
OEChem's threaded `oemolistream`) should implement that parallelism within
their `next()` / `write()` methods. The threading configuration is passed
through the handler's config struct.

**Multiple independent readers/writers.** Creating multiple `MolRange` or
`Writer` objects (even for the same file) from different threads is safe,
since each holds its own independent `MolSource` or `MolSink`.

Example of threaded reading through the oeio API:

```cpp
// OEMaestro threaded reading
oemaestro::ReaderConfig cfg;
cfg.set_num_threads(4);

for (auto& mol : oeio::read("library.maegz", cfg)) {
    process(mol);  // molecules arrive from 4 parser threads
}

// OEChem threaded reading (via oemolistream thread count)
oeio::oechem::ReaderConfig cfg;
cfg.set_num_threads(4);

for (auto& mol : oeio::read("library.oeb.gz", cfg)) {
    process(mol);
}
```

### 4.3 OEChem Flavor Integration

The built-in `OEChemHandler` provides direct, un-translated access to the
full `OEIFlavor` and `OEOFlavor` bitmask system. There is no abstraction
layer or string-based mapping between oeio and the OEChem flavor enums.

```cpp
namespace oeio::oechem {

/// Configuration for reading via OEChem's oemolistream.
struct ReaderConfig {
    /// OEFormat constant. If 0 (default), the format is
    /// inferred from the file extension by oemolistream.
    unsigned int format = 0;

    /// The OEFormat to which iflavor applies. If format
    /// is 0, this is inferred from the file extension.
    unsigned int iflavor_format = 0;

    /// OEIFlavor bitmask. Applied via
    /// oemolistream::SetFlavor(iflavor_format, iflavor).
    unsigned int iflavor = 0;

    /// Number of reader threads. 0 = single-threaded.
    unsigned int num_threads = 0;
};

/// Configuration for writing via OEChem's oemolostream.
struct WriterConfig {
    /// OEFormat constant. If 0, inferred from extension.
    unsigned int format = 0;

    /// The OEFormat to which oflavor applies.
    unsigned int oflavor_format = 0;

    /// OEOFlavor bitmask.
    unsigned int oflavor = 0;

    /// Number of writer threads. 0 = single-threaded.
    unsigned int num_threads = 0;
};

}  // namespace oeio::oechem
```

Usage example with PDB flavors:

```cpp
oeio::oechem::ReaderConfig cfg;
cfg.iflavor_format = OEFormat::PDB;
cfg.iflavor = OEIFlavor::Generic::Default
            | OEIFlavor::PDB::Default
            | OEIFlavor::PDB::TER;

for (auto& mol : oeio::read("complex.pdb", cfg)) {
    // Each TER-delimited fragment is a separate molecule
}
```

Usage example with SDF output flavors:

```cpp
oeio::oechem::WriterConfig cfg;
cfg.oflavor_format = OEFormat::SDF;
cfg.oflavor = OEOFlavor::Generic::Default
            | OEOFlavor::MDL::Default
            | OEOFlavor::MDL::Add2D;

auto writer = oeio::write("output.sdf", cfg);
```

### 4.4 Maestro Format Integration

The OEMaestro handler adapts the existing `OEMaestroReader` and
`OEMaestroWriter` classes behind the `FormatHandler` interface. The
Maestro-specific config types are re-exported under `oeio::maestro` for
convenience, but they are the same types defined in the `oemaestro` package.

```cpp
namespace oeio::maestro {

// Re-exported from oemaestro for convenience.
using ReaderConfig = oemaestro::OEMaestroReaderConfig;
using WriterConfig = oemaestro::OEMaestroWriterConfig;

}  // namespace oeio::maestro

namespace oeio {

/// Format tag for compile-time dispatch.
struct Maestro {
    using ReaderConfig = maestro::ReaderConfig;
    using WriterConfig = maestro::WriterConfig;
};

}  // namespace oeio
```

Example with full Maestro configuration:

```cpp
oeio::maestro::ReaderConfig cfg;
cfg.SetPerception(oemaestro::PERCEPTION_RINGS
                | oemaestro::PERCEPTION_FORMAL_CHARGES);
cfg.SetTags(oemaestro::TAG_NAME);
cfg.SetNumThreads(4);

for (auto& mol : oeio::read<oeio::Maestro>("poses.maegz", cfg)) {
    process(mol);
}
```

### 4.5 Extension Matching

File extensions are matched using **longest-suffix-wins** semantics. This
ensures that compound extensions like `.mae.gz` are correctly routed to
the Maestro handler rather than being interpreted as generic gzip.

**Algorithm:**

Given a file path, the registry extracts candidate suffixes of decreasing
length and checks each against the registered extensions:

```
Path: "structures.mae.gz"

Candidate suffixes (longest first):
  1. ".mae.gz"    → match: MaestroHandler  ✓ (selected)
  2. ".gz"        → match: (none registered, or OEChem gzip)

Path: "output.sdf.gz"

Candidate suffixes:
  1. ".sdf.gz"    → match: OEChemHandler   ✓ (selected)
  2. ".gz"        → match: (fallback, not needed)

Path: "molecules.sdf"

Candidate suffixes:
  1. ".sdf"       → match: OEChemHandler   ✓ (selected)
```

**Implementation detail:** When a handler registers, its extensions are
inserted into the registry's `ext_map_` sorted by length (descending).
Lookup iterates through this list checking `path.ends_with(entry.extension)`,
returning the first match. This is O(n) in the number of registered
extensions, but n is small (typically <50) and lookup is fast on short
strings.

**Conflict resolution:** If two handlers register the same extension, the
later registration wins. A warning is issued via `OEThrow.Warning`. This
allows downstream packages to override built-in handlers if needed.

### 4.6 Library Structure

`oeio` is distributed as a small static library plus headers.

**What goes in the static library (`liboeio.a`):**
- `FormatRegistry` singleton and its methods.
- `OEChemHandler` (the built-in handler for all OEChem-native formats).
- `MolRange` iterator machinery.
- Pipeline operator implementations.
- Default implementations of `FormatHandler::make_reader(oeifstream&, ...)`.

**What stays header-only:**
- Template functions (`read<Format>`, `write<Format>`).
- Config structs (`oeio::oechem::ReaderConfig`, etc.).
- `FormatInfo`, `FormatHandler`, `MolSource`, `MolSink` (abstract classes).
- `OEIO_REGISTER_FORMAT` macro.

This split keeps compile times low for downstream users (they only see
headers with abstract classes and templates) while providing a single
linkable unit for the registry and built-in handler.

### 4.7 Dependencies

`oeio` depends only on:
- **OpenEye C++ Toolkits** (OEChem TK, OEPlatform TK) — required.
- **C++17 standard library** — `<any>`, `<shared_mutex>`, `<optional>`,
  `<string>`, `<vector>`, `<memory>`, `<functional>`.

Plugin packages (e.g., OEMaestro) depend on `oeio` headers and whatever
additional libraries they need for their format.

---

## 5. Built-In OEChem Handler

The `OEChemHandler` is always available (it is compiled into `liboeio.a`)
and covers every format that OEChem supports natively.

### 5.1 Registered Extensions

The OEChemHandler registers extensions for all formats recognized by
`OEChem::OEGetFileType`:

```
.smi  .ism  .can  .sdf  .mol  .mol2  .pdb  .ent
.oeb  .oeb.gz  .oez  .xyz  .fasta  .csv
.mopac  .cdx  .cif  .mmcif  .sdf.gz  .mol2.gz
.pdb.gz  .smi.gz  .csv.gz  .xyz.gz
```

(The full list is generated at build time by querying OEChem's format
registry. This ensures oeio stays in sync as OpenEye adds new formats.)

### 5.2 OEChemMolSource (Reader)

```cpp
namespace oeio::builtin {

class OEChemMolSource : public MolSource {
public:
    OEChemMolSource(const std::string& path,
                    const oechem::ReaderConfig& cfg)
    {
        if (!ifs_.open(path))
            OESystem::OEThrow.Fatal(
                "oeio: unable to open '%s' for reading", path.c_str());

        if (cfg.format != 0)
            ifs_.SetFormat(cfg.format);

        if (cfg.iflavor != 0)
            ifs_.SetFlavor(
                cfg.iflavor_format ? cfg.iflavor_format : ifs_.GetFormat(),
                cfg.iflavor);

        if (cfg.num_threads > 0)
            ifs_.SetNumThreads(cfg.num_threads);
    }

    bool next(OEChem::OEGraphMol& mol) override {
        mol.Clear();
        return OEChem::OEReadMolecule(ifs_, mol);
    }

private:
    OEChem::oemolistream ifs_;
};

}  // namespace oeio::builtin
```

### 5.3 OEChemMolSink (Writer)

```cpp
namespace oeio::builtin {

class OEChemMolSink : public MolSink {
public:
    OEChemMolSink(const std::string& path,
                  const oechem::WriterConfig& cfg)
    {
        if (!ofs_.open(path))
            OESystem::OEThrow.Fatal(
                "oeio: unable to open '%s' for writing", path.c_str());

        if (cfg.format != 0)
            ofs_.SetFormat(cfg.format);

        if (cfg.oflavor != 0)
            ofs_.SetFlavor(
                cfg.oflavor_format ? cfg.oflavor_format : ofs_.GetFormat(),
                cfg.oflavor);

        if (cfg.num_threads > 0)
            ofs_.SetNumThreads(cfg.num_threads);
    }

    bool write(const OEChem::OEMolBase& mol) override {
        return OEChem::OEWriteMolecule(ofs_, mol);
    }

    void close() override {
        ofs_.close();
    }

private:
    OEChem::oemolostream ofs_;
};

}  // namespace oeio::builtin
```

---

## 6. Plugin Author Guide

Adding a new format to oeio requires three steps.

### Step 1: Implement MolSource and MolSink

These are the actual reader and writer implementations that do the
format-specific work.

```cpp
// In mypkg/src/my_mol_source.h

#include <oeio/format_handler.h>
#include "my_parser.h"    // your format parser
#include "my_config.h"    // your config struct

namespace mypkg {

class MyMolSource : public oeio::MolSource {
public:
    MyMolSource(const std::string& path, const MyReaderConfig& cfg)
        : parser_(path, cfg) {}

    bool next(OEChem::OEGraphMol& mol) override {
        mol.Clear();
        return parser_.read_next(mol);
    }

private:
    MyParser parser_;
};

}  // namespace mypkg
```

### Step 2: Implement FormatHandler

The handler is a factory that creates MolSource/MolSink instances and
describes the format's metadata.

```cpp
// In mypkg/src/my_format_handler.h

#include <oeio/format_handler.h>
#include "my_mol_source.h"
#include "my_mol_sink.h"
#include "my_config.h"

namespace mypkg {

class MyFormatHandler : public oeio::FormatHandler {
public:
    oeio::FormatInfo info() const override {
        return {
            "MyFormat",                     // name
            {".myf", ".myf.gz"},            // extensions
            "My custom molecular format",   // description
            true,                           // supports_read
            true,                           // supports_write
            false,                          // supports_threaded_read
            false                           // supports_threaded_write
        };
    }

    std::unique_ptr<oeio::MolSource> make_reader(
        const std::string& path,
        const std::any& config) override
    {
        MyReaderConfig cfg;
        if (config.has_value()) {
            try {
                cfg = std::any_cast<MyReaderConfig>(config);
            } catch (const std::bad_any_cast&) {
                OESystem::OEThrow.Warning(
                    "oeio: MyFormat reader received unexpected "
                    "config type; using defaults");
            }
        }
        return std::make_unique<MyMolSource>(path, cfg);
    }

    std::unique_ptr<oeio::MolSink> make_writer(
        const std::string& path,
        const std::any& config) override
    {
        MyWriterConfig cfg;
        if (config.has_value()) {
            try {
                cfg = std::any_cast<MyWriterConfig>(config);
            } catch (const std::bad_any_cast&) {
                OESystem::OEThrow.Warning(
                    "oeio: MyFormat writer received unexpected "
                    "config type; using defaults");
            }
        }
        return std::make_unique<MyMolSink>(path, cfg);
    }
};

}  // namespace mypkg
```

### Step 3: Register

Place the registration macro in exactly one `.cpp` file. Linking against
the library containing this file is all a user needs to do.

```cpp
// In mypkg/src/oeio_plugin.cpp

#include <oeio/format_registry.h>
#include "my_format_handler.h"

OEIO_REGISTER_FORMAT(mypkg::MyFormatHandler)
```

That's it. Users who link against `libmypkg.a` (or `mypkg.so`) get the
format automatically:

```cpp
// Works without any explicit registration by the user
for (auto& mol : oeio::read("data.myf")) {
    ...
}
```

---

## 7. OEMaestro Integration

The OEMaestro package registers itself as an oeio plugin in a single file.
The existing OEMaestro API (`OEMaestroReader`, `OEMaestroWriter`,
`OEMaestroReaderConfig`, etc.) is unchanged. The oeio handler is a thin
adapter.

### 7.1 MaestroMolSource

```cpp
// In oemaestro/src/oeio_mol_source.h

#include <oeio/format_handler.h>
#include <oemaestro/reader.h>

namespace oemaestro {

class MaestroMolSource : public oeio::MolSource {
public:
    MaestroMolSource(const std::string& path,
                     const OEMaestroReaderConfig& cfg)
        : reader_(path, cfg) {}

    MaestroMolSource(OEPlatform::oeifstream& stream,
                     const OEMaestroReaderConfig& cfg)
        : reader_(stream, cfg) {}

    bool next(OEChem::OEGraphMol& mol) override {
        mol.Clear();
        return reader_.read(mol);
    }

private:
    OEMaestroReader reader_;
};

}  // namespace oemaestro
```

### 7.2 MaestroMolSink

```cpp
// In oemaestro/src/oeio_mol_sink.h

#include <oeio/format_handler.h>
#include <oemaestro/writer.h>

namespace oemaestro {

class MaestroMolSink : public oeio::MolSink {
public:
    MaestroMolSink(const std::string& path,
                   const OEMaestroWriterConfig& cfg)
        : writer_(path, cfg) {}

    bool write(const OEChem::OEMolBase& mol) override {
        return writer_.write(mol);
    }

    void close() override {
        writer_.close();
    }

private:
    OEMaestroWriter writer_;
};

}  // namespace oemaestro
```

### 7.3 Registration

```cpp
// In oemaestro/src/oeio_plugin.cpp

#include <oeio/format_registry.h>
#include "oeio_mol_source.h"
#include "oeio_mol_sink.h"

namespace oemaestro {

class MaestroFormatHandler : public oeio::FormatHandler {
public:
    oeio::FormatInfo info() const override {
        return {
            "Maestro",
            {".mae.gz", ".maegz", ".mae"},
            "Schrödinger Maestro format",
            true,   // supports_read
            true,   // supports_write
            true,   // supports_threaded_read
            false   // supports_threaded_write
        };
    }

    std::unique_ptr<oeio::MolSource> make_reader(
        const std::string& path,
        const std::any& config) override
    {
        auto cfg = extract_config<OEMaestroReaderConfig>(config,
            "MaestroReader");
        return std::make_unique<MaestroMolSource>(path, cfg);
    }

    std::unique_ptr<oeio::MolSource> make_reader(
        OEPlatform::oeifstream& stream,
        const std::any& config) override
    {
        auto cfg = extract_config<OEMaestroReaderConfig>(config,
            "MaestroReader");
        return std::make_unique<MaestroMolSource>(stream, cfg);
    }

    std::unique_ptr<oeio::MolSink> make_writer(
        const std::string& path,
        const std::any& config) override
    {
        auto cfg = extract_config<OEMaestroWriterConfig>(config,
            "MaestroWriter");
        return std::make_unique<MaestroMolSink>(path, cfg);
    }

private:
    /// Helper to extract a typed config from std::any,
    /// falling back to defaults on mismatch.
    template <typename ConfigT>
    ConfigT extract_config(const std::any& config,
                           const char* context)
    {
        if (!config.has_value())
            return ConfigT{};
        try {
            return std::any_cast<ConfigT>(config);
        } catch (const std::bad_any_cast&) {
            OESystem::OEThrow.Warning(
                "oeio: %s received unexpected config type; "
                "using defaults", context);
            return ConfigT{};
        }
    }
};

OEIO_REGISTER_FORMAT(MaestroFormatHandler)

}  // namespace oemaestro
```

### 7.4 Migration Path

The OEMaestro API remains fully functional. Users can adopt oeio
incrementally.

| Current OEMaestro Code | oeio Equivalent |
|------------------------|-----------------|
| `for (auto& mol : OEMaestroReader("in.mae"))` | `for (auto& mol : oeio::read("in.mae"))` |
| `OEMaestroReader(path, config)` | `oeio::read("in.mae", config)` |
| `OEMaestroWriter writer("out.mae"); writer.write(mol);` | `auto w = oeio::write("out.mae"); w.add(mol);` |
| `OEMaestroReaderConfig cfg; cfg.SetNumThreads(4);` | Same config, passed to `oeio::read()` |

---

## 8. Usage Examples

### 8.1 Simple Format Conversion

```cpp
#include <oeio/oeio.h>

int main() {
    // Convert Maestro to SDF — one line
    oeio::read("input.mae") | oeio::write("output.sdf");
    return 0;
}
```

### 8.2 Filtered Conversion with Transforms

```cpp
#include <oeio/oeio.h>
#include <oechem.h>

int main() {
    auto mols = oeio::read("library.maegz");

    auto heavy = oeio::filter(std::move(mols),
        [](const OEChem::OEMolBase& m) {
            return m.NumAtoms() > 5 && m.NumAtoms() < 100;
        });

    auto prepared = oeio::transform(std::move(heavy),
        [](OEChem::OEGraphMol& m) {
            OEChem::OEAddExplicitHydrogens(m);
        });

    std::move(prepared) | oeio::write("filtered.sdf");

    return 0;
}
```

### 8.3 PDB with Custom Input Flavors

```cpp
#include <oeio/oeio.h>
#include <oechem.h>

int main() {
    oeio::oechem::ReaderConfig cfg;
    cfg.iflavor_format = OEFormat::PDB;
    cfg.iflavor = OEIFlavor::Generic::Default
                | OEIFlavor::PDB::Default
                | OEIFlavor::PDB::TER;

    for (auto& mol : oeio::read("complex.pdb", cfg)) {
        OEChem::OEWriteMolecule(std::cout, mol);
    }

    return 0;
}
```

### 8.4 Maestro with Full Configuration

```cpp
#include <oeio/oeio.h>
#include <oemaestro/config.h>

int main() {
    oemaestro::OEMaestroReaderConfig cfg;
    cfg.SetPerception(oemaestro::PERCEPTION_RINGS
                    | oemaestro::PERCEPTION_FORMAL_CHARGES);
    cfg.SetTags(oemaestro::TAG_NAME);
    cfg.SetNumThreads(4);

    // Typed path — compile-time config checking
    for (auto& mol : oeio::read<oeio::Maestro>("poses.maegz", cfg)) {
        std::cout << mol.GetTitle() << ": "
                  << mol.NumAtoms() << " atoms\n";
    }

    return 0;
}
```

### 8.5 Querying Available Formats

```cpp
#include <oeio/oeio.h>
#include <iostream>

int main() {
    for (const auto& fmt : oeio::FormatRegistry::instance().formats()) {
        std::cout << fmt.name << ": " << fmt.description << "\n";
        std::cout << "  Extensions:";
        for (const auto& ext : fmt.extensions)
            std::cout << " " << ext;
        std::cout << "\n";
        std::cout << "  Read: " << (fmt.supports_read ? "yes" : "no")
                  << "  Write: " << (fmt.supports_write ? "yes" : "no")
                  << "  Threaded read: "
                  << (fmt.supports_threaded_read ? "yes" : "no")
                  << "\n\n";
    }
    return 0;
}
```

### 8.6 Multi-Format Throughput (OEChem Threaded + Maestro Threaded)

```cpp
#include <oeio/oeio.h>
#include <oemaestro/config.h>
#include <thread>
#include <vector>

void process_file(const std::string& path) {
    for (auto& mol : oeio::read(path)) {
        // process mol...
    }
}

int main() {
    // Each file gets its own reader — safe to run in parallel.
    std::vector<std::string> files = {
        "batch1.sdf.gz",
        "batch2.maegz",
        "batch3.oeb.gz",
    };

    std::vector<std::thread> threads;
    for (auto& f : files) {
        threads.emplace_back(process_file, f);
    }
    for (auto& t : threads) {
        t.join();
    }

    return 0;
}
```

---

## 9. Project Layout

```
oeio/
├── CMakeLists.txt
├── CMakePresets.json
├── README.md
├── LICENSE
├── include/
│   └── oeio/
│       ├── oeio.h                  # umbrella header
│       ├── read.h                  # read() free functions
│       ├── write.h                 # write(), Writer class
│       ├── mol_range.h             # MolRange, Iterator, Sentinel
│       ├── pipeline.h              # operator|, filter, transform
│       ├── format_handler.h        # FormatHandler, MolSource, MolSink
│       ├── format_registry.h       # FormatRegistry, OEIO_REGISTER_FORMAT
│       ├── oechem_config.h         # oechem::ReaderConfig, WriterConfig
│       └── version.h               # version macros
├── src/
│   ├── format_registry.cpp         # singleton, extension matching
│   ├── oechem_handler.cpp          # OEChemHandler + registration
│   ├── oechem_mol_source.cpp       # OEChemMolSource implementation
│   ├── oechem_mol_sink.cpp         # OEChemMolSink implementation
│   ├── mol_range.cpp               # MolRange / Iterator logic
│   ├── read.cpp                    # oeio::read() implementations
│   ├── write.cpp                   # oeio::write(), Writer
│   └── pipeline.cpp                # operator|, filter, transform
├── tests/
│   ├── test_read_sdf.cpp
│   ├── test_read_pdb_flavors.cpp
│   ├── test_write_sdf.cpp
│   ├── test_registry.cpp
│   ├── test_extension_matching.cpp
│   ├── test_pipeline.cpp
│   ├── test_thread_safety.cpp
│   └── data/
│       ├── aspirin.sdf
│       ├── fragment.pdb
│       └── two_mols.smi
├── examples/
│   ├── convert.cpp                 # CLI: oeio-convert in.mae out.sdf
│   ├── filter_by_mw.cpp
│   └── list_formats.cpp
└── docs/
    ├── design.md                   # this document
    └── plugin_guide.md             # extracted plugin author guide
```

---

## 10. CMake Integration

### 10.1 Building oeio

```cmake
cmake_minimum_required(VERSION 3.21)
project(oeio VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(OpenEye REQUIRED COMPONENTS oechem oeplatform oesystem)

add_library(oeio STATIC
    src/format_registry.cpp
    src/oechem_handler.cpp
    src/oechem_mol_source.cpp
    src/oechem_mol_sink.cpp
    src/mol_range.cpp
    src/read.cpp
    src/write.cpp
    src/pipeline.cpp
)

target_include_directories(oeio
    PUBLIC  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
            $<INSTALL_INTERFACE:include>
)

target_link_libraries(oeio
    PUBLIC OpenEye::oechem OpenEye::oeplatform OpenEye::oesystem
)
```

### 10.2 Consuming oeio from OEMaestro

```cmake
# In oemaestro/CMakeLists.txt

find_package(oeio REQUIRED)

target_sources(oemaestro PRIVATE
    src/oeio_plugin.cpp      # contains OEIO_REGISTER_FORMAT
    src/oeio_mol_source.cpp
    src/oeio_mol_sink.cpp
)

target_link_libraries(oemaestro PUBLIC oeio::oeio)
```

### 10.3 Consuming oeio from User Code

```cmake
find_package(oeio REQUIRED)
find_package(oemaestro REQUIRED)   # optional: adds Maestro support

add_executable(my_app main.cpp)
target_link_libraries(my_app
    oeio::oeio
    oemaestro::oemaestro   # linking this is enough to register .mae
)
```

---

## 11. Testing Strategy

| Category | What's Tested | Framework |
|----------|---------------|-----------|
| Unit: Registry | Extension matching (compound > simple), conflict resolution, thread-safe registration and lookup, formats() introspection. | Catch2 or GoogleTest |
| Unit: OEChem handler | Read/write SDF, PDB, OEB, SMILES. Flavor pass-through. Threaded read. Round-trip property preservation. | Catch2 + OEChem test data |
| Unit: MolRange | Iterator protocol, sentinel comparison, move semantics, empty source. | Catch2 |
| Unit: Pipeline | `operator\|`, `filter`, `transform`, chained combinations. | Catch2 |
| Integration: Maestro | Read `.mae`/`.maegz`/`.mae.gz` through oeio, verify atom count, title, properties match direct OEMaestroReader. | Catch2 + OEMaestro test data |
| Integration: Cross-format | Read Maestro → write SDF → read SDF → compare. | Catch2 |
| Thread safety | Concurrent lookups, concurrent reads of independent files, registration during lookup. | Catch2 + std::thread |

---

## 12. Future Work

These items are explicitly deferred from the initial release.

| Item | Notes |
|------|-------|
| Design unit support | Add `oeio::read_design_units()` or a separate `DesignUnitRange`. Requires extending `FormatHandler` with a `make_du_reader()` method. |
| Python bindings via SWIG | `MolRange` → Python iterator, `Writer` → context manager, config structs → Python constructors. The API is designed for this. |
| `OEMCMolBase` support | Currently `MolSource::next()` takes `OEGraphMol`. Add `next(OEMol&)` for multi-conformer molecules to avoid lossy conversion. |
| Format negotiation | Allow handlers to declare capabilities (2D/3D coords, properties, conformers) so the pipeline can warn about lossy conversions. |
| Async / coroutine readers | C++20 `co_yield` based molecule generator for coroutine pipelines. |
| Config introspection | Handlers optionally describe their config schema for CLI `--help` auto-generation. |
