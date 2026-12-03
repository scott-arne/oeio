/// \file pipeline.cpp
/// \brief Implementation of pipeline operators and functional combinators.

#include "oeio/pipeline.h"

#include <oesystem.h>

#include <cstddef>
#include <string>

namespace oeio {
namespace detail {

// ============================================================================
// FilteredMolSource — skips molecules that don't match a predicate
// ============================================================================

/// \brief MolSource adapter that filters molecules by a predicate.
class FilteredMolSource : public MolSource {
public:
    /// \brief Construct a filtered source.
    ///
    /// \param upstream The upstream source to read from.
    /// \param pred Predicate that returns true for molecules to keep.
    FilteredMolSource(std::unique_ptr<MolSource> upstream,
                      std::function<bool(const OEChem::OEMolBase&)> pred)
        : upstream_(std::move(upstream)), pred_(std::move(pred)) {}

    OEIO_HOT bool next(OEChem::OEGraphMol& mol) override {
        while (upstream_->next(mol)) {
            if (pred_(mol))
                return true;
        }
        return false;
    }

    OEIO_HOT bool next(OEChem::OEMolBase& mol) override {
        while (upstream_->next(mol)) {
            if (pred_(mol))
                return true;
        }
        return false;
    }

    bool can_resynchronize() const override {
        return upstream_ && upstream_->can_resynchronize();
    }

    std::optional<std::uint64_t> position() override {
        return upstream_ ? upstream_->position() : std::nullopt;
    }

    ReadResult try_next(OEChem::OEMolBase& mol) override {
        // Loop on upstream try_next(); pass RecordError and EndOfStream through
        // UNCHANGED (including message and resynchronized). Apply the predicate
        // only on Ok, continuing the loop when the predicate rejects.
        for (;;) {
            ReadResult result = upstream_->try_next(mol);
            if (result.status != ReadStatus::Ok) {
                // Non-Ok: pass through unchanged (EOF or error)
                return result;
            }
            if (pred_(mol)) {
                // Ok and passes predicate: return it
                return result;
            }
            // Ok but rejected by predicate: continue loop
        }
    }

    /// Collapse a second predicate into this filter, returning a new
    /// FilteredMolSource that combines both predicates.
    std::unique_ptr<MolSource> collapse_with(
            std::function<bool(const OEChem::OEMolBase&)> other_pred) {
        auto combined = [p1 = std::move(pred_), p2 = std::move(other_pred)]
                        (const OEChem::OEMolBase& mol) {
            return p1(mol) && p2(mol);
        };
        return std::make_unique<FilteredMolSource>(
            std::move(upstream_), std::move(combined));
    }

private:
    std::unique_ptr<MolSource> upstream_;
    std::function<bool(const OEChem::OEMolBase&)> pred_;
};

// ============================================================================
// TransformedMolSource — applies a function to each molecule
// ============================================================================

/// \brief MolSource adapter that transforms molecules in-place.
class TransformedMolSource : public MolSource {
public:
    /// \brief Construct a transformed source.
    ///
    /// \param upstream The upstream source to read from.
    /// \param fn Transformation function applied to each molecule.
    TransformedMolSource(std::unique_ptr<MolSource> upstream,
                         std::function<void(OEChem::OEMolBase&)> fn)
        : upstream_(std::move(upstream)), fn_(std::move(fn)) {}

    OEIO_HOT bool next(OEChem::OEGraphMol& mol) override {
        if (!upstream_->next(mol))
            return false;
        fn_(mol);
        return true;
    }

    OEIO_HOT bool next(OEChem::OEMolBase& mol) override {
        // Forward the caller's OEMolBase& unchanged so the dynamic type reaches
        // the upstream source and multi-conformer records are preserved.
        if (!upstream_->next(mol))
            return false;
        fn_(mol);
        return true;
    }

    bool can_resynchronize() const override {
        return upstream_ && upstream_->can_resynchronize();
    }

    std::optional<std::uint64_t> position() override {
        return upstream_ ? upstream_->position() : std::nullopt;
    }

    ReadResult try_next(OEChem::OEMolBase& mol) override {
        // Forward upstream try_next(); apply fn only on Ok; pass non-Ok through unchanged.
        ReadResult result = upstream_->try_next(mol);
        if (result.status == ReadStatus::Ok) {
            fn_(mol);
        }
        return result;
    }

private:
    std::unique_ptr<MolSource> upstream_;
    std::function<void(OEChem::OEMolBase&)> fn_;
};

}  // namespace detail

// ============================================================================
// Pipe operators
// ============================================================================

namespace {

/// Records a pipe hands its writer, and how many the writer turned down.
struct PipeCounts {
    std::size_t total = 0;
    std::size_t rejected = 0;
};

PipeCounts pipe_into(MolRange& range, Writer& writer) {
    PipeCounts counts;
    for (auto& mol : range) {
        ++counts.total;
        if (!writer.append(mol)) ++counts.rejected;
    }
    return counts;
}

/// A pipe has no return value, so a rejected record would otherwise pass
/// without a trace beyond the sink's own per-record message, if it has one.
/// One summary, rather than a throw, keeps the records that were written.
void warn_rejected(const PipeCounts& counts, const std::string& path) {
    if (counts.rejected == 0) return;
    OESystem::OEThrow.Warning("oeio: %zu of %zu records were not written to %s",
                              counts.rejected, counts.total, path.c_str());
}

}  // namespace

OEIO_FLATTEN void operator|(MolRange&& range, Writer&& writer) {
    const PipeCounts counts = pipe_into(range, writer);
    // Copied first: close() is where a sink reports a late failure, and the
    // summary should follow those messages.
    const std::string path = writer.path();
    writer.close();
    warn_rejected(counts, path);
}

OEIO_FLATTEN void operator|(MolRange&& range, Writer& writer) {
    // Do not close — caller owns the writer.
    warn_rejected(pipe_into(range, writer), writer.path());
}

// ============================================================================
// Functional combinators
// ============================================================================

MolRange filter(MolRange&& range, std::function<bool(const OEChem::OEMolBase&)> pred) {
    auto source = range.release_source();

    // Filter chain collapsing: if the upstream is already a FilteredMolSource,
    // combine the predicates into a single filter to eliminate one virtual
    // dispatch level per molecule.
    auto* upstream_filter = dynamic_cast<detail::FilteredMolSource*>(source.get());
    if (upstream_filter) {
        auto combined_source = upstream_filter->collapse_with(std::move(pred));
        source.reset();
        return MolRange(std::move(combined_source));
    }

    return MolRange(std::make_unique<detail::FilteredMolSource>(
        std::move(source), std::move(pred)));
}

MolRange transform(MolRange&& range, std::function<void(OEChem::OEMolBase&)> fn) {
    auto source = range.release_source();
    return MolRange(std::make_unique<detail::TransformedMolSource>(
        std::move(source), std::move(fn)));
}

}  // namespace oeio
