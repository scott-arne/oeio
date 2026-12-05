#pragma once

/// \file pdb_records_internal.h
/// \brief Per-family writer/reader pairs behind to_pdb_records/from_pdb_records.
///
/// Each write_* appends the family's records to the output vector; each
/// read_* receives only that family's records, in source order. Families are
/// declared up front so later stages add definitions without touching callers.

#include <cstddef>
#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "oeio/structure/pdb_records.h"

namespace oeio {
namespace structure {

/// \brief True when \p rendered equals \p source line for line: same tags and
/// the same values once right-trimmed.
bool reproduces(const std::vector<PdbRecord>& source, const std::vector<PdbRecord>& rendered);

namespace detail {
template <typename T>
std::optional<T> as_optional(std::optional<T> value) { return value; }
template <typename T>
std::optional<T> as_optional(T value) { return std::optional<T>(std::move(value)); }
}  // namespace detail

/// \brief The codec's passthrough rule, shared by every mapped family.
///
/// Decodes \p group with \p decode (returning the value, or an empty optional
/// for text it cannot parse), renders the value with the writer's \p render
/// and stores it in \p out only when the rendering reproduces \p group. A
/// group that does not reproduce is appended verbatim to
/// Structure::extra_pdb_records and \p out is left as it was, so the writer
/// emits the source lines and never a decoded twin of them.
///
/// \param decode `T` or `std::optional<T>` from `const std::vector<PdbRecord>&`.
/// \param render `void(const T&, std::vector<PdbRecord>&)`.
/// \return true when the group was decoded.
template <typename T, typename Decode, typename Render>
bool map_or_pass(const std::vector<PdbRecord>& group, Decode decode, Render render, T& out, Structure& s) {
    std::optional<T> decoded = detail::as_optional(decode(group));
    if (decoded) {
        std::vector<PdbRecord> rendered;
        render(*decoded, rendered);
        if (reproduces(group, rendered)) {
            out = std::move(*decoded);
            return true;
        }
    }
    s.extra_pdb_records.insert(s.extra_pdb_records.end(), group.begin(), group.end());
    return false;
}

/// \brief Fingerprint of the typed HEADER fields: classification, date and
/// the effective id (id_code when set, else entry_id).
std::string header_fingerprint(const Metadata& m);

/// \brief True when Metadata::header_verbatim is set but the typed fields
/// no longer give it: the passthrough HEADER is stale and must not be
/// written to PDB or mmCIF.
bool header_verbatim_stale(const Metadata& m);

/// \brief Index in Structure::extra_pdb_records of the stale passthrough
/// HEADER (the first HEADER there), or npos when header_verbatim_stale is false.
std::size_t stale_header_index(const Structure& s);

/// \brief Metadata::pdb_title_without_molecule as the COMPND tokens decide
/// it: \p s has a title and no entity has a non-empty MOLECULE token, so the
/// title alone names the molecule.
bool title_without_molecule(const Structure& s);

// HEADER, TITLE, KEYWDS, EXPDTA, AUTHOR.
void write_free_text(const Structure& s, std::vector<PdbRecord>& out);
void read_free_text(const std::vector<PdbRecord>& records, Structure& s);

// CRYST1, ORIGX1-3, SCALE1-3, MTRIX1-3.
void write_crystal(const Structure& s, std::vector<PdbRecord>& out);
void read_crystal(const std::vector<PdbRecord>& records, Structure& s);

// REMARK 2.
void write_remark2(const Structure& s, std::vector<PdbRecord>& out);
void read_remark2(const std::vector<PdbRecord>& records, Structure& s);

// COMPND, SOURCE.
void write_compnd_source(const Structure& s, std::vector<PdbRecord>& out);
void read_compnd_source(const std::vector<PdbRecord>& records, Structure& s);

// DBREF, DBREF1, DBREF2, SEQADV, SEQRES, MODRES.
void write_seq(const Structure& s, std::vector<PdbRecord>& out);
/// \brief Every distinct id of \p s's entity sequences -> the name write_seq
/// renders it with in SEQRES (the id itself when it maps to nothing). Taken
/// from the same mapping write_seq uses, so the OEChem block that records
/// these names describes its own SEQRES pairs (spec 10.5).
std::map<std::string, std::string> seqres_names(const Structure& s);
/// \brief Entity id -> the sequence the entity held before the records were
/// parsed (the OEMol block's sequences in from_oemol's pass 2). SEQRES uses
/// them only to split a chain several entities list (spec 10.4).
using SequenceHints = std::map<std::string, std::vector<std::string>>;

void read_seq(const std::vector<PdbRecord>& records, Structure& s, const SequenceHints& hints = {});
void from_pdb_records(const std::vector<PdbRecord>& records, Structure& s, const SequenceHints& hints);

// HET, HETNAM, HETSYN, FORMUL.
void write_het(const Structure& s, std::vector<PdbRecord>& out);
void read_het(const std::vector<PdbRecord>& records, Structure& s);

// HELIX, SHEET, SSBOND, LINK, CISPEP, SITE.
void write_annotations(const Structure& s, std::vector<PdbRecord>& out);
void read_annotations(const std::vector<PdbRecord>& records, Structure& s);

// REMARK 350, 465, 470.
void write_remarks(const Structure& s, std::vector<PdbRecord>& out);
void read_remarks(const std::vector<PdbRecord>& records, Structure& s);

}  // namespace structure
}  // namespace oeio
