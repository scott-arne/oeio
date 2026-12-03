#pragma once

/// \file pdb_records.h
/// \brief Codec between PDB header records and the format-neutral Structure.
///
/// Records use the form OEGetPDBDataPairs returns: a 6-character tag (space
/// padded) and the value, columns 7-80 with trailing whitespace removed.

#include <string>
#include <utility>
#include <vector>

#include "oeio/structure/structure.h"

namespace oeio {
namespace structure {

/// \brief One PDB record: (tag padded to 6, columns 7-80 right-trimmed).
using PdbRecord = std::pair<std::string, std::string>;

/// \brief Render the header records of \p s in canonical order.
///
/// Canonical order (wwPDB format guide v3.3): HEADER, OBSLTE, TITLE, SPLIT,
/// CAVEAT, COMPND, SOURCE, KEYWDS, EXPDTA, NUMMDL, MDLTYP, AUTHOR, REVDAT,
/// SPRSDE, JRNL, REMARK (ascending remark number), DBREF, DBREF1, DBREF2,
/// SEQADV, SEQRES, MODRES, HET, HETNAM, HETSYN, FORMUL, HELIX, SHEET, SSBOND,
/// LINK, CISPEP, SITE, CRYST1, ORIGX1-3, SCALE1-3, MTRIX1-3, then non-standard
/// tags. Records of one rank keep their relative order. Mapped records and
/// Structure::extra_pdb_records are merged into this order; a passthrough
/// record with a known Structure::extra_pdb_positions entry goes back to
/// that position among the records of its rank, any other follows them.
std::vector<PdbRecord> to_pdb_records(const Structure& s);

/// \brief Parse mapped record families into \p s; every other record (except
/// MASTER and END, which OEChem regenerates) is appended to
/// Structure::extra_pdb_records in source order, with its position among the
/// records of its rank in Structure::extra_pdb_positions. The given records
/// replace any existing Structure::extra_pdb_records.
void from_pdb_records(const std::vector<PdbRecord>& records, Structure& s);

/// \brief Undo OEChem's rewrite of the first COMPND MOLECULE value.
///
/// OEChem's PDB reader rebuilds the first entity's first `MOLECULE:` line from
/// the molecule title, dropping its terminating `;` (and capping the value at
/// 51 characters, which cannot be undone). This restores the `;` when the
/// next COMPND line starts a new `TOKEN:`; every other record is unchanged.
/// Apply it to OEGetPDBDataPairs output before comparing or decoding it.
std::vector<PdbRecord> repair_oechem_compnd(std::vector<PdbRecord> records);

/// \brief Sort key placing a record in canonical order.
///
/// REMARKs return 15 * 10000 + remark number, every other record
/// rank * 10000, so one integer orders everything.
int pdb_record_rank(const PdbRecord& r);

/// \brief REMARK number of \p r, or -1 when \p r is not a REMARK.
int remark_number(const PdbRecord& r);

/// \brief True when an adapter translates \p r to and from Structure.
bool is_mapped_record(const PdbRecord& r);

/// \brief True for tags whose text wraps over continuation lines (TITLE,
/// COMPND, SOURCE, KEYWDS, EXPDTA, AUTHOR, HETNAM, HETSYN).
bool is_free_text_tag(const std::string& tag);

/// \brief Spec 9.2 normal form of \p records, one string per logical record.
///
/// MASTER and END are dropped. Header records (those before the first ATOM,
/// HETATM or MODEL) are stably sorted into canonical order; coordinate
/// records keep theirs. Free-text records are joined per logical record
/// (HETNAM and HETSYN per het id) with whitespace runs collapsed, and AUTHOR
/// also loses the spaces after commas, since wwPDB wraps it there. Every
/// other record is right-trimmed. Two record lists are
/// logically equal when their normal forms are equal.
std::vector<std::string> logical_pdb_records(const std::vector<PdbRecord>& records);

}  // namespace structure
}  // namespace oeio
