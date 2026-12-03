#pragma once

/// \file pdb_format.h
/// \brief Fixed-column text helpers for the PDB-record codec, and the few
/// helpers the codec shares with the mmCIF adapters.

#include <cstddef>
#include <string>
#include <vector>

#include "oeio/structure/pdb_records.h"

namespace oeio {
namespace structure {

/// \brief ASCII lower case of \p s; CIF names and enumerated values compare
/// case-insensitively.
std::string lower(std::string s);

/// \brief A record tag without its padding ("ATOM  " -> "ATOM").
std::string trim_tag(const std::string& tag);

/// \brief True when \p a and \p b are the same residue by chain, number and
/// insertion code (the name is not compared).
///
/// SSBOND/LINK records and `_struct_conn` rows must match a connection's
/// partners the same way, so the PDB codec and the mmCIF reader both use this.
bool same_residue(const ResidueId& a, const ResidueId& b);

/// \brief Left-justify \p s in \p width columns (pad with spaces, truncate).
std::string fixed(const std::string& s, std::size_t width);

/// \brief Right-justify \p s in \p width columns (pad left; keeps the last
/// \p width characters when too long).
std::string rjust(const std::string& s, std::size_t width);

/// \brief Split a PDB line into (tag padded to 6, value right-trimmed).
PdbRecord split_line(const std::string& line);

/// \brief Inverse of split_line: tag padded to 6 followed by the value.
std::string join_line(const PdbRecord& r);

/// \brief Greedy word wrap on spaces; a word longer than the line is split.
std::vector<std::string> wrap_words(const std::string& text, std::size_t first_width,
                                    std::size_t next_width);

/// \brief "DD-MON-YY" -> "YYYY-MM-DD"; empty on empty or malformed input.
std::string pdb_date_to_iso(const std::string& date);

/// \brief "YYYY-MM-DD" -> "DD-MON-YY"; empty on empty or malformed input.
std::string iso_to_pdb_date(const std::string& iso);

/// \brief "Last, I.N." -> "I.N.LAST".
std::string author_to_pdb(const std::string& name);

/// \brief "I.N.LAST" -> "LAST, I.N."; names without initials are unchanged.
std::string author_from_pdb(const std::string& name);

/// \brief Trimmed text of 1-based inclusive columns \p first..\p last.
std::string col(const std::string& line, int first, int last);

/// \brief Like col() but untrimmed; missing columns read as spaces.
std::string col_raw(const std::string& line, int first, int last);

/// \brief Chain ids of a COMPND CHAIN value such as "A, C", in order.
///
/// The PDB codec and the mmCIF writer's stale-CHAIN check must split a list
/// the same way, so both use this.
std::vector<std::string> compnd_chain_ids(const std::string& value);

/// \brief Free text as PDB records carry it: upper case when
/// \p meta.pdb_text_upper is set (the wwPDB convention for metadata read from
/// mmCIF), else verbatim. Only for free-text fields, never ids or chain ids.
std::string pdb_free_text(const Metadata& meta, const std::string& text);

/// \brief Atom name laid out in the 4-column PDB convention.
///
/// A 4-character name or a 2-letter \p element starts in column 1 ("ZN  ",
/// "HD11"); any other name starts in column 2 (" SG "). An unknown element
/// takes the second case.
std::string pdb_atom_name(const std::string& name, const std::string& element);

/// \brief Element symbol (upper case) implied by a raw 4-column atom-name field.
///
/// A blank first column gives the second character (" SG " -> "S"); a 4-character
/// name gives its first character ("HD11" -> "H"); any other name gives its
/// leading two characters ("ZN  " -> "ZN"). Inverse of pdb_atom_name for every
/// field wwPDB writes.
std::string element_from_pdb_field(const std::string& field4);

}  // namespace structure
}  // namespace oeio
