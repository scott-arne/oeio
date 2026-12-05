#pragma once

/// \file mmcif_write_internal.h
/// \brief Internal pieces of the mmCIF writer shared by mmcif_write.cpp (CIF
/// text, block layout, patched and private categories) and
/// mmcif_write_meta.cpp (rows of the owned and regenerated categories).

#include <string>
#include <utility>
#include <vector>

#include "oeio/structure/structure.h"

namespace oeio {
namespace structure {

/// \brief One value of a written row.
///
/// A model value is TEXT (quoted as needed) or ABSENT (the model has none;
/// written `?`, and a column of nothing else is left out; its text, normally
/// empty, is only the key value a key item stands for). A RAW value comes from the file through extra_items or
/// extra_rows; its null markers are written bare. \p null_equiv says that a
/// null reads back as this model value, so a filed null may replace it
/// without loss (decision: a filed null never overrides a value the model
/// holds, e.g. one edited after reading).
struct Cell {
    enum Kind { ABSENT, TEXT, RAW };
    Kind kind = ABSENT;
    std::string text;
    bool null_equiv = true;

    static Cell absent() { return {}; }
    static Cell raw(const std::string& value) { return {RAW, value, true}; }
    /// \brief Model text; empty text is ABSENT.
    static Cell of(const std::string& value) {
        return value.empty() ? Cell{} : Cell{TEXT, value, false};
    }
    /// \brief Model text whose null reading is \p null_equiv (defaults the
    /// reader fills in, values the reader never stores).
    static Cell of(const std::string& value, bool null_equiv) {
        return value.empty() ? Cell{} : Cell{TEXT, value, null_equiv};
    }
};

using Row = std::vector<std::pair<std::string, Cell>>;

/// \brief A category ready to print: item names and quoted value tokens.
struct OutTable {
    std::string name;
    std::vector<std::string> items;
    std::vector<std::vector<std::string>> rows;
};

/// \brief Decimal text that reads back as \p v: the shortest fixed-notation
/// form for 1e-4 <= |v| < 1e15 (50 -> "50"), else the shortest %g form
/// ("-0" printed as "0").
std::string format_real(double v);

/// \brief Token of one raw file value: null markers bare, else cif_quote.
std::string raw_token(const std::string& value, const std::string& item);

/// \brief Model rows of owned category \p category, items in the carrier's
/// modelled order, key items holding the regenerated key (mmcif_carriers.h).
std::vector<Row> owned_rows(const Structure& s, const std::string& category);

/// \brief Rows of regenerated category \p category (`_struct_asym`,
/// `_pdbx_nonpoly_scheme`, `_chem_comp_atom`, `_chem_comp_bond`,
/// `_atom_type`), rebuilt from the model.
std::vector<Row> regenerated_rows(const Structure& s, const std::string& category);

/// \brief Owned category \p category as written: model rows merged with their
/// extra_items (an extra item replaces the derived value of the same item,
/// except a filed null over a value the model holds), then the category's
/// extra_rows; columns are the union, `?` for a missing cell, and a column
/// with no value in any row is left out.
OutTable owned_table(const Structure& s, const std::string& category);

/// \brief Remove the Structure::extra_items rows of owned categories whose
/// key no row of the model is written under any more (an entity, helix or
/// connection that was removed or rebuilt), so they cannot attach to a later
/// row that happens to take the same key.
void drop_unwritten_extra_items(Structure& s);

/// \brief True when \p s has an entity the writer types `polymer`.
bool has_polymer_entity(const Structure& s);

/// \brief COMPND tokens the reader derives for \p e from the rows written
/// for it: the carriers of compnd_token_carriers in their order.
std::vector<SpecToken> derived_compnd(const Structure& s, const Entity& e);

/// \brief SOURCE tokens the reader derives for \p e from its written source
/// row: the row's carriers in their order, after `SYNTHETIC: YES` for a
/// synthetic source.
std::vector<SpecToken> derived_source(const Structure& s, const Entity& e);

/// \brief A table of model rows (no extra items), columns as in owned_table.
OutTable plain_table(const std::string& category, const std::vector<Row>& rows);

/// \brief `_oeio_entity_atom_chains` for the OEChem MMCIF block (spec 10.3):
/// one row for every polymer entity with no COMPND tokens and no sequence,
/// listing the author chains of models[0] holding its residues. Nothing but
/// the block names such an entity's atomless strands, and the block omits
/// the atoms, so from_oemol needs this to tell an unedited strand list from
/// one whose atoms moved.
OutTable entity_atom_chains_table(const Structure& s);

/// \brief `_oeio_seqres_names` for the OEChem MMCIF block (spec 10.5): one
/// row per distinct id of the entities' sequences, giving the name the
/// SEQRES pairs to_oemol writes beside the block use for it (seqres_names).
/// from_oemol renders SEQRES for residues without label_comp_id under these
/// names, so an unedited molecule reproduces its own pairs and a residue
/// renamed in the OEMol does not read as a SEQRES edit. A row for every id,
/// unmapped ones included, so a block with the category never falls back to
/// inferring names from the residues.
OutTable seqres_names_table(const Structure& s);

/// \brief True when the reader finds PDB pairs (to_pdb_records non-empty) in
/// the block write_mmcif_block writes for \p s.
///
/// Judged on the `_entry.id` and `_struct.title` as written, which an extra
/// item can override, not on the model's: the writer's molecule title check
/// must agree with what the reader of the block derives.
bool written_block_has_pdb_pairs(const Structure& s);

}  // namespace structure
}  // namespace oeio
