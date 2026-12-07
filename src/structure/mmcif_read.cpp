/// \file mmcif_read.cpp
/// \brief mmCIF document parsing, classification and _atom_site conversion.

#include "oeio/structure/mmcif.h"

#include <oeplatform.h>
#include <zlib.h>

#include <algorithm>
#include <cctype>
#include <climits>
#include <cstdlib>
#include <map>
#include <optional>
#include <set>
#include <unordered_map>

#include "../gz_suffix.h"
#include "cif_table.h"
#include "gunzip.h"
#include "mmcif_carriers.h"
#include "pdb_format.h"
#include "gemmi/cif.hpp"

namespace oeio {
namespace structure {

namespace {

std::string upper(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
    return s;
}

bool starts_with_atom_site(const std::string& tag) {
    static const std::string PREFIX = "_atom_site.";
    return tag.size() >= PREFIX.size() && lower(tag.substr(0, PREFIX.size())) == PREFIX;
}

bool has_atom_site(const gemmi::cif::Block& block) {
    for (const gemmi::cif::Item& item : block.items) {
        if (item.type == gemmi::cif::ItemType::Pair && starts_with_atom_site(item.pair[0]))
            return true;
        if (item.type == gemmi::cif::ItemType::Loop &&
            std::any_of(item.loop.tags.begin(), item.loop.tags.end(), starts_with_atom_site))
            return true;
    }
    return false;
}

/// CIF item names are case-insensitive, so a repeat that differs only in case
/// is still a duplicate.
void check_duplicates(const gemmi::cif::Block& block) {
    std::set<std::string> seen;
    auto note = [&](const std::string& tag) {
        if (!seen.insert(lower(tag)).second)
            throw BlockError("oeio: duplicate item " + tag + " in block " + block.name);
    };
    for (const gemmi::cif::Item& item : block.items) {
        if (item.type == gemmi::cif::ItemType::Pair) {
            note(item.pair[0]);
        } else if (item.type == gemmi::cif::ItemType::Loop) {
            for (const std::string& tag : item.loop.tags) note(tag);
        }
    }
}

/// Two-letter element symbols; used only to resolve ambiguous HETATM names
/// when type_symbol is absent ("FE" is iron in a heme, "CA" is an alpha carbon
/// in a residue).
bool is_two_letter_element(const std::string& sym) {
    static const std::set<std::string> ELEMENTS = {
        "HE", "LI", "BE", "NE", "NA", "MG", "AL", "SI", "CL", "AR", "CA", "SC", "TI", "CR",
        "MN", "FE", "CO", "NI", "CU", "ZN", "GA", "GE", "AS", "SE", "BR", "KR", "RB", "SR",
        "ZR", "NB", "MO", "TC", "RU", "RH", "PD", "AG", "CD", "IN", "SN", "SB", "TE", "XE",
        "CS", "BA", "LA", "CE", "PR", "ND", "PM", "SM", "EU", "GD", "TB", "DY", "HO", "ER",
        "TM", "YB", "LU", "HF", "TA", "RE", "OS", "IR", "PT", "AU", "HG", "TL", "PB", "BI",
        "PO", "AT", "RN", "FR", "RA", "AC", "TH", "PA", "NP", "PU", "AM", "CM", "BK", "CF",
        "ES", "FM", "MD", "NO", "LR"};
    return ELEMENTS.count(sym) != 0;
}

std::string guess_element(const std::string& atom_name, bool het) {
    // A leading digit (1HG1) is a hydrogen numbering prefix, as in the PDB
    // codec, so the element is the single letter after it.
    if (!atom_name.empty() && std::isdigit(static_cast<unsigned char>(atom_name[0]))) {
        for (char c : atom_name)
            if (std::isalpha(static_cast<unsigned char>(c)))
                return std::string(1, static_cast<char>(std::toupper(static_cast<unsigned char>(c))));
        return {};
    }
    std::string letters;
    for (char c : atom_name) {
        if (!std::isalpha(static_cast<unsigned char>(c))) break;
        letters += static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
        if (letters.size() == 2) break;
    }
    if (letters.size() == 2 && het && is_two_letter_element(letters)) return letters;
    return letters.substr(0, 1);
}

/// Coordinates have no default: a null or missing cell is a block error.
double required_coordinate(const Table& atoms, std::size_t row, const Table::Column& item) {
    const std::optional<double> v = atoms.num(row, item);
    if (!v)
        throw BlockError("oeio: _atom_site." + item.name + " row " + std::to_string(row + 1) +
                         ": coordinate is null");
    return *v;
}

bool contains_ci(const std::string& haystack, const std::string& needle) {
    return lower(haystack).find(lower(needle)) != std::string::npos;
}

char first_char_or_space(const std::string& s) { return s.empty() ? ' ' : s[0]; }

/// Entity and chem_comp lookups that drive HETATM decisions.
struct TypeTables {
    bool have_entity = false;
    bool have_chem_comp = false;
    std::unordered_map<std::string, std::string> entity_type;
    std::unordered_map<std::string, std::string> comp_type;

    // emplace keeps the first row of a repeated id: the metadata readers
    // model that row and keep repeats whole (repeated_keys), so the HETATM
    // decision must agree with the entity and component the model holds.
    explicit TypeTables(const gemmi::cif::Block& block) {
        const Table entity = find_table(block, "_entity");
        have_entity = entity.has("id") && entity.has("type");
        for (std::size_t i = 0; have_entity && i < entity.rows(); ++i)
            entity_type.emplace(entity.str(i, "id", ""), lower(entity.str(i, "type", "")));
        const Table comp = find_table(block, "_chem_comp");
        have_chem_comp = comp.has("id") && comp.has("type");
        for (std::size_t i = 0; have_chem_comp && i < comp.rows(); ++i)
            comp_type.emplace(comp.str(i, "id", ""), comp.str(i, "type", ""));
    }

    std::string entity_kind(const std::string& entity_id) const {
        auto it = entity_type.find(entity_id);
        return it == entity_type.end() ? std::string() : it->second;
    }

    /// HETATM decision for a file without a group_PDB column.
    bool is_het(const std::string& entity_id, const std::string& label_comp,
                const std::string& name) const {
        if (!have_entity && !have_chem_comp)
            return name == "HOH" || name == "WAT" || name == "DOD";
        const std::string kind = entity_kind(entity_id);
        if (kind == "non-polymer" || kind == "water") return true;
        auto it = comp_type.find(label_comp);
        if (it != comp_type.end()) {
            const std::string& t = it->second;
            return !(contains_ci(t, "peptide") || contains_ci(t, "DNA") || contains_ci(t, "RNA"));
        }
        return false;
    }
};

struct ResidueKey {
    std::string chain, name, label_asym;
    int seq = 0;
    char icode = ' ';
    bool operator==(const ResidueKey& o) const {
        return chain == o.chain && name == o.name && label_asym == o.label_asym &&
               seq == o.seq && icode == o.icode;
    }
};

/// Value of the author column, else the label column. Only an absent or
/// null author value falls back: an empty one (`''`, a blank PDB chain id)
/// is a value of its own.
std::string auth_or_label(const Table& t, std::size_t row, const Table::Column& auth,
                          const Table::Column& label) {
    const std::optional<std::string> v = t.raw(row, auth);
    return v && !is_null(*v) ? raw_literal(*v) : t.str(row, label, "");
}

/// `_atom_site.id` -> atom, one map per model; an id that repeats within a
/// model maps to nothing, since a bond row naming it could mean either atom.
using AtomIds = std::vector<std::unordered_map<std::string, std::optional<AtomRef>>>;

std::optional<int> parse_int(const std::string& text) {
    if (text.empty()) return std::nullopt;
    char* end = nullptr;
    const long v = std::strtol(text.c_str(), &end, 10);
    if (end != text.c_str() + text.size()) return std::nullopt;
    return static_cast<int>(v);
}

/// Segments as derived_segments gives them, then those of `_oeio_segment`
/// for the models it lists: each row gives the segment of the written
/// residue at its ordinal and of the residues after it, up to the next row.
/// Rows naming a model the block lacks are skipped.
void assign_segments(const gemmi::cif::Block& block, Structure& s) {
    for (Model& m : s.models) {
        const std::vector<int> derived = derived_segments(s, m);
        std::size_t i = 0;
        for (Chain& c : m.chains) {
            for (Residue& r : c.residues) r.segment = derived[i++];
        }
    }
    const Table t = find_table(block, "_oeio_segment");
    std::map<std::size_t, std::map<int, int>> listed;  // model index -> ordinal -> segment
    for (std::size_t row = 0; row < t.rows(); ++row) {
        const std::optional<int> number = parse_int(t.str(row, "model_num", "1"));
        const std::optional<int> ordinal = parse_int(t.str(row, "residue_ordinal", ""));
        const std::optional<int> segment = parse_int(t.str(row, "segment", ""));
        if (!number || !ordinal || !segment) continue;
        std::size_t mi = 0;
        while (mi < s.models.size() && s.models[mi].number != *number) ++mi;
        if (mi < s.models.size()) listed[mi][*ordinal] = *segment;
    }
    for (const auto& [mi, starts] : listed) {
        int ordinal = 0;
        int segment = 1;
        for (Chain& c : s.models[mi].chains) {
            for (Residue& r : c.residues) {
                const auto it = starts.find(++ordinal);
                if (it != starts.end()) segment = it->second;
                r.segment = segment;
            }
        }
    }
}

/// Decision 8: `_oeio_bond` rows are the exact bond list of their model.
/// Rows naming a model or atom the block lacks are skipped. The bonds are
/// marked PERCEIVED, as from_oemol marks the molecule bonds they record.
void read_bonds(const gemmi::cif::Block& block, const AtomIds& ids, Structure& s) {
    const Table t = find_table(block, "_oeio_bond");
    for (std::size_t row = 0; row < t.rows(); ++row) {
        const std::optional<int> number = parse_int(t.str(row, "model_num", "1"));
        if (!number) continue;
        std::size_t mi = 0;
        while (mi < s.models.size() && s.models[mi].number != *number) ++mi;
        if (mi == s.models.size()) continue;
        const auto x = ids[mi].find(t.str(row, "atom_id_1", ""));
        const auto y = ids[mi].find(t.str(row, "atom_id_2", ""));
        if (x == ids[mi].end() || y == ids[mi].end() || !x->second || !y->second) continue;
        Bond b;
        b.a = *x->second;
        b.b = *y->second;
        b.order = value_order_number(t.str(row, "value_order", ""));
        b.aromatic = upper(t.str(row, "pdbx_aromatic_flag", "")) == "Y";
        b.source = BondSource::PERCEIVED;
        s.models[mi].bonds.push_back(b);
    }
}

Structure convert_block(const gemmi::cif::Block& block) {
    check_duplicates(block);
    const Table atoms = find_table(block, "_atom_site");
    for (const char* required : {"Cartn_x", "Cartn_y", "Cartn_z"}) {
        if (!atoms.has(required))
            throw BlockError(std::string("oeio: block ") + block.name +
                             ": _atom_site." + required + " is missing");
    }
    if (!atoms.has("auth_atom_id") && !atoms.has("label_atom_id"))
        throw BlockError("oeio: block " + block.name +
                         ": _atom_site has neither auth_atom_id nor label_atom_id");

    const TypeTables types(block);
    const bool have_group = atoms.has("group_PDB");

    Structure s;
    s.block_name = block.name;
    AtomIds ids;
    // Loop order is not a grouping, so a row rejoins the model of its number
    // and continues that model's residue: rows of models 1, 2, 1 read as the
    // same rows grouped by model would. Models keep first-appearance order.
    struct Cursor {
        ResidueKey key;
        bool have_key = false;
    };
    std::vector<Cursor> cursors;  // parallel to s.models
    std::unordered_map<int, std::size_t> model_index;
    // Looked up once: the loop below reads every column on every row.
    const Table::Column model_num = atoms.column("pdbx_PDB_model_num");
    const Table::Column auth_asym = atoms.column("auth_asym_id");
    const Table::Column label_asym_col = atoms.column("label_asym_id");
    const Table::Column auth_comp = atoms.column("auth_comp_id");
    const Table::Column label_comp_col = atoms.column("label_comp_id");
    const Table::Column label_seq_col = atoms.column("label_seq_id");
    const Table::Column ins_code = atoms.column("pdbx_PDB_ins_code");
    const Table::Column auth_seq_col = atoms.column("auth_seq_id");
    const Table::Column entity_col = atoms.column("label_entity_id");
    const Table::Column group_col = atoms.column("group_PDB");
    const Table::Column auth_atom = atoms.column("auth_atom_id");
    const Table::Column label_atom_col = atoms.column("label_atom_id");
    const Table::Column type_symbol = atoms.column("type_symbol");
    const Table::Column alt_id = atoms.column("label_alt_id");
    const Table::Column cartn_x = atoms.column("Cartn_x");
    const Table::Column cartn_y = atoms.column("Cartn_y");
    const Table::Column cartn_z = atoms.column("Cartn_z");
    const Table::Column occupancy = atoms.column("occupancy");
    const Table::Column b_iso = atoms.column("B_iso_or_equiv");
    const Table::Column formal_charge = atoms.column("pdbx_formal_charge");
    const Table::Column atom_id = atoms.column("id");
    for (std::size_t row = 0; row < atoms.rows(); ++row) {
        const int model_number = atoms.integer(row, model_num).value_or(1);
        const auto [found, added] = model_index.emplace(model_number, s.models.size());
        if (added) {
            Model m;
            m.number = model_number;
            s.models.push_back(std::move(m));
            ids.emplace_back();
            cursors.emplace_back();
        }
        const std::size_t mi = found->second;
        Model& model = s.models[mi];
        ResidueKey& key = cursors[mi].key;
        bool& have_key = cursors[mi].have_key;

        const std::string chain_id = auth_or_label(atoms, row, auth_asym, label_asym_col);
        const std::string label_asym = atoms.str(row, label_asym_col, "");
        const std::string name = auth_or_label(atoms, row, auth_comp, label_comp_col);
        const std::string label_comp = atoms.str(row, label_comp_col, "");
        const std::optional<int> label_seq = atoms.integer(row, label_seq_col);
        ResidueKey row_key;
        row_key.chain = chain_id;
        row_key.name = name;
        row_key.label_asym = label_asym;
        row_key.icode = first_char_or_space(atoms.str(row, ins_code, ""));
        const std::optional<int> auth_seq = atoms.integer(row, auth_seq_col);
        row_key.seq = auth_seq ? *auth_seq : label_seq.value_or(0);

        if (model.chains.empty() || model.chains.back().auth_id != chain_id) {
            Chain c;
            c.auth_id = chain_id;
            model.chains.push_back(std::move(c));
            have_key = false;
        }
        Chain& chain = model.chains.back();

        if (!have_key || !(key == row_key)) {
            Residue r;
            r.name = name;
            r.seq_num = row_key.seq;
            r.icode = row_key.icode;
            r.label_asym_id = label_asym;
            r.label_seq_id = label_seq;
            r.label_comp_id = label_comp;
            r.entity_id = atoms.str(row, entity_col, "");
            r.het = have_group ? atoms.str(row, group_col, "") == "HETATM"
                               : types.is_het(r.entity_id, label_comp, name);
            chain.residues.push_back(std::move(r));
            key = row_key;
            have_key = true;
        }
        Residue& residue = chain.residues.back();

        Atom a;
        a.name = auth_or_label(atoms, row, auth_atom, label_atom_col);
        const std::string label_atom = atoms.str(row, label_atom_col, "");
        if (!label_atom.empty() && label_atom != a.name) a.label_name = label_atom;
        a.element = upper(atoms.str(row, type_symbol, ""));
        if (a.element.empty()) a.element = guess_element(a.name, residue.het);
        a.alt_loc = first_char_or_space(atoms.str(row, alt_id, ""));
        a.xyz.x = required_coordinate(atoms, row, cartn_x);
        a.xyz.y = required_coordinate(atoms, row, cartn_y);
        a.xyz.z = required_coordinate(atoms, row, cartn_z);
        a.occupancy = atoms.num(row, occupancy).value_or(1.0);
        a.b_iso = atoms.num(row, b_iso).value_or(0.0);
        a.charge = atoms.integer(row, formal_charge);
        // A non-numeric id (some writers use labels) falls back to the row number.
        try {
            a.serial = atoms.integer(row, atom_id).value_or(static_cast<int>(row) + 1);
        } catch (const BlockError&) {
            a.serial = static_cast<int>(row) + 1;
        }
        residue.atoms.push_back(std::move(a));
        const std::string id = atoms.str(row, atom_id, "");
        if (!id.empty()) {
            const AtomRef ref{model.chains.size() - 1, chain.residues.size() - 1, residue.atoms.size() - 1};
            const auto [it, fresh] = ids[mi].emplace(id, ref);
            if (!fresh) it->second.reset();
        }
    }

    read_bonds(block, ids, s);
    read_metadata(block, s);
    // After the metadata: segments follow the entity types.
    assign_segments(block, s);
    return s;
}

}  // namespace

namespace {

std::string drain(OEPlatform::oeistream& in) {
    std::string out;
    char buf[1 << 16];
    for (;;) {
        const std::size_t n = in.read(buf, sizeof buf);
        if (n == 0) break;
        out.append(buf, n);
    }
    return out;
}

}  // namespace

// OEPlatform's oeigzstream reports a truncated or corrupt stream as a clean
// end of input, so a file cut where the decoded text happens to end a data
// block would parse as a shorter, valid document. zlib checks each member's
// trailer and reports input that ends inside a member.
std::string gunzip(const std::string& bytes, const std::string& path) {
    z_stream zs{};
    if (inflateInit2(&zs, 15 + 16) != Z_OK) throw FileError("oeio: cannot initialize gzip decoder for " + path);
    struct InflateEnd {
        z_stream* zs;
        ~InflateEnd() { inflateEnd(zs); }
    } guard{&zs};

    // avail_in is 32 bits wide, so larger inputs are fed in pieces.
    std::size_t fed = 0;
    std::string out;
    char buf[1 << 16];
    for (;;) {
        if (zs.avail_in == 0 && fed < bytes.size()) {
            const std::size_t n = std::min<std::size_t>(bytes.size() - fed, UINT_MAX);
            zs.next_in = reinterpret_cast<Bytef*>(const_cast<char*>(bytes.data() + fed));
            zs.avail_in = static_cast<uInt>(n);
            fed += n;
        }
        zs.next_out = reinterpret_cast<Bytef*>(buf);
        zs.avail_out = sizeof buf;
        const int rc = inflate(&zs, Z_NO_FLUSH);
        out.append(buf, sizeof buf - zs.avail_out);
        if (rc == Z_OK) continue;
        if (rc == Z_STREAM_END) {
            const std::size_t used = fed - zs.avail_in;
            // Zero padding after the last member (tape and block-device
            // copies) is accepted, as gzip accepts it; anything else must be
            // another member, as bgzip and `cat a.gz b.gz` write.
            if (std::all_of(bytes.begin() + static_cast<std::ptrdiff_t>(used), bytes.end(),
                            [](char c) { return c == 0; }))
                return out;
            inflateReset(&zs);
            continue;
        }
        if (rc == Z_BUF_ERROR && zs.avail_in == 0 && fed == bytes.size())
            throw FormatError("oeio: truncated gzip file: " + path);
        throw FormatError("oeio: corrupt gzip file: " + path + (zs.msg ? std::string(" (") + zs.msg + ")" : ""));
    }
}

std::string read_text_file(const std::string& path) {
    OEPlatform::oeifstream in(path.c_str());
    if (!in) throw FileError("oeio: cannot open file: " + path);
    std::string bytes = drain(in);
    // oeifstream hands back raw bytes; the gzip magic number, not the
    // extension, decides whether to decompress.
    const bool gzip_magic = bytes.size() >= 2 && static_cast<unsigned char>(bytes[0]) == 0x1f &&
                            static_cast<unsigned char>(bytes[1]) == 0x8b;
    if (gzip_magic) return gunzip(bytes, path);
    // But a ".gz" name promises gzip: OEPlatform, and so every OEChem-backed
    // reader, decompresses by that suffix. Reading such a file as plain text
    // would let a damaged magic number skip every gzip check, and would
    // accept a file that the OEChem path cannot read.
    if (oeio::detail::has_gz_suffix(path))
        throw FormatError("oeio: not a gzip file (no gzip magic number): " + path);
    return bytes;
}

struct MmcifDocument::Impl {
    std::string text;
    gemmi::cif::Document doc;
    std::vector<std::size_t> coordinate_blocks;
    std::vector<std::string> skipped;
};

MmcifDocument::MmcifDocument(std::string text, const std::string& source_name)
    : impl_(new Impl) {
    impl_->text = std::move(text);
    try {
        impl_->doc = gemmi::cif::read_memory(impl_->text.data(), impl_->text.size(),
                                             source_name.c_str(), 0);
    } catch (const std::exception& e) {
        throw FormatError(std::string("oeio: mmCIF syntax error: ") + e.what());
    }
    for (std::size_t i = 0; i < impl_->doc.blocks.size(); ++i) {
        const gemmi::cif::Block& block = impl_->doc.blocks[i];
        if (has_atom_site(block))
            impl_->coordinate_blocks.push_back(i);
        else
            impl_->skipped.push_back(block.name);
    }
}

MmcifDocument::~MmcifDocument() = default;
MmcifDocument::MmcifDocument(MmcifDocument&&) noexcept = default;
MmcifDocument& MmcifDocument::operator=(MmcifDocument&&) noexcept = default;

DocumentKind MmcifDocument::kind() const {
    return impl_->coordinate_blocks.empty() ? DocumentKind::SMALL_MOLECULE : DocumentKind::MMCIF;
}

std::size_t MmcifDocument::num_blocks() const { return impl_->coordinate_blocks.size(); }

const std::vector<std::string>& MmcifDocument::skipped_blocks() const { return impl_->skipped; }

std::string MmcifDocument::block_name(std::size_t i) const {
    return impl_->doc.blocks.at(impl_->coordinate_blocks.at(i)).name;
}

Structure MmcifDocument::read_block(std::size_t i) const {
    return convert_block(impl_->doc.blocks.at(impl_->coordinate_blocks.at(i)));
}

std::vector<RawCategory> MmcifDocument::raw_categories(std::size_t i) const {
    return structure::raw_categories(impl_->doc.blocks.at(impl_->coordinate_blocks.at(i)));
}

}  // namespace structure
}  // namespace oeio
