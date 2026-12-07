#pragma once

/// \file mmcif_carriers.h
/// \brief The mmCIF carriers of the PDB-record families (spec section 6.1),
/// shared by the mmCIF reader and writer so both sides agree on which
/// categories they own, patch or regenerate.

#include <cstddef>
#include <functional>
#include <map>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

#include "gemmi/cif.hpp"
#include "oeio/structure/structure.h"

namespace oeio {
namespace structure {

/// \brief One carrier category.
///
/// Owned categories are consumed by an adapter: \p modelled_items are the
/// items the model can hold, and the writer's column set. The reader decides
/// per row which of them the model actually holds; every other item of a row
/// (including a declared modelled item whose value the model does not store
/// for that row) survives in Structure::extra_items under the row key (the
/// \p key_items values joined by compose_key, or the element identity for rows
/// numbered by position, see identity_keys), and the writer prefers that value
/// over a derived one. A row the model cannot represent passes through whole
/// in Structure::extra_rows instead. Patched categories stay whole in
/// Structure::extra_categories; the writer sets only \p modelled_items.
/// Regenerated categories have no key or modelled items: they are rebuilt from
/// the atoms on every write.
struct CarrierSpec {
    const char* category;
    std::vector<const char*> key_items;
    std::vector<const char*> modelled_items;
    bool patched;
};

/// \brief Every carrier of spec section 6.1 plus the regenerated categories.
const std::vector<CarrierSpec>& carrier_specs();

/// \brief Spec of \p category (case-insensitive), or nullptr.
const CarrierSpec* find_carrier(const std::string& category);

bool is_owned_category(const std::string& category);
bool is_patched_category(const std::string& category);
bool is_regenerated_category(const std::string& category);

/// \brief A COMPND or SOURCE token and the mmCIF item that carries it.
struct TokenCarrier {
    const char* token;    ///< "ORGANISM_SCIENTIFIC"
    const char* item;     ///< item name within the carrier category
};

/// \brief COMPND tokens in regeneration order, each with its carrier as
/// "category.item": MOLECULE, CHAIN, FRAGMENT, SYNONYM, EC, ENGINEERED,
/// MUTATION, OTHER_DETAILS. ENGINEERED and MUTATION are derived ("YES") from
/// `_entity.src_method` and `_entity.pdbx_mutation`.
const std::vector<TokenCarrier>& compnd_token_carriers();

/// \brief SOURCE tokens carried by `_entity_src_gen`, in wwPDB order.
const std::vector<TokenCarrier>& source_gen_token_carriers();

/// \brief SOURCE tokens carried by `_entity_src_nat`, in wwPDB order.
const std::vector<TokenCarrier>& source_nat_token_carriers();

/// \brief SOURCE tokens carried by `_pdbx_entity_src_syn`, in wwPDB order;
/// the block also starts with `SYNTHETIC: YES`.
const std::vector<TokenCarrier>& source_syn_token_carriers();

/// \brief Values of the items a polymer entity's COMPND tokens come from, as
/// a reader of the block holds them (an empty value gives no token).
struct CompndItems {
    std::string description;  ///< `_entity.pdbx_description`
    std::string chains;       ///< the entity's strand ids joined with ", "
    std::string fragment;     ///< `_entity.pdbx_fragment`
    std::string synonym;      ///< `_entity_name_com.name`
    std::string ec;           ///< `_entity.pdbx_ec`
    std::string src_method;   ///< `_entity.src_method`
    std::string mutation;     ///< `_entity.pdbx_mutation`
    std::string details;      ///< `_entity.details`
};

/// \brief COMPND tokens of a polymer entity with \p items, in
/// compnd_token_carriers order. ENGINEERED is "YES" for a src_method of
/// `man` or `syn` (wwPDB marks synthetic entities engineered too), MUTATION
/// "YES" for any pdbx_mutation. The reader derives an entity's tokens with
/// this, and the writer predicts them with it from the items it writes.
std::vector<SpecToken> derive_compnd(const CompndItems& items);

/// \brief SOURCE tokens of a polymer entity whose source row is in
/// \p category, \p value giving each item of that row: `SYNTHETIC: YES`
/// first for `_pdbx_entity_src_syn`, then every token of the category's
/// carrier table with a value. Without a source row (\p category empty) the
/// only token is `SYNTHETIC: YES`, for a \p src_method of `syn`. Shared by
/// the reader and the writer like derive_compnd.
std::vector<SpecToken> derive_source(const std::string& category, const std::string& src_method,
                                     const std::function<std::string(const std::string&)>& value);

/// \brief Carrier table of source category \p category (case-insensitive),
/// or nullptr for any other category.
const std::vector<TokenCarrier>* source_token_carriers(const std::string& category);

// --- key regeneration ----------------------------------------------------------
//
// Structure does not store most row ids of the owned categories verbatim, so
// the writer regenerates them, following wwPDB conventions. The reader keys a
// row's extra_items by the same regenerated key and files the raw key items
// that differ from it, which the writer then emits instead (an extra item wins
// over a derived value). Both sides call these functions, so the keys agree by
// construction. Rows numbered by position are the exception: their ids are
// regenerated here, but their extra_items are keyed by identity_keys below.

/// \brief Entry id written to every entry_id item: `_entry.id`, else the PDB
/// id code.
std::string entry_key(const Metadata& meta);

/// \brief 1-based ordinal of row \p index: `_audit_author.pdbx_ordinal`,
/// `_struct_ref_seq.align_id`, `_struct_ref_seq_dif.pdbx_ordinal`,
/// `_pdbx_struct_mod_residue.id`, `_pdbx_unobs_or_zero_occ_*.id`,
/// `_struct_site_gen.id` and `_entity_poly_seq.num`.
std::string ordinal_key(std::size_t index);

/// \brief `_struct_conn.id` of connection \p i: its type plus the count of
/// connections of that type up to and including it ("disulf2"), so
/// alternate-location rows sharing an SSBOND serial still get distinct ids.
std::string conn_id(const std::vector<Connection>& connections, std::size_t i);

/// \brief conn_id of every connection, in one pass: element i equals
/// conn_id(connections, i).
std::vector<std::string> conn_ids(const std::vector<Connection>& connections);

/// \brief `pdbx_src_id` of the source row of entity \p e: its source_id, else
/// "1" (a source row read without an id, or SOURCE tokens from PDB records).
std::string source_row_id(const Entity& e);

/// \brief `_struct_conf.id` of helix \p i: "HELX_P" plus its 1-based index.
std::string helix_conf_id(std::size_t i);

/// \brief `_struct_sheet_range.id` of a strand (also the range ids of
/// `_struct_sheet_order` and `_pdbx_struct_sheet_hbond`).
std::string strand_range_id(const Strand& strand);

/// \brief `_pdbx_struct_assembly_gen.oper_expression` of operator ids: "1"
/// for one id, else a parenthesised list with runs of three or more as
/// ranges ("(1-60)", "(1,2,6)").
std::string oper_expression(const std::vector<int>& ids);

/// \brief `_pdbx_struct_assembly_gen.asym_id_list` of author chains: each
/// chain of models[0] expands to its label subchains in atom order.
///
/// A chain with no atoms is left out: the list may name label subchains of
/// the block only, and an author id written in their place can be another
/// chain's subchain (1AON: absent chains H-U, ligand subchains H-U). The
/// writer carries such chains in `_oeio_assembly_chains` instead.
std::string assembly_asym_ids(const Structure& s, const std::vector<std::string>& chains);

/// \brief label_asym_id -> author chain of the first residue of models[0]
/// with atoms and that id, the lookup derived_assembly_chains takes (the
/// reader of a block sees only residues with atoms).
std::map<std::string, std::string> label_asym_chains(const Structure& s);

/// \brief Author chains the reader derives from an `asym_id_list`: each
/// comma-separated id (blanks trimmed) maps through \p label_asym_chain, an
/// id it lacks stands for itself, and repeats are dropped. The writer lists a
/// generator whose chains differ (`_oeio_assembly_chains`).
std::vector<std::string> derived_assembly_chains(const std::map<std::string, std::string>& label_asym_chain,
                                                 const std::string& asym_id_list);

// --- extra_items keys of position-numbered rows ------------------------------------
//
// The rows of the categories below are written with ids or ordinals numbered
// by position (wwPDB convention). A position cannot key their extra_items:
// deleting an element would hand its items to the next one. They are keyed by
// the identity of the model element instead, in two tiers (see
// identity_keys): a short identity, which usually tells the elements of a
// category apart and survives edits of descriptive fields, and, for elements
// whose short identities collide, every field the model stores for them.
// Only elements equal in every stored field fall back to an occurrence suffix
// ("#2", "#3", ... in model order). The reader files every row's raw id
// (positional_id_item) in its extra_items, even one equal to the position,
// so the id stays with its element when an earlier one is deleted; the
// writer numbers by position only the rows without a filed id, past the ids
// it writes for the others.
// Sequence positions (`_entity_poly_seq`, `_pdbx_poly_seq_scheme`) keep
// positional keys: there the position is the identity.
//
// Helix::serial is part of the helix full identity. The reader numbers helices
// by position, but nothing renumbers them afterwards, so within one read, edit
// and write cycle the serial is unique and stable, and it is all that tells
// apart helices equal in every other modelled field. Connection::serial is
// left out: the reader derives it from a running disulfide count, so it
// carries only bridge order, and alternate-location rows of one bridge share it.

/// \brief The id item of \p category when its rows are numbered by position:
/// those of identity_keys except `_struct_mon_prot_cis`, whose pdbx_id the
/// model stores (CisPep::serial). nullptr for every other category.
const char* positional_id_item(const std::string& category);

/// \brief Identity of one position-numbered row, in two tiers.
struct RowIdentity {
    std::vector<std::string> brief;  ///< the short identity
    std::vector<std::string> rest;   ///< every other field the model stores for the element
};

/// \brief `_audit_author` row: the name (the model stores nothing else).
RowIdentity author_identity(const std::string& name);

/// \brief `_struct_ref_seq` row: chain and the aligned author range; then the
/// PDB id code, database name, accession and code, the database range and
/// the long-form flag.
RowIdentity dbref_identity(const DbRef& ref);

/// \brief `_struct_ref_seq_dif` row: the residue plus the database residue
/// and number (a deletion names no residue of the structure); then the PDB id
/// code, database name, accession and the conflict text.
RowIdentity seqadv_identity(const SeqAdv& adv);

/// \brief `_pdbx_struct_mod_residue` row: the residue; then the PDB id code,
/// standard residue and comment.
RowIdentity modres_identity(const ModRes& mod);

/// \brief `_struct_conf` (helix) row: the first and last residues; then the
/// helix id, class, comment, length and serial.
RowIdentity helix_identity(const Helix& helix);

/// \brief `_struct_conn` row: the type, then for each partner its residue,
/// atom name, alternate location and symmetry; then both partner elements and
/// the distance.
RowIdentity conn_identity(const Connection& conn);

/// \brief `_struct_mon_prot_cis` row: both residues and the model; then the
/// serial (read from pdbx_id) and the angle.
RowIdentity cis_identity(const CisPep& cis);

/// \brief `_struct_site_gen` row: the site id and the residue; then the
/// site's evidence and description.
RowIdentity site_gen_identity(const Site& site, const ResidueId& res);

/// \brief `_pdbx_unobs_or_zero_occ_residues` row: model and residue (the model
/// stores nothing else).
RowIdentity missing_residue_identity(const MissingResidue& missing);

/// \brief `_pdbx_unobs_or_zero_occ_atoms` row: model, residue and atom name
/// (the model keeps no alternate location or anything else for a missing
/// atom).
RowIdentity missing_atom_identity(const MissingAtoms& missing, const std::string& atom);

/// \brief extra_items row key of \p fields: the fields joined with "|", each
/// with "\\", "|" and "#" escaped by a backslash.
///
/// Every extra_items key is built here, on the reader's side and the
/// writer's. The escaping makes the key injective: an unescaped "|" can only
/// be a field separator and an unescaped "#" only an occurrence suffix
/// (identity_keys), so a field holding either character cannot take another
/// row's key.
std::string compose_key(const std::vector<std::string>& fields);

/// \brief extra_items keys of the model rows of \p category, one per row in
/// the order the writer emits them, when the category is keyed by element
/// identity (the list above); empty for every other category.
///
/// A row's key is its short identity, unless another row of the category has
/// the same short identity; then it is the full identity (both tiers), so a
/// deletion cannot hand one colliding element's items to another. A row
/// whose short identity is unique but whose full identity is already filed
/// in \p s.extra_items takes the full one too: it collided when it was read,
/// and the element it collided with has since been deleted. The reader calls
/// this before it files the category, so it groups exactly the elements it
/// keeps in the model. Keys repeated after that (elements equal in every
/// stored field) get an occurrence suffix ("#2", "#3", ...) in model order.
std::vector<std::string> identity_keys(const Structure& s, const std::string& category);

/// \brief mmCIF `_chem_comp.formula` -> FORMUL text: upper case, and a
/// trailing charge "-3" or "1" becomes "3-" or "1+" ("O4 P -3" -> "O4 P 3-").
std::string pdb_formula(const std::string& formula);

/// \brief Inverse of pdb_formula: element symbols in mixed case ("CL" ->
/// "Cl") and a trailing "3-" / "1+" as "-3" / "1".
std::string mmcif_formula(const std::string& pdb);

/// \brief `value_order` spelling of a bond order (`_chem_comp_bond`,
/// `_oeio_bond`): `sing`, `doub`, `trip` or `quad`; any other order is `sing`.
const char* value_order_text(int order);

/// \brief Inverse of value_order_text, case-insensitive. `arom` and the other
/// orders (`delo`, `pi`, `poly`) have no Kekule order and read as single.
int value_order_number(const std::string& value_order);

/// \brief REMARK 2 "NOT APPLICABLE" as the reader derives it for a wwPDB
/// block, which has no carrier for it: no resolution, and methods none of
/// which is a diffraction or microscopy method. The writer flags a model
/// that disagrees (`_oeio_structure.resolution_not_applicable`).
bool resolution_not_applicable_by_method(const Metadata& meta);

/// \brief FORMUL component numbers as the reader derives them for a wwPDB
/// block, which has no carrier for them, by component id: each polymer chain
/// is one component, then every HETATM residue of models[0] takes a number in
/// first-appearance order (a group is listed under its first), and water
/// comes last with one number. The writer lists components whose number
/// differs (`_oeio_formul`).
std::map<std::string, int> derived_formul_numbers(const Structure& s);

/// \brief `_entity.type` as the writer writes it: the entity's type, or
/// `polymer` for an untyped entity with COMPND or SOURCE tokens or a
/// sequence (wwPDB lists only polymers under COMPND, SOURCE and SEQRES).
std::string written_entity_type(const Entity& e);

/// \brief TER segments as the reader derives them, one per residue of \p m
/// in order: a new segment starts after the last residue of a polymer
/// subchain. When some entity has a type (written_entity_type, so the
/// writer and the reader of its block agree), a residue with a typed entity
/// is polymer by that type, and one whose entity is missing or untyped
/// takes its `label_asym_id`'s: polymer when a residue of that subchain has
/// a polymer entity. Being ATOM does not make such a residue polymer, so a
/// ligand or water subchain without an entity never ends a segment, while a
/// HETATM cap of a polymer subchain stays in it. Without any typed entity
/// (no `_entity`, the user's rule F1) a subchain is polymer when any of its
/// residues is ATOM. Residues without atoms are never written, so they keep
/// the current segment and break none. The writer lists a model whose
/// segments differ (`_oeio_segment`).
std::vector<int> derived_segments(const Structure& s, const Model& m);

/// \brief Fingerprint of the residues of \p m and their label ids, for
/// Metadata::labels_derived: from_oemol stores it for label ids it derived,
/// and to_oemol compares a model against it. It covers every residue in
/// order with each input of the derivation a residue holds (author chain,
/// number, insertion code, name, HETATM flag, segment) and the label ids
/// derived. The derivation's other inputs (backbone bonds, entity data from
/// the PDB pairs or the MMCIF block) are checked by derives_label_ids
/// instead.
std::string label_fingerprint(const Model& m);

/// \brief The molecule title to_oemol derives when Metadata::molecule_title
/// is unset, OEChem's PDB-reader rule applied to the generated header: the
/// first COMPND MOLECULE value as to_pdb_records writes it, else the title
/// (none for a PDB TITLE without COMPND MOLECULE), else the entry id. Past
/// those, a record with PDB pairs (\p has_pairs) gets no title, as OEChem's
/// PDB reader titles such a record from COMPND alone; any other record gets
/// the block name. The writer stores a molecule title this does not give
/// (`_oeio_structure.molecule_title`).
std::string derived_title(const Structure& s, bool has_pairs);

/// \brief derived_title with the title, entry id and block name a reader
/// of the written block holds in place of those of \p s: the writer prints
/// `_struct.title` and `_entry.id` from the model unless an extra item
/// overrides them, and normalises the block name.
std::string derived_title(const Structure& s, bool has_pairs, const std::string& title,
                          const std::string& entry_id, const std::string& block_name);

/// \brief The element the mmCIF reader gives a connection partner.
///
/// `_struct_conn` has no element item, so the reader takes the partner
/// atom's element, else the element a monatomic ion's names give (MG, ZN),
/// else the PDB name rule of a column-2 atom name (" FE " -> "F"). The writer
/// lists a partner whose element differs (`_oeio_conn_element`).
/// \param atom_element the partner atom's element when the atom is present, else nullptr.
std::string derived_conn_element(const ConnPartner& p, const std::string* atom_element);

/// \brief Elements and author names of the atoms connection partners name,
/// as the mmCIF reader resolves them: models[0] decides, and an atom only a
/// later model has comes from the first model that has it.
///
/// The reader resolves partners through it and the writer checks
/// `_oeio_conn_element` against it, so both sides agree on which atom a
/// partner names; every atom of every model costs two keys.
struct PartnerAtoms {
    /// residue key + Atom::name -> element
    std::unordered_map<std::string, std::string> element;
    /// residue key + label atom name -> Atom::name
    std::unordered_map<std::string, std::string> label_name;

    explicit PartnerAtoms(const Structure& s);
    /// Key of an atom: chain, number, insertion code and component, then the atom name.
    static std::string atom_key(const std::string& chain, int seq, char icode, const std::string& name,
                                const std::string& atom);
    /// Element of the atom \p p names (by Atom::name), else nullptr.
    const std::string* element_of(const ConnPartner& p) const;
};

/// \brief Fill the metadata families of \p s from their carriers in \p block.
///
/// Called by the block reader after the atoms are converted, because some
/// carriers resolve against models[0] (connection elements, author chains of
/// label subchains, HET groups).
void read_metadata(const gemmi::cif::Block& block, Structure& s);

/// \brief read_metadata for the first block of CIF \p text, which needs no
/// `_atom_site` (an OEChem MMCIF block). Text without a `data_` header is
/// read as one block.
/// \throws FormatError on a CIF syntax error.
void read_metadata_text(const std::string& text, Structure& s);

/// \brief A parsed MMCIF block, so from_oemol reads it twice without parsing
/// twice.
class ParsedMetadata {
public:
    /// \brief Parses \p text as read_metadata_text does.
    /// \throws FormatError on a CIF syntax error.
    explicit ParsedMetadata(const std::string& text);
    ~ParsedMetadata();
    ParsedMetadata(const ParsedMetadata&) = delete;
    ParsedMetadata& operator=(const ParsedMetadata&) = delete;

    /// \brief read_metadata of the parsed block into \p s (read_metadata_text).
    void read_into(Structure& s) const;

    /// \brief Only the Structure::entities read_into would give \p s, for
    /// a caller that needs nothing else. read_entities is the only reader
    /// that writes them, and it reads none of the other readers' results,
    /// only the block and the label ids of \p s.models[0].
    void read_entities_into(Structure& s) const;

    /// \brief Component id -> entity id for the block's non-polymer entities,
    /// from `_pdbx_entity_nonpoly` (entity_id, comp_id), then
    /// `_pdbx_nonpoly_scheme` (entity_id, mon_id) for entities the first
    /// lacks. A component listed under two entities, or an entity under two
    /// components, is left out.
    std::map<std::string, std::string> nonpoly_components() const;

    /// \brief Entity id -> the author chains `_oeio_entity_atom_chains`
    /// recorded as holding the entity's atoms when the OEChem block was
    /// written (spec 10.3); an empty list for a null value. Empty for a block
    /// without the category, which 0.7.2 and older wrote.
    std::map<std::string, std::vector<std::string>> entity_atom_chains() const;

    /// \brief Label component id -> the name the OEChem block's SEQRES pairs
    /// used for it, from `_oeio_seqres_names` (spec 10.5). Rows with an empty
    /// or null item, or a label_comp_id already seen, are left out (the first
    /// wins). Empty for a block without the category, which 0.7.3 and older
    /// wrote.
    std::map<std::string, std::string> seqres_names() const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

/// \brief Every category of \p block in file order, items as written and
/// values raw (unquoted, `?` and `.` kept).
std::vector<RawCategory> raw_categories(const gemmi::cif::Block& block);

}  // namespace structure
}  // namespace oeio
