#pragma once

/// \file structure.h
/// \brief Format-neutral macromolecular structure model shared by oeio's
/// structure formats (mmCIF today; PDB, PQR, mmJSON later).
///
/// Plain data only: no OpenEye or gemmi types, so any adapter can fill it and
/// the OEMol bridge (oemol_bridge.h) can convert it.

#include <cstddef>
#include <map>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace oeio {
namespace structure {

struct Vec3 { double x = 0.0, y = 0.0, z = 0.0; };

/// 3x3 matrix plus translation, row-major (PDB ORIGX/SCALE/MTRIX/BIOMT layout).
struct Transform {
    double m[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    double t[3] = {0, 0, 0};
};

/// Author-numbered residue identity, as PDB records cite residues.
struct ResidueId {
    std::string chain;      ///< auth_asym_id
    int seq_num = 0;        ///< auth_seq_id
    char icode = ' ';       ///< pdbx_PDB_ins_code (' ' when none)
    std::string name;       ///< auth_comp_id; may be empty where a record omits it
};

struct Atom {
    std::string name;            ///< auth_atom_id, unpadded ("CA")
    std::string element;         ///< type_symbol, upper case ("C", "CL")
    char alt_loc = ' ';
    Vec3 xyz;
    double occupancy = 1.0;
    double b_iso = 0.0;
    std::optional<int> charge;   ///< unset = unknown (distinct from 0)
    int serial = 0;
    /// label_atom_id where it differs from `name`, else empty. `name` is the
    /// one name the model resolves atoms by; this only lets mmCIF keep both.
    std::string label_name;
};

struct Residue {
    std::string name;            ///< auth_comp_id
    int seq_num = 0;             ///< auth_seq_id
    char icode = ' ';
    bool het = false;            ///< HETATM record
    std::string label_asym_id;
    std::optional<int> label_seq_id;
    std::string label_comp_id;
    std::string entity_id;
    int segment = 1;             ///< 1-based TER segment (OEResidue::FragmentNumber)
    std::vector<Atom> atoms;
};

struct Chain {
    std::string auth_id;         ///< auth_asym_id, possibly multi-character
    std::vector<Residue> residues;
};

/// Index path to an atom inside one Model.
struct AtomRef { std::size_t chain = 0, residue = 0, atom = 0; };

enum class BondSource { TEMPLATE, STRUCT_CONN, CONECT, PERCEIVED };

struct Bond {
    AtomRef a, b;
    int order = 1;
    bool aromatic = false;
    BondSource source = BondSource::PERCEIVED;
};

struct Model {
    int number = 1;              ///< pdbx_PDB_model_num (>= 1)
    std::vector<Chain> chains;
    std::vector<Bond> bonds;
};

struct ComponentAtom {
    std::string name, element;
    std::optional<int> charge;   ///< unset = not in the file (wwPDB templates); distinct from 0
};
struct ComponentBond { std::string atom1, atom2; int order = 1; bool aromatic = false; };

/// A chemical component (_chem_comp) with an optional bond template.
struct Component {
    std::string id;              ///< label_comp_id as written in the file
    std::string name;            ///< HETNAM text
    std::string type;            ///< _chem_comp.type ("L-peptide linking", "non-polymer", ...)
    std::string formula;         ///< FORMUL text without count ("O4 P 3-")
    std::string synonyms;        ///< HETSYN text, ';'-separated
    int formul_number = 0;       ///< FORMUL component number; 0 = derive from entity
    bool has_template = false;
    std::vector<ComponentAtom> atoms;
    std::vector<ComponentBond> bonds;
};

struct DbRef {
    std::string id_code;         ///< PDB idCode column
    std::string chain;
    int seq_begin = 0; char ins_begin = ' ';
    int seq_end = 0;   char ins_end = ' ';
    std::string db_name, db_accession, db_id_code;
    long db_seq_begin = 0; char db_ins_begin = ' ';
    long db_seq_end = 0;   char db_ins_end = ' ';
    bool long_form = false;      ///< written as DBREF1/DBREF2
};

struct SeqAdv {
    std::string id_code;
    ResidueId res;               ///< name empty for a deletion
    std::string db_name, db_accession, db_res;
    std::optional<long> db_seq;
    std::string conflict;
};

/// One COMPND or SOURCE specification token ("MOLECULE", "LYSOZYME").
using SpecToken = std::pair<std::string, std::string>;

struct Entity {
    std::string id;              ///< _entity.id == COMPND MOL_ID
    std::string type;            ///< polymer, non-polymer, water, branched
    std::string polymer_type;    ///< _entity_poly.type
    std::string description;     ///< _entity.pdbx_description
    std::vector<std::string> sequence;   ///< full sequence, one component id per position
    std::vector<std::string> strand_ids; ///< author chains (pdbx_strand_id)
    std::vector<std::string> subchains;  ///< label_asym_ids
    std::vector<SpecToken> compnd;       ///< COMPND tokens after MOL_ID, wwPDB order
    std::vector<SpecToken> source;       ///< SOURCE tokens after MOL_ID, wwPDB order
    /// mmCIF source row the SOURCE tokens came from: its category
    /// ("_entity_src_gen", "_entity_src_nat" or "_pdbx_entity_src_syn") and
    /// pdbx_src_id. Empty when the tokens have no source row (PDB input, or a
    /// synthetic entity without one). Only an entity's first source row is
    /// modelled; later ones pass through in Structure::extra_rows.
    std::string source_category;
    std::string source_id;
};

struct Helix {
    int serial = 0; std::string id;
    ResidueId begin, end;
    int helix_class = 1; std::string comment; int length = 0;
};

struct Strand {
    int strand = 0; ResidueId begin, end; int sense = 0;
    std::string cur_atom; ResidueId cur;   ///< registration (empty when absent)
    std::string prev_atom; ResidueId prev;
};
struct Sheet { std::string id; int num_strands = 0; std::vector<Strand> strands; };

struct ConnPartner {
    ResidueId res; std::string atom;
    std::string element;         ///< upper case; decides PDB atom-name alignment in LINK
    char alt_loc = ' '; std::string symmetry; ///< "1555"
};
struct Connection {
    std::string type;            ///< "disulf", "covale", "metalc", ...
    int serial = 0;              ///< SSBOND serial (0 for LINK)
    ConnPartner p1, p2;
    std::optional<double> distance;
};

struct CisPep {
    int serial = 0; ResidueId pep1, pep2; int model = 0; double angle = 0.0;
};

struct ModRes { std::string id_code; ResidueId res; std::string std_res, comment; };

struct Site {
    std::string id; std::string evidence, description;
    std::vector<ResidueId> residues;
};

struct AssemblyGen { std::vector<std::string> chains; std::vector<int> oper_ids; };
struct Assembly {
    std::string id;
    std::string author_unit, software_unit, software;  ///< REMARK 350 text fields
    std::vector<std::pair<std::string, double>> properties; ///< ("ABSA (A^2)", 1230.0), ...
    std::vector<AssemblyGen> gens;
};
struct Operator {
    int id = 0; Transform op; std::string type;
    /// BIOMT serial the PDB view writes when it is not \c id: serials restart
    /// per biomolecule, so one serial can name different matrices. 0 = id.
    int pdb_serial = 0;
};

struct MissingResidue { int model = 0; ResidueId res; };
struct MissingAtoms { int model = 0; ResidueId res; std::vector<std::string> atoms; };

struct Crystal {
    bool has_cell = false;
    double a = 1, b = 1, c = 1, alpha = 90, beta = 90, gamma = 90;
    std::string space_group;     ///< H-M symbol as in CRYST1
    /// Z of CRYST1; unset when the record leaves it out (Phenix), so the PDB
    /// view writes none.
    std::optional<int> z = 1;
    bool has_origx = false; Transform origx;
    bool has_scale = false; Transform scale;
    struct Ncs { int serial = 0; Transform op; bool given = false; };
    std::vector<Ncs> ncs;
};

/// One `_pdbx_poly_seq_scheme` row of an OEChem MMCIF block (spec 10.5).
struct SchemeName {
    std::string mon_id;      ///< the sequence entry at the row's label position
    std::string pdb_mon_id;  ///< the residue's name when the block was written
};

inline bool operator==(const SchemeName& a, const SchemeName& b) {
    return a.mon_id == b.mon_id && a.pdb_mon_id == b.pdb_mon_id;
}

/// (asym_id, seq_id) -> the scheme row at that label position.
using SchemeNames = std::map<std::pair<std::string, int>, SchemeName>;

struct Metadata {
    std::string id_code;         ///< 4-character PDB id, or empty
    std::string entry_id;        ///< _entry.id as given
    std::string deposition_date; ///< ISO YYYY-MM-DD, or empty
    std::string classification;
    std::string title;
    std::string keywords;
    std::vector<std::string> methods;
    std::vector<std::string> authors;   ///< mmCIF form "Last, I.N."
    std::optional<double> resolution;
    bool resolution_not_applicable = false;
    bool model_numbers_explicit = false;
    /// When set, to_pdb_records upper-cases free text (title, keywords,
    /// COMPND/SOURCE values, HETNAM, ...), the wwPDB convention for metadata
    /// that came from mmCIF; when clear, free text is written verbatim. Ids,
    /// chain ids and residue names are never changed.
    bool pdb_text_upper = false;
    /// The record had no header at all: no title, no PDB pairs and no MMCIF
    /// block, as OEChem's PDB reader gives records 2..N of a multi-model file
    /// and as docking or modelling programs write. to_oemol then attaches no
    /// title, pairs or MMCIF block, so the record does not gain a header.
    bool headerless = false;
    /// Set by from_pdb_records when the records gave a TITLE but no COMPND
    /// MOLECULE token. OEChem's PDB reader titles a record from COMPND alone,
    /// so to_oemol then gives the molecule no title until an entity has a
    /// MOLECULE token; otherwise meta.title is the fallback.
    bool pdb_title_without_molecule = false;
    /// Set when the PDB records decoded no HET record although models[0] has
    /// non-water HETATM residues (docking output): a fingerprint of those
    /// residues. to_pdb_records derives no HET record from the atoms while
    /// the residues still give this fingerprint and het_text is empty, so the
    /// file gains none until the HET family is edited. Empty otherwise.
    std::string het_absent;
    /// Set when the PDB HEADER did not re-render (non-wwPDB writers) and was
    /// decoded into classification, deposition_date and id_code/entry_id: a
    /// fingerprint of classification, date and the effective id (id_code when
    /// set, else entry_id). While those still give it, to_pdb_records emits
    /// the passthrough HEADER instead of a regenerated one. Empty otherwise.
    std::string header_verbatim;
    /// Set when the PDB records had no FORMUL record for the water residues
    /// of models[0]: a fingerprint of those residues. to_pdb_records derives
    /// no water FORMUL while the water residues still give it (water's is the
    /// one FORMUL record built from the atoms alone). Empty otherwise.
    std::string water_formul_absent;
    /// Set by from_oemol when the molecule carried no label ids (OEChem's
    /// PDB reader, a built molecule) and it derived them (from its residues,
    /// bonds and PDB pairs, and the entities its MMCIF block brought): a
    /// fingerprint of the residues and their derived label ids. to_oemol
    /// leaves EntityID, SubChainID and SequenceID as OEChem's PDB reader sets
    /// them while a model still gives this fingerprint and the molecule it
    /// builds still derives these label ids, because OEChem's PDB writer
    /// orders a chain's residues by EntityID. Any edit that changes
    /// what would be derived (residues, segments, bonds, entity data) or the
    /// label ids themselves makes it set them again. Empty otherwise.
    std::string labels_derived;
    /// The molecule title, set by from_oemol for a record with a header.
    /// to_oemol uses it as given; unset, it derives the title from the rest
    /// of the model (COMPND MOLECULE, TITLE, the entry id, or the block name
    /// of a record without PDB pairs), so an edit of those retitles the
    /// molecule only while this is unset. The mmCIF writer stores it only
    /// where that derivation would give another title.
    std::optional<std::string> molecule_title;
    /// Set by from_oemol from the MMCIF block's `_pdbx_poly_seq_scheme`
    /// (ParsedMetadata::scheme_names): the residue names the block and the
    /// SEQRES pairs were written with, by label position. SEQRES rendering
    /// uses them for residues without label_comp_id, so a residue renamed in
    /// the OEMol does not change the SEQRES the block renders (spec 10.5).
    /// No reader sets it and no writer stores it; structures_equal ignores it.
    SchemeNames scheme_names;
};

/// \name Raw values
///
/// RawCategory::rows, Structure::extra_items and Structure::extra_rows hold
/// raw values, which keep a CIF null apart from every string:
///
/// - A null is the bare one-character value RAW_UNKNOWN (`?`) or
///   RAW_INAPPLICABLE (`.`). The writer prints it bare.
/// - The literal strings "?" and "." are held quoted, as "'?'" and "'.'".
/// - Nesting rule: a literal that is a null marker inside k >= 1 pairs of
///   single quotes ("'?'", "''.''", ...) is held with one more pair ("''?''",
///   "'''.'''", ...), so it cannot be taken for the literal it encloses.
/// - Every other literal, "'abc'" and "" included, is held unchanged.
///
/// raw_from_text and text_from_raw convert between the two forms, and are
/// exact inverses over every literal string. Store a literal through
/// raw_from_text: a string stored unconverted is written as the literal it
/// encodes, so "'?'" stored as is comes back as "?". The reader fills these
/// fields with the same encoding.
///
/// CIF 1.1 cannot hold every literal: the writer refuses, with FormatError
/// naming the item, a literal in which a line after the first starts with
/// ';' (`\n`, `\r\n` and a lone `\r` all end a line), since that line would
/// end the text field, and a literal that ends with `\r`.
/// @{

constexpr const char* RAW_UNKNOWN = "?";       ///< CIF null: value unknown
constexpr const char* RAW_INAPPLICABLE = ".";  ///< CIF null: value inapplicable

/// \brief True when \p raw is a null (RAW_UNKNOWN or RAW_INAPPLICABLE).
bool raw_is_null(std::string_view raw);

/// \brief The raw value that holds the literal string \p text.
std::string raw_from_text(std::string_view text);

/// \brief The literal string the raw value \p raw holds; empty for a null,
/// so test raw_is_null first where a null and "" differ.
std::string text_from_raw(std::string_view raw);

/// @}

/// An mmCIF category kept as raw values.
struct RawCategory {
    std::string name;                          ///< "_refine"
    std::vector<std::string> items;            ///< item names without prefix
    /// Raw values (see "Raw values" above): raw_from_text of a literal, or a
    /// bare RAW_UNKNOWN / RAW_INAPPLICABLE for a null.
    std::vector<std::vector<std::string>> rows;
};

/// Items of owned-category rows whose values the model does not hold for that
/// row (unmodelled items, and modelled items the row's model object does not
/// store): category -> row key -> item -> raw value. Values follow the "Raw
/// values" rule above: raw_from_text of a literal, or a bare RAW_UNKNOWN /
/// RAW_INAPPLICABLE for a null.
///
/// A row key joins the literals of the row's key items (text_from_raw, so a
/// null is empty), in the category's key order, with `|`, after escaping each
/// `\`, `|` and `#` in a literal with a `\`: key literals `1` and `A|B` give
/// `1|A\|B`. A key item the writer regenerates (an ordinal, a generated id)
/// contributes the value the writer gives it. In categories whose ids are
/// positional (`_struct_conn`, `_struct_conf`, `_audit_author`, ...) the
/// writer renumbers rows, so the key is built the same way from the
/// element's content instead, with `#n` appended to its n-th repeat
/// (n >= 2).
using ExtraItems = std::map<std::string,
                   std::map<std::string, std::vector<std::pair<std::string, std::string>>>>;

struct Structure {
    std::string block_name;
    Metadata meta;
    Crystal crystal;
    std::vector<Model> models;
    std::vector<Component> components;
    std::vector<Entity> entities;
    std::vector<DbRef> dbrefs;
    std::vector<SeqAdv> seqadvs;
    std::vector<ModRes> modres;
    std::map<std::string, std::string> het_text; ///< "A 165 PO4" -> HET text column
    /// HET numHetAtoms of a residue where the PDB record gave another count
    /// than its atoms in models[0] (a ligand with alternate conformers counts
    /// every one of them; the molecule keeps one): het_key -> (record count,
    /// atoms the residue had when read). The writer uses the record count
    /// while the residue still has that many atoms, so an atom edit wins.
    std::map<std::string, std::pair<int, int>> het_atom_counts;
    std::vector<Helix> helices;
    std::vector<Sheet> sheets;
    std::vector<Connection> connections;
    std::vector<CisPep> cispeps;
    std::vector<Site> sites;
    std::vector<Assembly> assemblies;
    std::vector<Operator> operators;
    std::vector<MissingResidue> missing_residues;
    std::vector<MissingAtoms> missing_atoms;
    std::vector<RawCategory> extra_categories;
    ExtraItems extra_items;
    /// Rows of owned section 6.1 categories that the model cannot represent
    /// (icosahedral sub-assemblies, non-helix `_struct_conf` rows, ...), kept
    /// whole: every item, raw values, file order; one RawCategory per
    /// category. The writer appends them to that category. None of their
    /// items are in extra_items.
    std::vector<RawCategory> extra_rows;
    std::vector<std::pair<std::string, std::string>> extra_pdb_records;
    /// Position of each extra_pdb_records entry among the source records of
    /// its canonical rank (one tag, or one REMARK number), counted from 0, so
    /// to_pdb_records can put a passthrough record back between the records
    /// it regenerates for that rank. -1, or no entry, places it after them.
    std::vector<int> extra_pdb_positions;
};

/// Key used in Structure::het_text: "<chain> <seq><icode-or-empty> <name>".
std::string het_key(const ResidueId& id);

/// Field-by-field equality for tests. Coordinates compare within 0.0005 A,
/// occupancy and B within 0.005; everything else exactly. On mismatch, writes
/// the first differing path (e.g. "models[0].chains[1].residues[3].name") to
/// *why when why is not null.
bool structures_equal(const Structure& a, const Structure& b, std::string* why = nullptr);

}  // namespace structure
}  // namespace oeio
