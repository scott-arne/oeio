/// \file pdb_records_seq.cpp
/// \brief PDB-record codec: DBREF, DBREF1, DBREF2, SEQADV, SEQRES and MODRES.

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <vector>

#include "pdb_format.h"
#include "pdb_records_internal.h"

namespace oeio {
namespace structure {

namespace {

// --- DBREF, SEQADV, SEQRES, MODRES ------------------------------------------
//
// Every record is mapped by parsing it, regenerating it with the writer's
// format and comparing. A record the writer would not reproduce byte for byte
// (shifted columns, blank numbers, inconsistent SEQRES counts) makes its whole
// family pass through unchanged: records of one family share a canonical
// rank, so splitting a family would let the writer reorder it.

constexpr std::size_t SEQRES_PER_LINE = 13;

/// Formats with snprintf into a buffer that holds any record written here.
template <typename... Args>
std::string format_line(const char* fmt, Args... args) {
    char buffer[256];
    std::snprintf(buffer, sizeof(buffer), fmt, args...);
    return buffer;
}

int to_int(const std::string& text) { return text.empty() ? 0 : std::atoi(text.c_str()); }
long to_long(const std::string& text) { return text.empty() ? 0 : std::atol(text.c_str()); }

char char_at(const std::string& line, int column) { return col_raw(line, column, column)[0]; }

char chain_char(const std::string& chain) { return chain.empty() ? ' ' : chain[0]; }

std::string chain_at(const std::string& line, int column) { return col(line, column, column); }

std::string dbref_line(const DbRef& d) {
    return format_line("DBREF  %-4s %c %4d%c %4d%c %-6s %-8s %-12s %5ld%c %5ld%c",
                       d.id_code.c_str(), chain_char(d.chain), d.seq_begin, d.ins_begin,
                       d.seq_end, d.ins_end, d.db_name.c_str(), d.db_accession.c_str(),
                       d.db_id_code.c_str(), d.db_seq_begin, d.db_ins_begin, d.db_seq_end,
                       d.db_ins_end);
}

std::string dbref1_line(const DbRef& d) {
    std::string line = format_line("DBREF1 %-4s %c %4d%c %4d%c %-6s", d.id_code.c_str(),
                                   chain_char(d.chain), d.seq_begin, d.ins_begin, d.seq_end,
                                   d.ins_end, d.db_name.c_str());
    // Names such as UNIPROT overrun column 32; the id code stays at column 48.
    if (line.size() < 47) line.resize(47, ' ');
    return line + d.db_id_code;
}

std::string dbref2_line(const DbRef& d) {
    return format_line("DBREF2 %-4s %c     %-22s     %10ld  %10ld", d.id_code.c_str(),
                       chain_char(d.chain), d.db_accession.c_str(), d.db_seq_begin,
                       d.db_seq_end);
}

/// Fields shared by DBREF and DBREF1.
void parse_dbref_head(const std::string& line, DbRef& d) {
    d.id_code = col(line, 8, 11);
    d.chain = chain_at(line, 13);
    d.seq_begin = to_int(col(line, 15, 18));
    d.ins_begin = char_at(line, 19);
    d.seq_end = to_int(col(line, 21, 24));
    d.ins_end = char_at(line, 25);
}

/// Parses the DBREF family, or nothing when its records do not pair up.
std::optional<std::vector<DbRef>> parse_dbrefs(const std::vector<PdbRecord>& records) {
    std::vector<DbRef> out;
    for (std::size_t i = 0; i < records.size(); ++i) {
        const PdbRecord& r = records[i];
        const std::string tag = col(r.first, 1, 6);
        const std::string line = join_line(r);
        DbRef d;
        parse_dbref_head(line, d);
        if (tag == "DBREF") {
            d.db_name = col(line, 27, 32);
            d.db_accession = col(line, 34, 41);
            d.db_id_code = col(line, 43, 54);
            d.db_seq_begin = to_long(col(line, 56, 60));
            d.db_ins_begin = char_at(line, 61);
            d.db_seq_end = to_long(col(line, 63, 67));
            d.db_ins_end = char_at(line, 68);
        } else if (tag == "DBREF1" && i + 1 < records.size() && col(records[i + 1].first, 1, 6) == "DBREF2") {
            const std::string line2 = join_line(records[++i]);
            d.long_form = true;
            d.db_name = col(line, 27, 47);
            d.db_id_code = col(line, 48, 67);
            d.db_accession = col(line2, 19, 40);
            d.db_seq_begin = to_long(col(line2, 46, 55));
            d.db_seq_end = to_long(col(line2, 58, 67));
        } else {
            return std::nullopt;  // DBREF2 without a preceding DBREF1, or DBREF1 without DBREF2
        }
        out.push_back(d);
    }
    return out;
}

void render_dbrefs(const std::vector<DbRef>& dbrefs, std::vector<PdbRecord>& out) {
    for (const DbRef& d : dbrefs) {
        if (d.long_form) {
            out.push_back(split_line(dbref1_line(d)));
            out.push_back(split_line(dbref2_line(d)));
        } else {
            out.push_back(split_line(dbref_line(d)));
        }
    }
}

std::string seqadv_line(const SeqAdv& a) {
    return format_line("SEQADV %-4s %3s %c %4d%c %-4s %-9s %3s %5s %-21s", a.id_code.c_str(),
                       a.res.name.c_str(), chain_char(a.res.chain), a.res.seq_num, a.res.icode,
                       a.db_name.c_str(), a.db_accession.c_str(), a.db_res.c_str(),
                       a.db_seq ? std::to_string(*a.db_seq).c_str() : "", a.conflict.c_str());
}

std::string modres_line(const ModRes& m) {
    return format_line("MODRES %-4s %3s %c %4d%c %3s  %-41s", m.id_code.c_str(),
                       m.res.name.c_str(), chain_char(m.res.chain), m.res.seq_num, m.res.icode,
                       m.std_res.c_str(), m.comment.c_str());
}

/// Fields shared by SEQADV and MODRES: id code, residue name, chain, number.
void parse_residue_head(const std::string& line, std::string& id_code, ResidueId& res) {
    id_code = col(line, 8, 11);
    res.name = col(line, 13, 15);
    res.chain = chain_at(line, 17);
    res.seq_num = to_int(col(line, 19, 22));
    res.icode = char_at(line, 23);
}

std::vector<SeqAdv> parse_seqadvs(const std::vector<PdbRecord>& records) {
    std::vector<SeqAdv> out;
    for (const PdbRecord& r : records) {
        const std::string line = join_line(r);
        SeqAdv a;
        parse_residue_head(line, a.id_code, a.res);
        a.db_name = col(line, 25, 28);
        a.db_accession = col(line, 30, 38);
        a.db_res = col(line, 40, 42);
        const std::string db_seq = col(line, 44, 48);
        if (!db_seq.empty()) a.db_seq = to_long(db_seq);
        a.conflict = col(line, 50, 70);
        out.push_back(a);
    }
    return out;
}

void render_seqadvs(const std::vector<SeqAdv>& seqadvs, std::vector<PdbRecord>& out) {
    for (const SeqAdv& a : seqadvs) out.push_back(split_line(seqadv_line(a)));
}

std::vector<ModRes> parse_modres(const std::vector<PdbRecord>& records) {
    std::vector<ModRes> out;
    for (const PdbRecord& r : records) {
        const std::string line = join_line(r);
        ModRes m;
        parse_residue_head(line, m.id_code, m.res);
        m.std_res = col(line, 25, 27);
        m.comment = col(line, 30, 70);
        out.push_back(m);
    }
    return out;
}

void render_modres(const std::vector<ModRes>& modres, std::vector<PdbRecord>& out) {
    for (const ModRes& m : modres) out.push_back(split_line(modres_line(m)));
}

/// Appends the SEQRES block of one chain.
void emit_seqres(char chain, const std::vector<std::string>& names, std::vector<PdbRecord>& out) {
    for (std::size_t first = 0, serial = 1; first < names.size();
         first += SEQRES_PER_LINE, ++serial) {
        std::string line = format_line("SEQRES %3d %c %4d  ", static_cast<int>(serial), chain,
                                       static_cast<int>(names.size()));
        const std::size_t last = std::min(names.size(), first + SEQRES_PER_LINE);
        // wwPDB right-justifies shorter names (" DC", "  A"); longer ids are cut.
        for (std::size_t i = first; i < last; ++i) line += rjust(names[i].substr(0, 3), 3) + " ";
        out.push_back(split_line(line));
    }
}

/// One chain's SEQRES block as written: the chain id and the entities whose
/// sequences it concatenates, in order of first appearance in models[0]. Several entities share a chain
/// when label segments of one author chain are separate entities (Schrodinger
/// exports); the PDB view has a single SEQRES chain for them.
struct ChainSequence {
    std::string chain;
    std::vector<const Entity*> entities;
};

/// Chains with a sequence in writer order: entity order and strand order,
/// stably sorted by first appearance in models[0] when it holds atoms.
std::vector<ChainSequence> seqres_chain_order(const std::vector<Entity>& entities,
                                              const std::vector<Model>& models) {
    std::vector<ChainSequence> order;
    for (const Entity& e : entities) {
        if (e.sequence.empty()) continue;
        for (const std::string& chain : e.strand_ids) {
            const auto it = std::find_if(order.begin(), order.end(),
                                         [&](const ChainSequence& c) { return c.chain == chain; });
            if (it == order.end()) {
                order.push_back({chain, {&e}});
            } else if (it->entities.back() != &e) {
                it->entities.push_back(&e);
            }
        }
    }
    bool has_atoms = false;
    if (!models.empty()) {
        for (const Chain& c : models[0].chains) {
            for (const Residue& r : c.residues) has_atoms = has_atoms || !r.atoms.empty();
        }
    }
    if (!has_atoms) return order;
    const std::vector<Chain>& chains = models[0].chains;
    const auto position = [&chains](const std::string& chain) {
        const auto it = std::find_if(chains.begin(), chains.end(),
                                     [&](const Chain& c) { return c.auth_id == chain; });
        return static_cast<std::size_t>(it - chains.begin());
    };
    std::stable_sort(order.begin(), order.end(),
                     [&position](const ChainSequence& a, const ChainSequence& b) {
                         return position(a.chain) < position(b.chain);
                     });
    // Segments of one chain follow the residues: the entity whose first residue
    // comes first leads. Entities with no residue on the chain keep entity order
    // after those that have one. An author chain interrupted by another one
    // resumes in a later Chain object, so every Chain with its id counts.
    for (ChainSequence& c : order) {
        if (c.entities.size() < 2) continue;
        const auto first_residue = [&](const Entity* e) {
            std::size_t offset = 0;
            for (const Chain& chain : chains) {
                if (chain.auth_id != c.chain) continue;
                const auto it = std::find_if(chain.residues.begin(), chain.residues.end(),
                                             [&](const Residue& r) { return r.entity_id == e->id; });
                if (it != chain.residues.end()) {
                    return offset + static_cast<std::size_t>(it - chain.residues.begin());
                }
                offset += chain.residues.size();
            }
            return std::string::npos;
        };
        std::stable_sort(c.entities.begin(), c.entities.end(),
                         [&first_residue](const Entity* a, const Entity* b) {
                             return first_residue(a) < first_residue(b);
                         });
    }
    return order;
}

/// SEQRES names a residue by its author name, so a label component variant
/// (Schrodinger's "ALA1") maps to the author name its residues in models[0]
/// carry; any other id is written as is. from_oemol renders the block's
/// records to decide whether pass 2 runs before residues carry
/// label_comp_id. The names \p recorded (the OEChem block's
/// `_oeio_seqres_names`) are those the molecule's SEQRES pairs were rendered
/// with, so when there are any, residues without label_comp_id take exactly
/// those and nothing is inferred from them: a residue renamed in the OEMol
/// then changes nothing, and an edited pair still differs (spec 10.5).
/// Without recorded names (a block written by 0.7.3 or earlier), a residue
/// without label_comp_id maps the entry of its entity's sequence at its label
/// position instead; only entries longer than three characters, which SEQRES
/// cannot hold, are mapped that way, so a residue renamed after reading still
/// reads as an edit (spec 10.4).
std::map<std::string, std::string> author_names(const std::vector<Model>& models,
                                                const std::vector<Entity>& entities,
                                                const std::map<std::string, std::string>& recorded) {
    std::map<std::string, std::string> names;
    if (models.empty()) return names;
    std::map<std::string, const Entity*> by_id;
    for (const Entity& e : entities) by_id.emplace(e.id, &e);
    for (const Chain& c : models[0].chains) {
        for (const Residue& r : c.residues) {
            if (!r.label_comp_id.empty()) {
                if (r.label_comp_id != r.name) names.emplace(r.label_comp_id, r.name);
                continue;
            }
            if (!recorded.empty() || r.entity_id.empty() || !r.label_seq_id) continue;
            const auto e = by_id.find(r.entity_id);
            if (e == by_id.end()) continue;
            const std::vector<std::string>& sequence = e->second->sequence;
            const int n = *r.label_seq_id;
            if (n < 1 || n > static_cast<int>(sequence.size())) continue;
            const std::string& id = sequence[static_cast<std::size_t>(n - 1)];
            if (id.size() > 3 && id != r.name) names.emplace(id, r.name);
        }
    }
    // After the residues, so a labelled residue's mapping wins a conflict.
    for (const auto& [id, name] : recorded) {
        if (name != id) names.emplace(id, name);
    }
    return names;
}

/// One chain's parsed SEQRES block.
struct SeqresBlock {
    std::string chain;
    std::vector<std::string> names;
};

/// Groups SEQRES records into per-chain blocks, or nothing when a chain is
/// split over two blocks (the writer gives each chain one).
std::optional<std::vector<SeqresBlock>> parse_seqres(const std::vector<PdbRecord>& records) {
    std::vector<SeqresBlock> blocks;
    std::size_t i = 0;
    while (i < records.size()) {
        SeqresBlock block;
        block.chain = chain_at(join_line(records[i]), 12);
        std::size_t j = i;
        for (; j < records.size(); ++j) {
            const std::string line = join_line(records[j]);
            if (chain_at(line, 12) != block.chain) break;
            for (int k = 0; k < static_cast<int>(SEQRES_PER_LINE); ++k) {
                const std::string name = col(line, 20 + 4 * k, 22 + 4 * k);
                if (name.empty()) break;
                block.names.push_back(name);
            }
        }
        for (const SeqresBlock& seen : blocks) {
            if (seen.chain == block.chain) return std::nullopt;
        }
        blocks.push_back(std::move(block));
        i = j;
    }
    return blocks;
}

/// Next entity id after the numeric ids in \p entities.
std::string next_entity_id(const std::vector<Entity>& entities) {
    long highest = 0;
    for (const Entity& e : entities) {
        const bool numeric = !e.id.empty() && std::all_of(e.id.begin(), e.id.end(), [](char c) {
            return std::isdigit(static_cast<unsigned char>(c)) != 0;
        });
        if (numeric) highest = std::max(highest, std::atol(e.id.c_str()));
    }
    return std::to_string(highest + 1);
}

/// \p ids under their SEQRES (author) names.
std::vector<std::string> mapped_names(const std::vector<std::string>& ids,
                                      const std::map<std::string, std::string>& names) {
    std::vector<std::string> out;
    out.reserve(ids.size());
    for (const std::string& id : ids) {
        const auto it = names.find(id);
        out.push_back(it == names.end() ? id : it->second);
    }
    return out;
}

/// A SEQRES chain several entities list (\p owners, indexes of entities that
/// existed before SEQRES) is accepted when its names equal the owners' hinted
/// sequences concatenated in the order the writer renders them, each mapped
/// to its author name; each owner then takes its hinted sequence, variant ids
/// included. Anything else is an edit nothing can split without guessing.
bool split_shared_chain(const SeqresBlock& b, const std::vector<std::size_t>& owners,
                        const std::vector<Model>& models, const SequenceHints& hints,
                        const std::map<std::string, std::string>& recorded, std::vector<Entity>& entities,
                        std::vector<bool>& assigned) {
    std::vector<Entity> hinted = entities;
    for (const std::size_t i : owners) {
        if (i >= assigned.size()) return false;
        const auto h = hints.find(entities[i].id);
        if (h == hints.end() || h->second.empty()) return false;
        hinted[i].sequence = h->second;
    }
    const std::map<std::string, std::string> names = author_names(models, hinted, recorded);
    // An owner an earlier single-owner chain already gave a sequence (its
    // author names) must name the same residues as its hint, whichever chain
    // SEQRES listed first.
    for (const std::size_t i : owners) {
        if (assigned[i] && entities[i].sequence != hinted[i].sequence &&
            entities[i].sequence != mapped_names(hinted[i].sequence, names))
            return false;
    }
    std::vector<std::string> expected;
    for (const ChainSequence& c : seqres_chain_order(hinted, models)) {
        if (c.chain != b.chain) continue;
        for (const Entity* e : c.entities) {
            const std::vector<std::string> part = mapped_names(e->sequence, names);
            expected.insert(expected.end(), part.begin(), part.end());
        }
    }
    if (expected != b.names) return false;
    for (const std::size_t i : owners) {
        entities[i].sequence = hints.at(entities[i].id);
        assigned[i] = true;
    }
    return true;
}

/// The hinted sequence of \p owner, the one entity listing \p b's chain,
/// when \p b's names equal it under the names split_shared_chain uses: the
/// chain's SEQRES is unedited, so the entity keeps its label ids (spec 10.6).
/// Nothing otherwise, and the block's names are taken as before.
std::optional<std::vector<std::string>> unedited_hint(const SeqresBlock& b, std::size_t owner,
                                                      const std::vector<Model>& models,
                                                      const SequenceHints& hints,
                                                      const std::map<std::string, std::string>& recorded,
                                                      const std::vector<Entity>& entities) {
    const auto h = hints.find(entities[owner].id);
    if (h == hints.end() || h->second.empty()) return std::nullopt;
    std::vector<Entity> hinted = entities;
    hinted[owner].sequence = h->second;
    if (mapped_names(h->second, author_names(models, hinted, recorded)) != b.names) return std::nullopt;
    return h->second;
}

/// Assigns each block's sequence to an entity in \p entities.
///
/// Chains already listed by an entity (COMPND CHAIN) keep that entity; when no
/// entity lists any chain, identical sequences share a new entity. Returns
/// false for anything that would make the writer emit different SEQRES.
bool assign_sequences(const std::vector<SeqresBlock>& blocks, const std::vector<Model>& models,
                      std::vector<Entity>& entities, const SequenceHints& hints,
                      const std::map<std::string, std::string>& recorded) {
    const std::size_t existing = entities.size();
    const bool chains_assigned = std::any_of(entities.begin(), entities.end(),
        [](const Entity& e) { return !e.strand_ids.empty(); });
    std::vector<bool> assigned(existing, false);
    for (const SeqresBlock& b : blocks) {
        std::vector<std::size_t> owners;
        for (std::size_t i = 0; i < entities.size(); ++i) {
            const auto& chains = entities[i].strand_ids;
            if (std::find(chains.begin(), chains.end(), b.chain) != chains.end()) owners.push_back(i);
        }
        if (owners.size() > 1) {
            // A chain several entities list: only an unedited SEQRES can be split.
            if (!split_shared_chain(b, owners, models, hints, recorded, entities, assigned)) return false;
            continue;
        }
        const std::size_t owner = owners.empty() ? entities.size() : owners.front();
        if (owner < existing) {
            if (assigned[owner] && entities[owner].sequence != b.names) {
                // The owner's sequence came from a shared chain with its
                // variant ids; this chain must name the same residues.
                if (mapped_names(entities[owner].sequence, author_names(models, entities, recorded)) != b.names)
                    return false;
            } else {
                entities[owner].sequence =
                    unedited_hint(b, owner, models, hints, recorded, entities).value_or(b.names);
            }
            assigned[owner] = true;
        } else if (owner != entities.size()) {
            entities[owner].sequence = b.names;  // entity created for an earlier chain
        } else if (chains_assigned) {
            return false;  // a chain the COMPND CHAIN lists do not mention
        } else {
            auto same = std::find_if(entities.begin() + static_cast<std::ptrdiff_t>(existing),
                                     entities.end(),
                                     [&](const Entity& e) { return e.sequence == b.names; });
            if (same == entities.end()) {
                Entity e;
                e.id = next_entity_id(entities);
                e.type = "polymer";
                e.sequence = b.names;
                entities.push_back(e);
                same = entities.end() - 1;
            }
            same->strand_ids.push_back(b.chain);
        }
    }
    // Every chain of a sequenced entity gets a block, so each must have been read.
    std::set<std::string> read_chains;
    for (const SeqresBlock& b : blocks) read_chains.insert(b.chain);
    for (const Entity& e : entities) {
        if (e.sequence.empty()) continue;
        for (const std::string& chain : e.strand_ids) {
            if (read_chains.count(chain) == 0) return false;
        }
    }
    const std::vector<ChainSequence> order = seqres_chain_order(entities, models);
    if (order.size() != blocks.size()) return false;
    for (std::size_t i = 0; i < blocks.size(); ++i) {
        if (order[i].chain != blocks[i].chain) return false;
    }
    return true;
}

/// The SEQRES blocks of every sequenced chain. A chain whose id or component
/// ids do not fit SEQRES columns (multi-character chains, ids longer than
/// three characters from mmCIF) gets no block: cutting them would write
/// another sequence, and the mmCIF categories keep it.
void render_seqres(const std::vector<Entity>& entities, const std::vector<Model>& models,
                   const std::map<std::string, std::string>& recorded, std::vector<PdbRecord>& out) {
    const std::map<std::string, std::string> names = author_names(models, entities, recorded);
    for (const ChainSequence& c : seqres_chain_order(entities, models)) {
        std::vector<std::string> sequence;
        for (const Entity* e : c.entities) {
            const std::vector<std::string> part = mapped_names(e->sequence, names);
            sequence.insert(sequence.end(), part.begin(), part.end());
        }
        const bool fits = c.chain.size() <= 1 && std::all_of(sequence.begin(), sequence.end(), [](const std::string& n) {
                              return n.size() <= 3;
                          });
        if (fits) emit_seqres(chain_char(c.chain), sequence, out);
    }
}

}  // namespace

std::map<std::string, std::string> seqres_names(const Structure& s) {
    const std::map<std::string, std::string> names = author_names(s.models, s.entities, s.meta.seqres_names);
    std::map<std::string, std::string> out;
    for (const Entity& e : s.entities) {
        for (const std::string& id : e.sequence) {
            const auto it = names.find(id);
            out.emplace(id, it == names.end() ? id : it->second);
        }
    }
    return out;
}

void write_seq(const Structure& s, std::vector<PdbRecord>& out) {
    render_dbrefs(s.dbrefs, out);
    std::vector<SeqAdv> seqadvs = s.seqadvs;
    for (SeqAdv& a : seqadvs) a.conflict = pdb_free_text(s.meta, a.conflict);
    render_seqadvs(seqadvs, out);
    render_seqres(s.entities, s.models, s.meta.seqres_names, out);
    std::vector<ModRes> modres = s.modres;
    for (ModRes& m : modres) m.comment = pdb_free_text(s.meta, m.comment);
    render_modres(modres, out);
}

void read_seq(const std::vector<PdbRecord>& records, Structure& s, const SequenceHints& hints) {
    s.dbrefs.clear();
    s.seqadvs.clear();
    s.modres.clear();
    // Sequences come only from SEQRES, so stale ones must not be written back.
    for (Entity& e : s.entities) e.sequence.clear();

    // Records of one sub-family share a canonical rank, so each passes
    // through whole: splitting one would let the writer reorder it.
    std::vector<PdbRecord> dbref, seqadv, seqres, modres;
    for (const PdbRecord& r : records) {
        const std::string tag = col(r.first, 1, 6);
        if (tag == "SEQADV") {
            seqadv.push_back(r);
        } else if (tag == "SEQRES") {
            seqres.push_back(r);
        } else if (tag == "MODRES") {
            modres.push_back(r);
        } else {
            dbref.push_back(r);
        }
    }
    if (!dbref.empty()) map_or_pass(dbref, parse_dbrefs, render_dbrefs, s.dbrefs, s);
    if (!seqadv.empty()) map_or_pass(seqadv, parse_seqadvs, render_seqadvs, s.seqadvs, s);
    if (!seqres.empty()) {
        // One decode and reproduce check under the given names, without
        // touching s: map_or_pass would record a pass-through on failure.
        const auto attempt = [&s, &seqres](const std::map<std::string, std::string>& names,
                                           const SequenceHints& with_hints)
            -> std::optional<std::vector<Entity>> {
            std::vector<Entity> entities = s.entities;
            const std::optional<std::vector<SeqresBlock>> blocks = parse_seqres(seqres);
            if (!blocks || !assign_sequences(*blocks, s.models, entities, with_hints, names)) return std::nullopt;
            std::vector<PdbRecord> rendered;
            render_seqres(entities, s.models, names, rendered);
            if (!reproduces(seqres, rendered)) return std::nullopt;
            return entities;
        };
        std::optional<std::vector<Entity>> decoded = attempt(s.meta.seqres_names, hints);
        if (!decoded && !s.meta.seqres_names.empty()) {
            // An edit the recorded names cannot reproduce (a recorded label id
            // written literally): read the group as its records alone say,
            // without the block's sequences either, since the 10.4 inference
            // would map a hinted variant to a renamed residue and mask a pair
            // edit made alike; drop the names so later renders agree (spec 10.6).
            decoded = attempt({}, SequenceHints{});
            if (decoded) s.meta.seqres_names.clear();
        }
        if (decoded) {
            s.entities = std::move(*decoded);
        } else {
            s.extra_pdb_records.insert(s.extra_pdb_records.end(), seqres.begin(), seqres.end());
        }
    }
    if (!modres.empty()) map_or_pass(modres, parse_modres, render_modres, s.modres, s);
}

}  // namespace structure
}  // namespace oeio
