# 2026-12-05: A SEQRES edit that writes a recorded label id literally passes the chain through

On a chain whose `_oeio_seqres_names` map a three-character label id to another name (label `HIS`, author HIE), editing a SEQRES pair in the OEMol to write the label id literally (`HIE GLY` to `HIE HIS`) makes pass 2 parse the entity as [HIE, HIS], which renders as `HIE HIE` under the recorded names, so `map_or_pass` passes the chain through as SEQRES text and its `_entity_poly_seq` is dropped. 0.7.3 kept the edited sequence. The edit itself survives as text. Parsing in pass 2 would need to tell a literal label id from an author name; it needs its own design and tests.

Source: [docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md](docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md), docs/hyperpowers/plans/2026-12-05-mmcif-backlog-round-5.md (final fix-wave re-review)

# 2026-12-05: Schrodinger OEMols carry no SEQRES pairs for chain R after the second hop

After one mmCIF to OEMol to mmCIF hop, `_atom_site.label_comp_id` is written as the author name (ALA, Decision 10) while `_entity_poly_seq` keeps `ALA1`. On the next `to_oemol`, no residue maps `ALA1`, which is too long for SEQRES, so chain R gets no SEQRES pair. The mmCIF output keeps the sequences (the recorded SEQRES names match the pairs), but a PDB file OEChem writes from that OEMol has no SEQRES for chain R. 0.7.3 lost the sequences entirely there. Writing the label id instead of the author name, or recording the variant's author name across hops, would need to revisit Decision 10.

Source: [docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md](docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md), docs/hyperpowers/plans/2026-12-05-mmcif-backlog-round-5.md (final fix wave)

# 2026-12-05: Pass 2 replaces a single-owner chain's label variants with author names

When an unrelated PDB-pair edit forces pass 2, `assign_sequences` gives an entity with its own SEQRES chain the SEQRES names (`entities[owner].sequence = b.names` in `src/structure/pdb_records_seq.cpp`), so a label variant comes back as its author name (HIS becomes HIE, `ALA1` becomes ALA). 0.7.2 and 0.7.3 did the same, and 0.7.3 did it even without an edit. Round 4 applied the block's sequences (hints) in pass 2 only to chains shared by several entities; extending its exact unedited-match rule to single-owner chains would keep the label ids. It needs its own tests.

Source: [docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md](docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md), docs/hyperpowers/plans/2026-12-05-mmcif-backlog-round-5.md (Codex final gate)
