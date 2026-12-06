# 2026-12-05: Schrodinger OEMols carry no SEQRES pairs for chain R after the second hop

After one mmCIF to OEMol to mmCIF hop, `_atom_site.label_comp_id` is written as the author name (ALA, Decision 10) while `_entity_poly_seq` keeps `ALA1`. On the next `to_oemol`, no residue maps `ALA1`, which is too long for SEQRES, so chain R gets no SEQRES pair. The mmCIF output keeps the sequences (the recorded SEQRES names match the pairs), but a PDB file OEChem writes from that OEMol has no SEQRES for chain R. 0.7.3 lost the sequences entirely there. Writing the label id instead of the author name, or recording the variant's author name across hops, would need to revisit Decision 10.

Source: [docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md](docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md), docs/hyperpowers/plans/2026-12-05-mmcif-backlog-round-5.md (final fix wave)
