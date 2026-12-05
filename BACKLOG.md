# 2026-12-04: Label-id gate turns the strand fixes off for any unlabelled residue

`from_oemol` applies the moved-entity strand rule and the pass-2 SEQRES seeding only when every residue of models[0] carries label ids (`all_labelled` in `src/structure/oemol_from.cpp`). The risk the gate guards against concerns polymer residues only: without label ids, `atom_chains` cannot tell which polymer entity a residue belongs to. An mmCIF protein with a docked ligand that has no entity id therefore loses both fixes and falls back to the 0.7.2 behaviour. Gating on unlabelled polymer-kind residues would keep the fixes for such molecules; it needs its own tests.

Source: [docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md](docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md), docs/hyperpowers/plans/2026-12-04-mmcif-backlog-round-3.md (final review)

# 2026-12-04: Strand snapshot and restore_family disagree on "unsequenced"

`restore_family` decides whether to apply the strand rule from the block's sequence, while the snapshot around `assign_label_ids` in `from_oemol` checks the entity's sequence after pass 2. When a caller adds SEQRES pairs for a recorded unsequenced entity, the rule runs in pass 2 but the snapshot skips the entity, so `note_entity` can re-add a chain the rule left out (an entity listed on A with its atoms on unlisted chain B gains B). Key both on the same test and add a test.

Source: [docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md](docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md), docs/hyperpowers/plans/2026-12-04-mmcif-backlog-round-3.md (Task 2 review)
