# 2026-12-03: Atomless tokenless polymer entity could share a chain after pass 2

Untested and unreproduced. Take a polymer entity with no typed COMPND tokens and no atoms, where no other entity has strand ids when SEQRES is parsed. `assign_sequences` (`src/structure/pdb_records_seq.cpp`, around the new-entity branch) could create a new entity for its SEQRES chain, while `restore_family` gives the original entity the block's strand list, so two entities might claim one chain. Write a test that confirms or rules it out, and fix it if it reproduces.

Source: [docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md](docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md), docs/hyperpowers/plans/2026-12-03-mmcif-backlog-round-2.md (final fix wave 2 re-review, commit 823fa90)

