# 2026-12-03: Tokenless entity moved between two listed chains gets both back

On pass 2, an entity with no typed COMPND tokens gets the block's strand ids back while pass 2's derived chains are a subset of them (`restore_family` in `src/structure/oemol_from.cpp`). An unsequenced entity listed on A,C with its atoms on A, whose atoms the caller moves to C while editing some other PDB pair, therefore gets A,C back and A is written as an atomless strand. Before the second backlog round it came out as C. Telling this apart from an unedited entity needs the block's original atom chains, which the restore does not carry; pass them in, or compare against them, and add a test.

Source: [docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md](docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md), docs/hyperpowers/plans/2026-12-03-mmcif-backlog-round-2.md (final fix wave 2 re-review, commit 823fa90)

# 2026-12-03: Atomless tokenless polymer entity could share a chain after pass 2

Untested and unreproduced. Take a polymer entity with no typed COMPND tokens and no atoms, where no other entity has strand ids when SEQRES is parsed. `assign_sequences` (`src/structure/pdb_records_seq.cpp`, around the new-entity branch) could create a new entity for its SEQRES chain, while `restore_family` gives the original entity the block's strand list, so two entities might claim one chain. Write a test that confirms or rules it out, and fix it if it reproduces.

Source: [docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md](docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md), docs/hyperpowers/plans/2026-12-03-mmcif-backlog-round-2.md (final fix wave 2 re-review, commit 823fa90)

# 2026-12-03: restore_family summary comment overstates the strand-id restore

The doc comment above `restore_family` in `src/structure/oemol_from.cpp` still lists the polymer strand ids among the values always restored. Since commit 823fa90 an entity without COMPND tokens gets them back only while pass 2's derived strand ids agree with the block's; the inline comment in the function states this correctly. Bring the summary in line.

Source: [docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md](docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md), docs/hyperpowers/plans/2026-12-03-mmcif-backlog-round-2.md (final review re-run at aa64e23)

# 2026-12-04: concurrency group for the wheel workflow

`.github/workflows/build-wheels.yml` has no `concurrency` block. A release pushes master and a `v*` tag together, so the Windows wheel job runs twice for the same commit, and repeated master pushes each start their own credential-holding Windows build. A concurrency group keyed on the ref would cancel the superseded runs. Cost only; no correctness effect.

Source: [docs/hyperpowers/specs/2026-12-03-static-link-molecule-handoff-design.md](docs/hyperpowers/specs/2026-12-03-static-link-molecule-handoff-design.md), docs/hyperpowers/plans/2026-12-03-static-link-molecule-handoff.md (Task 5 review)
