# 2026-12-03: COMPND values containing "; TOKEN:"

When the first SYNONYM name or a MOLECULE value contains text such as `; EC:`, or the last SYNONYM name ends in `;`, the COMPND parse splits the value at that text, so it does not survive from_oemol's PDB-pair pass (pass 2). This predates the backlog round.

Source: [docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md](docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md), docs/hyperpowers/plans/2026-12-03-mmcif-backlog-round.md (Task 2)

# 2026-12-03: Stale entry id after a re-rendered HEADER edit

A HEADER that re-renders as a wwPDB HEADER (the `map_or_pass` branch) keeps the `_entry.id` held from the MMCIF block. Editing the idCode pair of an mmCIF-origin molecule therefore still writes the old `_entry.id`. The loose-HEADER branch no longer has this problem; the re-rendered branch is untested. This predates the backlog round.

Source: [docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md](docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md), docs/hyperpowers/plans/2026-12-03-mmcif-backlog-round.md (Task 1)

# 2026-12-03: Branch-scheme pdb_* matching in auth-convention sources

`regenerate_branch_scheme` matches every residue by its `pdb_*` values before it tries `auth_*`. A source that puts coordinate values in `auth_*` and label values in `pdb_*`, has a label asym equal to the author chain, and has author numbers offset from `num` can have one residue take another's row. An unedited rewrite then swaps rows. wwPDB entries are not affected.

Source: [docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md](docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md), docs/hyperpowers/plans/2026-12-03-mmcif-backlog-round.md (Task 5)

# 2026-12-03: LINK partner element for atoms only a later model has

The writer's lookup for the `_oeio_conn_element` partner element differs from the reader's ModelIndex for atoms that exist only in a later model, so the element of such a partner may not round-trip. Untested.

Source: [docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md](docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md), docs/hyperpowers/plans/2026-12-03-mmcif-backlog-round.md (Task 1)

# 2026-12-03: Branch-scheme "never inherits" wording overstates the rule

Spec 10.1, spec 7.2 and CHANGELOG.md say a glycan residue never takes another residue's `auth_*`. `regenerate_branch_scheme` still pairs rows by component, in order, when a whole subchain reads as renumbered: a glycan deleted and re-added with the same components in order, or a renumber combined with a same-component swap. There the depositor's `auth_*` can land on the wrong residue (`pdb_*` stays correct). Scope the wording to subchains that are not read as renumbered, and record the remaining ambiguity as a known limit.

Source: [docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md](docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md), docs/hyperpowers/plans/2026-12-03-mmcif-backlog-round.md (final review, commit 2f9953d)

# 2026-12-03: Partial glycan renumbering drops depositor auth_*

Component-only matching applies only when a whole glycan subchain was renumbered. A partial renumber (some residues keep their numbers, or residues are also added, removed or reordered) writes fresh rows for the renumbered residues, so their depositor `auth_*` values (for example 1A14's `N ... 200`) are replaced by the new author values; `pdb_*` stay correct. The scheme data alone cannot tell this from delete-plus-add. Decide whether that trade-off stands, state it in spec 7.2, and add a test that pins it.

Source: [docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md](docs/hyperpowers/specs/2026-11-30-mmcif-structure-io-design.md), docs/hyperpowers/plans/2026-12-03-mmcif-backlog-round.md (final review, commit 2f9953d)
