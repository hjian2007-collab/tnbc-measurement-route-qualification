# v1.1 release preparation (not yet published)

The current GPB manuscript uses MRQ-F3-2, an independently reconstructed raw-cell benchmark. The earlier v1.0 archive remains historical (DOI: 10.5281/zenodo.23939311).

The locally prepared archive MRQ_CodeArchive_v1.1.zip contains the locked MRQ-F3-2 generator and outputs, recovered Phase 3 simulation, independently reconstructed clinical and longitudinal scripts, intermediate measurement checks, and audit logs. The integration independently replayed 86,400,000 cell draws, 72,000 pseudobulk sums, 1,800 regressions, and 900 primary route calls. Current primary counts: 587/600 pure correct; 281/300 mixed unresolved. Full individual-cell input is excluded from the public bundle; reconstruction from freshly downloaded full GEO files remains unverified.

Archive SHA-256: `7d9229a3ad5b5144c8cae5e0fdcb298a1dff05de5eeb734761103e427c251b28`.

Before creating the v1.1 release, commit the actual verified archive (or its extracted contents), check the source snapshot, confirm redistribution terms and update citation metadata. Do not tag this preparation-only commit as v1.1. No new DOI is claimed.
