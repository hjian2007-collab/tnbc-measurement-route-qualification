# TNBC Measurement Route Qualification v1.1

Companion to *Measurement route qualification resolves biological identity of transcriptomic biomarkers*.

- MRQ-F3-2 replaces the historical raw-cell benchmark for Figure 3, Supplementary Figures 9–10 and Tables S13–S16. It recovered 587/600 pure routes without opposite-route calls and left 281/300 mixed simulations unresolved.
- The release includes the reconstructed simulation protocol, figure and verification programs, the recovered Phase 3 simulation and portable runner, clinical and longitudinal reconstructions, and provenance and audit records.
- The frozen 23-signature registry, outcome-blind routing decisions and locked numerical rules were preserved. The original full expression matrices and derived individual-cell array are excluded. A fresh full GEO rebuild was not independently verified.
- The article's supplementary workbook is distributed separately in Supplementary Data 6. All 22 Python scripts, the locked configurations and all retained outputs are byte-identical to the analysis archive. The README, release notes and manifest reflect this public distribution.

Use the `v1.1/` directory in a repository snapshot or the root of `MRQ_CodeArchive_v1.1_Public_1.zip`. Run `python verify_archive.py` to verify the 142 listed files. The complete scope and remaining limitations are documented in the README and `audit/reproducibility_matrix.csv`.
