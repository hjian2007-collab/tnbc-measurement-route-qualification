# TNBC Measurement Route Qualification (MRQ) · v1.1

Public code and audit archive for *Measurement route qualification resolves biological identity of transcriptomic biomarkers*, prepared for **Genomics, Proteomics & Bioinformatics** (GPB).

## Scope of this distribution

The public ZIP and the repository's `v1.1/` directory contain the same 143 files. The workbook `Supplementary_Data_GPB_6.xlsx` is supplied separately in the manuscript's Supplementary Data. All analysis programs, frozen configuration files, audit outputs and simulated counts are unchanged. The public distribution updates the README, release notes and file manifest. Run `python verify_archive.py` from this directory to verify the 142 files listed in `SHA256SUMS` without running the analyses.

MRQ-F3-2 supersedes the historical raw-cell benchmark for Figure 3, Supplementary Figures 9–10 and Supplementary Tables S13–S16. It recovered 587/600 pure routes with no opposite-route calls and left 281/300 mixed simulations unresolved. The protocol was independently reconstructed retrospectively. The 23-signature registry, decision thresholds and tie-handling rules used for the submitted analysis have been preserved. See [raw_cell/README.md](raw_cell/README.md) for the design and provenance.

[GitHub release v1.1](https://github.com/hjian2007-collab/tnbc-measurement-route-qualification/releases/tag/v1.1) · [Repository](https://github.com/hjian2007-collab/tnbc-measurement-route-qualification) · [Historical Zenodo v1.0](https://doi.org/10.5281/zenodo.23939311). The v1.0 record predates MRQ-F3-2 and must not be used for these panels.

## Reproduction scope
- `raw_cell/`: locked MRQ-F3-2 generator, source and stress challenges, all distributed simulated counts and replicate results, figure generation, and independent checks. This integration independently replayed all 86,400,000 primary cell draws (72,000 samples), 1,800 primary regressions and 900 decisions using the authors' retained derived cell array. All 55 distributed file hashes matched before and after these checks. The separate 4,380 stress and 9,000 resplit calls and 300 source correlations were independently reclassified/recomputed from saved outputs. The full stress/resplit raw-cell generator was not independently rerun during this integration. The derived individual-cell array is intentionally excluded from this public bundle. Obtain original GEO files and follow `raw_cell/README.md` and `build_input.py`; rebuilding from a freshly downloaded full GEO dataset has not been verified. Simulated pseudobulk counts are included.
- `semi_synthetic/`: exact recovered original Phase 3 script and outputs; `scripts/phase3_portable.py` is a path-portable adaptation. Three output CSVs reproduced; 39 summary metrics, 15 generic and 45 interaction proxy rows checked.
- `scripts/reconstruct_clinical.py` and `scripts/reconstruct_neotrip_longitudinal.py`: independent reconstructions from deposited processed expression, preserved cohort manifests, frozen registry, and marker sets. Not original historical scripts. The integration refitted 230 converged GLMs and passed 43 comparison groups. The NeoTRIP paired scoring and contrasts were recalculated (150 pairs). Input gene-level expression must be obtained from GEO; expected input filenames and hashes in `audit/input_provenance_sha256.csv`.
- `scripts/recompute_measurement_outputs.py`: source correlations, abundance-state transfer, patient-level positive control, Bassez BH correction and PCA recomputation from historical intermediate workbooks; not a full single-cell preprocessing pipeline. Historical held-out code has missing dependencies; Bassez patient-level AUC/bootstrap and some longitudinal analyses are not end-to-end rerunnable from this archive. See `audit/reproducibility_matrix.csv`.

## Commands (from archive root; Python without -O)
```sh
python -m pip install -r requirements-audit.txt
python verify_archive.py
(cd raw_cell && python -B verify_release.py && python -B code/check.py)
python scripts/phase3_portable.py --out rerun/phase3
python scripts/compare_phase3.py --historical semi_synthetic/historical_original --recomputed rerun/phase3
python scripts/recompute_measurement_outputs.py --source measurement/source_data --out rerun/measurement
python scripts/reconstruct_clinical.py --inputs inputs --expression-dir /path/to/geo_expression --archive . --out rerun/clinical
python scripts/reconstruct_neotrip_longitudinal.py --inputs inputs --expression-dir /path/to/geo_expression --out rerun/longitudinal
```

For Fig.3 full sampling and figures, follow `raw_cell/README.md` with its own pinned environment. The public archive checks use the exact locked output manifests; regenerate in a copy or separate working directory. Float formatting and figure output can vary across Python and library versions. `requirements-audit.txt` documents this integration's versions; `raw_cell/requirements*.txt` preserve the authors' original locked versions. `verify_archive.py` checks distributed file hashes, not all computational steps.

## Data provenance and redistribution
Original public datasets: GEO GSE246613, GSE176078, GSE169246, GSE161529, GSE319641 and GSE194040; Bassez publication resources. `inputs/` and `measurement/source_data/` contain de-identified derived analytical inputs and historical source tables; no new participant data were collected. The full original GEO expression matrices and individual-cell derived array are not included. Third-party data and marker sets retain their original terms and attribution; MIT applies to the authors' original software, not to third-party source data. Consult the original sources for terms governing reuse. The clinical cohort manifests were assembled from publicly deposited study resources.

No changes to any current manuscript statistics, figures, or frozen assignments were made in this integration. `audit/current/` contains actual rerun outputs and logs. The historical governance boundary is retained: six-module feasibility screen before registry freeze; retrospective outcome-blind hierarchy; no downstream outcome-driven rerouting.
