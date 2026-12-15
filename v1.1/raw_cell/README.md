# MRQ-F3-2 | GSE246613 raw-cell benchmark

This revised analysis supports Figure 3, Supplementary Figures 9 and 10 and Supplementary Tables S13–S16. The numerical design was fixed on 15 December 2026 following exploratory reconstruction. It supersedes the old raw-cell benchmark for these panels. The original historical generator could not be established. The registry and MRQ decision thresholds were retained. This was a retrospective reconstruction without prospective registration.

## Run the analyses

Use a new working directory. Reference environment is Python 3.12.16 on Linux x86-64. The numbered random streams use NumPy 2.3.5 PCG64. Keep assertions enabled. If the results directory is present, run.py moves it to previous_1, previous_2, etc. The simulated data require no outcome variables.

To check existing simulated counts, rerun the summaries and regenerate the three figures from the deposited results, without access to the individual cells, run

```bash
python -m pip install -r requirements-figures.txt
python -B code/check.py
python -B code/summarize.py
python -B code/figures.py
```

To resample the original cells, first prepare data/baseline.npz if absent. The authors' local copy includes this derived array. The public supplement omits it. For a numerical rerun only, install requirements.txt and run python -B run.py. To include the figures use

```bash
python -m pip install -r requirements-figures.txt
python -B run.py --figures
python -B verify_release.py
```

verify_release.py checks the distributed reference SHA-256 digests of the numerical output files. CPU libraries or numerical software versions may affect last decimal places in floating-point CSVs. Inspect the individual diagnostics if hashes change. The raw counts and call counts should agree for the locked inputs and environment. The verification manifest is independent of the historical v1.0 archive.

## Build the cell array

Obtain the two original matrices for [GSE246613](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246613) and decompress them into one folder using the original names GSE246613_PembroRT_immune_R100_final.h5ad and GSE246613_PembroRT_non_immune_cells.h5ad. Use the published cell order. The builder uses immune X and nonimmune raw/X. It reads baseline annotations, cell order, transcriptome library sizes and the 174 genes in data/panel.txt. It validates the four resulting arrays against data/provenance.json before writing.

```bash
python -m pip install -r requirements-prepare.txt
python -B build_input.py /path/to/decompressed_GSE246613
```

The actual rerun started from the archived GSE246613 174-gene subsets and the matched nonimmune raw-count repair. To use that entry point, put the five non-registry files listed in data/provenance.json in one folder and run

```bash
python -B build_input.py /path/to/archived_subsets --subsets
```

The original extraction in code/prepare.py read the supplied compact files and registry membership. build_input.py independently reproduced the four arrays from the same compact inputs. The public H5AD layout was also tested with the corresponding raw counts placed in X and raw/X in a local test fixture. A fresh download of the complete GEO files was not used in this rerun. The manifest contains the exact original local filenames, including copy suffixes. build_input.py accepts matching names with or without those suffixes. The data hashes are calculated on contiguous array bytes in the original cell order.

## Parameter and decision record

* design.json is the fixed machine-readable specification. LOCK.sha256 covers the numerical generator, source and stress tests, additional splits, original preparation and independent checks. The summary, input adapter, boundary audit and figure code are downstream utilities. They do not change the locked model or its seeds.
* Shared sample identifiers define tracks. Patient03T1 and Patient03T2 are two tracks kept in the same half. The 34 labels are split into two sets of 17. At baseline, 104,660 immune plus 47,765 matched nonimmune cells give 152,425 matched cells. Among them 139,772 are retained for the six sources. T cells, myeloid cells and fibroblasts are the three targets in that order. Only epithelial cells annotated as cancer cells contribute to the cancer source.
* Within an eligible lineage and subset, log2(1 + 10^6 × count / transcriptome total) is standardized gene by gene with population SD. The score is the mean of the frozen gene z-scores. Constant genes contribute zero. A random permutation followed by stable sorting only breaks exact score ties. For N eligible cells, the low and high pools each contain ceil(0.30 N) cells. The two sets must be disjoint and strictly ordered in mean. Even if the two cutoff scores coincide, ranks fix the pool sizes. A flat score distribution or impossible split raises an exception. results/tie_boundaries.csv gives the numbers of tied cells and those retained at each primary boundary.
* Pseudobulks have 1,200 cells and 40 samples per cohort per replicate. The abundance probability is 0.28 + 0.22 × wA × U. The high-state fraction is 0.50 + 0.45 × wS × V. U and V are independent uniform draws on [−1, 1]. The target count is binomial, constrained to [1, n−1]. The high count is rounded to nearest integer with ties to even. Replacement draws from both pools plus the pooled other five sources are summed before CPM and scoring. The total UMI denominator always includes the full transcriptome.
* A paired replicate contributes one route decision. For each cohort, compare the bulk score B with observed abundance A and the target score S in a model with intercept. ADI and SSI are partial R-squared values conditional on the other predictor. Both deltas (SSI minus ADI) must have the same strict sign and one absolute delta must reach 0.25. Positive indicates state, negative abundance. Zero, conflicting signs or insufficient magnitude yield unresolved. No numerical rounding precedes classification. The generator assigns zero to degenerate partial correlations at denominator ≤ 1e−12. The source gate uses the full-precision Pearson r ≥ 0.80.
* The three primary conditions use (wA, wS) = (1, 0), (0, 1), (1, 1), each with 100 paired replicates per signature. The five continuum points (w, 1−w) have 25 fresh replicates per signature. The midpoint differs from the full-range mixed condition and is not a variance allocation. The 10 additional splits sample both partitions and pseudobulks anew. Their ranges include both sources of variation. No split was selected by performance.
* Source portability is a separate challenge, with 50 pairs per signature and 1,200 cells per source in each cohort. In the second cohort replace target draws by draws from its bottom tail and alternative draws by draws from its top tail. The alternatives are myeloid, fibroblast and B cells, in signature order. Each gene's source shares sum to one after log-expression normalization. The profile averages those shares across genes. The four remaining source draws are shared.
* The track-count test uses fresh subsamples without replacement within the original halves. Implementation variable donor_number refers to track count. The same subset is used across signatures and truth conditions for an iteration. Label-error tests flip target versus pooled background symmetrically. Depth tests thin disjoint raw-count categories and update library sizes. These three tests use 50 paired replicates per signature, truth and level. The separate sample-size test uses 20. Each series has its own random draws. State recovery and abundance calls use different truth sets.

## Output map

| Figure | Supplementary table | Files within results/ |
|---|---|---|
| 3A–B and S9a | S13 | main_split.csv, main_pools.csv, primary_known_truth_results.csv, resplit_summary.csv |
| 3C and S9b | S14 | mixture_continuum_results.csv |
| 3D and S9c | S15 | source_replicates.csv, source_conflict_results.csv |
| 3E and S10 | S16 | stress_pooled.csv, stress_by_signature.csv, stress_replicates.csv |

main_replicates.csv contains the primary and continuum decisions. The three primary_pseudobulks_*.npz files use signature indices 0, 1 and 2. Their keys start with condition and cohort (1 or 2). Within each block the 4,000 samples are ordered by replicate then sample. Target and bulk arrays contain signature UMI counts in provenance order, transcriptome total and 174-gene subtotal. The remaining keys record counts, probabilities and scores. Independent count replay uses lexicographic tie ranking and cell-wise accumulation. Independent regression uses nested least squares. See independent_cell_replay.json and independent_checks.json.

Table S13 uses 1-based split numbers. Zero-based indices in the raw replicates and PCG64 stream keys are intentional. All percentages are computed from pooled integer counts within a single condition. Raw-cell simulations evaluate the specified abundance versus state decision and the separate source gate. They do not relabel clinical signatures or validate natural state boundaries.
