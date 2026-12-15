# TNBC Measurement Route Qualification (MRQ) · v1.1

Companion code and audit records for *Measurement route qualification resolves biological identity of transcriptomic biomarkers*, prepared for **Genomics, Proteomics & Bioinformatics** (GPB).

## Which files to use

Use the [v1.1 directory](v1.1/) for the current analyses. This is a source snapshot, pending formal release. It contains 143 of the 144 files of the locked `MRQ_CodeArchive_v1.1.zip` without changes, including the original build-time README. The supplementary table workbook `data/Supplementary_Data_GPB_6.xlsx` is omitted here. This checkout is not the complete author ZIP. Its manuscript version numbers and local preparation status describe the time of assembly. The matching submission files are the GPB manuscript based on version 5 (version 6 for code citation changes), Supplementary Information 6 and Supplementary Data 6. The root directories outside `v1.1/` are retained for historical v1.0 provenance. Do not run the v1.0 headline self-test to check v1.1.

The **MRQ-F3-2** reconstruction supersedes the historical raw-cell benchmark for Figure 3, Figures S9–S10 and Tables S13–S16. It recovered 587/600 pure routes without opposite-route calls and left 281/300 mixed simulations unresolved. With 20% lineage-label error, 21/150 pure abundance simulations were assigned to state. The locked design and tie handling are documented in [the raw-cell README](v1.1/raw_cell/README.md) and [design file](v1.1/raw_cell/design.json).

## File verification

The SHA-256 of the original author-supplied ZIP is `7d9229a3ad5b5144c8cae5e0fdcb298a1dff05de5eeb734761103e427c251b28`. A GitHub-generated snapshot of the whole repository has different packaging. Check a checkout or extracted snapshot from the repository root with:

```sh
cd v1.1
sha256sum -c PUBLIC_SHA256SUMS
```

[PUBLIC_SHA256SUMS](v1.1/PUBLIC_SHA256SUMS) covers the 143 included archive files, including the original manifest. For the complete author ZIP, use `python verify_archive.py` in the extraction directory. That script checks [SHA256SUMS](v1.1/SHA256SUMS) and will report the omitted workbook if run on this checkout. Neither check reruns any analysis.

## Reproducibility and data

- See [release notes](v1.1/RELEASE_NOTES.md), the [reproducibility matrix](v1.1/audit/reproducibility_matrix.csv), [commands](v1.1/README.md) and [input provenance](v1.1/audit/input_provenance_sha256.csv).
- The raw-cell generator was reconstructed retrospectively. The primary replay used retained derived inputs. A complete rebuild from fresh GEO files was not independently verified. Some historical analyses can be checked only from intermediate tables.
- The original full expression matrices and derived individual-cell array are excluded. Obtain the relevant data from GEO (GSE246613, GSE176078, GSE169246, GSE161529, GSE319641 and GSE194040) and the Bassez publication resources. Original software is distributed under [MIT](LICENSE). Third-party resources retain their own terms and attribution.
- The 23-signature registry was frozen on 8 August 2026. Its [workbook](v1.1/config/TNBC_ImmuneStromal_LockedRegistry_v1.0.xlsx) has SHA-256 `022b69b94632e182d0d9d162d76e70a685b58426964cd9786a70870a42a32be2`. The canonical registry hash is `d25800a0aa7f3cc2767e0607299e23e436fd2a60cd485dd774fd58cebf0eb136`. A limited six-module feasibility screen preceded the freeze. The hierarchy was formalized retrospectively, without outcome-driven rerouting.

## Versions and citation

Use [CITATION.cff](CITATION.cff) and identify the exact code version or commit used. The [v1.0 tag](https://github.com/hjian2007-collab/tnbc-measurement-route-qualification/tree/v1.0) and [v1.0 Zenodo record](https://doi.org/10.5281/zenodo.23939311) document the prior analysis. The [concept DOI](https://doi.org/10.5281/zenodo.23939310) represents the version series. Neither identifier specifies MRQ-F3-2. See [GitHub Releases](https://github.com/hjian2007-collab/tnbc-measurement-route-qualification/releases) for published releases.
