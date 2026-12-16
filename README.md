# TNBC Measurement Route Qualification (MRQ) · v1.1

Companion code and audit records for *Measurement route qualification resolves biological identity of transcriptomic biomarkers*, prepared for **Genomics, Proteomics & Bioinformatics** (GPB).

**Archived release** · [Zenodo v1.1](https://doi.org/10.5281/zenodo.25242898) · [GitHub release](https://github.com/hjian2007-collab/tnbc-measurement-route-qualification/releases/tag/v1.1)

## Which files to use

Use the **[v1.1 directory](v1.1/)** for the current analyses or the public ZIP on the [v1.1 release page](https://github.com/hjian2007-collab/tnbc-measurement-route-qualification/releases/tag/v1.1). Both contain the same 143 files. The article's supplementary workbook is provided in Supplementary Data 6. Historical directories outside `v1.1/` are retained for v1.0 provenance. The v1.0 headline self-test does not represent MRQ-F3-2.

The **MRQ-F3-2** reconstruction supersedes the historical raw-cell benchmark for Figure 3, Figures S9–S10 and Tables S13–S16. It recovered 587/600 pure routes without opposite-route calls and left 281/300 mixed simulations unresolved. With 20% lineage-label error, 21/150 pure abundance simulations were assigned to state. The locked design and tie handling are documented in [the raw-cell README](v1.1/raw_cell/README.md) and [design file](v1.1/raw_cell/design.json).

## File verification

The SHA-256 of `MRQ_CodeArchive_v1.1_Public_1.zip` is `fc4e17a9ea20269c619f6df311796f680075f89159924056dc911a49903b6667`. This checksum applies only to the named asset. The automatic GitHub and Zenodo repository snapshots use different containers. In a snapshot, enter `v1.1/` before running either integrity check. In the extracted public ZIP, run them directly from the archive root.

```sh
python verify_archive.py
sha256sum -c SHA256SUMS
```

Each command checks the 142 files listed in [SHA256SUMS](v1.1/SHA256SUMS) without executing any analysis. The manifest itself has SHA-256 `076b0ff545651310916e4efde7c36546af265107b57adc3ef07e0be2239d55c6`.

## Reproducibility and data

- See [release notes](v1.1/RELEASE_NOTES.md), the [reproducibility matrix](v1.1/audit/reproducibility_matrix.csv), [commands](v1.1/README.md) and [input provenance](v1.1/audit/input_provenance_sha256.csv).
- The raw-cell generator was reconstructed retrospectively. The primary replay used retained derived inputs. A complete rebuild from fresh GEO files was not independently verified. Some historical analyses can be checked only from intermediate tables.
- The original full expression matrices and derived individual-cell array are excluded. Obtain the relevant data from GEO (GSE246613, GSE176078, GSE169246, GSE161529, GSE319641 and GSE194040) and the Bassez publication resources. Original software is distributed under [MIT](LICENSE). Third-party resources retain their own terms and attribution.
- The 23-signature registry was frozen on 8 August 2026. Its [workbook](v1.1/config/TNBC_ImmuneStromal_LockedRegistry_v1.0.xlsx) has SHA-256 `022b69b94632e182d0d9d162d76e70a685b58426964cd9786a70870a42a32be2`. The canonical registry hash is `d25800a0aa7f3cc2767e0607299e23e436fd2a60cd485dd774fd58cebf0eb136`. A limited six-module feasibility screen preceded the freeze. The hierarchy was formalized retrospectively, without outcome-driven rerouting.

## Versions and citation

Huang J. *TNBC Measurement Route Qualification code and audit archive* [software]. Version v1.1. Zenodo, 2026. [https://doi.org/10.5281/zenodo.25242898](https://doi.org/10.5281/zenodo.25242898).

The [v1.1 tag](https://github.com/hjian2007-collab/tnbc-measurement-route-qualification/tree/v1.1) and Zenodo archive refer to commit [16eb993](https://github.com/hjian2007-collab/tnbc-measurement-route-qualification/commit/16eb993f9a5e386d81aaeae081fd5aced61d40c4). The software version in [CITATION.cff](CITATION.cff) is 1.1.0. The 143 files in the archived `v1.1/` directory are byte-identical to the files in the GitHub release asset. The article's supplementary workbook is distributed in `Supplementary_Data_GPB_6.zip`.

The [v1.0 tag](https://github.com/hjian2007-collab/tnbc-measurement-route-qualification/tree/v1.0) and [v1.0 Zenodo record](https://doi.org/10.5281/zenodo.23939311) document the prior analysis. The [concept DOI](https://doi.org/10.5281/zenodo.23939310) identifies the series. Cite the version-specific DOI above for MRQ-F3-2.
