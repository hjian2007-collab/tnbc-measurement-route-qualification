# Step 3 — Realistic comparator: naïve bulk vs cell-composition-adjusted bulk vs MRQ

## Objective
Test whether conventional adjustment for estimated cellular composition is sufficient to solve biological misprioritization, or whether measurement-route qualification addresses a distinct problem.

## Cell-composition proxies
NeoTRIP's deposited cTME/ConsensusTME gene sets were scored response-blind in the same 241 baseline RNA profiles. Within baseline samples, each available cTME gene was z-standardized and the gene-set mean was re-standardized. These are transcriptomic composition proxies, not direct flow-cytometric cell fractions.

Source-matched proxies were assigned without outcome information. Examples:
- T-cell signatures: CD4/CD8 T-cell composition proxy
- Bassez CD8: cTME CD8 T-cell proxy
- TLS_ST30: cTME B-cell proxy
- macrophage-state signatures: cTME macrophage proxy
- Zhang_FCN1: cTME monocyte proxy
- cDC1: cTME dendritic-cell proxy
- CAF signatures: cTME fibroblast proxy
- Tumor_MHCII_Operational4: broad myeloid proxy because MRQ had already established a reproducible myeloid-dominant source conflict

## Models
Naïve conventional:
pCR ~ signature + treatment

Composition-adjusted conventional:
pCR ~ signature + source-matched composition proxy + treatment

Treatment interaction:
pCR ~ signature + source-matched composition proxy + treatment + signature×treatment

BH-FDR was applied across 23 signatures for the conventional families.

MRQ route-matched results were retained from the locked eight-signature family.

## Generic-response results

Naïve bulk:
- 12/23 q<0.05.
- 8 route-compatible hits.
- 4 measurement-mismatched hits: IFNG4, Bassez_CD8_Expansion5, Croizer_ECMmyCAF2 and TLS_ST30.
- Mismatched fraction among hits: 33.3%.

Cell-composition-adjusted bulk:
- 1/23 q<0.05.
- The sole hit was Zhang_SPP1_TREM2_NR4, a state-route signature.
- Therefore 1/1 adjusted FDR-qualified hit remained measurement-mismatched.
- None of the eight route-compatible ecosystem/bulk signatures remained q<0.05 after composition adjustment.

MRQ route-matched:
- 8/8 route-compatible signatures had q<0.05 in the locked generic-response family.
- These results are not interpreted as treatment-selection evidence because 0/8 interactions qualified.

## What happened to the four original mismatched hits?
- IFNG4: naïve OR 1.96, BH23 q=0.0015 -> adjusted OR 1.85, BH23 q=0.067.
- Bassez_CD8_Expansion5: OR 1.84, q=0.0033 -> OR 1.51, q=0.252.
- Croizer_ECMmyCAF2: OR 0.66, q=0.0093 -> OR 0.65, q=0.067.
- TLS_ST30: OR 1.41, q=0.0386 -> OR 0.42, q=0.109.

Thus 0/4 original mismatched hits retained FDR significance after composition adjustment.

However, this did not yield a clean biologically specific screen. Zhang_SPP1_TREM2_NR4 changed from a non-FDR naïve bulk association (OR 0.75, BH23 q=0.0587) to the only FDR-qualified adjusted association (OR 0.49, BH23 q=0.0024).

## Route-compatible signal loss
Composition adjustment removed FDR qualification from all eight route-compatible ecosystem/bulk signatures. This is consistent with a conceptual limitation of generic composition adjustment: for ecosystem biomarkers, cellular composition can be part of the biological measurement rather than a nuisance variable. Adjusting it away can therefore remove route-valid biological signal.

## Treatment interactions
Composition-adjusted workflow:
- 0/23 interaction tests passed BH-FDR.
- Minimum BH q = 0.413.

Thus composition adjustment did not create treatment-selection evidence.

## Interpretation
The comparator does not support the claim that MRQ simply reproduces cell-composition adjustment.

Instead, source-matched composition adjustment had two opposing consequences:
1. it removed several apparent associations driven partly by lineage composition;
2. it also removed all FDR-qualified route-compatible ecosystem/bulk response signals and left one residual state-route association that still cannot be interpreted as direct within-lineage state validation.

A statistically significant residual bulk coefficient after adjusting a transcriptomic composition proxy is not equivalent to measuring the corresponding cellular state directly.

The appropriate claim is therefore:
"Cell-composition adjustment and measurement qualification address different inferential problems. Composition adjustment treats source abundance as a nuisance covariate, whereas MRQ determines whether abundance, within-lineage state, multicellular context or aggregate tissue signal is itself the biological measurement of interest."

## Important boundary
The cTME variables are transcriptomic composition proxies derived from ConsensusTME marker sets, not directly observed cell fractions. High signature-proxy correlations can also introduce collinearity and coefficient instability. Accordingly, this analysis should be presented as a realistic conventional-comparator stress test, not as proof that all formal deconvolution methods behave identically.
