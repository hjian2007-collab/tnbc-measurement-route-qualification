# Step 4C — I-SPY2 independent three-workflow validation

## Primary cohort
n=114 TNBC: 85 paclitaxel controls and 29 paclitaxel+pembrolizumab cases.

## Cell-composition proxy construction
ConsensusTME/cTME gene sets were scored response-blind from the full GSE194040 gene-level matrix. Each available marker gene was z-standardized across the 114-patient primary cohort; gene-set means were then re-standardized. These are transcriptomic composition proxies, not direct measured cell fractions.

## Primary three-workflow comparison

### Naïve bulk
- 23 signatures tested.
- Generic-response BH23 q<0.05: 0/23.
- Generic-response BH23 q<0.10: 9/23.
- Treatment-interaction BH23 q<0.05: 0/23.

Among the nine q<0.10 generic signals, five were route-compatible and four were state/unresolved objects, showing that prioritization ambiguity persists even without q<0.05 hits.

### Cell-composition-adjusted bulk
Model: pCR ~ signature + source-matched composition proxy + treatment + MammaPrint + processing.
- Generic-response BH23 q<0.05: 0/23.
- Generic-response BH23 q<0.10: 0/23.
- Treatment-interaction BH23 q<0.05: 0/23.

Composition adjustment therefore removed the suggestive q<0.10 conventional signals, but did not create a biologically selective all-23 screen.

### MRQ route-matched
Eight ecosystem/bulk-compatible signatures were evaluated as the prespecified route-compatible family.
- Generic-response BH8 q<0.05: 4/8.
- Generic-response BH8 q<0.10: 5/8.
- Treatment-interaction BH8 q<0.05: 1/8.

The four generic-response signals were:
- GeparNuevo_APM_IFN7
- Chemokine12
- TIS18
- Hammerl_Inflamed10

Hammerl_Excluded8 showed the only FDR-qualified interaction in the MRQ family:
- unadjusted interaction OR=0.166, P=0.00477, BH8 q=0.0382.

## Does cell-composition adjustment explain the MRQ results?

When the eight route-compatible signatures were additionally adjusted for source-matched composition:
- Generic-response BH8 q<0.05: 0/8.
- Generic-response BH8 q<0.10: 3/8.
- Interaction BH8 q<0.05: 1/8.

Thus the same qualitative pattern seen in NeoTRIP was reproduced:
1. composition adjustment attenuated route-compatible ecosystem generic-response signals;
2. this cannot be interpreted simply as removal of confounding because cellular composition is part of the ecosystem measurement object;
3. MRQ and composition adjustment therefore answer different inferential questions.

Importantly, Hammerl_Excluded8 remained interaction-qualified after fibroblast-composition adjustment:
- adjusted interaction OR=0.155
- P=0.00386
- BH8 q=0.0309

This indicates that the primary stromal treatment-context signal is not explained by a simple fibroblast-composition proxy.

## GPL20078-only sensitivity, n=85

Using the same frozen cTME proxies and model structure in the platform-restricted subset:
- adjusted MRQ8 generic-response BH8 q<0.05: 0/8
- adjusted MRQ8 interaction BH8 q<0.05: 0/8

Hammerl_Excluded8 remained directionally consistent but did not pass BH8 in this smaller subset:
- interaction OR=0.170
- P=0.01084
- BH8 q=0.0867

Therefore the treatment-context signal should be described as primary-family significant with directionally consistent but statistically attenuated platform-restricted sensitivity evidence, not as a fully validated predictive biomarker.

## Independent-validation conclusion

I-SPY2 does not replicate NeoTRIP by reproducing the same number of significant signatures. Instead, it independently reproduces the key measurement-aware pattern:
- naïve bulk prioritization mixes route-compatible and route-mismatched biology;
- conventional composition adjustment attenuates ecosystem signals rather than substituting for measurement qualification;
- route-matched testing enriches for coherent ecosystem response-context signals;
- the only treatment-interaction signal arises from the stromal bulk-route object Hammerl_Excluded8 and persists after fibroblast-composition adjustment in the primary cohort.

This supports external transfer of the measurement-qualification framework while preserving a strict boundary around treatment-selection claims.
