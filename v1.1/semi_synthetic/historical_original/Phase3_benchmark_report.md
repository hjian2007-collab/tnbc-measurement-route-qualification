# Phase 3 — Conventional bulk vs measurement-aware biomarker workflow benchmark

## Objective
Phase 3 tested whether biological measurement qualification changes biomarker prioritization rather than merely adding procedural complexity. All Phase 1/2 route thresholds remained frozen. The benchmark separates classical statistical false positives from biologically misleading prioritization of route-mismatched scores that remain associated with outcome because they correlate with the true response-associated construct.

## Synthetic benchmark design
The synthetic cohort size (n=241), treatment-arm balance (CT 122; CT/A 119), and crude treatment-response odds ratio were matched to NeoTRIP. A true route-compatible latent biomarker was assigned a generic-response OR of 1.75. Seven additional route-compatible null scores and 15 route-mismatched bulk proxies were generated. Proxy–truth correlations were fixed to the empirical response-blind correlations observed between the 15 forced-bulk NeoTRIP comparators and their closest route-compatible primary scores (r=0.134–0.912).

The measurement-aware workflow applied BH-FDR across the eight route-compatible candidates. The conventional workflow treated all 23 candidates as bulk biomarkers and applied BH-FDR across all 23. Monte Carlo analyses used 300 replicates with a fixed random seed. Interaction scenarios used true signature×treatment ORs of 1.0, 1.5 and 2.0.

## Synthetic generic-response results
- Matched biomarker FDR-qualified detection: 91.7% with measurement-aware BH8 vs 91.0% with conventional BH23.
- At least one route-mismatched proxy was selected by the conventional workflow in 91.3% of effect-present replicates.
- Mean number of selected mismatched proxies: 8.31 per replicate.
- Mean fraction of selected calls represented by mismatched proxies: 79.9%.
- The top-ranked candidate was a mismatched proxy in 57.7% of replicates.
- Under the complete null, BH23 selected at least one mismatched proxy in only 2.3% of replicates. Thus the misprioritization observed under the effect-present scenario is not primarily a failure of multiplicity control; it arises because correlated proxies inherit genuine outcome association from the true biological driver.
- Across the 15 empirically calibrated proxies, correlation with the true driver was almost perfectly related to recovered effect size (r≈0.999) and strongly related to BH-FDR selection probability (r≈0.993).

## Synthetic treatment-interaction results
Under a true null interaction (OR=1.0), the probability that any mismatched proxy passed BH23 was 4.3%, consistent with controlled false-positive behavior. With true interaction OR=1.5, the matched biomarker passed FDR in 6.3% of measurement-aware simulations and 6.0% of conventional simulations; any mismatched proxy passed in 10.7%. With true interaction OR=2.0, matched-marker detection was 25.0% vs 24.3%, whereas at least one mismatched proxy was selected in 30.7% of conventional runs.

These simulations do not show a major power advantage for measurement-aware testing at NeoTRIP-like sample size. Instead, the principal benefit is interpretive specificity: the matched signal is preserved while correlated measurement-mismatched proxies are prevented from being promoted as if they represented the intended biological construct.

## NeoTRIP real-world case study
A new conventional all-bulk analysis family was defined by combining the eight route-compatible and 15 forced-bulk state/unresolved signatures and applying BH-FDR across all 23 generic-response tests.

- Conventional all-bulk workflow: 12/23 signatures had q<0.05.
- Of these 12 hits, 8 were route-compatible and 4 were measurement-mismatched.
- Therefore, 33.3% of conventional FDR-qualified generic-response hits were biologically non-route-compatible bulk representations.
- The four additional hits were IFNG4 (state), Bassez_CD8_Expansion5 (state), Croizer_ECMmyCAF2 (unresolved), and TLS_ST30 (unresolved).
- Their response-blind correlations with the closest route-compatible primary scores were 0.905, 0.912, 0.687 and 0.684, respectively (median r=0.796), supporting shared response context as a plausible explanation for their apparently convincing bulk associations.
- Reapplying BH-FDR across all 23 treatment-interaction tests produced 0/23 qualified interactions; minimum q=0.341. Thus the broader bulk screening strategy increased generic-response hits but did not generate treatment-selection evidence.

## Interpretation
Phase 3 supports a more precise claim than “measurement-aware analysis improves prediction.” At the current sample size, route qualification preserved detection of the true matched response signal with essentially no loss of power. Its main advantage was to reduce biological overinterpretation: conventional bulk testing frequently prioritized correlated proxies that were statistically associated with outcome but did not represent the measurement object supported by single-cell evidence.

The real NeoTRIP analysis provides the same pattern. Treating all 23 signatures as interchangeable bulk biomarkers would yield 12 FDR-qualified pCR associations, of which one third are measurement-mismatched. Measurement qualification therefore functions as an interpretive specificity filter rather than as a mechanism for manufacturing stronger P values.

## Boundary
This remains a semi-synthetic benchmark calibrated to empirical cross-signature correlations, not a prospective clinical trial of the qualification procedure. Phase 3 should therefore support claims about biomarker interpretation and prioritization, not improved clinical utility or predictive accuracy.
