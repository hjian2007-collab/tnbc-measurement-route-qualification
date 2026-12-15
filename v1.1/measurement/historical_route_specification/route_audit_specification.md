# Deterministic route audit specification

This specification formalizes the outcome-blind evidence hierarchy used for the 23-signature measurement-route map. Formalization occurred after the original route synthesis but before the held-out GSE161529 analysis. Clinical response, treatment interaction, Bassez E/NE phenotype, and temporal results cannot change route assignment.

Reference audit parameters: harmonized six-compartment source-profile Pearson r >= 0.80; state/abundance balance delta threshold |SSI-ADI| >= 0.25; expected-state localization rank <= 3.

1. COVERAGE: apply the frozen gene-availability rule; never substitute genes.
2. SOURCE: require compatible dominant source and source-profile portability.
3. OBJECT: broad multi-compartment immune objects may qualify as ecosystem; aggregate tissue/stromal objects explicitly intended for bulk interpretation may qualify as bulk.
4. SINGLE-LINEAGE: assign state if expected-state rank <=3 or if delta is state-favoring in both available cohorts and max(delta)>=0.25. Assign abundance only if delta is abundance-favoring in both cohorts, max(abs(delta))>=0.25, and no state-localization evidence is present.
5. UNRESOLVED: retain unresolved if observed source conflicts with the frozen biological label, the required spatial/subtype object cannot be represented by the available assay, or outcome-blind evidence is conflicting/insufficient.
6. LOCK: downstream phenotype, response, treatment-interaction, and temporal evidence cannot alter the route.

Sensitivity audit: source-profile r gates 0.75-0.90; delta thresholds 0.20-0.35; expected-state ranks 1-3. Gates r=0.75-0.85, delta=0.20-0.35, and rank <=2-3 reproduce all 23 existing routes. r>=0.90 moves only GeparNuevo_APM_IFN7 to unresolved; rank-1-only moves two myeloid state objects to unresolved.
