# Results Summary

## 1. Curation and Cohort Takeaways

- Filtering `28,370` raw `bpRNA-1m(90)` structures reduced the dataset to `5,703` valid nested RNAs (`20.1%`). Rule 5 (`valid_pairs_and_hairpins`) removed `17,731` structures because many experimental and consensus annotations contain non-canonical pairs or tight loops outside ViennaRNA's base-pair model. Rule 4 removed `2,633` pseudoknots, Rule 6 removed `1,299` sequences outside `30–120 nt`, and Rule 2 removed `1,004` sequences with non-ACGU bases.
- The `1,200`-RNA stratified cohort preserves the curated distribution (`median length = 79.0 nt`, `median GC = 47.09%`, `median paired fraction = 0.387`) across six source databases (`1,048` RFAM, `76` CRW, `42` SPR, `32` SRP, `1` PDB, `1` tmRNA).
- Only `59` of `1,200` wild-type RNAs (`4.9%`) match their `bpRNA` `annotated_structure` exactly under ViennaRNA MFE (`D = 0`), and `5` RFAM RNAs fold with zero base pairs. This baseline discrepancy confirms why primary recovery evaluates against `reference_mfe_structure` while keeping `annotated_structure` in a stratified audit.

## 2. Mutation Vulnerability Findings (`287,379` Single Mutants)

- **Paired vs. Unpaired Gap:** Across `287,379` single-base substitutions, `87.73%` of mutations at MFE-paired sites (`n = 170,532`, `mean D/L = 0.140`, `median D = 5.0`) disrupt folding compared to `39.48%` at unpaired sites (`n = 116,847`, `mean D/L = 0.052`, `median D = 0.0`).
- **Wobble Survival in Stems:** On paired sites, `A->G` (`37.46%` disrupted, `median D = 0`) and `C->U` (`46.14%`, `median D = 0`) preserve structure roughly half the time by converting Watson-Crick pairs into `G-U` wobbles. `U->C` (`77.25%`) and `G->A` (`81.48%`) also retain partial wobble compatibility, whereas all eight non-wobble base changes disrupt `100.00%` of paired sites.
- **Structural Region Nuance:** Grouped by `bpRNA` annotation codes, disruption drops from stems (`S`: `82.41%`) to internal loops (`I`: `66.33%`), hairpins (`H`: `62.44%`), bulges (`B`: `60.60%`), multiloops (`M`: `56.99%`), external loops (`X`: `55.64%`), and dangling ends (`E`: `51.89%`). Region rates exceed MFE-unpaired rates (`39.48%`) because ViennaRNA MFE pairs `59.3%` of bases overall while `bpRNA` annotations label `36.2%` as stems (`S`), placing many database `H` and `E` sites inside predicted MFE stems.

## 3. Five-Method Eval Results and Bio-Rule Contrast

Out of `1,916` scheduled Eval cases, `695` were harmless (`D0 = 0`) and `1,221` caused misfolding (`835` paired, `386` unpaired). On Dev (`n = 296`), `guided_beam` ranked first (`94.26%` exact, `97.97%` improved, `14.21` calls) and carried over cleanly to held-out Eval:

- **Overall Winner:** `guided_beam` recovers `92.87%` exact matches (`1,134 / 1,221`) and improves `97.79%` of disrupted structures using `16.76` mean fold calls (`median D1/L = 0.000`, `median edits = 1`). Every uninformed baseline stays below `39%` exact (`greedy`: `38.49%`, `unguided_beam`: `37.67%`, `random`: `25.63%`) despite spending `82–106` calls per case.
- **Why Direct Bio Rule Hits a Ceiling:** `direct_bio_rule` solves `68.86%` of paired disruptions (`575 / 835`) in `1.00` fold call by flipping broken partners, yet fails on `25.87%` of paired cases where a wobble swap (`G-C -> G-U`) still triggers global misfolding or a single partner flip (`A-U`) cannot stabilize the stem. On all `386` unpaired disruptions, `direct_bio_rule` achieves `0.00%` recovery (`0` incompatible target pairs exist), whereas `guided_beam` reaches `90.16%` exact match by breaking competing unexpected pairs and reinforcing stems.
- **Case Study (`fig6_recovery_case_study.png`):** In `bpRNA_CRW_16602__paired` (`58 nt`), mutating `52:A->G` creates a valid `U42-G52` wobble yet collapses both stems (`D0 = 25`, `F1 = 0.000`). `guided_beam` ranks a coupled `A39-U55 -> G39-C55` stem edit (`39:G;55:C`) first and restores the exact target fold (`D1 = 0`, `F1 = 1.000`) in `1` fold evaluation.

## 4. Edit Budget Efficiency (`K = 1, 2, 3`) and Dev Sensitivity

| `guided_beam` Metric on Eval (`n = 1,221`) | `K = 1` | `K = 2` | `K = 3` |
|---|---:|---:|---:|
| Exact Match % (`n`) | 60.52% (739) | 83.95% (1,025) | 92.87% (1,134) |
| Total Improved % (Exact + Partial) | 77.40% | 96.72% | 97.79% |

- Even at `K = 1`, `guided_beam` (`60.52%` exact) outperforms `direct_bio_rule` (`47.09%`) because it fixes unpaired disruptions and unexpected pairings directly. Moving from `K = 1` to `K = 2` adds `+23.43` percentage points via coupled 2-base pair swaps and 2-edit pairs, and `K = 3` recovers another `+8.93` points on multi-stem cascades.
- **Dev sensitivity justification (`n = 296`):** Cutting budget to `B = 64` reduces `guided_beam` Dev exact match from `94.26%` to `90.88%`, while raising `B = 256` produces identical `94.26%` exact match (`14.21` mean calls) because width-4 expands at most `126` calls across three depths. Changing beam width from `W = 4` (`94.26%` exact, `97.97%` improved) to `W = 2` drops exact match to `92.91%`, and `W = 8` adds only `+0.34%` exact while dipping total improvement slightly to `97.64%`.

## 5. Dual Audits and Honest Limitations

- **Annotated-Target Audit (`target_and_ensemble_audit.csv`):** When the unmutated wild-type MFE matched `bpRNA` annotation (`n = 59` disrupted Eval cases), `guided_beam` maintains **`91.53%` exact match** (`94.92%` improved, `15.44` mean calls). When wild-type MFE already differed from annotation (`n = 1,814` disrupted), exact recovery drops to **`24.48%`** (`99.78%` improved, `median recovery = 66.67%`, `median D1/L = 0.057`) because `K <= 3` edits cannot override pre-existing model disagreements alongside mutation repair.
- **Ensemble Stability Audit (`n = 1,221`):** Median **Ensemble Defect** improves from `0.2538` (mutated seed) to `0.1349` (recovered), improving `88.70%` of cases (`91.36%` among exact matches: `0.2527 -> 0.1293`). Median **Target Probability** increases nearly fivefold from `0.0209` to `0.1031`, improving `67.49%` of cases (`68.43%` among exact matches: `0.0251 -> 0.1116`).
- **Key Limitations:**
  1. Achieving `D1 = 0` on the single MFE fold does not guarantee a dominant thermodynamic state—roughly `31.6%` of exact MFE matches did not increase Boltzmann target probability, and median target probability stays around `0.112`.
  2. All folds use `ViennaRNA` 2D energy parameters without pseudoknots, 3D tertiary contacts, or wet-lab validation, restricted to `30–120 nt` sequences.
  3. Our `20% / 80%` split is **RNA-disjoint** (zero shared IDs or sequence hashes) rather than strictly family-disjoint across RFAM homologs (`6` of `960` Eval RNAs show `>= 0.50` 5-mer Jaccard similarity to Dev).
