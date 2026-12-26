# Results Summary

## 1. Dataset Curation and Cohort Profile

Filtering the `28,370` raw `bpRNA-1m(90)` structures left `5,703` clean nested RNAs (`20.1%`). The largest drop occurred at the base-pair validity rule (`17,731` removed), largely because database annotations from evolutionary alignments or 3D structures often include non-canonical pairs and tight loops outside ViennaRNA's pairing model. Pseudoknots (`2,633`), out-of-range lengths (`1,299`), and ambiguous bases (`1,004`) accounted for the remaining removals.

The `1,200`-RNA stratified cohort preserves the curated distribution (`median length = 79.0 nt`, `median GC = 47.09%`, `median paired fraction = 0.387`) across six source databases (`1,048` RFAM, `76` CRW, `42` SPR, `32` SRP, `1` PDB, `1` tmRNA). Five RFAM RNAs folded with zero MFE base pairs, yielding `1,195` RNAs (`2,390` paired/unpaired mutation cases). Across the cohort, `59` wild-type MFE predictions (`4.9%`) matched `bpRNA` annotations with `D = 0`.

## 2. Single-Mutation Vulnerability (`287,379` Mutants)

Across `287,379` exhaustive single-base substitutions, mutations at MFE-paired positions disrupted folding **`87.73%`** of the time (`mean D/L = 0.140`, `median D = 5.0`), compared to **`39.48%`** at unpaired positions (`mean D/L = 0.052`, `median D = 0.0`).

Substitution direction strongly governs stem survival through `G-U` wobble pairing:
- On paired sites, `A->G` (`37.46%` disrupted, `median D = 0`) and `C->U` (`46.14%`, `median D = 0`) preserve structure roughly half the time by forming `G-U` wobbles, while `U->C` (`77.25%`) and `G->A` (`81.48%`) retain partial compatibility.
- All eight non-wobble base changes on paired sites caused **`100.00%`** structural disruption.
- Across `bpRNA` motif annotations, disruption ranged from stems (`S`: `82.41%`) and internal loops (`I`: `66.33%`) down to hairpins (`H`: `62.44%`), bulges (`B`: `60.60%`), multiloops (`M`: `56.99%`), external loops (`X`: `55.64%`), and ends (`E`: `51.89%`). Region rates exceed the MFE-unpaired rate because ViennaRNA MFE pairs `59.3%` of bases overall whereas `bpRNA` annotations mark `36.2%` as stems (`S`).

## 3. Five-Method Recovery Performance

On the `1,916` evaluation cases, `695` mutations were neutral (`D0 = 0`) and `1,221` disrupted folding (`835` paired, `386` unpaired). Under equal `K <= 3` edits and `B = 128` calls, `guided_beam` outperformed every comparator across both site types:

| Method | Overall Exact | Paired Exact | Unpaired Exact | Overall Improved | Mean Calls |
|---|---:|---:|---:|---:|---:|
| Guided Beam | 92.87% | 94.13% | 90.16% | 97.79% | 16.76 |
| Direct Bio Rule | 47.09% | 68.86% | 0.00% | 50.70% | 0.68 |
| Greedy Hill Climb | 38.49% | 30.90% | 54.92% | 81.41% | 82.41 |
| Unguided Beam | 37.67% | 27.90% | 58.81% | 80.34% | 96.07 |
| Random Search | 25.63% | 18.44% | 41.19% | 70.68% | 106.32 |

`Direct Bio Rule` solves `68.86%` of paired disruptions in one call by flipping broken partners, yet fails on wobble-triggered cascades and scores `0.00%` on all `386` unpaired disruptions where no base pair is sequence-incompatible. `Guided Beam` solves both regimes by prioritizing coupled stem anchors and breaking competing pairs, as seen in `bpRNA_CRW_16602__paired` (`58 nt`): mutation `52:A->G` created a valid `U42-G52` wobble yet collapsed both stems (`D0 = 25`), and `guided_beam` restored the exact fold (`D1 = 0`) in `1` call using coupled edit `39:G;55:C`.

## 4. Edit Budget Progression (`K = 1, 2, 3`)

| `guided_beam` Metric (`n = 1,221`) | `K = 1` | `K = 2` | `K = 3` |
|---|---:|---:|---:|
| Exact Match % (`n`) | 60.52% (739) | 83.95% (1,025) | 92.87% (1,134) |
| Total Improved % | 77.40% | 96.72% | 97.79% |

At `K = 1`, `guided_beam` (`60.52%`) already leads `direct_bio_rule` (`47.09%`) by fixing unpaired disruptions. Allowing a second edit (`K = 2`) adds `+23.43` percentage points through coupled pair swaps and 2-edit repairs, and `K = 3` resolves remaining multi-stem cascades.

## 5. External Annotation and Ensemble Audits

When targeting `bpRNA`'s `annotated_structure` instead of `reference_mfe_structure`, `guided_beam` maintained **`91.53%` exact recovery** (`94.92%` improved, `n = 59`) when the wild-type sequence matched the database annotation. On cases where the wild-type MFE already diverged from the annotation (`n = 1,814`), exact recovery dropped to `24.48%` while still improving structural distance on `99.78%` of cases (`median recovery = 66.67%`).

Across all `1,221` disrupted evaluation cases, partition-function **Ensemble Defect** decreased from a median of `0.2538` to `0.1349` (`88.70%` of cases improved), and median **Target Probability** increased from `0.0209` to `0.1031` (`67.49%` improved).

## 6. Model Boundaries

All thermodynamic estimates reflect `ViennaRNA` 2D energy parameters (`30–120 nt`, nested pairs only) without pseudoknots, 3D tertiary contacts, folding kinetics, or experimental validation. Exact MFE recovery (`D1 = 0`) also reduces ensemble defect strongly, though competing low-energy folds can still keep single-structure Boltzmann probabilities modest (`0.1116` median on exact matches).
