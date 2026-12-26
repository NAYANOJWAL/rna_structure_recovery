# Methodology

## 1. Dataset and Curation Rules

The pipeline starts from the public `bpRNA-1m(90)` Parquet dataset (`28,370` RNAs) and checks its SHA-256 hash (`9866dff9d7174aa8a825b45a06f25056e4f7ccec7cf7ccab1d8c837344f84105`) before processing. We apply eight rules in fixed order and verify exact row accounting at every step (`results/tables/curation_summary.csv`):

1. **Non-empty fields:** Drop rows missing `id`, `sequence`, `secondary_structure`, or `structural_annotation`.
2. **Standard bases:** Strip whitespace, uppercase `sequence`, and reject any base outside `A, C, G, U` (`1,004` dropped).
3. **Equal lengths:** Require identical string lengths across sequence, secondary structure, and structural annotation.
4. **Nested dot-bracket syntax:** Reject unbalanced brackets or pseudoknot symbols outside `. ( )` (`2,633` dropped).
5. **Valid pairs and hairpins:** Keep structures with at least one base pair, hairpin span `j - i > 3`, and only Watson-Crick (`AU, UA, GC, CG`) or wobble (`GU, UG`) pairs (`17,731` dropped).
6. **Length window:** Retain sequences between `30` and `120 nt` (`1,299` dropped).
7. **Deduplication:** Drop sequences with conflicting annotations; otherwise keep the lexicographically smallest ID (`5,703` unique RNAs kept).
8. **Feature extraction:** Parse `source_db` (`RFAM, CRW, SPR, SRP, PDB, tmRNA`), length bins (`30-60`, `61-90`, `91-120`), GC fraction, pair count, paired fraction, and sequence SHA-256 hash.

## 2. Folding Engine and Structural Metrics

All thermodynamic folds run with `ViennaRNA 2.7.2` at `37.0 C`, `dangles = 2`, `circ = 0`, and `noGU = 0`. Given a target pair set $T$ and predicted MFE pair set $P$ (both 0-based tuples `(i, j)`):

- **Base-Pair Distance ($D$):** Counts mismatched base pairs (lost plus unexpected):
  $$D = |T \setminus P| + |P \setminus T|$$
  where $D = 0$ indicates an exact match. We also report normalized distance $D / L$ where $L$ is sequence length.
- **Pair $F_1$:** Measures pair-level overlap:
  $$F_1 = \frac{2|T \cap P|}{|T| + |P|}$$
- **Recovery Percentage:** On disrupted cases ($D_0 > 0$), measures relative repair from initial distance $D_0$ to final distance $D_1$:
  $$\text{Recovery \%} = \frac{100 \cdot (D_0 - D_1)}{D_0}$$
- **Thermodynamic Ensemble Metrics:** For stability audits, we fold MFE first, call `fc.exp_params_rescale(mfe)` to prevent partition-function numerical overflow on strong stems, and run `fc.pf()` to compute **Ensemble Defect** (average fraction of bases in the wrong pairing state across competing folds, $0$ to $1$) and **Target Probability** (Boltzmann probability of the exact target fold).

## 3. Cohort Sampling and `3L` Vulnerability Scan

From the `5,703` curated RNAs, we draw a deterministic `1,200`-RNA cohort using largest-remainder proportional allocation across `length_bin x source_db` strata (`SPLIT_SEED = 43`). For every RNA in the cohort, `scripts/run_mutation_scan.py` folds all $3L$ single-nucleotide substitutions (`287,379` mutants) and compares each mutant MFE fold against the wild-type MFE reference (`reference_mfe_structure`). We aggregate disruption rates (`% D > 0`), $D/L$, and $F_1$ by MFE pairing state, `bpRNA` annotation region (`S, I, H, B, M, X, E`), and base substitution type.

## 4. Five Recovery Methods and Search Constraints

Every recovery algorithm receives the mutated sequence $x_0$, target structure $t$, locked position set $P$ (always containing the initiating mutation), maximum compensatory edits $K = 3$, and equal fold budget $B = 128$. No method ever sees the wild-type sequence. All methods share the same legal move generator:
- **Single-base moves (cost 1):** Change any unlocked, unedited position to one of the 3 alternate bases.
- **Coupled pair moves (cost 2):** When `k_left >= 2`, change both bases of an unlocked, unedited target pair simultaneously into a valid pair in `{AU, UA, GC, CG, GU, UG}`.

| Method | Search Strategy | Role in Benchmark |
|---|---|---|
| `random` | Picks a random expandable archive sequence and folds one unvisited legal move until `B = 128`. | Lower-bound baseline. |
| `direct_bio_rule` | Checks sequence-incompatible target pairs and tests valid partner flips (Watson-Crick before wobble), plus 2-edit resets if unlocked. | Tests a deterministic biological rule. |
| `greedy` | Shuffles unvisited moves at the current sequence and evaluates `BRANCH_LIMIT = 14` mini-batches until finding a strictly improving step or exhausting `B = 128`. | Uninformed single-path hill climber. |
| `unguided_beam` | Maintains top `W = 4` sequences per edit bucket (`k = 0..3`) and samples up to `14` shuffled moves per parent. | Width-4 breadth ablation without heuristics. |
| `guided_beam` | Same width-4 cost-bucketed beam, but scores legal moves *before* folding and caps coupled moves at `7` per parent so 1-edit paths remain open. | Tests lightweight structural guidance under equal `B = 128`. |

**Pre-fold guidance score (`guided_beam`):** Ranks candidates in descending order of `(-broken_compat, restored, strengthened, hits_lost, hits_unexp)`. It penalizes moves that break valid target pairs, prioritizes repairing incompatible target pairs, favors upgrading melted `AU/GU` pairs to `GC/CG`, and targets bases involved in lost or unexpected competing pairs.

**Seed fallback rule:** Every method keeps the mutated seed (`0` edits) in its archive and selects candidates strictly by `D1 < D0` (tie-breaking by lower `D`, higher `F1`, fewer edits). If no move improves distance, the method returns the mutated seed (`outcome = "no_improvement"`, `0` edits).

## 5. Partitioning, Harmless Separation, and Dual Audits

We split the `1,200` RNAs proportionally across strata into `240` Dev (20%) and `960` Eval (80%) RNAs. Dev and Eval share `0` RNA IDs and `0` identical sequence hashes, with a median maximum 5-mer Jaccard similarity of `0.145` across Eval-to-Dev pairs (`6` of `960` Eval RNAs exceed `0.50`).

Before running search, we sample one paired and one unpaired site per RNA (`CASE_SEED = 42`). Five RNAs have zero base pairs in their wild-type MFE prediction (`ref_pair_count == 0`), so `1,195` RNAs yield `2,390` scheduled cases (`474` Dev, `1,916` Eval). Any case where the initiating mutation leaves the fold unchanged (`D0 = 0`) is marked `"already_matches"` with `0` search folds and `recovery_pct = None` and kept out of the recovery denominator.

We validate all methods and run a budget/width sensitivity check (`B in {64, 128, 256}`, `W in {2, 4, 8}`) strictly on Dev, lock the winning method (`guided_beam`), and evaluate held-out Eval once. Finally, we run two audits on `guided_beam` over Eval:
1. **Annotated-target audit:** Re-runs recovery using `bpRNA`'s `annotated_structure` instead of `reference_mfe_structure`, stratified by whether the unmutated RNA originally matched the annotation (`wt_matches_annotation`).
2. **Ensemble stability audit:** Compares Ensemble Defect and Target Probability before vs. after recovery across all `1,221` disrupted Eval cases.
