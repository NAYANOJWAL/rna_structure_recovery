# Methodology

## 1. Dataset and Filtering Rules

We start from the public `bpRNA-1m(90)` dataset (`28,370` RNAs) and verify file integrity via SHA-256 before processing. Eight sequential filters keep only valid, single-strand nested RNAs:

1. Drop records with missing or blank ID, sequence, secondary structure, or region annotation.
2. Strip whitespace, uppercase sequences, and keep only standard `A, C, G, U` bases.
3. Require identical lengths across sequence, secondary structure, and region annotation.
4. Keep nested dot-bracket strings containing only `(`, `)`, and `.` with balanced pairs.
5. Require at least one base pair, hairpin loop span `j - i > 3`, and valid Watson-Crick (`AU, UA, GC, CG`) or wobble (`GU, UG`) pairs.
6. Retain sequences between `30` and `120` nucleotides.
7. Remove sequences with conflicting duplicate annotations and keep the first sorted ID for exact duplicates.
8. Extract source database tags (`RFAM, CRW, SPR, SRP, PDB, tmRNA`), length bins (`30-60`, `61-90`, `91-120`), GC fraction, pair count, and paired fraction.

## 2. Thermodynamic Engine and Metrics

All secondary structures fold with `ViennaRNA 2.7.2` at `37.0 °C` (`dangles = 2`, linear strand, `GU` pairs allowed). Given target pair set $T$ and predicted pair set $P$:

- **Base-Pair Distance ($D$):** Counts lost plus unexpected pairs, $D = |T \setminus P| + |P \setminus T|$, where $D = 0$ is an exact structural match. Dividing by length $L$ gives normalized distance $D / L$.
- **Pair $F_1$:** Measures pair overlap as $F_1 = \frac{2|T \cap P|}{|T| + |P|}$.
- **Recovery Percentage:** On disrupted inputs ($D_0 > 0$), measures repair progress as $\text{Recovery \%} = \frac{100 \cdot (D_0 - D_1)}{D_0}$.
- **Ensemble Metrics:** For partition-function stability checks, we compute MFE first, rescale Boltzmann parameters to prevent numerical overflow on strong stems, and evaluate **Ensemble Defect** (mean fraction of bases in the wrong pairing state across the ensemble, `0` to `1`) and **Target Probability** (Boltzmann probability of the exact target fold).

## 3. Cohort Sampling and Single-Mutation Scan

From the curated pool, we select a deterministic `1,200`-RNA cohort using proportional largest-remainder allocation across `length_bin x source_db` strata. For each RNA, we fold all $3L$ single-nucleotide substitutions and compare each mutant MFE fold against the wild-type reference MFE structure, grouping disruption rates by pairing state, `bpRNA` annotation region (`S, I, H, B, M, X, E`), and nucleotide substitution type.

## 4. Constrained Recovery Algorithms

Each recovery solver receives a mutated sequence $x_0$, a target structure $t$, a locked position set $P$ (always including the initiating mutation), edit limit `K = 3`, and budget `B = 128` MFE calls without access to the wild-type sequence. Every method shares the same legal move space: single-base edits (`cost = 1`) on unlocked, unedited sites, and coupled 2-base edits (`cost = 2`) that simultaneously replace both bases of an unlocked target pair with another valid pair.

| Method | Search Strategy |
|---|---|
| `random` | Samples random unvisited legal moves from archived candidates until exhausting `B = 128` or reaching `D = 0`. |
| `direct_bio_rule` | Checks sequence-incompatible target pairs and applies deterministic partner flips (Watson-Crick prioritized over wobble). |
| `greedy` | Evaluates shuffled batches of legal moves from the current sequence and accepts the best strictly improving step until plateau or budget limit. |
| `unguided_beam` | Keeps the top `4` candidates per edit depth (`k = 0..3`) and evaluates randomly sampled legal moves per parent. |
| `guided_beam` | Uses the same width-4 cost-bucketed beam search, but ranks candidate moves before folding and balances 1-edit and 2-edit branches per parent. |

Before folding, `guided_beam` ranks moves using five structural signals: preserving existing compatible target pairs, restoring broken target pairs, upgrading melted `AU/GU` stems to stronger `GC/CG` pairs, touching lost target pairs, and disrupting unexpected competing pairs. Every search retains the mutated seed (`0` edits) as a fallback so a candidate never worsens distance (`D1 <= D0`).

## 5. Evaluation Protocol and Audits

We partition the `1,200` RNAs proportionally into `240` development (20%) and `960` evaluation (80%) RNAs with zero shared IDs or sequences. For each RNA with at least one MFE pair (`1,195` RNAs), we choose one paired site and one unpaired site (`2,390` cases total: `474` Dev, `1,916` Eval). Cases where the single mutation leaves the MFE fold unchanged (`D0 = 0`) are logged as neutral (`already_matches`) and excluded from recovery rates.

We run all five methods on the evaluation split and audit the primary method (`guided_beam`) against two additional checks: recovery toward `bpRNA`'s database `annotated_structure` (stratified by whether the wild-type MFE matched that annotation) and before-vs-after partition-function ensemble stability.
