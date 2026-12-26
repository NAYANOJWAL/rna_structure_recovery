# RNA Mutation Profiling and Compensatory Structure Recovery

This project measures how single-letter mutations damage RNA secondary structures and searches for small compensatory edits that restore the original fold. Because biological adaptation cannot simply erase an initiating mutation, the search keeps the mutated site locked and looks for up to 3 additional base substitutions within a fixed budget of 128 thermodynamic folds.

**Live Interactive App:** https://helixpatch.streamlit.app/

## Core Capabilities

1. **Mutation Vulnerability Profiling:** Curates the `bpRNA-1m(90)` dataset down to `5,703` clean nested RNAs (`30–120 nt`) and runs an exhaustive `3L` single-mutation scan across a `1,200`-RNA stratified cohort (`287,379` mutant folds).
2. **Controlled Recovery Benchmark:** Compares five recovery strategies—Random Search, Direct Bio Rule, Greedy Hill Climb, Unguided Beam, and Guided Beam—across `2,390` paired and unpaired mutation cases split RNA-disjoint into `474` Dev and `1,916` Eval cases.
3. **Stability Audits and Live Studio:** Evaluates the winning method against external `bpRNA` structure annotations and ViennaRNA Boltzmann ensembles, and provides an interactive Streamlit Live Recovery Studio.

## Repository Structure

```text
rna_structure_recovery/
├── app.py                        # Streamlit Live Recovery Studio
├── requirements.txt              # Pinned Python dependencies
├── LICENSE                       # MIT license
├── README.md                     # Project overview and usage
├── src/
│   ├── __init__.py
│   ├── config.py                 # Seeds, paths, folding settings, search limits
│   ├── data_prep.py              # Dataset curation, EDA, stratified split
│   ├── rna_folding.py            # ViennaRNA MFE, ensemble metrics, distance, F1
│   ├── mutation_engine.py        # Mutation helper, 3L scan, case builder
│   ├── recovery_methods.py       # Shared move generator and 5 search methods
│   └── plot_utils.py             # Plotly circular arc diagrams and 4xL heatmap
├── scripts/
│   ├── prepare_data.py           # Curates bpRNA-90 and builds 1,200-RNA cohort
│   ├── run_mutation_scan.py      # Runs 3L scan and generates benchmark cases
│   ├── run_benchmark.py          # Runs Dev/Eval benchmarks, sensitivity, audits
│   └── generate_outputs.py       # Builds all 6 CSV tables and 6 PNG figures
├── tests/
│   └── test_core_logic.py        # Unit checks for parsing, locks, budget, ensembles
├── data/
│   └── demo_examples.csv         # 4 verified Eval examples for the live app
├── results/
│   ├── tables/                   # 6 finalized result CSV tables
│   └── figures/                  # 6 publication-ready PNG figures
└── docs/
    ├── methodology.md            # Data rules, metrics, algorithms, split protocol
    └── results_summary.md        # Measured findings and honest project limits
```

## Setup and Commands

Create a Python 3.11 virtual environment and install dependencies:

```bash
python -m venv .venv
# Windows PowerShell: .venv\Scripts\Activate.ps1
# Linux / macOS: source .venv/bin/activate
pip install -r requirements.txt
```

Download `data/raw/bprna_90.parquet` (`https://huggingface.co/datasets/multimolecule/bprna-90/resolve/main/data.parquet`), then run the tests and pipeline:

```bash
pytest -q
python -m scripts.prepare_data
python -m scripts.run_mutation_scan --workers 4
python -m scripts.run_benchmark --split dev --workers 4
python -m scripts.run_benchmark --task dev_sensitivity --workers 4
python -m scripts.run_benchmark --split eval --workers 4
python -m scripts.run_benchmark --task audit --workers 4
python -m scripts.generate_outputs
```

## Held-Out Eval Results (`1,221` Disrupted Cases)

We separate the `695` harmless Eval mutations (`D0 = 0`) before scoring recovery so zero-edit cases do not inflate accuracy. On the `1,221` disrupted Eval cases (`835` paired, `386` unpaired) with `K <= 3` and `B = 128`:

| Method | Exact Match (%) | Partial Recovery (%) | Total Improved (%) | Median D1/L | Mean Fold Calls |
|---|---:|---:|---:|---:|---:|
| Guided Beam | 92.87% (1,134) | 4.91% (60) | 97.79% | 0.000 | 16.76 |
| Direct Bio Rule | 47.09% (575) | 3.60% (44) | 50.70% | 0.011 | 0.68 |
| Greedy Hill Climb | 38.49% (470) | 42.92% (524) | 81.41% | 0.012 | 82.41 |
| Unguided Beam | 37.67% (460) | 42.67% (521) | 80.34% | 0.012 | 96.07 |
| Random Search | 25.63% (313) | 45.05% (550) | 70.68% | 0.014 | 106.32 |

## Live Recovery Studio and Scope Limits

Access the deployed studio online at **https://helixpatch.streamlit.app/** or start it locally:

Start the interactive app locally:

```bash
streamlit run app.py
```

**Scope limits:** This pipeline models single linear RNAs (`30–120 nt`, `A/C/G/U` only) with nested dot-bracket structures under `ViennaRNA 2.7.2` 2D thermodynamics (`37.0 C`, `dangles = 2`). It does not predict pseudoknots, 3D tertiary interactions, cellular kinetics, or experimental function.
