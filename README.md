# RNA Mutation Profiling and Compensatory Structure Recovery

This project profiles how single-base mutations damage RNA secondary structures and searches for small compensatory edits that restore the original fold. Because biological rescue cannot erase an initiating mutation, the recovery search keeps the mutated site locked and looks for at most 3 additional substitutions under a fixed budget of 128 thermodynamic folds.

**Live Studio:** https://helixpatch.streamlit.app/

## Highlights

- **Locked-Mutation Compensatory Repair:** Unlike unconstrained inverse folding that rewrites an entire RNA, this pipeline keeps the initiating mutation fixed and finds minimal local patches (`K <= 3`) using both single-base edits and coupled 2-base stem substitutions.
- **Pre-Fold Structural Guidance (`92.87%` Exact Recovery):** Simple partner-flip rules miss unpaired disruptions (`0.00%` recovery) and wobble-triggered folding collapses. Ranking candidate edits by base-pair compatibility before folding achieves `92.87%` exact recovery (`97.79%` improved) in `16.76` mean fold calls, beating unguided beam search (`37.67%` in `96.07` calls) under the same `128`-fold cap.
- **Large-Scale Profiling and Ensemble Checks:** Combines a `287,379`-mutant vulnerability scan across `1,200` `bpRNA-1m(90)` RNAs with partition-function ensemble stability checks and an interactive web studio.

## Architecture

![System Architecture](docs/system_architecture.png)

## Repository Structure

```text
rna_structure_recovery/
├── app.py                        # Streamlit web studio
├── requirements.txt              # Pinned Python packages
├── LICENSE                       # MIT license
├── README.md                     # Project overview and usage
├── .streamlit/
│   └── config.toml               # Light theme settings
├── src/
│   ├── __init__.py
│   ├── config.py                 # Constants, paths, and search limits
│   ├── data_prep.py            # Dataset curation, EDA, stratified split
│   ├── rna_folding.py            # ViennaRNA MFE, ensemble metrics, distance, F1
│   ├── mutation_engine.py        # Mutation helper, 3L scan, case builder
│   ├── recovery_methods.py       # Move generator and 5 search methods
│   └── plot_utils.py             # Plotly circular arc diagrams and 4xL heatmap
├── scripts/
│   ├── prepare_data.py           # Curates bpRNA-90 and builds 1,200-RNA cohort
│   ├── run_mutation_scan.py      # Runs 3L scan and generates test cases
│   ├── run_benchmark.py          # Runs benchmarks and stability audits
│   ├── generate_outputs.py       # Exports all 6 CSV tables and 6 PNG figures
│   └── generate_architecture.py  # Draws the system architecture diagram
├── tests/
│   └── test_core_logic.py        # Unit tests for parsing, locks, budget, ensembles
├── data/
│   └── demo_examples.csv         # 4 pre-loaded RNA examples for the web app
├── results/
│   ├── tables/                   # 6 summary CSV tables
│   └── figures/                  # 6 result PNG figures
└── docs/
    ├── methodology.md            # Filtering rules, metrics, and algorithms
    ├── results_summary.md        # Main findings and scope
    └── system_architecture.png   # High-level pipeline overview diagram
```

## Setup and Commands

Create a Python 3.11 virtual environment and install packages:

```bash
python -m venv .venv
# Windows PowerShell: .venv\Scripts\Activate.ps1
# Linux / macOS: source .venv/bin/activate
pip install -r requirements.txt
```

Download `data/raw/bprna_90.parquet` (`https://huggingface.co/datasets/multimolecule/bprna-90/resolve/main/data.parquet`), then run tests and pipeline scripts:

```bash
pytest -q
python -m scripts.prepare_data
python -m scripts.run_mutation_scan --workers 4
python -m scripts.run_benchmark --split dev --workers 4
python -m scripts.run_benchmark --split eval --workers 4
python -m scripts.run_benchmark --task audit --workers 4
python -m scripts.generate_outputs
```

## Benchmark Results

Results below cover `1,221` structure-disrupting evaluation mutations (`835` paired, `386` unpaired; `695` neutral mutations with zero initial structural change are reported separately) at `K <= 3` and `B = 128`:

| Method | Exact Match | Partial Recovery | Total Improved | Median D1/L | Mean Fold Calls |
|---|---:|---:|---:|---:|---:|
| Guided Beam | 92.87% (1,134) | 4.91% (60) | 97.79% | 0.000 | 16.76 |
| Direct Bio Rule | 47.09% (575) | 3.60% (44) | 50.70% | 0.011 | 0.68 |
| Greedy Hill Climb | 38.49% (470) | 42.92% (524) | 81.41% | 0.012 | 82.41 |
| Unguided Beam | 37.67% (460) | 42.67% (521) | 80.34% | 0.012 | 96.07 |
| Random Search | 25.63% (313) | 45.05% (550) | 70.68% | 0.014 | 106.32 |

## Interactive Studio and Scope

Use the hosted studio at **https://helixpatch.streamlit.app/** or start it locally:

```bash
streamlit run app.py
```

**Model scope:** All folding and recovery runs apply to single linear RNAs (`30–120 nt`, `A/C/G/U` bases) with nested dot-bracket structures under `ViennaRNA 2.7.2` 2D thermodynamics (`37.0 °C`, `dangles = 2`). Pseudoknots, 3D tertiary interactions, and wet-lab kinetics sit outside this model.
