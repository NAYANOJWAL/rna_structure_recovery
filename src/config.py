from pathlib import Path

ROOT_DIR = Path(__file__).resolve().parent.parent
RAW_DATA_PATH = ROOT_DIR / "data" / "raw" / "bprna_90.parquet"
PROCESSED_DIR = ROOT_DIR / "data" / "processed"
TABLES_DIR = ROOT_DIR / "results" / "tables"
FIGURES_DIR = ROOT_DIR / "results" / "figures"

EXPECTED_SHA256 = "9866dff9d7174aa8a825b45a06f25056e4f7ccec7cf7ccab1d8c837344f84105"

MIN_LEN = 30
MAX_LEN = 120
VALID_BASES = frozenset("ACGU")
VALID_PAIRS = frozenset({"AU", "UA", "GC", "CG", "GU", "UG"})

TEMPERATURE = 37.0
DANGLES = 2

COHORT_SIZE = 1200
DEV_FRACTION = 0.20
SPLIT_SEED = 43
CASE_SEED = 42
SEARCH_SEED = 42

MAX_EDITS = 3
FOLD_BUDGET = 128
BEAM_WIDTH = 4
BRANCH_LIMIT = 14
