import argparse
from concurrent.futures import ProcessPoolExecutor
import time

import pandas as pd

from src.config import CASE_SEED, PROCESSED_DIR, TABLES_DIR
from src.mutation_engine import (
    build_all_cases,
    build_vulnerability_table,
    scan_all_single_mutations,
)


def _scan_worker(task):
    rna_id, sequence, ref_structure, structural_annotation = task
    return scan_all_single_mutations(rna_id, sequence, ref_structure, structural_annotation)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()

    start_time = time.perf_counter()
    PROCESSED_DIR.mkdir(parents=True, exist_ok=True)
    TABLES_DIR.mkdir(parents=True, exist_ok=True)

    cohort_df = pd.read_parquet(PROCESSED_DIR / "cohort_1200.parquet")
    tasks = list(
        zip(
            cohort_df["rna_id"],
            cohort_df["sequence"],
            cohort_df["reference_mfe_structure"],
            cohort_df["structural_annotation"],
        )
    )

    all_rows = []
    if args.workers > 1:
        with ProcessPoolExecutor(max_workers=args.workers) as executor:
            for chunk in executor.map(_scan_worker, tasks, chunksize=10):
                all_rows.extend(chunk)
    else:
        for task in tasks:
            all_rows.extend(_scan_worker(task))

    scan_df = pd.DataFrame(all_rows)
    expected_counts = dict(zip(cohort_df["rna_id"], 3 * cohort_df["length"]))
    actual_counts = scan_df["rna_id"].value_counts().to_dict()
    assert len(scan_df) == int((3 * cohort_df["length"]).sum())
    assert actual_counts == expected_counts

    vuln_df = build_vulnerability_table(scan_df)
    cases_df, skipped_rna_ids = build_all_cases(cohort_df, seed=CASE_SEED)

    scan_df.to_parquet(PROCESSED_DIR / "mutation_scan.parquet", index=False)
    cases_df.to_parquet(PROCESSED_DIR / "cases.parquet", index=False)
    vuln_df.to_csv(TABLES_DIR / "mutation_vulnerability.csv", index=False)

    elapsed = time.perf_counter() - start_time
    print(f"Elapsed seconds: {elapsed:.2f}")
    print(f"Total RNAs scanned: {len(cohort_df)}")
    print(f"Total mutant folds: {len(scan_df)}")
    print(f"Skipped RNAs ({len(skipped_rna_ids)}): {skipped_rna_ids}")

    print("\nMutation Vulnerability Table:")
    print(vuln_df.to_string(index=False))

    case_detail = (
        cases_df.groupby(["split", "site_type", "is_disrupted"], as_index=False)
        .size()
        .rename(columns={"size": "n_cases"})
    )
    case_summary = cases_df.groupby(["split", "site_type"], as_index=False).agg(
        total_cases=("case_id", "count"),
        disrupted_cases=("is_disrupted", "sum"),
    )
    case_summary["pct_disrupted"] = (
        100.0 * case_summary["disrupted_cases"] / case_summary["total_cases"]
    )

    print("\nCase Counts Breakdown (split, site_type, is_disrupted):")
    print(case_detail.to_string(index=False))

    print("\nCase Disruption Summary (split, site_type):")
    print(case_summary.to_string(index=False))


if __name__ == "__main__":
    main()
