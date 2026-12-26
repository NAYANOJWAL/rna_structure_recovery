import pandas as pd

from src.config import (
    COHORT_SIZE,
    DEV_FRACTION,
    EXPECTED_SHA256,
    PROCESSED_DIR,
    RAW_DATA_PATH,
    SPLIT_SEED,
    TABLES_DIR,
)
from src.data_prep import (
    add_reference_mfe,
    audit_dev_eval_overlap,
    build_eda_summary,
    curate_bprna,
    sample_stratified_cohort,
    split_dev_eval,
    verify_sha256,
)


def main():
    PROCESSED_DIR.mkdir(parents=True, exist_ok=True)
    TABLES_DIR.mkdir(parents=True, exist_ok=True)

    sha256_digest = verify_sha256(RAW_DATA_PATH, EXPECTED_SHA256)
    print(f"SHA-256 verified: {sha256_digest}")

    raw_df = pd.read_parquet(RAW_DATA_PATH)
    curated_df, curation_summary_df = curate_bprna(raw_df)

    cohort_df = sample_stratified_cohort(curated_df, n_total=COHORT_SIZE, seed=SPLIT_SEED)
    cohort_df = split_dev_eval(cohort_df, dev_fraction=DEV_FRACTION, seed=SPLIT_SEED)
    cohort_df = add_reference_mfe(cohort_df)

    eda_summary_df = build_eda_summary(curated_df, cohort_df)
    overlap_per_eval_df, overlap_summary_dict = audit_dev_eval_overlap(cohort_df)

    curated_df.to_parquet(PROCESSED_DIR / "curated.parquet", index=False)
    cohort_df.to_parquet(PROCESSED_DIR / "cohort_1200.parquet", index=False)
    overlap_per_eval_df.to_csv(PROCESSED_DIR / "dev_eval_overlap.csv", index=False)
    curation_summary_df.to_csv(TABLES_DIR / "curation_summary.csv", index=False)
    eda_summary_df.to_csv(TABLES_DIR / "cohort_eda_summary.csv", index=False)

    print("\nCuration Summary:")
    print(curation_summary_df.to_string(index=False))

    dev_count = int((cohort_df["split"] == "dev").sum())
    eval_count = int((cohort_df["split"] == "eval").sum())
    zero_pair_count = int((cohort_df["ref_pair_count"] == 0).sum())
    zero_unpaired_count = int((cohort_df["ref_unpaired_count"] == 0).sum())
    match_true = int(cohort_df["wt_matches_annotation"].sum())
    match_false = int((~cohort_df["wt_matches_annotation"]).sum())
    print(
        f"\nCohort counts: total={len(cohort_df)}, dev={dev_count}, eval={eval_count}, "
        f"ref_zero_pairs={zero_pair_count}, ref_zero_unpaired={zero_unpaired_count}, "
        f"wt_matches_annotation_true={match_true}, wt_matches_annotation_false={match_false}"
    )

    curated_db = curated_df["source_db"].value_counts()
    dev_db = cohort_df[cohort_df["split"] == "dev"]["source_db"].value_counts()
    eval_db = cohort_df[cohort_df["split"] == "eval"]["source_db"].value_counts()
    all_dbs = sorted(set(curated_db.index) | set(dev_db.index) | set(eval_db.index))
    db_df = pd.DataFrame(
        [
            {
                "source_db": db,
                "curated": int(curated_db.get(db, 0)),
                "dev": int(dev_db.get(db, 0)),
                "eval": int(eval_db.get(db, 0)),
            }
            for db in all_dbs
        ]
    )
    print("\nSource DB Breakdown:")
    print(db_df.to_string(index=False))

    print("\nDev/Eval Overlap Summary:")
    print(overlap_summary_dict)

    print("\nCohort EDA Summary:")
    print(eda_summary_df.to_string(index=False))


if __name__ == "__main__":
    main()
