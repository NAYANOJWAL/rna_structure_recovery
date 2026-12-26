import hashlib
import math

import pandas as pd

from src.config import (
    COHORT_SIZE,
    DEV_FRACTION,
    MAX_LEN,
    MIN_LEN,
    SPLIT_SEED,
    VALID_BASES,
    VALID_PAIRS,
)
from src.rna_folding import compare_pairs, fold_mfe, parse_pairs


def verify_sha256(path, expected):
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if digest != expected.lower():
        raise ValueError(f"SHA-256 mismatch: expected {expected}, got {digest}")
    return digest


def assign_length_bin(length):
    if length <= 60:
        return "30-60"
    if length <= 90:
        return "61-90"
    return "91-120"


def _is_nested_dot_bracket(structure):
    try:
        parse_pairs(structure)
        return True
    except ValueError:
        return False


def _has_valid_pairs(sequence, structure):
    pairs = parse_pairs(structure)
    if not pairs:
        return False
    for i, j in pairs:
        if j - i <= 3:
            return False
        if (sequence[i] + sequence[j]) not in VALID_PAIRS:
            return False
    return True


def _log_rule(summary_rows, rule_order, rule_name, input_rows, kept_rows):
    summary_rows.append(
        {
            "rule_order": rule_order,
            "rule_name": rule_name,
            "input_rows": int(input_rows),
            "kept_rows": int(kept_rows),
            "rejected_rows": int(input_rows - kept_rows),
        }
    )


def curate_bprna(raw_df):
    df = raw_df.copy()
    summary_rows = []
    required_cols = ["id", "sequence", "secondary_structure", "structural_annotation"]

    # Rule 1: drop missing or blank fields, then normalize strings
    input_rows = len(df)
    mask = pd.Series(True, index=df.index)
    for col in required_cols:
        mask = mask & df[col].notna() & (df[col].astype(str).str.strip() != "")
    df = df[mask].copy()
    for col in required_cols:
        df[col] = df[col].astype(str).str.strip()
    df["sequence"] = df["sequence"].str.upper()
    _log_rule(summary_rows, 1, "non_empty_fields", input_rows, len(df))

    # Rule 2: standard ACGU bases only
    input_rows = len(df)
    mask = df["sequence"].map(lambda s: set(s) <= VALID_BASES)
    df = df[mask].copy()
    _log_rule(summary_rows, 2, "valid_acgu_bases", input_rows, len(df))

    # Rule 3: matching lengths across sequence, structure, and annotation
    input_rows = len(df)
    seq_len = df["sequence"].str.len()
    mask = (seq_len == df["secondary_structure"].str.len()) & (
        seq_len == df["structural_annotation"].str.len()
    )
    df = df[mask].copy()
    _log_rule(summary_rows, 3, "equal_lengths", input_rows, len(df))

    # Rule 4: nested dot-bracket syntax using only (, ), .
    input_rows = len(df)
    mask = df["secondary_structure"].map(_is_nested_dot_bracket)
    df = df[mask].copy()
    _log_rule(summary_rows, 4, "nested_dot_bracket", input_rows, len(df))

    # Rule 5: at least one pair, hairpin loop > 3 nt, and canonical or GU wobble pairs
    input_rows = len(df)
    mask = [
        _has_valid_pairs(seq, struct)
        for seq, struct in zip(df["sequence"], df["secondary_structure"])
    ]
    df = df[mask].copy()
    _log_rule(summary_rows, 5, "valid_pairs_and_hairpins", input_rows, len(df))

    # Rule 6: sequence length window
    input_rows = len(df)
    lengths = df["sequence"].str.len()
    df = df[(lengths >= MIN_LEN) & (lengths <= MAX_LEN)].copy()
    _log_rule(summary_rows, 6, "length_30_to_120", input_rows, len(df))

    # Rule 7: drop conflicting sequence duplicates; keep lexicographically smallest id otherwise
    input_rows = len(df)
    struct_nunique = df.groupby("sequence")["secondary_structure"].transform("nunique")
    df = df[struct_nunique == 1].copy()
    df = df.sort_values("id", ascending=True, kind="mergesort")
    df = df.drop_duplicates(subset=["sequence"], keep="first").copy()
    _log_rule(summary_rows, 7, "deduplicate_sequences", input_rows, len(df))

    # Rule 8: rename core columns and derive sequence/structure features
    input_rows = len(df)
    df = df.rename(columns={"id": "rna_id", "secondary_structure": "annotated_structure"})
    df["source_db"] = df["rna_id"].map(
        lambda rna_id: rna_id.split("_")[1] if "_" in rna_id else rna_id
    )
    df["length"] = df["sequence"].str.len()
    df["length_bin"] = df["length"].map(assign_length_bin)
    df["gc_fraction"] = [
        (seq.count("G") + seq.count("C")) / length
        for seq, length in zip(df["sequence"], df["length"])
    ]
    df["pair_count"] = df["annotated_structure"].map(lambda s: len(parse_pairs(s)))
    df["paired_fraction"] = (2 * df["pair_count"]) / df["length"]
    df["seq_sha256"] = df["sequence"].map(
        lambda s: hashlib.sha256(s.encode("utf-8")).hexdigest()
    )
    _log_rule(summary_rows, 8, "feature_extraction", input_rows, len(df))

    curated_df = df.sort_values("rna_id", ascending=True, kind="mergesort").reset_index(drop=True)
    assert len(raw_df) == len(curated_df) + sum(r["rejected_rows"] for r in summary_rows)
    return curated_df, pd.DataFrame(summary_rows)


def _largest_remainder_alloc(counts, total, min_one=False):
    total = int(total)
    if total > int(counts.sum()):
        raise ValueError("Requested total exceeds available stratum counts")

    exact = counts * (total / counts.sum())
    alloc = exact.map(math.floor).astype(int)
    if min_one and total >= len(counts):
        for name in counts.index:
            if counts[name] >= 1 and alloc[name] < 1:
                alloc[name] = 1
    alloc = alloc.clip(upper=counts)

    remaining = total - int(alloc.sum())
    while remaining > 0:
        eligible = [name for name in counts.index if alloc[name] < counts[name]]
        eligible.sort(
            key=lambda name: (float(exact[name] - alloc[name]), int(counts[name]), str(name)),
            reverse=True,
        )
        for name in eligible[:remaining]:
            alloc[name] += 1
            remaining -= 1

    while remaining < 0:
        eligible = [name for name in counts.index if alloc[name] > 1]
        eligible.sort(
            key=lambda name: (float(exact[name] - alloc[name]), str(name)),
        )
        for name in eligible[:-remaining]:
            alloc[name] -= 1
            remaining += 1

    assert int(alloc.sum()) == total
    assert (alloc <= counts).all()
    return alloc.astype(int)


def sample_stratified_cohort(curated_df, n_total=COHORT_SIZE, seed=SPLIT_SEED):
    df = curated_df.sort_values("rna_id", ascending=True, kind="mergesort").reset_index(drop=True)
    df["stratum"] = df["length_bin"] + "_" + df["source_db"]
    counts = df["stratum"].value_counts().sort_index()
    alloc = _largest_remainder_alloc(counts, n_total, min_one=True)

    parts = []
    for stratum_name in sorted(alloc.index):
        n_take = int(alloc[stratum_name])
        if n_take > 0:
            sub = df[df["stratum"] == stratum_name]
            parts.append(sub.sample(n=n_take, random_state=seed))

    cohort = pd.concat(parts, axis=0).drop(columns=["stratum"])
    cohort = cohort.sort_values("rna_id", ascending=True, kind="mergesort").reset_index(drop=True)
    assert len(cohort) == n_total
    assert cohort["rna_id"].nunique() == n_total
    return cohort


def split_dev_eval(cohort_df, dev_fraction=DEV_FRACTION, seed=SPLIT_SEED):
    df = cohort_df.sort_values("rna_id", ascending=True, kind="mergesort").reset_index(drop=True)
    stratum = df["length_bin"] + "_" + df["source_db"]
    counts = stratum.value_counts().sort_index()
    dev_total = int(round(len(df) * dev_fraction))
    alloc = _largest_remainder_alloc(counts, dev_total, min_one=False)

    dev_indices = []
    for stratum_name in sorted(alloc.index):
        n_take = int(alloc[stratum_name])
        if n_take > 0:
            sub = df[stratum == stratum_name]
            dev_indices.extend(sub.sample(n=n_take, random_state=seed + 1).index.tolist())

    df["split"] = "eval"
    df.loc[dev_indices, "split"] = "dev"

    dev_df = df[df["split"] == "dev"]
    eval_df = df[df["split"] == "eval"]
    assert set(dev_df["rna_id"]).isdisjoint(set(eval_df["rna_id"]))
    assert set(dev_df["seq_sha256"]).isdisjoint(set(eval_df["seq_sha256"]))
    return df


def add_reference_mfe(cohort_df):
    df = cohort_df.copy()
    ref_structures = []
    ref_mfes = []
    ref_pair_counts = []
    ref_unpaired_counts = []
    wt_distances = []
    wt_f1s = []
    wt_matches = []

    for seq, annot_struct in zip(df["sequence"], df["annotated_structure"]):
        mfe_res = fold_mfe(seq)
        ref_struct = mfe_res["structure"]
        annot_pairs = parse_pairs(annot_struct)
        ref_pairs = parse_pairs(ref_struct)
        cmp_res = compare_pairs(annot_pairs, ref_pairs)

        ref_structures.append(ref_struct)
        ref_mfes.append(mfe_res["mfe"])
        ref_pair_counts.append(len(ref_pairs))
        ref_unpaired_counts.append(ref_struct.count("."))
        wt_distances.append(cmp_res["distance"])
        wt_f1s.append(cmp_res["f1"])
        wt_matches.append(cmp_res["distance"] == 0)

    df["reference_mfe_structure"] = ref_structures
    df["reference_mfe"] = ref_mfes
    df["ref_pair_count"] = ref_pair_counts
    df["ref_unpaired_count"] = ref_unpaired_counts
    df["wt_annot_distance"] = wt_distances
    df["wt_annot_f1"] = wt_f1s
    df["wt_matches_annotation"] = wt_matches
    return df


def build_eda_summary(curated_df, cohort_df):
    subsets = [
        ("curated_all", curated_df),
        ("curated_30-60", curated_df[curated_df["length_bin"] == "30-60"]),
        ("curated_61-90", curated_df[curated_df["length_bin"] == "61-90"]),
        ("curated_91-120", curated_df[curated_df["length_bin"] == "91-120"]),
        ("cohort_all", cohort_df),
        ("cohort_30-60", cohort_df[cohort_df["length_bin"] == "30-60"]),
        ("cohort_61-90", cohort_df[cohort_df["length_bin"] == "61-90"]),
        ("cohort_91-120", cohort_df[cohort_df["length_bin"] == "91-120"]),
        ("dev_all", cohort_df[cohort_df["split"] == "dev"]),
        ("eval_all", cohort_df[cohort_df["split"] == "eval"]),
    ]

    rows = []
    for subset_name, sub_df in subsets:
        n_rnas = len(sub_df)
        metric_series = {
            "length": sub_df["length"],
            "gc_pct": 100.0 * sub_df["gc_fraction"],
            "pair_count": sub_df["pair_count"],
            "paired_fraction": sub_df["paired_fraction"],
        }
        for metric_name, values in metric_series.items():
            q25 = float(values.quantile(0.25))
            q75 = float(values.quantile(0.75))
            rows.append(
                {
                    "subset": subset_name,
                    "n_rnas": int(n_rnas),
                    "metric": metric_name,
                    "min": float(values.min()),
                    "median": float(values.median()),
                    "iqr": q75 - q25,
                    "max": float(values.max()),
                }
            )
    return pd.DataFrame(rows)


def audit_dev_eval_overlap(cohort_df):
    dev_df = cohort_df[cohort_df["split"] == "dev"].reset_index(drop=True)
    eval_df = cohort_df[cohort_df["split"] == "eval"].reset_index(drop=True)

    dev_kmers = [
        (row["rna_id"], {row["sequence"][i : i + 5] for i in range(len(row["sequence"]) - 4)})
        for _, row in dev_df.iterrows()
    ]

    eval_rows = []
    for _, row in eval_df.iterrows():
        seq = row["sequence"]
        eval_set = {seq[i : i + 5] for i in range(len(seq) - 4)}
        best_jaccard = -1.0
        best_dev_id = None
        for dev_id, dev_set in dev_kmers:
            union_size = len(eval_set | dev_set)
            jaccard = (len(eval_set & dev_set) / union_size) if union_size > 0 else 0.0
            if jaccard > best_jaccard:
                best_jaccard = jaccard
                best_dev_id = dev_id
        eval_rows.append(
            {
                "rna_id": row["rna_id"],
                "source_db": row["source_db"],
                "length": int(row["length"]),
                "length_bin": row["length_bin"],
                "best_dev_rna_id": best_dev_id,
                "max_5mer_jaccard": float(best_jaccard),
            }
        )

    overlap_per_eval_df = pd.DataFrame(eval_rows)
    jaccards = overlap_per_eval_df["max_5mer_jaccard"]

    all_dbs = sorted(set(dev_df["source_db"]) | set(eval_df["source_db"]))
    dev_db_counts = dev_df["source_db"].value_counts().to_dict()
    eval_db_counts = eval_df["source_db"].value_counts().to_dict()
    source_db_counts = {
        db: {"dev": int(dev_db_counts.get(db, 0)), "eval": int(eval_db_counts.get(db, 0))}
        for db in all_dbs
    }

    overlap_summary_dict = {
        "dev_rnas": int(len(dev_df)),
        "eval_rnas": int(len(eval_df)),
        "shared_ids": int(len(set(dev_df["rna_id"]) & set(eval_df["rna_id"]))),
        "shared_seq_hashes": int(len(set(dev_df["seq_sha256"]) & set(eval_df["seq_sha256"]))),
        "median_max_5mer_jaccard": float(jaccards.median()),
        "p95_max_5mer_jaccard": float(jaccards.quantile(0.95)),
        "max_5mer_jaccard": float(jaccards.max()),
        "eval_ge_0_5_jaccard": int((jaccards >= 0.5).sum()),
        "source_db_counts": source_db_counts,
    }
    return overlap_per_eval_df, overlap_summary_dict
