import hashlib
import random

import pandas as pd

from src.config import CASE_SEED, VALID_BASES
from src.rna_folding import compare_pairs, fold_mfe, parse_pairs


def apply_mutations(sequence, edits):
    bases = list(sequence)
    seen = set()
    for pos, new_base in edits:
        if pos in seen:
            raise ValueError(f"Duplicate mutation position: {pos}")
        if pos < 0 or pos >= len(sequence):
            raise ValueError(f"Mutation position out of range: {pos}")
        if new_base not in VALID_BASES:
            raise ValueError(f"Invalid base {new_base!r} at position {pos}")
        if new_base == sequence[pos]:
            raise ValueError(f"No-op mutation at position {pos}: {new_base}")
        seen.add(pos)
        bases[pos] = new_base
    return "".join(bases)


def scan_all_single_mutations(rna_id, sequence, ref_structure, structural_annotation):
    ref_pairs = parse_pairs(ref_structure)
    paired_sites = {idx for pair in ref_pairs for idx in pair}
    seq_len = len(sequence)
    rows = []

    for pos, ref_base in enumerate(sequence):
        for alt_base in "ACGU":
            if alt_base == ref_base:
                continue
            mut_seq = sequence[:pos] + alt_base + sequence[pos + 1 :]
            res = fold_mfe(mut_seq)
            cmp_res = compare_pairs(ref_pairs, parse_pairs(res["structure"]))
            rows.append(
                {
                    "rna_id": rna_id,
                    "position_1based": pos + 1,
                    "ref_base": ref_base,
                    "alt_base": alt_base,
                    "paired_in_mfe": pos in paired_sites,
                    "region_label": structural_annotation[pos],
                    "distance": cmp_res["distance"],
                    "norm_distance": cmp_res["distance"] / seq_len,
                    "f1": cmp_res["f1"],
                    "mutated_mfe": res["mfe"],
                }
            )
    return rows


def build_two_cases_for_rna(row, seed=CASE_SEED):
    # Pick paired and unpaired sites from wild-type structure before checking mutant folds.
    digest = hashlib.sha256(f"{row['rna_id']}:{seed}".encode("utf-8")).hexdigest()
    rng = random.Random(int(digest[:8], 16))

    ref_pairs = parse_pairs(row["reference_mfe_structure"])
    paired = sorted({idx for pair in ref_pairs for idx in pair})
    unpaired = sorted(set(range(len(row["sequence"]))) - set(paired))
    if not paired or not unpaired:
        return []

    cases = []
    for site_type, pool in [("paired", paired), ("unpaired", unpaired)]:
        pos = rng.choice(pool)
        ref_base = row["sequence"][pos]
        alt_choices = [b for b in "ACGU" if b != ref_base]
        alt_base = rng.choice(alt_choices)

        mut_seq = apply_mutations(row["sequence"], [(pos, alt_base)])
        mut_fold = fold_mfe(mut_seq)
        init_cmp = compare_pairs(ref_pairs, parse_pairs(mut_fold["structure"]))

        cases.append(
            {
                "case_id": f"{row['rna_id']}__{site_type}",
                "rna_id": row["rna_id"],
                "split": row["split"],
                "source_db": row["source_db"],
                "length": int(row["length"]),
                "length_bin": row["length_bin"],
                "site_type": site_type,
                "region_label": row["structural_annotation"][pos],
                "mutation_pos_0based": int(pos),
                "mutation_pos_1based": int(pos + 1),
                "ref_base": ref_base,
                "alt_base": alt_base,
                "wt_sequence": row["sequence"],
                "mutated_sequence": mut_seq,
                "reference_mfe_structure": row["reference_mfe_structure"],
                "annotated_structure": row["annotated_structure"],
                "wt_matches_annotation": bool(row["wt_matches_annotation"]),
                "initial_mfe_structure": mut_fold["structure"],
                "initial_mfe": float(mut_fold["mfe"]),
                "initial_distance": int(init_cmp["distance"]),
                "initial_f1": float(init_cmp["f1"]),
                "is_disrupted": bool(init_cmp["distance"] > 0),
            }
        )
    return cases


def build_all_cases(cohort_df, seed=CASE_SEED):
    sorted_df = cohort_df.sort_values("rna_id", ascending=True, kind="mergesort")
    all_cases = []
    skipped_rna_ids = []

    for _, row in sorted_df.iterrows():
        rna_cases = build_two_cases_for_rna(row, seed=seed)
        if not rna_cases:
            skipped_rna_ids.append(row["rna_id"])
        else:
            all_cases.extend(rna_cases)

    return pd.DataFrame(all_cases), skipped_rna_ids


def _agg_group(group_df, category, group_label):
    q25 = float(group_df["norm_distance"].quantile(0.25))
    q75 = float(group_df["norm_distance"].quantile(0.75))
    return {
        "category": category,
        "group_label": group_label,
        "n_mutations": int(len(group_df)),
        "pct_disrupted": float(100.0 * (group_df["distance"] > 0).mean()),
        "mean_norm_distance": float(group_df["norm_distance"].mean()),
        "median_norm_distance": float(group_df["norm_distance"].median()),
        "iqr_norm_distance": q75 - q25,
        "mean_distance": float(group_df["distance"].mean()),
        "median_distance": float(group_df["distance"].median()),
        "mean_f1": float(group_df["f1"].mean()),
    }


def build_vulnerability_table(scan_df):
    df = scan_df.copy()
    df["substitution"] = df["ref_base"] + "->" + df["alt_base"]

    rows = [
        _agg_group(df, "pairing_state", "all"),
        _agg_group(df[df["paired_in_mfe"]], "pairing_state", "paired"),
        _agg_group(df[~df["paired_in_mfe"]], "pairing_state", "unpaired"),
    ]

    for label, sub in df.groupby("region_label", sort=True):
        rows.append(_agg_group(sub, "region_label", label))

    for sub_label, sub in df.groupby("substitution", sort=True):
        rows.append(_agg_group(sub, "substitution_all", sub_label))

    paired_df = df[df["paired_in_mfe"]]
    for sub_label, sub in paired_df.groupby("substitution", sort=True):
        rows.append(_agg_group(sub, "substitution_paired", sub_label))

    return pd.DataFrame(rows)
