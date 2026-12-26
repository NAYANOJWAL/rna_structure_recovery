import argparse
from concurrent.futures import ProcessPoolExecutor
import time

import pandas as pd

from src.config import (
    BEAM_WIDTH,
    BRANCH_LIMIT,
    FOLD_BUDGET,
    MAX_EDITS,
    PROCESSED_DIR,
    SEARCH_SEED,
)
from src.recovery_methods import run_recovery
from src.rna_folding import fold_ensemble


METHODS = ("random", "direct_bio_rule", "greedy", "unguided_beam", "guided_beam")


def _run_case_worker(task):
    case_dict, method_name, target_col, fold_budget, beam_width, branch_limit = task
    target_struct = case_dict[target_col]
    pos = int(case_dict["mutation_pos_0based"])
    locked = [pos]

    seed_fold = None
    if target_col == "reference_mfe_structure":
        seed_fold = {
            "structure": case_dict["initial_mfe_structure"],
            "mfe": float(case_dict["initial_mfe"]),
        }

    res = run_recovery(
        method_name,
        case_dict["mutated_sequence"],
        target_struct,
        locked,
        max_edits=MAX_EDITS,
        fold_budget=fold_budget,
        beam_width=beam_width,
        branch_limit=branch_limit,
        seed=SEARCH_SEED,
        seed_fold=seed_fold,
    )

    locked_ok = (res["best_sequence"][pos] == case_dict["mutated_sequence"][pos]) and all(
        p != pos for p, _ in res["edits"]
    )
    edits_ok = (res["edit_count"] <= MAX_EDITS) and (len(res["edits"]) == res["edit_count"])
    budget_ok = res["fold_calls"] <= fold_budget

    length = int(case_dict["length"])
    row = {
        "case_id": case_dict["case_id"],
        "rna_id": case_dict["rna_id"],
        "split": case_dict["split"],
        "source_db": case_dict["source_db"],
        "length": length,
        "length_bin": case_dict["length_bin"],
        "site_type": case_dict["site_type"],
        "region_label": case_dict["region_label"],
        "mutation_pos_0based": pos,
        "wt_matches_annotation": bool(case_dict["wt_matches_annotation"]),
        "method": method_name,
        "target_type": target_col,
        "outcome": res["outcome"],
        "initial_distance": int(res["initial_distance"]),
        "final_distance": int(res["final_distance"]),
        "initial_f1": float(res["initial_f1"]),
        "final_f1": float(res["final_f1"]),
        "recovery_pct": res["recovery_pct"],
        "initial_norm_distance": float(res["initial_distance"] / length),
        "final_norm_distance": float(res["final_distance"] / length),
        "best_sequence": res["best_sequence"],
        "best_structure": res["best_structure"],
        "best_mfe": float(res["best_mfe"]),
        "edits_str": ";".join(f"{p + 1}:{b}" for p, b in res["edits"]),
        "edit_count": int(res["edit_count"]),
        "fold_calls": int(res["fold_calls"]),
        "runtime_sec": float(res["runtime_sec"]),
        "locked_ok": bool(locked_ok),
        "edits_ok": bool(edits_ok),
        "budget_ok": bool(budget_ok),
    }
    for k in (1, 2, 3):
        entry_k = res["best_by_k"][k]
        row[f"k{k}_outcome"] = entry_k["outcome"]
        row[f"k{k}_distance"] = int(entry_k["distance"])
        row[f"k{k}_norm_distance"] = float(entry_k["distance"] / length)
        row[f"k{k}_f1"] = float(entry_k["f1"])
        row[f"k{k}_recovery_pct"] = entry_k["recovery_pct"]
        row[f"k{k}_edit_count"] = int(entry_k["edit_count"])
    return row


def _ensemble_worker(row_dict):
    mut_ens = fold_ensemble(row_dict["mutated_sequence"], row_dict["reference_mfe_structure"])
    best_ens = fold_ensemble(row_dict["best_sequence"], row_dict["reference_mfe_structure"])
    return {
        "case_id": row_dict["case_id"],
        "rna_id": row_dict["rna_id"],
        "site_type": row_dict["site_type"],
        "method": row_dict["method"],
        "outcome": row_dict["outcome"],
        "initial_distance": int(row_dict["initial_distance"]),
        "final_distance": int(row_dict["final_distance"]),
        "mut_mfe_structure": mut_ens["mfe_structure"],
        "mut_mfe": float(mut_ens["mfe"]),
        "mut_pf_energy": float(mut_ens["pf_energy"]),
        "mut_ensemble_defect": float(mut_ens["ensemble_defect"]),
        "mut_target_prob": float(mut_ens["target_prob"]),
        "best_ensemble_defect": float(best_ens["ensemble_defect"]),
        "best_target_prob": float(best_ens["target_prob"]),
        "best_pf_energy": float(best_ens["pf_energy"]),
        "delta_ensemble_defect": float(
            best_ens["ensemble_defect"] - mut_ens["ensemble_defect"]
        ),
        "delta_target_prob": float(best_ens["target_prob"] - mut_ens["target_prob"]),
    }


def _run_tasks_parallel(worker_fn, tasks, workers):
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as executor:
            return list(executor.map(worker_fn, tasks, chunksize=10))
    return [worker_fn(task) for task in tasks]


def select_primary_method(dev_df):
    disrupted = dev_df[dev_df["initial_distance"] > 0]
    rows = []
    for method in sorted(disrupted["method"].unique()):
        sub = disrupted[disrupted["method"] == method]
        rows.append(
            {
                "method": method,
                "n_disrupted": int(len(sub)),
                "exact_rate": float((sub["outcome"] == "exact_match").mean()),
                "median_d1_norm": float(sub["final_norm_distance"].median()),
                "median_edits": float(sub["edit_count"].median()),
            }
        )
    summary_df = pd.DataFrame(rows)
    summary_df = summary_df.sort_values(
        by=["exact_rate", "median_d1_norm", "median_edits", "method"],
        ascending=[False, True, True, True],
        kind="mergesort",
    ).reset_index(drop=True)
    winning_method = str(summary_df.iloc[0]["method"])
    return winning_method, summary_df


def summarize_benchmark(df):
    method_order = [m for m in METHODS if m in set(df["method"])]
    extra_methods = sorted(set(df["method"]) - set(method_order))
    rows = []

    for method in method_order + extra_methods:
        sub = df[df["method"] == method]
        dis = sub[sub["initial_distance"] > 0]
        n_dis = len(dis)
        exact_n = int((dis["outcome"] == "exact_match").sum())
        partial_n = int((dis["outcome"] == "partial_recovery").sum())
        no_imp_n = int((dis["outcome"] == "no_improvement").sum())

        exact_pct = (100.0 * exact_n / n_dis) if n_dis > 0 else 0.0
        partial_pct = (100.0 * partial_n / n_dis) if n_dis > 0 else 0.0
        no_imp_pct = (100.0 * no_imp_n / n_dis) if n_dis > 0 else 0.0

        rows.append(
            {
                "method": method,
                "scheduled": int(len(sub)),
                "harmless": int((sub["initial_distance"] == 0).sum()),
                "disrupted": int(n_dis),
                "exact_n": exact_n,
                "exact_pct": exact_pct,
                "partial_n": partial_n,
                "partial_pct": partial_pct,
                "improved_pct": exact_pct + partial_pct,
                "no_imp_pct": no_imp_pct,
                "median_recovery_pct": float(dis["recovery_pct"].median()) if n_dis > 0 else 0.0,
                "median_d1_norm": float(dis["final_norm_distance"].median()) if n_dis > 0 else 0.0,
                "median_edits": float(dis["edit_count"].median()) if n_dis > 0 else 0.0,
                "mean_fold_calls": float(dis["fold_calls"].mean()) if n_dis > 0 else 0.0,
                "mean_runtime_sec": float(dis["runtime_sec"].mean()) if n_dis > 0 else 0.0,
            }
        )
    return pd.DataFrame(rows)


def _assert_legality(df):
    assert bool(df["locked_ok"].all())
    assert bool(df["edits_ok"].all())
    assert bool(df["budget_ok"].all())


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--split", choices=("dev", "eval"), default=None)
    parser.add_argument(
        "--task", choices=("benchmark", "dev_sensitivity", "audit"), default="benchmark"
    )
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--method", type=str, default=None)
    args = parser.parse_args()

    start_t = time.perf_counter()
    PROCESSED_DIR.mkdir(parents=True, exist_ok=True)
    cases_df = pd.read_parquet(PROCESSED_DIR / "cases.parquet")

    if args.task == "benchmark":
        if args.split is None:
            raise ValueError("--split ('dev' or 'eval') is required for --task benchmark")

        sub_df = cases_df[cases_df["split"] == args.split]
        case_dicts = sub_df.to_dict(orient="records")
        tasks = [
            (case_dict, method, "reference_mfe_structure", FOLD_BUDGET, BEAM_WIDTH, BRANCH_LIMIT)
            for case_dict in case_dicts
            for method in METHODS
        ]
        rows = _run_tasks_parallel(_run_case_worker, tasks, args.workers)
        df = pd.DataFrame(rows)
        _assert_legality(df)

        out_path = PROCESSED_DIR / f"benchmark_{args.split}.parquet"
        df.to_parquet(out_path, index=False)

        elapsed = time.perf_counter() - start_t
        print(f"Elapsed seconds ({args.split} benchmark): {elapsed:.2f}")
        print("\nOverall Benchmark Summary:")
        print(summarize_benchmark(df).to_string(index=False))

        for site_type in ("paired", "unpaired"):
            site_df = df[df["site_type"] == site_type]
            print(f"\nBenchmark Summary (site_type={site_type}):")
            print(summarize_benchmark(site_df).to_string(index=False))

        if args.split == "dev":
            winner, rank_df = select_primary_method(df)
            print("\nPreregistered Dev Ranking:")
            print(rank_df.to_string(index=False))
            print(f"\nSelected primary method: {winner}")

    elif args.task == "dev_sensitivity":
        dev_disrupted = cases_df[(cases_df["split"] == "dev") & (cases_df["is_disrupted"])]
        case_dicts = dev_disrupted.to_dict(orient="records")

        sweep_specs = [
            ("fold_budget", 64, 4),
            ("fold_budget", 128, 4),
            ("fold_budget", 256, 4),
            ("beam_width", 128, 2),
            ("beam_width", 128, 4),
            ("beam_width", 128, 8),
        ]

        all_rows = []
        summary_rows = []
        for sweep_type, budget, width in sweep_specs:
            tasks = [
                (case_dict, "guided_beam", "reference_mfe_structure", budget, width, BRANCH_LIMIT)
                for case_dict in case_dicts
            ]
            sweep_rows = _run_tasks_parallel(_run_case_worker, tasks, args.workers)
            sweep_df = pd.DataFrame(sweep_rows)
            _assert_legality(sweep_df)
            sweep_df["sweep_type"] = sweep_type
            sweep_df["fold_budget"] = int(budget)
            sweep_df["beam_width"] = int(width)
            all_rows.append(sweep_df)

            exact_pct = float(100.0 * (sweep_df["outcome"] == "exact_match").mean())
            partial_pct = float(100.0 * (sweep_df["outcome"] == "partial_recovery").mean())
            summary_rows.append(
                {
                    "sweep_type": sweep_type,
                    "fold_budget": int(budget),
                    "beam_width": int(width),
                    "n_disrupted": int(len(sweep_df)),
                    "exact_pct": exact_pct,
                    "improved_pct": exact_pct + partial_pct,
                    "median_recovery_pct": float(sweep_df["recovery_pct"].median()),
                    "median_d1_norm": float(sweep_df["final_norm_distance"].median()),
                    "mean_fold_calls": float(sweep_df["fold_calls"].mean()),
                    "mean_runtime_sec": float(sweep_df["runtime_sec"].mean()),
                }
            )

        out_df = pd.concat(all_rows, axis=0, ignore_index=True)
        out_df.to_parquet(PROCESSED_DIR / "dev_sensitivity.parquet", index=False)

        elapsed = time.perf_counter() - start_t
        print(f"Elapsed seconds (dev_sensitivity): {elapsed:.2f}")
        print("\nDev Sensitivity Summary:")
        print(pd.DataFrame(summary_rows).to_string(index=False))

    else:
        if args.method is not None:
            primary_method = args.method
        else:
            dev_df = pd.read_parquet(PROCESSED_DIR / "benchmark_dev.parquet")
            primary_method, _ = select_primary_method(dev_df)

        eval_cases = cases_df[cases_df["split"] == "eval"].to_dict(orient="records")
        annot_tasks = [
            (case_dict, primary_method, "annotated_structure", FOLD_BUDGET, BEAM_WIDTH, BRANCH_LIMIT)
            for case_dict in eval_cases
        ]
        annot_rows = _run_tasks_parallel(_run_case_worker, annot_tasks, args.workers)
        annot_df = pd.DataFrame(annot_rows)
        _assert_legality(annot_df)
        annot_df.to_parquet(PROCESSED_DIR / "audit_annotated.parquet", index=False)

        eval_bench = pd.read_parquet(PROCESSED_DIR / "benchmark_eval.parquet")
        eval_dis = eval_bench[
            (eval_bench["method"] == primary_method) & (eval_bench["initial_distance"] > 0)
        ]
        merged = eval_dis.merge(
            cases_df[["case_id", "mutated_sequence", "reference_mfe_structure"]],
            on="case_id",
            how="left",
        )
        ens_rows = _run_tasks_parallel(
            _ensemble_worker, merged.to_dict(orient="records"), args.workers
        )
        ens_df = pd.DataFrame(ens_rows)
        ens_df.to_parquet(PROCESSED_DIR / "audit_ensemble.parquet", index=False)

        elapsed = time.perf_counter() - start_t
        print(f"Elapsed seconds (audit, method={primary_method}): {elapsed:.2f}")
        print("\nAnnotated-Target Audit Summary:")
        print(summarize_benchmark(annot_df).to_string(index=False))

        for matched_flag in (True, False):
            sub_annot = annot_df[annot_df["wt_matches_annotation"] == matched_flag]
            print(f"\nAnnotated-Target Audit (wt_matches_annotation={matched_flag}):")
            print(summarize_benchmark(sub_annot).to_string(index=False))

        ens_summary = (
            ens_df.groupby("outcome", as_index=False)
            .agg(
                n_cases=("case_id", "count"),
                median_mut_defect=("mut_ensemble_defect", "median"),
                median_best_defect=("best_ensemble_defect", "median"),
                median_delta_defect=("delta_ensemble_defect", "median"),
                median_mut_prob=("mut_target_prob", "median"),
                median_best_prob=("best_target_prob", "median"),
                median_delta_prob=("delta_target_prob", "median"),
            )
        )
        print("\nEnsemble Stability Audit Summary:")
        print(ens_summary.to_string(index=False))


if __name__ == "__main__":
    main()
