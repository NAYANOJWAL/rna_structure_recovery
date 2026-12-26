import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np
import pandas as pd

from scripts.run_benchmark import METHODS, select_primary_method, summarize_benchmark
from src.config import FIGURES_DIR, PROCESSED_DIR, ROOT_DIR, TABLES_DIR
from src.rna_folding import compare_pairs, parse_pairs


METHOD_LABELS = {
    "random": "Random Search",
    "direct_bio_rule": "Direct Bio Rule",
    "greedy": "Greedy Hill Climb",
    "unguided_beam": "Unguided Beam",
    "guided_beam": "Guided Beam",
}

METHOD_COLORS = {
    "random": "#888888",
    "direct_bio_rule": "#E69F00",
    "greedy": "#56B4E9",
    "unguided_beam": "#CC79A7",
    "guided_beam": "#0072B2",
}


def _configure_matplotlib():
    plt.rcParams.update(
        {
            "figure.dpi": 300,
            "savefig.dpi": 300,
            "font.size": 10,
            "axes.titlesize": 11,
            "axes.labelsize": 10,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "legend.fontsize": 9,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )


def _save_eval_summary(eval_df):
    overall = summarize_benchmark(eval_df)
    overall.insert(0, "stratum", "overall")

    paired = summarize_benchmark(eval_df[eval_df["site_type"] == "paired"])
    paired.insert(0, "stratum", "paired")

    unpaired = summarize_benchmark(eval_df[eval_df["site_type"] == "unpaired"])
    unpaired.insert(0, "stratum", "unpaired")

    out_df = pd.concat([overall, paired, unpaired], axis=0, ignore_index=True)
    out_df.to_csv(TABLES_DIR / "benchmark_eval_summary.csv", index=False)
    return out_df


def _save_edit_budget_frontier(eval_df):
    eval_dis = eval_df[eval_df["initial_distance"] > 0]
    rows = []
    for method in METHODS:
        sub = eval_dis[eval_dis["method"] == method]
        n_dis = len(sub)
        for k in (1, 2, 3):
            exact_n = int((sub[f"k{k}_outcome"] == "exact_match").sum())
            partial_n = int((sub[f"k{k}_outcome"] == "partial_recovery").sum())
            exact_pct = 100.0 * exact_n / n_dis
            partial_pct = 100.0 * partial_n / n_dis
            rows.append(
                {
                    "method": method,
                    "max_edits_k": k,
                    "n_disrupted": int(n_dis),
                    "exact_n": exact_n,
                    "exact_pct": exact_pct,
                    "partial_n": partial_n,
                    "partial_pct": partial_pct,
                    "improved_pct": exact_pct + partial_pct,
                    "median_recovery_pct": float(sub[f"k{k}_recovery_pct"].median()),
                    "median_d1_norm": float(sub[f"k{k}_norm_distance"].median()),
                    "median_edits": float(sub[f"k{k}_edit_count"].median()),
                }
            )
    out_df = pd.DataFrame(rows)
    out_df.to_csv(TABLES_DIR / "edit_budget_frontier.csv", index=False)
    return out_df


def _target_audit_row(audit_section, group_label, df):
    summary = summarize_benchmark(df).iloc[0]
    return {
        "audit_section": audit_section,
        "group_label": group_label,
        "scheduled": int(summary["scheduled"]),
        "harmless": int(summary["harmless"]),
        "disrupted": int(summary["disrupted"]),
        "exact_pct": float(summary["exact_pct"]),
        "improved_pct": float(summary["improved_pct"]),
        "median_recovery_pct": float(summary["median_recovery_pct"]),
        "median_d1_norm": float(summary["median_d1_norm"]),
        "median_mut_defect": np.nan,
        "median_best_defect": np.nan,
        "median_delta_defect": np.nan,
        "median_mut_prob": np.nan,
        "median_best_prob": np.nan,
        "median_delta_prob": np.nan,
        "pct_defect_improved": np.nan,
        "pct_prob_improved": np.nan,
    }


def _ensemble_audit_row(group_label, sub):
    n_dis = len(sub)
    return {
        "audit_section": "ensemble_stability",
        "group_label": group_label,
        "scheduled": np.nan,
        "harmless": np.nan,
        "disrupted": int(n_dis),
        "exact_pct": np.nan,
        "improved_pct": np.nan,
        "median_recovery_pct": np.nan,
        "median_d1_norm": np.nan,
        "median_mut_defect": float(sub["mut_ensemble_defect"].median()) if n_dis > 0 else np.nan,
        "median_best_defect": float(sub["best_ensemble_defect"].median()) if n_dis > 0 else np.nan,
        "median_delta_defect": float(sub["delta_ensemble_defect"].median()) if n_dis > 0 else np.nan,
        "median_mut_prob": float(sub["mut_target_prob"].median()) if n_dis > 0 else np.nan,
        "median_best_prob": float(sub["best_target_prob"].median()) if n_dis > 0 else np.nan,
        "median_delta_prob": float(sub["delta_target_prob"].median()) if n_dis > 0 else np.nan,
        "pct_defect_improved": (
            float(100.0 * (sub["delta_ensemble_defect"] < 0).mean()) if n_dis > 0 else np.nan
        ),
        "pct_prob_improved": (
            float(100.0 * (sub["delta_target_prob"] > 0).mean()) if n_dis > 0 else np.nan
        ),
    }


def _save_target_and_ensemble_audit(eval_df, annot_df, ens_df, primary_method):
    ref_primary = eval_df[eval_df["method"] == primary_method]
    rows = [
        _target_audit_row("target_reference", "overall", ref_primary),
        _target_audit_row(
            "target_reference",
            "wt_matches_annotation_True",
            ref_primary[ref_primary["wt_matches_annotation"] == True],
        ),
        _target_audit_row(
            "target_reference",
            "wt_matches_annotation_False",
            ref_primary[ref_primary["wt_matches_annotation"] == False],
        ),
        _target_audit_row("target_annotated", "overall", annot_df),
        _target_audit_row(
            "target_annotated",
            "wt_matches_annotation_True",
            annot_df[annot_df["wt_matches_annotation"] == True],
        ),
        _target_audit_row(
            "target_annotated",
            "wt_matches_annotation_False",
            annot_df[annot_df["wt_matches_annotation"] == False],
        ),
        _ensemble_audit_row("all_disrupted", ens_df),
        _ensemble_audit_row("exact_match", ens_df[ens_df["outcome"] == "exact_match"]),
        _ensemble_audit_row(
            "partial_recovery", ens_df[ens_df["outcome"] == "partial_recovery"]
        ),
        _ensemble_audit_row("no_improvement", ens_df[ens_df["outcome"] == "no_improvement"]),
    ]
    out_df = pd.DataFrame(rows)
    out_df.to_csv(TABLES_DIR / "target_and_ensemble_audit.csv", index=False)
    return out_df


def _save_demo_examples(cases_df, eval_df, primary_method):
    eval_primary = eval_df[eval_df["method"] == primary_method]
    merged = eval_primary.merge(
        cases_df[
            [
                "case_id",
                "wt_sequence",
                "mutation_pos_1based",
                "ref_base",
                "alt_base",
                "reference_mfe_structure",
            ]
        ],
        on="case_id",
        how="left",
    ).sort_values("case_id", ascending=True, kind="mergesort")

    selections = [
        (
            "exact_paired",
            merged[
                (merged["site_type"] == "paired")
                & (merged["length"] >= 40)
                & (merged["length"] <= 80)
                & (merged["initial_distance"] >= 4)
                & (merged["outcome"] == "exact_match")
                & (merged["edit_count"] >= 1)
            ],
        ),
        (
            "exact_unpaired_or_cascade",
            merged[
                (merged["site_type"] == "unpaired")
                & (merged["length"] >= 40)
                & (merged["length"] <= 80)
                & (merged["initial_distance"] >= 4)
                & (merged["outcome"] == "exact_match")
                & (merged["edit_count"] >= 1)
            ],
        ),
        (
            "partial_recovery",
            merged[
                (merged["length"] >= 40)
                & (merged["length"] <= 85)
                & (merged["outcome"] == "partial_recovery")
                & (merged["initial_distance"] >= 6)
            ],
        ),
        (
            "already_matches",
            merged[
                (merged["initial_distance"] == 0)
                & (merged["length"] >= 40)
                & (merged["length"] <= 80)
            ],
        ),
    ]

    used_rna_ids = set()
    used_dbs = set()
    rows = []
    for example_name, subset in selections:
        candidates = subset[~subset["rna_id"].isin(used_rna_ids)].copy()
        if candidates.empty:
            candidates = subset.copy()
        candidates["is_seen_db"] = candidates["source_db"].isin(used_dbs)
        candidates = candidates.sort_values(
            by=["is_seen_db", "case_id"], ascending=[True, True], kind="mergesort"
        )
        row = candidates.iloc[0]
        used_rna_ids.add(row["rna_id"])
        used_dbs.add(row["source_db"])
        rows.append(
            {
                "example_name": example_name,
                "case_id": row["case_id"],
                "rna_id": row["rna_id"],
                "source_db": row["source_db"],
                "site_type": row["site_type"],
                "wt_sequence": row["wt_sequence"],
                "target_structure": row["reference_mfe_structure"],
                "mutation_pos_1based": int(row["mutation_pos_1based"]),
                "ref_base": row["ref_base"],
                "alt_base": row["alt_base"],
                "expected_outcome": row["outcome"],
                "expected_edits": row["edits_str"],
            }
        )

    demo_df = pd.DataFrame(rows)
    demo_df.to_csv(ROOT_DIR / "data" / "demo_examples.csv", index=False)
    return demo_df


def _plot_fig1_curation_and_eda(curation_df, curated_df, cohort_df):
    rule_labels = {
        "non_empty_fields": "Non-empty fields",
        "valid_acgu_bases": "Standard ACGU only",
        "equal_lengths": "Equal sequence/struct len",
        "nested_dot_bracket": "Nested dot-bracket",
        "valid_pairs_and_hairpins": "Valid pairs & hairpins",
        "length_30_to_120": "Length 30-120 nt",
    }
    sub_rules = curation_df[curation_df["rule_order"] <= 6]
    labels = [rule_labels[r] for r in sub_rules["rule_name"]] + ["Stratified cohort"]
    counts = list(sub_rules["kept_rows"]) + [len(cohort_df)]

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3))

    # Panel A: Curation funnel
    ax = axes[0]
    y_pos = np.arange(len(labels))
    bar_colors = ["#56B4E9"] * 6 + ["#0072B2"]
    ax.barh(y_pos, counts, color=bar_colors, edgecolor="#333333", linewidth=0.6)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels)
    ax.invert_yaxis()
    ax.set_xlim(0, max(counts) * 1.24)
    ax.set_xlabel("RNA count")
    ax.set_title("A. Dataset Curation Funnel")
    for idx, val in enumerate(counts):
        ax.text(val + 500, idx, f"{val:,}", va="center", fontsize=8.5)

    # Panel B: Length distribution
    ax = axes[1]
    bins_len = np.arange(30, 125, 5)
    ax.hist(
        curated_df["length"],
        bins=bins_len,
        density=True,
        alpha=0.55,
        color="#56B4E9",
        edgecolor="#333333",
        linewidth=0.5,
        label=f"Curated (n={len(curated_df):,})",
    )
    len_hist, len_edges = np.histogram(cohort_df["length"], bins=bins_len, density=True)
    ax.stairs(
        len_hist,
        len_edges,
        linewidth=1.8,
        color="#D55E00",
        label=f"Cohort (n={len(cohort_df):,})",
    )
    ax.set_xlabel("Sequence length (nt)")
    ax.set_ylabel("Density")
    ax.set_title("B. Sequence Length Distribution")
    ax.legend(frameon=False)

    # Panel C: GC% distribution
    ax = axes[2]
    bins_gc = np.arange(10, 95, 5)
    ax.hist(
        100.0 * curated_df["gc_fraction"],
        bins=bins_gc,
        density=True,
        alpha=0.55,
        color="#009E73",
        edgecolor="#333333",
        linewidth=0.5,
        label="Curated",
    )
    gc_hist, gc_edges = np.histogram(
        100.0 * cohort_df["gc_fraction"], bins=bins_gc, density=True
    )
    ax.stairs(
        gc_hist,
        gc_edges,
        linewidth=1.8,
        color="#D55E00",
        label="Cohort",
    )
    ax.set_xlabel("GC content (%)")
    ax.set_ylabel("Density")
    ax.set_title("C. GC Content Distribution")
    ax.legend(frameon=False)

    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "fig1_curation_and_eda.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def _plot_fig2_mutation_vulnerability(scan_df, vuln_df):
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.5))

    # Panel A: Paired vs Unpaired norm_distance boxplot
    ax = axes[0]
    paired_vals = scan_df.loc[scan_df["paired_in_mfe"], "norm_distance"].to_numpy()
    unpaired_vals = scan_df.loc[~scan_df["paired_in_mfe"], "norm_distance"].to_numpy()
    bp = ax.boxplot(
        [paired_vals, unpaired_vals],
        tick_labels=[f"Paired\n(n={len(paired_vals):,})", f"Unpaired\n(n={len(unpaired_vals):,})"],
        patch_artist=True,
        showfliers=False,
        widths=0.5,
        medianprops={"color": "#111111", "linewidth": 1.8},
    )
    for patch, color in zip(bp["boxes"], ["#D55E00", "#56B4E9"]):
        patch.set_facecolor(color)
        patch.set_alpha(0.75)

    p_row = vuln_df[
        (vuln_df["category"] == "pairing_state") & (vuln_df["group_label"] == "paired")
    ].iloc[0]
    u_row = vuln_df[
        (vuln_df["category"] == "pairing_state") & (vuln_df["group_label"] == "unpaired")
    ].iloc[0]
    p_whisker = min(
        float(paired_vals.max()),
        float(np.quantile(paired_vals, 0.75) + 1.5 * (np.quantile(paired_vals, 0.75) - np.quantile(paired_vals, 0.25))),
    )
    u_whisker = min(
        float(unpaired_vals.max()),
        float(np.quantile(unpaired_vals, 0.75) + 1.5 * (np.quantile(unpaired_vals, 0.75) - np.quantile(unpaired_vals, 0.25))),
    )
    ax.text(
        1,
        p_whisker + 0.03,
        f"{p_row['pct_disrupted']:.1f}% disrupted\nmed={p_row['median_norm_distance']:.3f}",
        ha="center",
        va="bottom",
        fontsize=8.5,
    )
    ax.text(
        2,
        u_whisker + 0.03,
        f"{u_row['pct_disrupted']:.1f}% disrupted\nmed={u_row['median_norm_distance']:.3f}",
        ha="center",
        va="bottom",
        fontsize=8.5,
    )
    ax.set_ylim(-0.02, max(p_whisker, u_whisker) + 0.18)
    ax.set_ylabel("Normalized structural distance (D / L)")
    ax.set_title("A. Paired vs Unpaired Sensitivity")

    # Panel B: bpRNA region labels
    ax = axes[1]
    region_names = {
        "S": "S (Stem)",
        "I": "I (Internal loop)",
        "H": "H (Hairpin loop)",
        "B": "B (Bulge)",
        "M": "M (Multiloop)",
        "X": "X (External)",
        "E": "E (Dangling end)",
    }
    order = ["S", "I", "H", "B", "M", "X", "E"]
    reg_df = vuln_df[vuln_df["category"] == "region_label"].set_index("group_label").loc[order]
    y_pos = np.arange(len(order))
    vals = reg_df["pct_disrupted"].to_numpy()
    ax.barh(y_pos, vals, color="#009E73", edgecolor="#333333", linewidth=0.6)
    ax.set_yticks(y_pos)
    ax.set_yticklabels([region_names.get(k, k) for k in order])
    ax.invert_yaxis()
    ax.set_xlim(0, 102)
    ax.set_xlabel("Disrupted mutations (%)")
    ax.set_title("B. Disruption by Structural Region")
    for idx, val in enumerate(vals):
        ax.text(val + 1.5, idx, f"{val:.1f}%", va="center", fontsize=8.5)

    # Panel C: 4x4 paired substitution heatmap
    ax = axes[2]
    bases = ["A", "C", "G", "U"]
    sub_df = vuln_df[vuln_df["category"] == "substitution_paired"].set_index("group_label")
    mat = np.full((4, 4), np.nan)
    for r_i, ref_b in enumerate(bases):
        for c_i, alt_b in enumerate(bases):
            if ref_b != alt_b:
                mat[r_i, c_i] = float(sub_df.loc[f"{ref_b}->{alt_b}", "pct_disrupted"])

    cmap = plt.cm.YlOrRd.copy()
    cmap.set_bad(color="#E5E5E5")
    im = ax.imshow(mat, cmap=cmap, vmin=30, vmax=100)
    ax.set_xticks(range(4))
    ax.set_xticklabels(bases)
    ax.set_yticks(range(4))
    ax.set_yticklabels(bases)
    ax.set_xlabel("Mutant base")
    ax.set_ylabel("Wild-type base")
    ax.set_title("C. Paired-Site Substitution Matrix (%)")
    for r_i in range(4):
        for c_i in range(4):
            val = mat[r_i, c_i]
            if np.isnan(val):
                ax.text(c_i, r_i, "-", ha="center", va="center", color="#666666")
            else:
                txt_color = "#FFFFFF" if val >= 78 else "#111111"
                ax.text(
                    c_i,
                    r_i,
                    f"{val:.1f}%",
                    ha="center",
                    va="center",
                    color=txt_color,
                    fontsize=8.5,
                )
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="% disrupted")

    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "fig2_mutation_vulnerability.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def _plot_fig3_method_comparison(eval_summary_df):
    overall = eval_summary_df[eval_summary_df["stratum"] == "overall"].copy()
    overall["order"] = [METHODS.index(m) for m in overall["method"]]
    overall = overall.sort_values("order", ascending=True)

    fig, axes = plt.subplots(1, 2, figsize=(13.0, 4.6))

    # Panel A: Stacked horizontal bars of Exact + Partial recovery
    ax = axes[0]
    y_pos = np.arange(len(overall))
    labels = [METHOD_LABELS[m] for m in overall["method"]]
    exact_vals = overall["exact_pct"].to_numpy()
    partial_vals = overall["partial_pct"].to_numpy()
    improved_vals = overall["improved_pct"].to_numpy()

    ax.barh(y_pos, exact_vals, color="#0072B2", edgecolor="#333333", linewidth=0.6, label="Exact match")
    ax.barh(
        y_pos,
        partial_vals,
        left=exact_vals,
        color="#56B4E9",
        edgecolor="#333333",
        linewidth=0.6,
        label="Partial recovery",
    )
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels)
    ax.invert_yaxis()
    ax.set_xlim(0, 114)
    ax.set_xlabel("Disrupted Eval cases (%)")
    n_dis_eval = int(overall["disrupted"].iloc[0])
    ax.set_title(f"A. Held-Out Recovery Outcomes (n={n_dis_eval:,})")
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.16),
        ncol=2,
        frameon=True,
        framealpha=0.9,
    )

    for idx, (ex, imp) in enumerate(zip(exact_vals, improved_vals)):
        if ex >= 12:
            ax.text(ex / 2, idx, f"{ex:.1f}%", va="center", ha="center", color="#FFFFFF", fontsize=8.5)
        ax.text(imp + 1.5, idx, f"{imp:.1f}%", va="center", ha="left", color="#111111", fontsize=8.5)

    # Panel B: Exact match % vs mean fold calls
    ax = axes[1]
    offsets = {
        "direct_bio_rule": (3.5, 1.0, "left"),
        "guided_beam": (3.5, -1.0, "left"),
        "greedy": (-3.0, 4.5, "right"),
        "unguided_beam": (3.0, 4.0, "left"),
        "random": (-3.0, -5.0, "right"),
    }
    for _, row in overall.iterrows():
        m = row["method"]
        ax.scatter(
            row["mean_fold_calls"],
            row["exact_pct"],
            s=110,
            color=METHOD_COLORS[m],
            edgecolor="#222222",
            linewidth=0.8,
            zorder=4,
        )
        dx, dy, ha = offsets.get(m, (3.0, 0.0, "left"))
        ax.text(
            row["mean_fold_calls"] + dx,
            row["exact_pct"] + dy,
            METHOD_LABELS[m],
            fontsize=8.5,
            ha=ha,
            va="center",
        )
    ax.axvline(128, color="#D55E00", linestyle="--", linewidth=1.3, label="Budget B=128")
    ax.set_xlim(-6, 142)
    ax.set_ylim(-4, 106)
    ax.set_xlabel("Mean ViennaRNA fold calls per case")
    ax.set_ylabel("Exact match rate (%)")
    ax.set_title("B. Recovery Accuracy vs Compute Cost")
    ax.legend(loc="upper right", frameon=True, framealpha=0.9)

    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "fig3_method_comparison.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def _plot_fig4_edit_budget_curves(frontier_df):
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.4))
    ks = [1, 2, 3]
    markers = {
        "random": "o",
        "direct_bio_rule": "s",
        "greedy": "^",
        "unguided_beam": "D",
        "guided_beam": "P",
    }

    for method in METHODS:
        sub = frontier_df[frontier_df["method"] == method].sort_values("max_edits_k")
        axes[0].plot(
            ks,
            sub["exact_pct"],
            marker=markers[method],
            linewidth=2.0,
            markersize=6.5,
            color=METHOD_COLORS[method],
            label=METHOD_LABELS[method],
        )
        axes[1].plot(
            ks,
            sub["improved_pct"],
            marker=markers[method],
            linewidth=2.0,
            markersize=6.5,
            color=METHOD_COLORS[method],
            label=METHOD_LABELS[method],
        )

    axes[0].set_xticks(ks)
    axes[0].set_ylim(0, 102)
    axes[0].set_xlabel("Maximum allowed compensatory edits (K)")
    axes[0].set_ylabel("Exact match rate (%)")
    axes[0].set_title("A. Exact Recovery vs Edit Budget")

    axes[1].set_xticks(ks)
    axes[1].set_ylim(0, 102)
    axes[1].set_xlabel("Maximum allowed compensatory edits (K)")
    axes[1].set_ylabel("Improved cases (%)")
    axes[1].set_title("B. Total Improved (Exact + Partial) vs K")
    axes[1].legend(loc="lower right", frameon=True, framealpha=0.9)

    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "fig4_edit_budget_curves.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def _plot_fig5_ensemble_stability(ens_df):
    exact_sub = ens_df[ens_df["outcome"] == "exact_match"]
    partial_sub = ens_df[ens_df["outcome"] == "partial_recovery"]

    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.6))
    x_labels = [
        f"Exact\nMutated\n(n={len(exact_sub)})",
        f"Exact\nRecovered\n(n={len(exact_sub)})",
        f"Partial\nMutated\n(n={len(partial_sub)})",
        f"Partial\nRecovered\n(n={len(partial_sub)})",
    ]
    box_colors = ["#D55E00", "#009E73", "#E69F00", "#56B4E9"]

    # Panel A: Ensemble Defect
    defect_groups = [
        exact_sub["mut_ensemble_defect"].to_numpy(),
        exact_sub["best_ensemble_defect"].to_numpy(),
        partial_sub["mut_ensemble_defect"].to_numpy(),
        partial_sub["best_ensemble_defect"].to_numpy(),
    ]
    bp_a = axes[0].boxplot(
        defect_groups,
        tick_labels=x_labels,
        patch_artist=True,
        showfliers=False,
        widths=0.55,
        medianprops={"color": "#111111", "linewidth": 1.8},
    )
    for patch, color in zip(bp_a["boxes"], box_colors):
        patch.set_facecolor(color)
        patch.set_alpha(0.78)
    axes[0].set_ylabel("Ensemble defect (lower is better)")
    axes[0].set_title("A. Partition-Function Ensemble Defect")

    # Panel B: Target Structure Probability
    prob_groups = [
        exact_sub["mut_target_prob"].to_numpy(),
        exact_sub["best_target_prob"].to_numpy(),
        partial_sub["mut_target_prob"].to_numpy(),
        partial_sub["best_target_prob"].to_numpy(),
    ]
    bp_b = axes[1].boxplot(
        prob_groups,
        tick_labels=x_labels,
        patch_artist=True,
        showfliers=False,
        widths=0.55,
        medianprops={"color": "#111111", "linewidth": 1.8},
    )
    for patch, color in zip(bp_b["boxes"], box_colors):
        patch.set_facecolor(color)
        patch.set_alpha(0.78)
    axes[1].set_ylabel("Target structure probability (higher is better)")
    axes[1].set_title("B. Boltzmann Target Probability")

    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "fig5_ensemble_stability.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def _draw_arc_set(ax, pairs, color, linestyle="-", linewidth=1.4, label=None):
    used_label = False
    for i, j in sorted(pairs):
        mid = (i + 1 + j + 1) / 2.0
        span = float(j - i)
        arc = patches.Arc(
            (mid, 0.0),
            width=span,
            height=span,
            angle=0.0,
            theta1=0.0,
            theta2=180.0,
            color=color,
            linestyle=linestyle,
            linewidth=linewidth,
            label=label if not used_label else None,
        )
        ax.add_patch(arc)
        used_label = True


def _plot_fig6_recovery_case_study(cases_df, eval_df, cohort_df, primary_method):
    eval_primary = eval_df[eval_df["method"] == primary_method].copy()
    bio_exact_ids = set(
        eval_df[(eval_df["method"] == "direct_bio_rule") & (eval_df["outcome"] == "exact_match")][
            "case_id"
        ]
    )

    merged = eval_primary.merge(
        cases_df[
            [
                "case_id",
                "mutation_pos_1based",
                "ref_base",
                "alt_base",
                "reference_mfe_structure",
                "initial_mfe_structure",
                "initial_mfe",
            ]
        ],
        on="case_id",
        how="left",
    ).merge(
        cohort_df[["rna_id", "reference_mfe"]],
        on="rna_id",
        how="left",
    )
    merged = merged.sort_values("case_id", ascending=True, kind="mergesort")

    preferred = merged[
        (merged["outcome"] == "exact_match")
        & (merged["length"] >= 40)
        & (merged["length"] <= 65)
        & (merged["initial_distance"] >= 6)
        & (merged["edit_count"].isin([2, 3]))
        & (~merged["case_id"].isin(bio_exact_ids))
    ]
    if preferred.empty:
        preferred = merged[
            (merged["outcome"] == "exact_match")
            & (merged["edit_count"] >= 2)
            & (merged["length"] <= 70)
        ]
    case = preferred.iloc[0]

    seq_len = int(case["length"])
    target_pairs = parse_pairs(case["reference_mfe_structure"])
    init_pairs = parse_pairs(case["initial_mfe_structure"])
    best_pairs = parse_pairs(case["best_structure"])

    init_cmp = compare_pairs(target_pairs, init_pairs)
    best_cmp = compare_pairs(target_pairs, best_pairs)

    lock_pos_1 = int(case["mutation_pos_1based"])
    edit_positions = []
    if str(case["edits_str"]).strip():
        for token in str(case["edits_str"]).split(";"):
            pos_str, base = token.split(":")
            edit_positions.append((int(pos_str), base))

    all_pairs = target_pairs | init_pairs | best_pairs
    max_span = max((j - i for i, j in all_pairs), default=10)

    fig, axes = plt.subplots(3, 1, figsize=(12.0, 8.4), sharex=True)

    # Panel 1: Target Reference MFE
    ax = axes[0]
    ax.axhline(0.0, color="#444444", linewidth=0.9)
    _draw_arc_set(ax, target_pairs, color="#009E73", linestyle="-", linewidth=1.4, label="Target pair")
    ax.set_title(
        f"Target Reference MFE | {case['case_id']} (L={seq_len}, MFE={case['reference_mfe']:.2f} kcal/mol)"
    )
    ax.legend(loc="upper right", frameon=True, framealpha=0.9)

    # Panel 2: Mutated Seed
    ax = axes[1]
    ax.axhline(0.0, color="#444444", linewidth=0.9)
    _draw_arc_set(ax, init_cmp["retained"], color="#009E73", linestyle="-", linewidth=1.4, label="Retained")
    _draw_arc_set(ax, init_cmp["lost"], color="#D55E00", linestyle="--", linewidth=1.4, label="Lost")
    _draw_arc_set(ax, init_cmp["unexpected"], color="#CC79A7", linestyle="-", linewidth=1.4, label="Unexpected")
    ax.scatter(
        [lock_pos_1],
        [0.0],
        marker="*",
        s=150,
        color="#D62728",
        zorder=5,
        label=f"Locked mut ({lock_pos_1}:{case['ref_base']}->{case['alt_base']})",
    )
    ax.set_title(
        f"Mutated Seed | D0={int(case['initial_distance'])}, F1_0={case['initial_f1']:.3f}, "
        f"MFE={case['initial_mfe']:.2f} kcal/mol"
    )
    ax.legend(loc="upper right", frameon=True, framealpha=0.9)

    # Panel 3: Recovered by Guided Beam
    ax = axes[2]
    ax.axhline(0.0, color="#444444", linewidth=0.9)
    already_retained = best_cmp["retained"] & init_pairs
    newly_recovered = best_cmp["retained"] - init_pairs
    _draw_arc_set(ax, already_retained, color="#0072B2", linestyle="-", linewidth=1.4, label="Kept target")
    _draw_arc_set(ax, newly_recovered, color="#2CA02C", linestyle="-", linewidth=1.5, label="Newly recovered")
    if best_cmp["lost"]:
        _draw_arc_set(ax, best_cmp["lost"], color="#D55E00", linestyle="--", linewidth=1.4, label="Lost")
    if best_cmp["unexpected"]:
        _draw_arc_set(ax, best_cmp["unexpected"], color="#CC79A7", linestyle="-", linewidth=1.4, label="Unexpected")

    ax.scatter([lock_pos_1], [0.0], marker="*", s=150, color="#D62728", zorder=5, label="Locked mut")
    if edit_positions:
        comp_xs = [p for p, _ in edit_positions]
        ax.scatter(
            comp_xs,
            [0.0] * len(comp_xs),
            marker="^",
            s=95,
            color="#2CA02C",
            zorder=5,
            label=f"Compensatory edits ({case['edits_str']})",
        )
    ax.set_title(
        f"Recovered by {METHOD_LABELS[primary_method]} | "
        f"D: {int(case['initial_distance'])} -> {int(case['final_distance'])}, "
        f"F1: {case['initial_f1']:.3f} -> {case['final_f1']:.3f}, "
        f"MFE={case['best_mfe']:.2f} kcal/mol, edits={case['edits_str']}"
    )
    ax.legend(loc="upper right", frameon=True, framealpha=0.9)
    ax.set_xlabel("Sequence position (1-based nt)")

    for ax in axes:
        ax.set_xlim(0.0, seq_len + 1.0)
        ax.set_ylim(-0.08 * max_span, 0.68 * max_span)
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)

    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "fig6_recovery_case_study.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    return str(case["case_id"])


def main():
    _configure_matplotlib()
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    curated_df = pd.read_parquet(PROCESSED_DIR / "curated.parquet")
    cohort_df = pd.read_parquet(PROCESSED_DIR / "cohort_1200.parquet")
    scan_df = pd.read_parquet(PROCESSED_DIR / "mutation_scan.parquet")
    cases_df = pd.read_parquet(PROCESSED_DIR / "cases.parquet")
    dev_df = pd.read_parquet(PROCESSED_DIR / "benchmark_dev.parquet")
    eval_df = pd.read_parquet(PROCESSED_DIR / "benchmark_eval.parquet")
    annot_df = pd.read_parquet(PROCESSED_DIR / "audit_annotated.parquet")
    ens_df = pd.read_parquet(PROCESSED_DIR / "audit_ensemble.parquet")
    curation_df = pd.read_csv(TABLES_DIR / "curation_summary.csv")
    vuln_df = pd.read_csv(TABLES_DIR / "mutation_vulnerability.csv")

    primary_method, _ = select_primary_method(dev_df)

    eval_summary_df = _save_eval_summary(eval_df)
    frontier_df = _save_edit_budget_frontier(eval_df)
    _save_target_and_ensemble_audit(eval_df, annot_df, ens_df, primary_method)
    _save_demo_examples(cases_df, eval_df, primary_method)

    _plot_fig1_curation_and_eda(curation_df, curated_df, cohort_df)
    _plot_fig2_mutation_vulnerability(scan_df, vuln_df)
    _plot_fig3_method_comparison(eval_summary_df)
    _plot_fig4_edit_budget_curves(frontier_df)
    _plot_fig5_ensemble_stability(ens_df)
    case_study_id = _plot_fig6_recovery_case_study(cases_df, eval_df, cohort_df, primary_method)

    print(f"Fig 6 case study: {case_study_id}")
    print(f"Generated 3 summary CSVs, demo_examples.csv, and 6 PNG figures (primary_method={primary_method}).")


if __name__ == "__main__":
    main()
