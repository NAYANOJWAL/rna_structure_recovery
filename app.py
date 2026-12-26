import html
import json

import pandas as pd
import streamlit as st

from src.config import (
    BEAM_WIDTH,
    BRANCH_LIMIT,
    FOLD_BUDGET,
    MAX_EDITS,
    MAX_LEN,
    MIN_LEN,
    ROOT_DIR,
    SEARCH_SEED,
    VALID_BASES,
)
from src.mutation_engine import apply_mutations, scan_all_single_mutations
from src.plot_utils import make_mutation_heatmap, make_side_by_side_arc_figure
from src.recovery_methods import run_recovery
from src.rna_folding import fold_ensemble, fold_mfe, parse_pairs


def _load_demo_examples():
    return pd.read_csv(ROOT_DIR / "data" / "demo_examples.csv")


load_demo_examples = st.cache_data(_load_demo_examples)


def validate_inputs(
    wt_sequence_raw,
    target_structure_raw,
    mut_pos_1based,
    alt_base_raw,
    extra_locked_raw,
    max_edits=MAX_EDITS,
):
    wt_seq = str(wt_sequence_raw).strip().upper()
    if len(wt_seq) < MIN_LEN or len(wt_seq) > MAX_LEN:
        return (
            None,
            f"Wild-type sequence length must be between {MIN_LEN} and {MAX_LEN} nt (got {len(wt_seq)}).",
        )

    bad_bases = sorted(set(wt_seq) - VALID_BASES)
    if bad_bases:
        return (
            None,
            f"Sequence contains invalid bases {bad_bases}; only A, C, G, U are allowed.",
        )

    try:
        mut_pos_1 = int(mut_pos_1based)
    except (TypeError, ValueError):
        return None, "Mutation position must be an integer."

    if mut_pos_1 < 1 or mut_pos_1 > len(wt_seq):
        return (
            None,
            f"Mutation position {mut_pos_1} must be between 1 and {len(wt_seq)}.",
        )

    alt_base = str(alt_base_raw).strip().upper()
    if alt_base not in VALID_BASES:
        return None, f"Mutant base {alt_base!r} must be one of A, C, G, U."

    mut_pos_0 = mut_pos_1 - 1
    ref_base = wt_seq[mut_pos_0]
    if alt_base == ref_base:
        return (
            None,
            f"No-op mutation: position {mut_pos_1} is already '{ref_base}'. Choose another base.",
        )

    extra_locked_0 = []
    extra_text = str(extra_locked_raw).strip()
    if extra_text:
        for token in extra_text.split(","):
            clean_tok = token.strip()
            if not clean_tok:
                return None, "Extra locked positions contain an empty comma-separated item."
            try:
                pos_val = int(clean_tok)
            except ValueError:
                return None, f"Invalid extra locked position {clean_tok!r}; expected integers."
            if pos_val < 1 or pos_val > len(wt_seq):
                return (
                    None,
                    f"Extra locked position {pos_val} must be between 1 and {len(wt_seq)}.",
                )
            extra_locked_0.append(pos_val - 1)

    target_raw = str(target_structure_raw).strip()
    if not target_raw:
        wt_fold = fold_mfe(wt_seq)
        target_struct = wt_fold["structure"]
        if not parse_pairs(target_struct):
            return (
                None,
                "Wild-type MFE structure has 0 base pairs; enter a folded sequence or a custom dot-bracket target.",
            )
    else:
        if len(target_raw) != len(wt_seq):
            return (
                None,
                f"Target structure length ({len(target_raw)}) must match sequence length ({len(wt_seq)}).",
            )
        try:
            pairs = parse_pairs(target_raw)
        except ValueError as exc:
            return None, f"Invalid dot-bracket target structure: {exc}"
        if not pairs:
            return None, "Custom target structure must contain at least 1 base pair."
        if any(j - i <= 3 for i, j in pairs):
            return (
                None,
                "Invalid target structure: hairpin loops must span more than 3 positions (j - i > 3).",
            )
        target_struct = target_raw

    try:
        max_edits_int = int(max_edits)
    except (TypeError, ValueError):
        return None, "Max compensatory edits must be 1, 2, or 3."
    if max_edits_int < 1 or max_edits_int > MAX_EDITS:
        return None, f"Max compensatory edits must be between 1 and {MAX_EDITS}."

    cleaned = {
        "wt_sequence": wt_seq,
        "target_structure": target_struct,
        "mut_pos_0": mut_pos_0,
        "mut_pos_1": mut_pos_1,
        "ref_base": ref_base,
        "alt_base": alt_base,
        "extra_locked_0": sorted(set(extra_locked_0) - {mut_pos_0}),
        "max_edits": max_edits_int,
    }
    return cleaned, None


def run_studio_analysis(cleaned):
    wt_seq = cleaned["wt_sequence"]
    target_struct = cleaned["target_structure"]
    mut_pos_0 = cleaned["mut_pos_0"]
    extra_locked_0 = cleaned["extra_locked_0"]
    max_edits = cleaned["max_edits"]

    mutated_seq = apply_mutations(wt_seq, [(mut_pos_0, cleaned["alt_base"])])
    locked_0 = sorted({mut_pos_0} | set(extra_locked_0))

    res = run_recovery(
        "guided_beam",
        mutated_seq,
        target_struct,
        locked_0,
        max_edits=max_edits,
        fold_budget=FOLD_BUDGET,
        beam_width=BEAM_WIDTH,
        branch_limit=BRANCH_LIMIT,
        seed=SEARCH_SEED,
    )

    ensemble_cache = {}
    seed_ens = fold_ensemble(mutated_seq, target_struct)
    ensemble_cache[mutated_seq] = seed_ens

    candidate_rows = []
    for k in range(1, max_edits + 1):
        entry_k = res["best_by_k"][k]
        cand_seq = entry_k["sequence"]
        if cand_seq not in ensemble_cache:
            ensemble_cache[cand_seq] = fold_ensemble(cand_seq, target_struct)
        ens_k = ensemble_cache[cand_seq]
        edits_1based = (
            "; ".join(f"{p + 1}:{b}" for p, b in entry_k["edits"])
            if entry_k["edits"]
            else "None"
        )
        candidate_rows.append(
            {
                "K": k,
                "Edits (1-based)": edits_1based,
                "Distance": int(entry_k["distance"]),
                "Pair F1": round(float(entry_k["f1"]), 4),
                "MFE (kcal/mol)": round(float(entry_k["mfe"]), 2),
                "Ensemble Defect": round(float(ens_k["ensemble_defect"]), 4),
                "Target Prob.": round(float(ens_k["target_prob"]), 4),
            }
        )

    best_ens = ensemble_cache[res["best_sequence"]]
    return {
        "cleaned": cleaned,
        "mutated_seq": mutated_seq,
        "locked_0": locked_0,
        "res": res,
        "seed_ens": seed_ens,
        "best_ens": best_ens,
        "candidates_df": pd.DataFrame(candidate_rows),
    }


def _inject_custom_css():
    css = """
    <style>
    .block-container {
        padding-top: 1.4rem;
        padding-bottom: 1.5rem;
    }
    section[data-testid="stSidebar"] .block-container {
        padding-top: 1.0rem;
    }
    section[data-testid="stSidebar"] div[data-testid="stVerticalBlock"] {
        gap: 0.55rem;
    }
    .kpi-grid {
        display: grid;
        grid-template-columns: repeat(6, minmax(0, 1fr));
        gap: 0.75rem;
        margin: 0.85rem 0 1.0rem 0;
    }
    @media (max-width: 1000px) {
        .kpi-grid {
            grid-template-columns: repeat(3, minmax(0, 1fr));
        }
    }
    .kpi-card {
        background: #FFFFFF;
        border: 1px solid #E2E8F0;
        border-radius: 10px;
        padding: 0.7rem 0.9rem;
        box-shadow: 0 1px 2px rgba(15, 23, 42, 0.04);
    }
    .kpi-label {
        font-size: 11px;
        text-transform: uppercase;
        color: #64748B;
        font-weight: 600;
        letter-spacing: 0.04em;
        margin-bottom: 0.25rem;
    }
    .kpi-value {
        font-size: 20px;
        color: #0F172A;
        font-weight: 700;
        line-height: 1.2;
    }
    .kpi-badge {
        display: inline-block;
        padding: 0.18rem 0.55rem;
        border-radius: 999px;
        font-size: 13px;
        font-weight: 700;
    }
    .badge-exact { background: #DCFCE7; color: #166534; }
    .badge-partial { background: #FEF3C7; color: #92400E; }
    .badge-match { background: #CCFBF1; color: #115E59; }
    .badge-none { background: #F1F5F9; color: #475569; }
    .seq-card {
        background: #F8FAFC;
        border: 1px solid #E2E8F0;
        border-radius: 10px;
        padding: 0.85rem 1.0rem;
        overflow-x: auto;
        font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
        font-size: 12.5px;
        line-height: 1.65;
        white-space: pre;
        color: #0F172A;
        margin-bottom: 0.4rem;
    }
    .nt-mut { background: #FEE2E2; color: #B91C1C; border-radius: 3px; font-weight: 700; padding: 1px 0; }
    .nt-edit { background: #DCFCE7; color: #15803D; border-radius: 3px; font-weight: 700; padding: 1px 0; }
    .nt-lock { background: #FEF3C7; color: #B45309; border-radius: 3px; font-weight: 700; padding: 1px 0; }
    </style>
    """
    st.markdown(css, unsafe_allow_html=True)


def _render_kpi_strip(res, cleaned):
    outcome_map = {
        "exact_match": ("Exact Match", "badge-exact"),
        "partial_recovery": ("Partial Recovery", "badge-partial"),
        "already_matches": ("Already Matches", "badge-match"),
        "no_improvement": ("No Improvement", "badge-none"),
    }
    badge_text, badge_cls = outcome_map.get(res["outcome"], (res["outcome"], "badge-none"))
    rec_text = "--" if res["recovery_pct"] is None else f"{res['recovery_pct']:.1f}%"

    cards = [
        ("Outcome", f'<span class="kpi-badge {badge_cls}">{html.escape(badge_text)}</span>'),
        ("Distance", f"{res['initial_distance']} &rarr; {res['final_distance']}"),
        ("Recovery %", html.escape(rec_text)),
        ("Edits Used", f"{res['edit_count']} / {cleaned['max_edits']}"),
        ("Fold Calls", f"{res['fold_calls']} / {FOLD_BUDGET}"),
        ("Runtime", f"{res['runtime_sec'] * 1000.0:.1f} ms"),
    ]
    cards_html = "".join(
        f'<div class="kpi-card"><div class="kpi-label">{label}</div><div class="kpi-value">{val}</div></div>'
        for label, val in cards
    )
    st.markdown(f'<div class="kpi-grid">{cards_html}</div>', unsafe_allow_html=True)


def _format_aligned_row(label, text, mut_pos_0, edit_set, extra_set, highlight_edits):
    chars = []
    for idx, ch in enumerate(text):
        esc = html.escape(ch)
        if idx == mut_pos_0:
            chars.append(f'<span class="nt-mut">{esc}</span>')
        elif highlight_edits and idx in edit_set:
            chars.append(f'<span class="nt-edit">{esc}</span>')
        elif idx in extra_set:
            chars.append(f'<span class="nt-lock">{esc}</span>')
        else:
            chars.append(esc)
    return f"{html.escape(label)}  {''.join(chars)}"


def _render_alignment_card(
    wt_seq, mutated_seq, res, target_struct, mut_pos_0, extra_locked_0, cleaned, locked_0
):
    edit_set = {int(p) for p, _ in res["edits"]}
    extra_set = set(int(p) for p in extra_locked_0)
    rows = [
        _format_aligned_row("WT      ", wt_seq, mut_pos_0, edit_set, extra_set, False),
        _format_aligned_row("Mutated ", mutated_seq, mut_pos_0, edit_set, extra_set, False),
        _format_aligned_row("Restored", res["best_sequence"], mut_pos_0, edit_set, extra_set, True),
        _format_aligned_row("Target  ", target_struct, mut_pos_0, edit_set, extra_set, False),
        _format_aligned_row("Best MFE", res["best_structure"], mut_pos_0, edit_set, extra_set, False),
    ]
    st.markdown(f'<div class="seq-card">{"<br>".join(rows)}</div>', unsafe_allow_html=True)

    edits_line = (
        ", ".join(f"{p + 1}:{b}" for p, b in res["edits"]) if res["edits"] else "None"
    )
    locked_line = ", ".join(str(p + 1) for p in locked_0)
    st.caption(
        f"Applied Edits (1-based): {edits_line} | "
        f"Locked Sites (1-based): {locked_line} | "
        f"Initiating Mutation: {cleaned['mut_pos_1']}:{cleaned['ref_base']}->{cleaned['alt_base']}"
    )


def main():
    st.set_page_config(
        page_title="RNA Structure Recovery Studio",
        layout="wide",
        initial_sidebar_state="expanded",
    )
    _inject_custom_css()

    st.markdown(
        '<div style="font-size: 1.65rem; font-weight: 700; color: #0F172A; margin-bottom: 0.2rem;">'
        "RNA Structure Recovery Studio"
        "</div>"
        '<div style="font-size: 0.95rem; color: #475569; margin-bottom: 0.15rem;">'
        "Profile single-nucleotide RNA folding damage and find minimal locked-mutation compensatory edits (K &le; 3)."
        "</div>"
        '<div style="font-size: 0.78rem; color: #64748B; margin-bottom: 0.4rem;">'
        "ViennaRNA 2.7.2 &middot; 37.0 &deg;C &middot; dangles = 2 &middot; Guided Beam Search"
        "</div>",
        unsafe_allow_html=True,
    )

    demo_df = load_demo_examples()
    example_options = ["Custom RNA"] + list(demo_df["example_name"])
    display_titles = {
        "exact_paired": "Paired Stem Collapse",
        "exact_unpaired_or_cascade": "Unpaired Loop Cascade",
        "partial_recovery": "Multi-Stem Partial Rescue",
        "already_matches": "Neutral Mutation",
    }
    label_map = {"Custom RNA": "Custom RNA"}
    for _, row in demo_df.iterrows():
        ex_name = str(row["example_name"])
        prefix = display_titles.get(ex_name, ex_name)
        label_map[ex_name] = f"{prefix} ({row['source_db']}, {len(str(row['wt_sequence']))} nt)"

    if "selected_example" not in st.session_state:
        first = demo_df.iloc[0]
        st.session_state["selected_example"] = str(first["example_name"])
        st.session_state["seq_input"] = str(first["wt_sequence"])
        st.session_state["target_input"] = str(first["target_structure"])
        st.session_state["mut_pos_input"] = int(first["mutation_pos_1based"])
        st.session_state["alt_base_input"] = str(first["alt_base"])
        st.session_state["extra_locks_input"] = ""
        st.session_state["max_edits_input"] = MAX_EDITS

    def _on_example_change():
        choice = st.session_state["selected_example"]
        if choice == "Custom RNA":
            return
        row = demo_df[demo_df["example_name"] == choice].iloc[0]
        st.session_state["seq_input"] = str(row["wt_sequence"])
        st.session_state["target_input"] = str(row["target_structure"])
        st.session_state["mut_pos_input"] = int(row["mutation_pos_1based"])
        st.session_state["alt_base_input"] = str(row["alt_base"])
        st.session_state["extra_locks_input"] = ""
        st.session_state["max_edits_input"] = MAX_EDITS
        st.session_state.pop("studio_result", None)
        st.session_state.pop("studio_heatmap", None)

    st.sidebar.subheader("RNA Input Controls")
    st.sidebar.selectbox(
        "Pre-loaded Example",
        example_options,
        key="selected_example",
        format_func=lambda key: label_map.get(key, key),
        on_change=_on_example_change,
    )

    with st.sidebar.form("recovery_form"):
        wt_sequence_raw = st.text_area(
            "Wild-type Sequence (30-120 nt A/C/G/U)",
            key="seq_input",
            height=82,
        )
        target_structure_raw = st.text_input(
            "Target Structure (blank uses WT MFE)",
            key="target_input",
        )
        c1, c2 = st.columns(2)
        with c1:
            mut_pos_1based = st.number_input(
                "Mut. Pos (1-based)",
                min_value=1,
                max_value=MAX_LEN,
                key="mut_pos_input",
            )
        with c2:
            alt_base_raw = st.selectbox(
                "Mutant Base",
                ["A", "C", "G", "U"],
                key="alt_base_input",
            )
        c3, c4 = st.columns(2)
        with c3:
            extra_locked_raw = st.text_input(
                "Extra Locks (1-based)",
                key="extra_locks_input",
            )
        with c4:
            max_edits = st.selectbox(
                "Max Edits (K)",
                [1, 2, 3],
                key="max_edits_input",
            )
        submitted = st.form_submit_button("Run Recovery", type="primary", width="stretch")

    if submitted or "studio_result" not in st.session_state:
        cleaned, err = validate_inputs(
            wt_sequence_raw,
            target_structure_raw,
            mut_pos_1based,
            alt_base_raw,
            extra_locked_raw,
            max_edits=max_edits,
        )
        if err:
            st.error(err)
            st.stop()
        st.session_state["studio_result"] = run_studio_analysis(cleaned)
        st.session_state.pop("studio_heatmap", None)

    payload = st.session_state["studio_result"]
    cleaned = payload["cleaned"]
    mutated_seq = payload["mutated_seq"]
    locked_0 = payload["locked_0"]
    res = payload["res"]
    seed_ens = payload["seed_ens"]
    candidates_df = payload["candidates_df"]

    wt_seq = cleaned["wt_sequence"]
    target_struct = cleaned["target_structure"]
    mut_pos_0 = cleaned["mut_pos_0"]
    extra_locked_0 = cleaned["extra_locked_0"]

    _render_kpi_strip(res, cleaned)

    tab_topo, tab_heat = st.tabs(["Topology & Recovery", "4 x L Sensitivity Map"])

    with tab_topo:
        fig_topo = make_side_by_side_arc_figure(
            mutated_seq,
            res["best_sequence"],
            target_struct,
            seed_ens["mfe_structure"],
            res["best_structure"],
            res["initial_distance"],
            res["final_distance"],
            mut_pos_0,
            extra_locked=extra_locked_0,
            edit_positions=[p for p, _ in res["edits"]],
        )
        st.plotly_chart(fig_topo, width="stretch")

        _render_alignment_card(
            wt_seq,
            mutated_seq,
            res,
            target_struct,
            mut_pos_0,
            extra_locked_0,
            cleaned,
            locked_0,
        )

        st.subheader("Candidate & Thermodynamic Stability Table")
        st.dataframe(
            candidates_df,
            width="stretch",
            hide_index=True,
            column_config={
                "K": st.column_config.NumberColumn("K", format="%d"),
                "Distance": st.column_config.NumberColumn("Distance", format="%d"),
                "Pair F1": st.column_config.NumberColumn("Pair F1", format="%.3f"),
                "MFE (kcal/mol)": st.column_config.NumberColumn("MFE (kcal/mol)", format="%.2f"),
                "Ensemble Defect": st.column_config.NumberColumn("Ensemble Defect", format="%.4f"),
                "Target Prob.": st.column_config.NumberColumn("Target Prob.", format="%.4f"),
            },
        )

        export_payload = {
            "wt_sequence": wt_seq,
            "mutated_sequence": mutated_seq,
            "target_structure": target_struct,
            "initiating_mutation_1based": f"{cleaned['mut_pos_1']}:{cleaned['ref_base']}->{cleaned['alt_base']}",
            "locked_positions_1based": [p + 1 for p in locked_0],
            "method": res["method"],
            "outcome": res["outcome"],
            "initial_distance": res["initial_distance"],
            "final_distance": res["final_distance"],
            "recovery_pct": res["recovery_pct"],
            "edits_1based": [f"{p + 1}:{b}" for p, b in res["edits"]],
            "best_sequence": res["best_sequence"],
            "best_structure": res["best_structure"],
            "best_mfe": res["best_mfe"],
            "fold_calls": res["fold_calls"],
            "seed_ensemble": seed_ens,
            "best_ensemble": payload["best_ens"],
            "candidates": candidates_df.to_dict(orient="records"),
        }

        dl_cols = st.columns(2)
        dl_cols[0].download_button(
            "Download JSON Report",
            data=json.dumps(export_payload, indent=2),
            file_name="rna_recovery_report.json",
            mime="application/json",
            width="stretch",
        )
        dl_cols[1].download_button(
            "Download Candidates CSV",
            data=candidates_df.to_csv(index=False),
            file_name="rna_recovery_candidates.csv",
            mime="text/csv",
            width="stretch",
        )

    with tab_heat:
        if st.button("Compute 4 x L Mutation Heatmap", type="secondary"):
            scan_rows = scan_all_single_mutations(
                "custom_rna", wt_seq, target_struct, "." * len(wt_seq)
            )
            st.session_state["studio_heatmap"] = (
                scan_rows,
                wt_seq,
                [p + 1 for p in locked_0],
            )

        if "studio_heatmap" in st.session_state:
            hm_rows, hm_seq, hm_locks = st.session_state["studio_heatmap"]
            hm_fig = make_mutation_heatmap(hm_rows, hm_seq, locked_positions=hm_locks)
            st.plotly_chart(hm_fig, width="stretch")
            st.caption(
                "Wild-type base cells have D = 0; vertical dashed lines indicate locked positions."
            )
        else:
            st.info(
                "Click the button above to compute single-nucleotide sensitivity across all 4 x L variants."
            )


if __name__ == "__main__":
    main()
