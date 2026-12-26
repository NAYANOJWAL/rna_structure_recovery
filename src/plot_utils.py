import math

import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from src.rna_folding import compare_pairs, parse_pairs


def _bezier_arc_coords(xs, ys, pair_set):
    t_vals = np.linspace(0.0, 1.0, 21)
    arc_x = []
    arc_y = []
    for i, j in sorted(pair_set):
        cx = 0.12 * (xs[i] + xs[j])
        cy = 0.12 * (ys[i] + ys[j])
        bx = ((1.0 - t_vals) ** 2) * xs[i] + 2.0 * (1.0 - t_vals) * t_vals * cx + (
            t_vals ** 2
        ) * xs[j]
        by = ((1.0 - t_vals) ** 2) * ys[i] + 2.0 * (1.0 - t_vals) * t_vals * cy + (
            t_vals ** 2
        ) * ys[j]
        arc_x.extend(bx.tolist() + [None])
        arc_y.extend(by.tolist() + [None])
    return arc_x, arc_y


def _populate_arc_panel(fig, col, sequence, xs, ys, categories, node_groups, seen_legend):
    # Thin circular backbone ring behind pair arcs
    fig.add_trace(
        go.Scatter(
            x=xs + [xs[0]],
            y=ys + [ys[0]],
            mode="lines",
            line=dict(color="#CBD5E1", width=1.0),
            hoverinfo="skip",
            showlegend=False,
        ),
        row=1,
        col=col,
    )

    for label, color, dash, width, pair_set in categories:
        if not pair_set:
            continue
        arc_x, arc_y = _bezier_arc_coords(xs, ys, pair_set)
        show_leg = label not in seen_legend
        seen_legend.add(label)
        fig.add_trace(
            go.Scatter(
                x=arc_x,
                y=arc_y,
                mode="lines",
                name=label,
                legendgroup=label,
                showlegend=show_leg,
                line=dict(color=color, dash=dash, width=width),
                hoverinfo="skip",
            ),
            row=1,
            col=col,
        )

    for status_label, indices, color, size, symbol in node_groups:
        if not indices:
            continue
        show_leg = status_label not in seen_legend
        seen_legend.add(status_label)
        fig.add_trace(
            go.Scatter(
                x=[xs[i] for i in indices],
                y=[ys[i] for i in indices],
                mode="markers",
                name=status_label,
                legendgroup=status_label,
                showlegend=show_leg,
                marker=dict(color=color, size=size, symbol=symbol),
                text=[f"Pos {i + 1}: {sequence[i]} | {status_label}" for i in indices],
                hovertemplate="%{text}<extra></extra>",
            ),
            row=1,
            col=col,
        )


def make_circular_arc_figure(
    sequence,
    target_structure,
    pred_structure,
    title,
    init_pos_0=None,
    extra_locked=(),
    edit_positions=(),
    baseline_retained=None,
):
    seq_len = len(sequence)
    thetas = [math.pi / 2.0 - (2.0 * math.pi * i / seq_len) for i in range(seq_len)]
    xs = [math.cos(t) for t in thetas]
    ys = [math.sin(t) for t in thetas]

    cmp_res = compare_pairs(parse_pairs(target_structure), parse_pairs(pred_structure))
    if baseline_retained is None:
        categories = [
            ("Retained", "#009E73", "solid", 2.0, cmp_res["retained"]),
            ("Lost", "#D55E00", "dash", 2.0, cmp_res["lost"]),
            ("Unexpected", "#7E57C2", "solid", 2.0, cmp_res["unexpected"]),
        ]
    else:
        categories = [
            ("Retained", "#009E73", "solid", 2.0, cmp_res["retained"] & baseline_retained),
            ("Recovered", "#2CA02C", "solid", 2.8, cmp_res["retained"] - baseline_retained),
            ("Lost", "#D55E00", "dash", 2.0, cmp_res["lost"]),
            ("Unexpected", "#7E57C2", "solid", 2.0, cmp_res["unexpected"]),
        ]

    fig = go.Figure()
    fig.add_trace(
        go.Scatter(
            x=xs + [xs[0]],
            y=ys + [ys[0]],
            mode="lines",
            line=dict(color="#CBD5E1", width=1.0),
            hoverinfo="skip",
            showlegend=False,
        )
    )

    for label, color, dash, width, pair_set in categories:
        if not pair_set:
            continue
        arc_x, arc_y = _bezier_arc_coords(xs, ys, pair_set)
        fig.add_trace(
            go.Scatter(
                x=arc_x,
                y=arc_y,
                mode="lines",
                name=f"{label} ({len(pair_set)})",
                line=dict(color=color, dash=dash, width=width),
                hoverinfo="skip",
            )
        )

    init_set = {int(init_pos_0)} if init_pos_0 is not None else set()
    edit_set = {int(p) for p in edit_positions} - init_set
    extra_set = {int(p) for p in extra_locked} - init_set - edit_set
    normal_idx = [
        i
        for i in range(seq_len)
        if i not in init_set and i not in edit_set and i not in extra_set
    ]

    marker_groups = [
        ("Normal", normal_idx, "#475569", 7, "circle"),
        ("Extra locked", sorted(extra_set), "#E69F00", 11, "diamond"),
        ("Compensatory edit", sorted(edit_set), "#2CA02C", 12, "triangle-up"),
        ("Locked mutation", sorted(init_set), "#D62728", 14, "star"),
    ]
    for status_label, indices, color, size, symbol in marker_groups:
        if not indices:
            continue
        fig.add_trace(
            go.Scatter(
                x=[xs[i] for i in indices],
                y=[ys[i] for i in indices],
                mode="markers",
                name=status_label,
                marker=dict(color=color, size=size, symbol=symbol),
                text=[f"Pos {i + 1}: {sequence[i]} | {status_label}" for i in indices],
                hovertemplate="%{text}<extra></extra>",
            )
        )

    fig.update_layout(
        title=dict(text=title, x=0.5, xanchor="center"),
        xaxis=dict(visible=False, range=[-1.18, 1.18]),
        yaxis=dict(visible=False, range=[-1.18, 1.18], scaleanchor="x", scaleratio=1),
        plot_bgcolor="white",
        paper_bgcolor="white",
        height=470,
        margin=dict(l=15, r=15, t=50, b=65),
        legend=dict(
            orientation="h",
            yanchor="top",
            y=-0.02,
            xanchor="center",
            x=0.5,
        ),
    )
    return fig


def make_side_by_side_arc_figure(
    mutated_seq,
    recovered_seq,
    target_structure,
    seed_structure,
    best_structure,
    d0,
    d1,
    init_pos_0,
    extra_locked=(),
    edit_positions=(),
):
    seq_len = len(mutated_seq)
    thetas = [math.pi / 2.0 - (2.0 * math.pi * i / seq_len) for i in range(seq_len)]
    xs = [math.cos(t) for t in thetas]
    ys = [math.sin(t) for t in thetas]

    target_pairs = parse_pairs(target_structure)
    init_cmp = compare_pairs(target_pairs, parse_pairs(seed_structure))
    best_cmp = compare_pairs(target_pairs, parse_pairs(best_structure))

    fig = make_subplots(
        rows=1,
        cols=2,
        horizontal_spacing=0.06,
        subplot_titles=(
            f"Mutated Seed vs Target (D0 = {d0})",
            f"Recovered Candidate vs Target (D1 = {d1})",
        ),
    )

    seen_legend = set()
    init_set = {int(init_pos_0)} if init_pos_0 is not None else set()
    extra_set = {int(p) for p in extra_locked} - init_set
    edit_set = {int(p) for p in edit_positions} - init_set

    left_normal = [i for i in range(seq_len) if i not in init_set and i not in extra_set]
    left_categories = [
        ("Retained", "#0D9488", "solid", 2.0, init_cmp["retained"]),
        ("Lost", "#EA580C", "dash", 2.0, init_cmp["lost"]),
        ("Unexpected", "#7C3AED", "solid", 2.0, init_cmp["unexpected"]),
    ]
    left_nodes = [
        ("Normal", left_normal, "#475569", 6.5, "circle"),
        ("Extra locked", sorted(extra_set), "#D97706", 10, "diamond"),
        ("Locked mutation", sorted(init_set), "#DC2626", 13, "star"),
    ]
    _populate_arc_panel(
        fig, 1, mutated_seq, xs, ys, left_categories, left_nodes, seen_legend
    )

    extra_right = sorted(extra_set - edit_set)
    right_normal = [
        i
        for i in range(seq_len)
        if i not in init_set and i not in extra_set and i not in edit_set
    ]
    right_categories = [
        ("Retained", "#0D9488", "solid", 2.0, best_cmp["retained"] & init_cmp["retained"]),
        ("Recovered", "#16A34A", "solid", 2.6, best_cmp["retained"] - init_cmp["retained"]),
        ("Lost", "#EA580C", "dash", 2.0, best_cmp["lost"]),
        ("Unexpected", "#7C3AED", "solid", 2.0, best_cmp["unexpected"]),
    ]
    right_nodes = [
        ("Normal", right_normal, "#475569", 6.5, "circle"),
        ("Extra locked", extra_right, "#D97706", 10, "diamond"),
        ("Compensatory edit", sorted(edit_set), "#16A34A", 11, "triangle-up"),
        ("Locked mutation", sorted(init_set), "#DC2626", 13, "star"),
    ]
    _populate_arc_panel(
        fig, 2, recovered_seq, xs, ys, right_categories, right_nodes, seen_legend
    )

    fig.update_xaxes(visible=False, range=[-1.16, 1.16], row=1, col=1)
    fig.update_xaxes(visible=False, range=[-1.16, 1.16], row=1, col=2)
    fig.update_yaxes(visible=False, range=[-1.16, 1.16], scaleanchor="x", scaleratio=1, row=1, col=1)
    fig.update_yaxes(visible=False, range=[-1.16, 1.16], scaleanchor="x2", scaleratio=1, row=1, col=2)
    fig.update_annotations(font=dict(size=13, color="#0F172A"))
    fig.update_layout(
        height=440,
        plot_bgcolor="white",
        paper_bgcolor="white",
        margin=dict(l=10, r=10, t=42, b=58),
        legend=dict(
            orientation="h",
            yanchor="top",
            y=-0.04,
            xanchor="center",
            x=0.5,
        ),
    )
    return fig


def make_mutation_heatmap(scan_rows, sequence, locked_positions=()):
    bases = ["A", "C", "G", "U"]
    base_to_row = {b: idx for idx, b in enumerate(bases)}
    seq_len = len(sequence)

    z = np.zeros((4, seq_len), dtype=float)
    hover = [["" for _ in range(seq_len)] for _ in range(4)]

    for pos, ref_b in enumerate(sequence):
        r = base_to_row[ref_b]
        hover[r][pos] = f"Pos: {pos + 1}<br>WT base: {ref_b}<br>D=0"

    for row in scan_rows:
        col = int(row["position_1based"]) - 1
        r = base_to_row[row["alt_base"]]
        pair_txt = "Paired" if row["paired_in_mfe"] else "Unpaired"
        if row["region_label"] == ".":
            region_line = f"Pairing: {pair_txt}"
        else:
            region_line = f"Region/Pair: {row['region_label']} / {pair_txt}"
        z[r, col] = float(row["distance"])
        hover[r][col] = (
            f"Pos: {col + 1}<br>"
            f"WT -> Alt: {row['ref_base']} -> {row['alt_base']}<br>"
            f"{region_line}<br>"
            f"D: {int(row['distance'])}<br>"
            f"F1: {float(row['f1']):.3f}<br>"
            f"MFE: {float(row['mutated_mfe']):.2f} kcal/mol"
        )

    fig = go.Figure(
        data=go.Heatmap(
            z=z,
            x=list(range(1, seq_len + 1)),
            y=bases,
            text=hover,
            hovertemplate="%{text}<extra></extra>",
            colorscale="YlOrRd",
            zmin=0,
            xgap=1,
            ygap=1,
            colorbar=dict(title="BP Distance D"),
        )
    )

    locked_sorted = sorted({int(p) for p in locked_positions})
    for pos_1 in locked_sorted:
        fig.add_vline(x=pos_1, line_dash="dash", line_color="#1D4ED8", line_width=1.5)
        fig.add_annotation(
            x=pos_1,
            y=1.06,
            yref="paper",
            text=f"Lock {pos_1}",
            showarrow=False,
            font=dict(size=10, color="#1D4ED8"),
        )

    lock_label = ", ".join(str(p) for p in locked_sorted) if locked_sorted else "None"
    fig.update_layout(
        title=dict(
            text=f"4 x L Single-Mutation Sensitivity (Locked 1-based: {lock_label})",
            x=0.5,
            xanchor="center",
        ),
        xaxis_title="Sequence position (1-based nt)",
        yaxis_title="Mutant base",
        plot_bgcolor="white",
        paper_bgcolor="white",
        height=360,
        margin=dict(l=50, r=30, t=70, b=50),
    )
    return fig
