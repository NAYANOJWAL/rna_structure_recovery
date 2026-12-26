import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np

from src.config import ROOT_DIR
from src.rna_folding import fold_mfe


def _draw_box(
    ax,
    x,
    y,
    w,
    h,
    facecolor,
    edgecolor="#475569",
    lw=1.3,
    radius=1.2,
    pad=0.3,
    zorder=1,
):
    box = patches.FancyBboxPatch(
        (x, y),
        w,
        h,
        boxstyle=f"round,pad={pad},rounding_size={radius}",
        facecolor=facecolor,
        edgecolor=edgecolor,
        linewidth=lw,
        zorder=zorder,
    )
    ax.add_patch(box)
    return box


def _draw_arrow(ax, x1, y1, x2, y2, color="#334155", lw=1.4, ls="-", zorder=5):
    arrow = patches.FancyArrowPatch(
        (x1, y1),
        (x2, y2),
        arrowstyle="-|>,head_length=6,head_width=3.5",
        color=color,
        linewidth=lw,
        linestyle=ls,
        mutation_scale=1.0,
        zorder=zorder,
    )
    ax.add_patch(arrow)
    return arrow


def _draw_polyline_arrow(ax, pts, color="#334155", lw=1.4, ls="-", zorder=5):
    if len(pts) < 2:
        return
    if len(pts) > 2:
        xs = [p[0] for p in pts[:-1]]
        ys = [p[1] for p in pts[:-1]]
        ax.plot(
            xs,
            ys,
            color=color,
            linewidth=lw,
            linestyle=ls,
            solid_capstyle="round",
            solid_joinstyle="round",
            zorder=zorder,
        )
    _draw_arrow(
        ax,
        pts[-2][0],
        pts[-2][1],
        pts[-1][0],
        pts[-1][1],
        color=color,
        lw=lw,
        ls="-",
        zorder=zorder,
    )


def _bezier_curve(p0, p1, ctrl, n_pts=25):
    t = np.linspace(0.0, 1.0, n_pts)
    xs = (1.0 - t) ** 2 * p0[0] + 2.0 * (1.0 - t) * t * ctrl[0] + t ** 2 * p1[0]
    ys = (1.0 - t) ** 2 * p0[1] + 2.0 * (1.0 - t) * t * ctrl[1] + t ** 2 * p1[1]
    return xs, ys


def _draw_dataset_block(ax):
    _draw_box(ax, 1.5, 32.5, 16.5, 20.0, facecolor="#FDF2F8", edgecolor="#9D174D", zorder=1)
    ax.text(
        9.75,
        50.6,
        "Dataset & Curation",
        ha="center",
        va="center",
        fontsize=11,
        fontweight="bold",
        color="#831843",
        zorder=3,
    )

    _draw_box(ax, 3.0, 44.7, 13.5, 3.6, facecolor="#FFFFFF", edgecolor="#FBCFE8", lw=1.1, radius=0.9, pad=0.15, zorder=2)
    ax.text(
        9.75,
        46.5,
        "bpRNA-1m(90) Dataset",
        ha="center",
        va="center",
        fontsize=9.0,
        fontweight="bold",
        color="#0F172A",
        zorder=3,
    )

    _draw_arrow(ax, 9.75, 44.5, 9.75, 43.0, color="#9D174D", lw=1.2)

    _draw_box(ax, 3.0, 39.2, 13.5, 3.6, facecolor="#FFFFFF", edgecolor="#FBCFE8", lw=1.1, radius=0.9, pad=0.15, zorder=2)
    ax.text(
        9.75,
        41.65,
        "Nested Structural Filter",
        ha="center",
        va="center",
        fontsize=8.7,
        fontweight="bold",
        color="#0F172A",
        zorder=3,
    )
    ax.text(
        9.75,
        39.95,
        "ACGU \u00b7 Valid Pairs \u00b7 30\u2013120 nt",
        ha="center",
        va="center",
        fontsize=7.3,
        color="#475569",
        zorder=3,
    )

    _draw_arrow(ax, 9.75, 39.0, 9.75, 37.5, color="#9D174D", lw=1.2)

    _draw_box(ax, 3.0, 33.7, 13.5, 3.6, facecolor="#FFFFFF", edgecolor="#FBCFE8", lw=1.1, radius=0.9, pad=0.15, zorder=2)
    ax.text(
        9.75,
        35.5,
        "Stratified RNA Cohort",
        ha="center",
        va="center",
        fontsize=9.0,
        fontweight="bold",
        color="#0F172A",
        zorder=3,
    )


def _draw_input_block(ax, wt_seq, mut_seq):
    _draw_box(ax, 1.5, 5.5, 16.5, 22.0, facecolor="#FFF1F2", edgecolor="#64748B", zorder=1)
    ax.text(
        9.75,
        25.5,
        "Input RNA",
        ha="center",
        va="center",
        fontsize=11,
        fontweight="bold",
        color="#0F172A",
        zorder=3,
    )

    sq_w = 1.12
    sq_h = 1.45
    gap = 0.14
    total_w = len(wt_seq) * sq_w + (len(wt_seq) - 1) * gap
    x0 = 9.75 - total_w / 2.0

    ax.text(
        x0,
        22.3,
        "Reference",
        ha="left",
        va="center",
        fontsize=8.6,
        fontweight="bold",
        color="#334155",
        zorder=3,
    )
    for idx, base in enumerate(wt_seq):
        bx = x0 + idx * (sq_w + gap)
        rect = patches.Rectangle(
            (bx, 19.3),
            sq_w,
            sq_h,
            facecolor="#FFFFFF",
            edgecolor="#94A3B8",
            linewidth=0.9,
            zorder=2,
        )
        ax.add_patch(rect)
        ax.text(
            bx + sq_w / 2.0,
            19.3 + sq_h / 2.0,
            base,
            ha="center",
            va="center",
            fontsize=8.2,
            fontweight="bold",
            color="#0F172A",
            zorder=3,
        )

    ax.text(
        x0,
        16.2,
        "Mutated",
        ha="left",
        va="center",
        fontsize=8.6,
        fontweight="bold",
        color="#991B1B",
        zorder=3,
    )
    locked_idx = 2
    for idx, base in enumerate(mut_seq):
        bx = x0 + idx * (sq_w + gap)
        is_locked = idx == locked_idx
        rect = patches.Rectangle(
            (bx, 13.2),
            sq_w,
            sq_h,
            facecolor="#FCA5A5" if is_locked else "#FFFFFF",
            edgecolor="#DC2626" if is_locked else "#94A3B8",
            linewidth=1.3 if is_locked else 0.9,
            zorder=2,
        )
        ax.add_patch(rect)
        ax.text(
            bx + sq_w / 2.0,
            13.2 + sq_h / 2.0,
            base,
            ha="center",
            va="center",
            fontsize=8.2,
            fontweight="bold",
            color="#7F1D1D" if is_locked else "#0F172A",
            zorder=3,
        )

    lock_cx = x0 + locked_idx * (sq_w + gap) + sq_w / 2.0
    ax.plot([lock_cx, lock_cx], [13.15, 12.15], color="#DC2626", linewidth=1.1, zorder=3)
    ax.text(
        lock_cx,
        11.35,
        "Locked",
        ha="center",
        va="center",
        fontsize=7.8,
        fontweight="bold",
        color="#B91C1C",
        zorder=3,
    )

    ax.text(
        9.75,
        7.8,
        "Initiating Substitution Fixed",
        ha="center",
        va="center",
        fontsize=7.9,
        color="#475569",
        zorder=3,
    )


def _draw_scan_blocks(ax):
    # Block 3A: Point Mutation Scan
    _draw_box(ax, 22.0, 35.5, 17.5, 17.0, facecolor="#FFFBEB", edgecolor="#B45309", zorder=1)
    ax.text(
        30.75,
        50.6,
        "Point Mutation Scan",
        ha="center",
        va="center",
        fontsize=10.5,
        fontweight="bold",
        color="#92400E",
        zorder=3,
    )
    ax.text(
        30.75,
        48.55,
        "Exhaustive 3L Substitutions",
        ha="center",
        va="center",
        fontsize=8.5,
        color="#78350F",
        zorder=3,
    )

    # Mini 4 x 8 heatmap grid
    _draw_box(ax, 23.4, 36.8, 14.7, 10.1, facecolor="#FFFFFF", edgecolor="#FDE68A", lw=1.0, radius=0.8, pad=0.1, zorder=2)
    bases = ["A", "C", "G", "U"]
    palette = ["#FEF9C3", "#FDE047", "#FDBA74", "#FB923C", "#EA580C", "#C2410C"]
    # Fixed example pattern representing WT cells (white) and paired/unpaired impacts
    pattern = [
        [2, 3, -1, 4, 1, 0, 1, 0],
        [4, 5, 4, 3, 0, 1, 0, 1],
        [-1, -1, 5, -1, 1, 0, 0, 1],
        [3, 4, 2, 5, 0, 0, 1, 0],
    ]
    cell_w = 1.42
    cell_h = 1.72
    gx0 = 25.6
    gy0 = 38.4
    for r_idx, base_label in enumerate(bases):
        ry = gy0 + (3 - r_idx) * cell_h
        ax.text(
            24.6,
            ry + cell_h / 2.0,
            base_label,
            ha="center",
            va="center",
            fontsize=7.6,
            fontweight="bold",
            color="#334155",
            zorder=4,
        )
        for c_idx in range(8):
            cx = gx0 + c_idx * cell_w
            level = pattern[r_idx][c_idx]
            fill = "#F8FAFC" if level < 0 else palette[level]
            rect = patches.Rectangle(
                (cx, ry),
                cell_w,
                cell_h,
                facecolor=fill,
                edgecolor="#FFFFFF",
                linewidth=0.8,
                zorder=3,
            )
            ax.add_patch(rect)
    ax.text(
        31.25,
        37.5,
        "Sequence Position",
        ha="center",
        va="center",
        fontsize=7.4,
        color="#64748B",
        zorder=4,
    )

    # Arrow 3A -> 3B
    _draw_arrow(ax, 39.85, 44.0, 42.15, 44.0, color="#334155", lw=1.4)

    # Block 3B: Sensitivity Profile
    _draw_box(ax, 42.5, 35.5, 18.5, 17.0, facecolor="#FFFBEB", edgecolor="#B45309", zorder=1)
    ax.text(
        51.75,
        50.6,
        "Sensitivity Profile",
        ha="center",
        va="center",
        fontsize=10.5,
        fontweight="bold",
        color="#92400E",
        zorder=3,
    )
    ax.text(
        51.75,
        48.55,
        "Paired vs. Unpaired",
        ha="center",
        va="center",
        fontsize=8.5,
        color="#78350F",
        zorder=3,
    )

    _draw_box(ax, 44.4, 38.4, 14.7, 8.6, facecolor="#FFFFFF", edgecolor="#FDE68A", lw=1.0, radius=0.8, pad=0.1, zorder=2)
    base_y = 40.3
    ax.plot([46.2, 57.6], [base_y, base_y], color="#475569", linewidth=1.1, zorder=3)
    ax.plot([46.2, 46.2], [base_y, 46.2], color="#94A3B8", linewidth=0.9, zorder=3)

    left_bar = patches.Rectangle((48.1, base_y), 3.0, 5.2, facecolor="#EA580C", edgecolor="#C2410C", linewidth=0.9, zorder=3)
    right_bar = patches.Rectangle((53.1, base_y), 3.0, 1.9, facecolor="#0D9488", edgecolor="#0F766E", linewidth=0.9, zorder=3)
    ax.add_patch(left_bar)
    ax.add_patch(right_bar)

    ax.text(49.6, 39.25, "Paired", ha="center", va="center", fontsize=7.8, color="#334155", zorder=4)
    ax.text(54.6, 39.25, "Unpaired", ha="center", va="center", fontsize=7.8, color="#334155", zorder=4)

    ax.text(
        51.75,
        36.8,
        "Pair Distance & F1",
        ha="center",
        va="center",
        fontsize=9.0,
        fontweight="bold",
        color="#78350F",
        zorder=3,
    )


def _draw_folding_block(ax, wt_fold, mut_fold):
    _draw_box(ax, 21.5, 5.5, 19.0, 24.0, facecolor="#F0F9FF", edgecolor="#0369A1", zorder=1)
    ax.text(
        31.0,
        27.6,
        "Reference Folding",
        ha="center",
        va="center",
        fontsize=10.5,
        fontweight="bold",
        color="#075985",
        zorder=3,
    )
    ax.text(
        31.0,
        25.6,
        "ViennaRNA 2.7.2 MFE",
        ha="center",
        va="center",
        fontsize=8.5,
        color="#0369A1",
        zorder=3,
    )

    # WT Hairpin Card
    _draw_box(ax, 22.3, 6.8, 8.2, 17.2, facecolor="#FFFFFF", edgecolor="#BAE6FD", lw=1.0, radius=0.8, pad=0.1, zorder=2)
    ax.text(26.4, 22.8, "WT Hairpin", ha="center", va="center", fontsize=8.3, fontweight="bold", color="#0F766E", zorder=3)

    # WT stem + loop backbone
    theta_wt = np.linspace(0.0, np.pi, 40)
    loop_x_wt = 26.4 - 1.35 * np.cos(theta_wt)
    loop_y_wt = 18.2 + 2.1 * np.sin(theta_wt)
    stem_x_wt = np.concatenate([[25.05], loop_x_wt, [27.75]])
    stem_y_wt = np.concatenate([[12.8], loop_y_wt, [12.8]])
    ax.plot(stem_x_wt, stem_y_wt, color="#0D9488", linewidth=2.0, solid_capstyle="round", zorder=3)

    for py in (13.4, 14.8, 16.2, 17.6):
        ax.plot([25.05, 27.75], [py, py], color="#0D9488", linewidth=1.6, zorder=3)
        ax.scatter([25.05, 27.75], [py, py], s=14, color="#0F766E", zorder=4)
    for ang in (0.25 * np.pi, 0.42 * np.pi, 0.58 * np.pi, 0.75 * np.pi):
        lx = 26.4 - 1.35 * np.cos(ang)
        ly = 18.2 + 2.1 * np.sin(ang)
        ax.scatter([lx], [ly], s=12, color="#0D9488", zorder=4)

    ax.text(
        26.4,
        10.4,
        wt_fold["structure"],
        ha="center",
        va="center",
        fontsize=7.3,
        family="monospace",
        fontweight="bold",
        color="#0F766E",
        zorder=4,
    )
    ax.text(
        26.4,
        8.2,
        f"\u0394G = {wt_fold['mfe']:.2f} kcal/mol",
        ha="center",
        va="center",
        fontsize=7.1,
        color="#334155",
        zorder=4,
    )

    # Mutated Fold Card
    _draw_box(ax, 31.5, 6.8, 8.2, 17.2, facecolor="#FFFFFF", edgecolor="#BAE6FD", lw=1.0, radius=0.8, pad=0.1, zorder=2)
    ax.text(35.6, 22.8, "Mutated Fold", ha="center", va="center", fontsize=8.3, fontweight="bold", color="#B91C1C", zorder=3)

    # Open splayed curve + lost dashed orange pairs + red broken pair
    theta_m = np.linspace(0.0, np.pi, 40)
    arch_x = 35.6 - 2.35 * np.cos(theta_m)
    arch_y = 14.8 + 5.1 * np.sin(theta_m)
    mut_xs = np.concatenate([[33.15], arch_x, [38.05]])
    mut_ys = np.concatenate([[12.8], arch_y, [12.8]])
    ax.plot(mut_xs, mut_ys, color="#64748B", linewidth=1.8, solid_capstyle="round", zorder=3)

    lost_pairs = [
        ((33.15, 13.5), (38.05, 13.5)),
        ((33.25, 14.9), (37.95, 14.9)),
        ((33.64, 17.6), (37.56, 17.6)),
    ]
    for p_l, p_r in lost_pairs:
        ax.plot([p_l[0], p_r[0]], [p_l[1], p_r[1]], color="#EA580C", linewidth=1.4, linestyle="--", zorder=3)

    # Broken pair at mutated site (red line + X)
    ax.plot([33.35, 37.85], [16.25, 16.25], color="#DC2626", linewidth=1.3, linestyle=":", zorder=3)
    ax.scatter([33.35], [16.25], s=24, color="#DC2626", zorder=5)
    ax.scatter([35.6], [16.25], s=28, marker="x", color="#DC2626", linewidths=1.5, zorder=5)

    ax.text(
        35.6,
        10.4,
        mut_fold["structure"],
        ha="center",
        va="center",
        fontsize=7.3,
        family="monospace",
        fontweight="bold",
        color="#B91C1C",
        zorder=4,
    )
    ax.text(
        35.6,
        8.2,
        f"\u0394G = {mut_fold['mfe']:.2f} kcal/mol",
        ha="center",
        va="center",
        fontsize=7.1,
        color="#334155",
        zorder=4,
    )


def _draw_recovery_block(ax):
    _draw_box(ax, 43.5, 5.5, 34.0, 24.0, facecolor="#EEF2FF", edgecolor="#3730A3", lw=1.6, zorder=1)
    ax.text(
        60.5,
        27.6,
        "Constraint-Aware Structure Recovery",
        ha="center",
        va="center",
        fontsize=11,
        fontweight="bold",
        color="#312E81",
        zorder=3,
    )
    ax.text(
        60.5,
        25.6,
        "Mutation Locked  |  K \u2264 3 Edits  |  Budget B = 128",
        ha="center",
        va="center",
        fontsize=8.5,
        color="#3730A3",
        zorder=3,
    )

    # Left inner panel: Search Methods
    _draw_box(ax, 45.0, 7.0, 14.2, 16.8, facecolor="#FFFFFF", edgecolor="#C7D2FE", lw=1.1, radius=0.9, pad=0.15, zorder=2)
    ax.text(
        52.1,
        22.3,
        "Search Methods",
        ha="center",
        va="center",
        fontsize=9.0,
        fontweight="bold",
        color="#1E1B4B",
        zorder=3,
    )

    methods = [
        ("Random Search", "#F1F5F9", "#CBD5E1", 1.0, False, "#0F172A"),
        ("Direct Bio-Rule", "#FEF3C7", "#F59E0B", 1.0, False, "#0F172A"),
        ("Greedy Hill Climb", "#FFEDD5", "#FB923C", 1.0, False, "#0F172A"),
        ("Unguided Beam", "#E0E7FF", "#818CF8", 1.0, False, "#0F172A"),
        ("Guided Beam", "#CCFBF1", "#0F766E", 1.5, True, "#0F766E"),
    ]
    pill_ys = [18.8, 16.0, 13.2, 10.4, 7.6]
    for (label, fill, edge, lw, is_bold, text_col), py in zip(methods, pill_ys):
        _draw_box(ax, 45.9, py, 12.4, 2.2, facecolor=fill, edgecolor=edge, lw=lw, radius=0.7, pad=0.1, zorder=3)
        ax.text(
            52.1,
            py + 1.1,
            label,
            ha="center",
            va="center",
            fontsize=8.1,
            fontweight="bold" if is_bold else "normal",
            color=text_col,
            zorder=4,
        )

    # Right inner panel: Optimization Loop
    _draw_box(ax, 61.5, 8.5, 14.5, 15.3, facecolor="#FFFFFF", edgecolor="#C7D2FE", lw=1.1, radius=0.9, pad=0.15, zorder=2)
    ax.text(
        68.75,
        22.3,
        "Optimization Loop",
        ha="center",
        va="center",
        fontsize=9.0,
        fontweight="bold",
        color="#1E1B4B",
        zorder=3,
    )

    loop_pills = [
        ("Single + Coupled Moves", "#EFF6FF", "#93C5FD", 17.5),
        ("Pre-Fold Structural Ranking", "#ECFDF5", "#6EE7B7", 13.2),
        ("MFE Folding & Distance", "#F8FAFC", "#CBD5E1", 8.9),
    ]
    for label, fill, edge, py in loop_pills:
        _draw_box(ax, 62.4, py, 12.7, 2.7, facecolor=fill, edgecolor=edge, lw=1.0, radius=0.7, pad=0.1, zorder=3)
        ax.text(
            68.75,
            py + 1.35,
            label,
            ha="center",
            va="center",
            fontsize=7.8,
            fontweight="bold",
            color="#0F172A",
            zorder=4,
        )

    _draw_arrow(ax, 68.75, 17.35, 68.75, 16.05, color="#475569", lw=1.1)
    _draw_arrow(ax, 68.75, 13.05, 68.75, 11.75, color="#475569", lw=1.1)

    # Horizontal arrow from Search Methods -> Optimization Loop
    _draw_arrow(ax, 59.35, 16.5, 61.35, 16.5, color="#3730A3", lw=1.4)

    # Clean dashed loop-back polyline from Optimization Loop bottom back up into Search Methods bottom
    _draw_polyline_arrow(
        ax,
        [(68.75, 8.35), (68.75, 6.2), (52.1, 6.2), (52.1, 6.85)],
        color="#3730A3",
        lw=1.3,
        ls="--",
    )


def _draw_right_blocks(ax):
    # Block 6: Top-Right Evaluation & Studio
    _draw_box(ax, 81.5, 32.5, 17.5, 20.0, facecolor="#F5F3FF", edgecolor="#5B21B6", zorder=1)
    ax.text(
        90.25,
        50.6,
        "Evaluation & Studio",
        ha="center",
        va="center",
        fontsize=10.5,
        fontweight="bold",
        color="#4C1D95",
        zorder=3,
    )

    _draw_box(ax, 82.6, 34.1, 15.3, 14.2, facecolor="#FFFFFF", edgecolor="#DDD6FE", lw=1.1, radius=0.9, pad=0.15, zorder=2)
    items = [
        "1. Pair Distance (D) & F1",
        "2. Exact & Partial Recovery",
        "3. Ensemble Defect & Prob.",
        "4. Interactive Web Studio",
    ]
    item_ys = [45.9, 42.8, 39.7, 36.6]
    for label, iy in zip(items, item_ys):
        ax.text(
            83.3,
            iy,
            label,
            ha="left",
            va="center",
            fontsize=8.6,
            fontweight="bold",
            color="#1E1B4B",
            zorder=3,
        )

    # Block 7: Bottom-Right Biophysical Validation
    _draw_box(ax, 81.5, 5.5, 17.5, 22.0, facecolor="#ECFDF5", edgecolor="#047857", zorder=1)
    ax.text(
        90.25,
        25.5,
        "Biophysical Validation",
        ha="center",
        va="center",
        fontsize=10.5,
        fontweight="bold",
        color="#065F46",
        zorder=3,
    )
    ax.text(
        90.25,
        23.5,
        "Partition Function & Annotation",
        ha="center",
        va="center",
        fontsize=7.9,
        color="#047857",
        zorder=3,
    )

    # Clean circular RNA arc glyph centered at (90.25, 14.5), radius 3.8
    cx, cy = 90.25, 14.5
    rx = 3.8
    # Scale y-radius by canvas aspect so glyph renders visually circular
    ry = 3.8 * (15.5 / 100.0) / (8.2 / 56.0)
    circle_bg = patches.Ellipse((cx, cy), 2.0 * rx, 2.0 * ry, facecolor="#FFFFFF", edgecolor="#CBD5E1", linewidth=1.2, zorder=2)
    ax.add_patch(circle_bg)

    angles = np.linspace(0.0, 2.0 * np.pi, 18, endpoint=False)
    pts = [(cx + rx * np.cos(a), cy + ry * np.sin(a)) for a in angles]

    arc_pairs = [
        (1, 7, "#0D9488", 1.7),
        (2, 6, "#0D9488", 1.7),
        (3, 5, "#16A34A", 2.0),
        (10, 16, "#16A34A", 2.0),
        (11, 15, "#0D9488", 1.7),
        (12, 14, "#16A34A", 1.9),
    ]
    for i, j, col, width in arc_pairs:
        p0 = pts[i]
        p1 = pts[j]
        ctrl = (cx + 0.14 * ((p0[0] - cx) + (p1[0] - cx)), cy + 0.14 * ((p0[1] - cy) + (p1[1] - cy)))
        xs, ys = _bezier_curve(p0, p1, ctrl)
        ax.plot(xs, ys, color=col, linewidth=width, zorder=3)

    ax.scatter([p[0] for p in pts], [p[1] for p in pts], s=14, color="#475569", zorder=4)
    # Small red dot at bottom (-pi / 2)
    ax.scatter([cx], [cy - ry], s=32, color="#DC2626", zorder=5)

    ax.text(
        90.25,
        7.7,
        "Ensemble Defect \u00b7 Target Prob.",
        ha="center",
        va="center",
        fontsize=7.9,
        fontweight="bold",
        color="#065F46",
        zorder=3,
    )


def _draw_connectors(ax):
    # 1. Block 1 bottom -> Block 2 top
    _draw_arrow(ax, 9.75, 32.15, 9.75, 27.85)

    # 2. Input RNA -> split at x=19.8 -> Block 3A and Block 4
    ax.scatter([19.8], [17.5], s=16, color="#334155", zorder=6)
    _draw_arrow(ax, 18.35, 17.5, 21.15, 17.5)
    _draw_polyline_arrow(ax, [(19.8, 17.5), (19.8, 44.0), (21.65, 44.0)])

    # 3. Reference Folding -> Structure Recovery
    _draw_arrow(ax, 40.85, 17.5, 43.15, 17.5)

    # 4. Structure Recovery -> Biophysical Validation
    _draw_arrow(ax, 77.85, 17.5, 81.15, 17.5)

    # 5. Biophysical Validation -> Evaluation & Studio
    _draw_arrow(ax, 90.25, 27.85, 90.25, 32.15)

    # 6. Sensitivity Profile -> Evaluation & Studio
    _draw_arrow(ax, 61.35, 44.0, 81.15, 44.0)


def main():
    wt_seq = "GGGGAAAACCCC"
    mut_seq = "GGAGAAAACCCC"

    wt_fold = fold_mfe(wt_seq)
    mut_fold = fold_mfe(mut_seq)

    print("WT fold:", wt_fold)
    print("Mutated fold:", mut_fold)

    plt.rcParams.update({"font.family": "sans-serif"})
    fig, ax = plt.subplots(figsize=(15.5, 8.2), dpi=300)
    fig.patch.set_facecolor("#FFFFFF")
    fig.subplots_adjust(left=0.01, right=0.99, bottom=0.01, top=0.99)

    ax.set_facecolor("#FFFFFF")
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 56)
    ax.axis("off")

    _draw_dataset_block(ax)
    _draw_input_block(ax, wt_seq, mut_seq)
    _draw_scan_blocks(ax)
    _draw_folding_block(ax, wt_fold, mut_fold)
    _draw_recovery_block(ax)
    _draw_right_blocks(ax)
    _draw_connectors(ax)

    out_path = ROOT_DIR / "docs" / "system_architecture.png"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=300, bbox_inches="tight", pad_inches=0.2, facecolor="#FFFFFF")
    plt.close(fig)

    size_bytes = out_path.stat().st_size
    print(f"Saved: {out_path} ({size_bytes} bytes)")


if __name__ == "__main__":
    main()
