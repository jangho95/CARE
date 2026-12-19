#!/usr/bin/env python3


from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon, FancyArrowPatch
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
OUT_PDF = ROOT / "TIST" / "paper" / "2nd_round" / "figures" / "fig_care_flow.pdf"
OUT_COLOR_PNG = ROOT / "results" / "revision" / "fig_care_flow_color_check.png"
OUT_GRAY_PNG = ROOT / "results" / "revision" / "fig_care_flow_grayscale_check.png"


def draw_box(ax, cx, cy, w, h, title, sub="", *, fc="#ffffff", ec="#1e293b",
             lw=1.35, ls="-", title_color="#0f172a", sub_color="#334155",
             double_border=False, rounding=0.14, title_fs=9.6, sub_fs=8.6, zorder=4):
    x0, y0 = cx - w / 2, cy - h / 2
    box = FancyBboxPatch(
        (x0, y0), w, h,
        boxstyle=f"round,pad=0.02,rounding_size={rounding}",
        facecolor=fc, edgecolor=ec, linewidth=lw, linestyle=ls, zorder=zorder
    )
    ax.add_patch(box)
    if double_border:
        inner = FancyBboxPatch(
            (x0 + 0.07, y0 + 0.07), w - 0.14, h - 0.14,
            boxstyle=f"round,pad=0.01,rounding_size={max(0.06, rounding - 0.04)}",
            facecolor="none", edgecolor=ec, linewidth=0.8, linestyle=ls, zorder=zorder + 0.1
        )
        ax.add_patch(inner)
    if sub:
        ax.text(cx, cy + h * 0.20, title, ha="center", va="center",
                fontsize=title_fs, fontweight="bold", color=title_color, zorder=zorder + 1)
        ax.text(cx, cy - h * 0.20, sub, ha="center", va="center",
                fontsize=sub_fs, color=sub_color, zorder=zorder + 1, linespacing=1.15)
    else:
        ax.text(cx, cy, title, ha="center", va="center",
                fontsize=title_fs, fontweight="bold", color=title_color, zorder=zorder + 1)


def draw_diamond(ax, cx, cy, w, h, text, *, fc="#ffffff", ec="#1e3a8a", lw=1.35, ls="-", fs=9.0, zorder=4):
    pts = [(cx, cy + h / 2), (cx + w / 2, cy), (cx, cy - h / 2), (cx - w / 2, cy)]
    poly = Polygon(pts, closed=True, facecolor=fc, edgecolor=ec, linewidth=lw, linestyle=ls, zorder=zorder)
    ax.add_patch(poly)
    ax.text(cx, cy, text, ha="center", va="center", fontsize=fs, fontweight="bold",
            color="#0f172a", zorder=zorder + 1, linespacing=1.18)


def draw_arrow(ax, p1, p2, *, color="#334155", lw=1.35, ls="-", zorder=3):
    arr = FancyArrowPatch(
        p1, p2,
        arrowstyle="-|>,head_length=5.2,head_width=3.0",
        color=color, linewidth=lw, linestyle=ls, zorder=zorder,
        shrinkA=0, shrinkB=0, mutation_scale=1.0
    )
    ax.add_patch(arr)


def draw_pill(ax, x, y, text, *, tc="#0f172a", ec="#94a3b8", fc="#ffffff", fs=8.6, bold=True, zorder=6):
    ax.text(
        x, y, text, ha="center", va="center",
        fontsize=fs, fontweight="bold" if bold else "normal", color=tc, zorder=zorder,
        bbox=dict(boxstyle="round,pad=0.18,rounding_size=0.14", facecolor=fc, edgecolor=ec, linewidth=0.75)
    )


def build():
    plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "sans-serif"]
    fig, ax = plt.subplots(figsize=(7.8, 3.95), dpi=300)
    ax.set_xlim(0.0, 17.6)
    ax.set_ylim(0.0, 8.80)
    ax.axis("off")

    c_cert_bg = "#eef5fc"
    c_cert_edge = "#1d4ed8"
    c_cert_dark = "#1b365d"
    c_imp_bg = "#fef6ea"
    c_imp_edge = "#b45309"
    c_gray_bg = "#e8edf2"
    c_gray_edge = "#475569"


    lane1 = FancyBboxPatch(
        (3.40, 4.45), 14.00, 4.12,
        boxstyle="round,pad=0.02,rounding_size=0.18",
        facecolor=c_cert_bg, edgecolor=c_cert_edge, linewidth=1.5, linestyle="-", zorder=1
    )
    ax.add_patch(lane1)
    ax.text(
        3.68, 8.28,
        "CERTIFICATION LAYER  ·  Plan Unchanged  ·  Witness-Invariant",
        ha="left", va="center", fontsize=9.0, fontweight="bold", color=c_cert_dark, zorder=5,
        bbox=dict(boxstyle="round,pad=0.18,rounding_size=0.10", facecolor="#dbeafe", edgecolor=c_cert_edge, linewidth=0.8)
    )


    lane2 = FancyBboxPatch(
        (3.40, 0.22), 14.00, 3.45,
        boxstyle="round,pad=0.02,rounding_size=0.18",
        facecolor=c_imp_bg, edgecolor=c_imp_edge, linewidth=1.5, linestyle="--", zorder=1
    )
    ax.add_patch(lane2)
    ax.text(
        6.10, 3.38,
        "OPTIONAL SAFE IMPROVEMENT  ·  Witness-Policy-Dependent",
        ha="left", va="center", fontsize=8.9, fontweight="bold", color="#7c2d12", zorder=5,
        bbox=dict(boxstyle="round,pad=0.18,rounding_size=0.10", facecolor="#ffedd5", edgecolor=c_imp_edge, linewidth=0.8, linestyle="--")
    )


    draw_box(
        ax, 1.48, 6.28, 2.82, 1.70,
        "Incumbent Plan",
        "Validated $\\pi$ ($U$)\n+ BFS distances $d$",
        fc="#ffffff", ec="#1e293b", lw=1.5, title_fs=9.4, sub_fs=8.5
    )
    ax.text(
        1.48, 4.90,
        "Any compatible\ncoverage planner",
        ha="center", va="center", fontsize=8.5, style="italic", color="#475569", zorder=4, linespacing=1.18
    )


    draw_diamond(
        ax, 5.20, 6.28, 2.95, 1.92,
        "Root Bounds\n$L_{\\mathrm{root}} = U$ ?",
        fc="#ffffff", ec=c_cert_edge, lw=1.45, fs=8.3
    )

    draw_box(
        ax, 9.75, 6.28, 3.92, 1.66,
        "CARE Solver: $R(U{-}1)$",
        "Fail-first DFS + Held–Karp\n($k \\leq 20$, 1 s cap)",
        fc="#ffffff", ec=c_cert_edge, lw=1.65, title_fs=9.5, sub_fs=8.6
    )

    draw_box(
        ax, 15.52, 7.25, 3.32, 1.28,
        "✓ CERTIFIED",
        "Optimal ($\\mathrm{OPT} = U$)",
        fc=c_cert_dark, ec="#0f172a", lw=1.55, title_color="#ffffff", sub_color="#e2e8f0",
        double_border=True, title_fs=9.5, sub_fs=8.6
    )

    draw_box(
        ax, 15.52, 5.32, 3.32, 1.28,
        "? UNDECIDED",
        "Keep $\\pi$; no proof\n(caps $\\neq$ proofs)",
        fc=c_gray_bg, ec=c_gray_edge, lw=1.35, ls="--", title_color="#1e293b", sub_color="#334155",
        title_fs=9.4, sub_fs=8.6
    )


    draw_box(
        ax, 5.45, 1.80, 3.65, 1.42,
        "Witness Executor",
        "Collision-aware rollout\nhorizon $U{-}1 \\rightarrow \\pi'$",
        fc="#ffffff", ec=c_imp_edge, lw=1.45, title_fs=9.4, sub_fs=8.6
    )

    draw_diamond(
        ax, 9.85, 1.80, 3.15, 1.78,
        "Valid &\n$U(\\pi') < U$ ?",
        fc="#ffffff", ec=c_imp_edge, lw=1.45, fs=8.8
    )

    draw_box(
        ax, 14.95, 2.38, 2.98, 1.08,
        "Adopt $\\pi'$",
        "Update $U$ (Thm. 4)",
        fc="#fffbeb", ec=c_imp_edge, lw=1.45, title_fs=9.4, sub_fs=8.6
    )

    draw_box(
        ax, 14.95, 0.90, 2.98, 1.05,
        "■ UNRESOLVED",
        "Keep $\\pi$ (no claim)",
        fc=c_gray_bg, ec=c_gray_edge, lw=1.35, ls=":", title_color="#1e293b", sub_color="#334155",
        title_fs=9.2, sub_fs=8.6
    )


    draw_arrow(ax, (2.92, 6.28), (3.70, 6.28), color="#1e293b", lw=1.45)


    ax.plot([5.20, 5.20, 13.78], [7.25, 7.62, 7.62], color=c_cert_edge, lw=1.4, zorder=3)
    draw_arrow(ax, (13.72, 7.62), (13.84, 7.62), color=c_cert_edge, lw=1.4)
    draw_pill(ax, 9.45, 7.62, "Yes (root)", tc=c_cert_dark, ec=c_cert_edge, fc="#ffffff")


    draw_arrow(ax, (6.68, 6.28), (7.80, 6.28), color=c_cert_edge, lw=1.45)
    draw_pill(ax, 7.22, 6.28, "No", tc=c_cert_dark, ec=c_cert_edge, fc="#ffffff")


    ax.plot([11.70, 12.75, 12.75], [6.62, 6.62, 7.05], color=c_cert_edge, lw=1.45, zorder=3)
    draw_arrow(ax, (12.75, 7.05), (13.84, 7.05), color=c_cert_edge, lw=1.45)
    draw_pill(ax, 12.75, 6.84, "Infeasible", tc=c_cert_dark, ec=c_cert_edge, fc="#ffffff")


    ax.plot([11.70, 12.75, 12.75], [5.85, 5.85, 5.32], color=c_gray_edge, lw=1.35, ls="--", zorder=3)
    draw_arrow(ax, (12.75, 5.32), (13.84, 5.32), color=c_gray_edge, lw=1.35, ls="--")
    draw_pill(ax, 12.75, 5.56, "Cap", tc="#334155", ec=c_gray_edge, fc="#ffffff")


    ax.plot([9.10, 9.10, 5.45], [5.46, 4.06, 4.06], color=c_imp_edge, lw=1.5, zorder=3)
    draw_arrow(ax, (5.45, 4.06), (5.45, 2.50), color=c_imp_edge, lw=1.5)
    draw_pill(ax, 7.25, 4.06, "Relaxation-feasible (witness)", tc="#7c2d12", ec=c_imp_edge, fc="#fffbeb")


    draw_arrow(ax, (7.25, 1.80), (8.27, 1.80), color=c_imp_edge, lw=1.45)


    ax.plot([11.42, 12.25, 12.25], [1.80, 1.80, 2.38], color=c_imp_edge, lw=1.45, zorder=3)
    draw_arrow(ax, (12.25, 2.38), (13.47, 2.38), color=c_imp_edge, lw=1.45)
    draw_pill(ax, 12.35, 2.38, "Yes", tc="#7c2d12", ec=c_imp_edge, fc="#ffffff")


    ax.plot([9.85, 9.85], [0.92, 0.72], color=c_gray_edge, lw=1.35, ls=":", zorder=3)
    draw_arrow(ax, (9.85, 0.72), (13.47, 0.72), color=c_gray_edge, lw=1.35, ls=":")
    draw_pill(ax, 11.45, 0.72, "No (invalid / $\\geq U$)", tc="#334155", ec=c_gray_edge, fc="#ffffff", fs=8.4)


    ax.plot([16.43, 17.08, 17.08, 10.65], [2.38, 2.38, 4.06, 4.06],
            color=c_imp_edge, lw=1.4, ls="--", zorder=3)
    draw_arrow(ax, (10.65, 4.06), (10.65, 5.46), color=c_imp_edge, lw=1.4, ls="--")
    draw_pill(ax, 13.95, 4.06, "Re-certify $U$ ($\\leq 10$ iters, 1 s)", tc="#7c2d12", ec=c_imp_edge, fc="#ffffff", fs=8.4)

    OUT_PDF.parent.mkdir(parents=True, exist_ok=True)
    OUT_COLOR_PNG.parent.mkdir(parents=True, exist_ok=True)
    plt.tight_layout(pad=0.05)
    fig.savefig(OUT_PDF, bbox_inches="tight")
    fig.savefig(OUT_COLOR_PNG, dpi=260, bbox_inches="tight")
    plt.close(fig)

    img = Image.open(OUT_COLOR_PNG).convert("L")
    img.save(OUT_GRAY_PNG)
    print("Wrote print-scale polished Figure 1:", OUT_PDF)


if __name__ == "__main__":
    build()
