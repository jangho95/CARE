from pathlib import Path
import os

os.environ["SOURCE_DATE_EPOCH"] = "1797206400"
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle, Patch
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
from matplotlib import patheffects as pe
import numpy as np
if __package__:
    from . import records
else:
    import records

ROOT = Path(__file__).resolve().parent
OUT = ROOT.parents[1] / "reproduced"
OUT.mkdir(exist_ok=True)
PALETTE = {
    "blue_main": "#0F4D92",
    "blue_secondary": "#3775BA",
    "green_1": "#DDF3DE",
    "green_2": "#AADCA9",
    "green_3": "#8BCF8B",
    "red_1": "#F6CFCB",
    "red_2": "#E9A6A1",
    "red_strong": "#B64342",
    "neutral": "#CFCECE",
    "highlight": "#FFD700",
    "teal": "#42949E",
    "violet": "#9A4D8E",
}
BLUE, SKY, GREEN, RED, TEAL, VIOLET = [
    PALETTE[k] for k in ("blue_main", "blue_secondary", "green_3", "red_strong", "teal", "violet")
]
INK = "#192734"
SLATE = "#445463"
PINE = "#205C43"
MILK = "#F2F7FD"
LINE = "#CAD4DF"
FONT = next(
    x
    for x in ["Helvetica", "Arial", "Liberation Sans", "DejaVu Sans"]
    if x in {f.name for f in fm.fontManager.ttflist}
)


def apply_publication_style():
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": [FONT, "DejaVu Sans"],
            "font.size": 8.2,
            "mathtext.fontset": "dejavusans",
            "axes.spines.right": False,
            "axes.spines.top": False,
            "axes.linewidth": 0.9,
            "axes.edgecolor": INK,
            "axes.labelcolor": INK,
            "text.color": INK,
            "xtick.color": INK,
            "ytick.color": INK,
            "xtick.labelsize": 7.6,
            "ytick.labelsize": 7.6,
            "xtick.major.width": 0.8,
            "ytick.major.width": 0.8,
            "xtick.major.size": 2.4,
            "ytick.major.size": 2.4,
            "xtick.major.pad": 2.4,
            "ytick.major.pad": 2.4,
            "lines.solid_capstyle": "round",
            "legend.frameon": False,
            "axes.labelpad": 3,
            "legend.fontsize": 7.6,
            "legend.handlelength": 1.35,
            "legend.handletextpad": 0.5,
            "legend.columnspacing": 1.2,
            "hatch.linewidth": 0.38,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "svg.hashsalt": "care_tist",
            "savefig.facecolor": "white",
            "savefig.transparent": False,
            "figure.dpi": 144,
            "path.simplify": False,
        }
    )


def finalize_figure(fig, name):

    fig.canvas.draw()
    ren = fig.canvas.get_renderer()
    for a in fig.findobj(mpl.text.Text):
        if not a.get_visible() or not a.get_text():
            continue
        x, y, w, h = a.get_window_extent(ren).bounds
        if x < -0.2 or y < -0.2 or x + w > fig.bbox.width + 0.2 or y + h > fig.bbox.height + 0.2:
            print("edge", name, a.get_text(), x, y, w, h)
    for ext in ["pdf", "svg", "png"]:
        fig.savefig(
            OUT / ("fig_" + name + "." + ext),
            dpi=600 if name in ["boundary_step", "trajectory_dense_certified"] else 300,
            facecolor="white",
        )
    plt.close(fig)


def canvas(w, h):
    fig = plt.figure(figsize=(w / 72, h / 72))
    fig.ww = w
    fig.hh = h
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set(xlim=(0, w), ylim=(h, 0))
    ax.set_axis_off()
    return fig, ax


def area(f, x, y, w, h):
    return f.add_axes([x / f.ww, 1 - (y + h) / f.hh, w / f.ww, h / f.hh])


def txt(a, x, y, s, size=8, c=INK, b=False, ha="center", **kw):
    return a.text(
        x,
        y,
        s,
        fontsize=size,
        color=c,
        ha=ha,
        va="center",
        fontweight="bold" if b else "normal",
        **kw,
    )


def box(a, x, y, w, h, fc="white", ec=INK, lw=0.85, ls="-", radius=3):
    a.add_patch(
        FancyBboxPatch(
            (x, y),
            w,
            h,
            boxstyle=f"round,pad=0,rounding_size={radius}",
            edgecolor=ec,
            facecolor=fc,
            linewidth=lw,
            linestyle=ls,
        )
    )


def arrow(a, coords, c=INK, lw=1.08, ls="solid", head=7):
    if len(coords) > 2:
        a.plot(*zip(*coords[:-1]), color=c, lw=lw, ls=ls, solid_joinstyle="round")
    a.add_patch(
        FancyArrowPatch(
            *coords[-2:],
            color=c,
            lw=lw,
            arrowstyle="-|>",
            mutation_scale=head,
            shrinkA=0,
            shrinkB=0.2,
            linestyle=ls,
            zorder=3,
        )
    )


def flow():
    f, a = canvas(394, 211)
    box(a, 1, 1, 392, 116, "#F3F7FC", BLUE, 1.1, radius=5)
    box(a, 1, 132, 392, 78, "#F4FAF5", PINE, 1.05, (0, (5, 3)), 5)
    txt(a, 10, 12, "Certification", 10, BLUE, True, "left")
    txt(a, 384, 12, "The supplied plan stays unchanged.", 8, SLATE, False, "right")

    def block(x, y, w, h, title, lines, edge=BLUE, bg="white", color=INK):
        box(a, x, y, w, h, bg, edge, 0.95)
        top = y + h / 2 - len(lines) * 5.4
        txt(a, x + w / 2, top, title, 8.7, color, True)
        for i, s in enumerate(lines):
            txt(a, x + w / 2, top + 11.3 + i * 10.35, s, 7.65, color)

    block(9, 46, 68, 42, "Valid input", [r"Plan $\pi$, cost $U$", r"BFS distances $d$"], SLATE)
    block(90, 46, 62, 42, "Root bound", [r"$L_{\mathrm{root}}=U$?"])
    block(176, 46, 78, 42, "CARE solver", [r"Test $R(U-1)$", "DFS + Held–Karp"])
    block(310, 24, 74, 32, "Certified", [r"Optimal, $U=\mathrm{OPT}$"], BLUE, BLUE, "white")
    block(310, 66, 74, 32, "Undecided", [r"Keep $\pi$"], SLATE, "#E7ECF1")
    arrow(a, [(77, 67), (90, 67)])
    arrow(a, [(152, 67), (176, 67)], BLUE)
    txt(a, 164, 60, "No", 7.45, BLUE, True)
    arrow(a, [(121, 46), (121, 28), (310, 28)], BLUE)
    txt(a, 157, 28, "Yes", 7.7, BLUE, True, bbox=dict(fc="#F3F7FC", ec="none", pad=2))
    arrow(a, [(254, 54), (260, 54), (260, 47), (310, 47)], BLUE)
    txt(a, 284, 40, "Infeasible", 7.5, BLUE, True)
    arrow(a, [(254, 78), (260, 78), (260, 82), (310, 82)], SLATE)
    txt(a, 284, 75, "Search limit", 7.5, SLATE, True)
    arrow(a, [(194, 88), (194, 104), (54, 104), (54, 155)], PINE)
    txt(
        a,
        122,
        104,
        "Feasible witness",
        8.15,
        PINE,
        True,
        bbox=dict(fc="#F3F7FC", ec="none", pad=2),
    )
    txt(a, 73, 143, "Optional improvement", 9.65, PINE, True, "left")
    block(
        9,
        155,
        90,
        44,
        "Build a candidate",
        [r"Collision-aware plan $\pi$′", r"Horizon $U-1$"],
        PINE,
    )
    block(
        115,
        155,
        111,
        44,
        "Validate the plan",
        [r"Is $\pi$′ valid and", r"is its makespan below $U$?"],
        PINE,
    )
    arrow(a, [(99, 177), (115, 177)], PINE)
    block(
        268,
        142,
        116,
        28,
        "Adopt the candidate",
        [r"Update $\pi$ and $U$"],
        PINE,
        PALETTE["green_1"],
        PINE,
    )
    block(268, 176, 116, 27, "Unresolved", [r"Keep $\pi$"], SLATE, "#E7ECF1")
    arrow(a, [(226, 166), (235, 166), (235, 157), (268, 157)], PINE)
    txt(a, 250, 150, "Yes", 7.45, PINE, True)
    arrow(a, [(226, 188), (268, 188)], SLATE)
    txt(a, 247, 181, "No", 7.45, SLATE, True)
    arrow(a, [(325, 142), (325, 124.5), (234, 124.5), (234, 88)], PINE, 1.1, (0, (3, 2)))
    txt(
        a,
        279,
        124.5,
        "Retest within budget",
        7.55,
        PINE,
        True,
        bbox=dict(fc="white", ec="none", pad=0.8),
    )
    finalize_figure(f, "care_flow")


def toy():
    starts, targets, paths = records.toy()
    f, bg = canvas(394, 163)
    titles = ["(a) Initial plan", "(b) Relaxed witness", "(c) Validated plan"]
    sub = [
        r"$U_0=6,\ L_{\mathrm{root}}=3$",
        r"$R(5)$ feasible, cost 4",
        r"$R(3)$ infeasible, $U_1=4$",
    ]
    for j in range(3):
        left = 3 + j * 132.5
        txt(bg, left + 61.5, 7, titles[j], 9.3, BLUE if j == 2 else INK, True)
        txt(bg, left + 61.5, 19, sub[j], 8.05)
        a = area(f, left, 29, 123, 123)
        a.set(xlim=(-0.5, 4.5), ylim=(4.5, -0.5))
        a.set_axis_off()
        a.add_patch(Rectangle((-0.5, -0.5), 5, 5, fc="#F9FBFE", ec="none"))
        for k in np.arange(-0.5, 5):
            a.plot([-0.5, 4.5], [k, k], color=LINE, lw=0.58)
            a.plot([k, k], [-0.5, 4.5], color=LINE, lw=0.58)
        a.add_patch(Rectangle((-0.5, -0.5), 5, 5, ec="#76899A", fc="none", lw=0.75, clip_on=False))
        for i, route in enumerate(paths[min(j, 1)]):
            col = [BLUE, RED][i]
            y, x = route.T
            ls = (0, (3, 2)) if j == 1 else "-"
            a.plot(x, y, lw=1.85, ls=ls, color=col, zorder=2)
            for k in range(1, len(route)):
                dy, dx = route[k] - route[k - 1]
                if j != 1:
                    a.annotate(
                        "",
                        (x[k] - dx * 0.31, y[k] - dy * 0.31),
                        (x[k] - dx * 0.67, y[k] - dy * 0.67),
                        arrowprops={
                            "arrowstyle": "-|>",
                            "lw": 1.15,
                            "color": col,
                            "mutation_scale": 8,
                            "shrinkA": 0,
                            "shrinkB": 0,
                        },
                    )
            a.plot(
                x[0], y[0], marker=["s", "D"][i], ms=8.2, mec="white", mew=0.7, color=col, zorder=4
            )
            txt(a, x[0] + [0.42, -0.42][i], y[0], r"$a_" + str(i + 1) + "$", 8.1, col, True)
        for t, (y, x) in enumerate(targets):
            a.plot(x, y, marker="o", ms=7.2, mew=1.4, mfc="white", mec=INK, zorder=4)
            txt(
                a,
                x + [0.33, 0.69, 0][t],
                y + [0.29, 0, 0.32][t],
                r"$t_" + str(t + 1) + "$",
                8.1,
                path_effects=[pe.withStroke(linewidth=2, foreground="#F9FBFE")],
            )
    txt(bg, 64.5, 158, "Agent 1 visits all three targets.", 7.55, SLATE)
    txt(bg, 197, 158, "Agent 2 takes target 3.", 7.55, SLATE)
    txt(bg, 329.5, 158, "Four steps are optimal.", 7.55, PINE, True)
    finalize_figure(f, "toy_example")


def make_heatmap(ns, ws, M):
    f, b = canvas(191, 187)
    txt(b, 95.5, 7, "(a) Additional route certification", 9.15, INK, True)
    txt(b, 95.5, 19, "Share of root-uncertified cases (%)", 7.9, SLATE)
    a = area(f, 35, 29, 151, 111)
    cmap = LinearSegmentedColormap.from_list(
        "coverage", ["#FBFCFE", "#DBEAF8", "#A2C6E9", "#4B88BE", BLUE]
    )
    assert np.shape(M) == (len(ns), len(ws))
    for i, row in enumerate(M):
        for j, v in enumerate(row):
            rgb = cmap(v / 100)
            lum = np.dot([0.2126, 0.7152, 0.0722], [((c + 0.055) / 1.055) ** 2.4 for c in rgb[:3]])
            a.add_patch(
                Rectangle(
                    (j - 0.5, i - 0.5), 1, 1, facecolor=rgb, edgecolor="white", linewidth=0.9
                )
            )
            txt(a, j, i, str(v), 8.65, "white" if lum < 0.19 else "#111923", True)
    a.set(xlim=(-0.5, len(ws) - 0.5), ylim=(-0.5, len(ns) - 0.5))
    a.set_xticks(range(len(ws)), ws)
    a.set_yticks(range(len(ns)), ns)
    a.tick_params(length=0, pad=3.3)
    for s in a.spines.values():
        s.set_visible(False)
    a.set(xlabel=r"Targets per window $W$", ylabel=r"Agents $N$")
    k = area(f, 36, 169, 149, 5)
    k.set(xlim=(0, 100), ylim=(0, 1))
    for i in range(100):
        k.add_patch(Rectangle((i, 0), 1.35, 1, color=cmap(i / 99), lw=0))
    k.add_patch(Rectangle((0, 0), 100, 1, fill=False, ec=SLATE, lw=0.5, clip_on=False))
    k.set_yticks([])
    k.set_xticks([0, 25, 50, 75, 100])
    k.tick_params(length=1.7, labelsize=7.1, pad=1.5)
    for s in k.spines.values():
        s.set_visible(False)
    finalize_figure(f, "scaling_heat")


def paired_bar(pairs):
    f, b = canvas(191, 187)
    txt(b, 95.5, 7, "(b) Outcomes at the load boundary", 9.15, INK, True)
    txt(b, 95.5, 19, "Upper bar  1 s       Lower bar  30 s", 7.9, SLATE)
    names = ["Certified", "Feasible witness", "Subset limit", "Timeout"]
    cols = [BLUE, PALETTE["green_2"], PALETTE["red_1"], "#E0E2E5"]
    hatch = [None, "ooo", "////", None]
    a = area(f, 33, 27, 152, 114)
    for j, ((n, w), rows) in enumerate(pairs):
        for t, row in enumerate(rows):
            u = 0
            for k, ncases in enumerate(row):
                if ncases:
                    a.barh(
                        j + (t - 0.5) * 0.39,
                        ncases,
                        left=u,
                        height=0.35,
                        color=cols[k],
                        edgecolor=INK,
                        lw=0.48,
                        hatch=hatch[k],
                    )
                    u += ncases
            assert u == 20
    a.set(ylim=(7.51, -0.51), xlim=(0, 20), xticks=[0, 5, 10, 15, 20])
    a.set_yticks(range(len(pairs)), [f"({n}, {w})" for (n, w), _ in pairs])
    a.tick_params(axis="y", length=0, labelsize=7.4)
    a.tick_params(axis="x", pad=1.7)
    txt(b, 108, 159, r"Instances per $(N, W)$ pair", 7.85)
    f.legend(
        handles=[
            Patch(fc=c, ec=INK, lw=0.55, hatch=h, label=n) for c, h, n in zip(cols, hatch, names)
        ],
        loc="lower center",
        bbox_to_anchor=(0.5, 0.002),
        ncol=2,
        borderaxespad=0,
        borderpad=0.25,
        handleheight=0.8,
        labelspacing=0.33,
        fontsize=7.55,
    )
    finalize_figure(f, "boundary_step")


def make_trend(data):
    f, b = canvas(394, 154)
    n, rate, lo, hi, time = data
    x = np.arange(4)
    for j, v in enumerate((rate, time)):
        l = 27 + 198 * j
        a = area(f, l, 24, 159, 91)
        txt(
            b,
            l + 77,
            9,
            ["(a) Certified share (%)", "(b) Threshold-solver p95 (ms)"][j],
            9.6,
            INK,
            True,
        )
        col = RED if j else BLUE
        a.set_xlim(-0.45, 3.45)
        a.set_xticks(x, [f"Q{i + 1}" for i in x])
        a.set_axisbelow(True)
        a.grid(axis="y", color="#DCE2E7", lw=0.5)
        if not j:
            a.set(ylim=(50, 90), yticks=[50, 60, 70, 80, 90])
            a.errorbar(
                x,
                v,
                yerr=[v - lo, hi - v],
                marker="o",
                lw=1.3,
                elinewidth=1.25,
                capthick=1.1,
                capsize=3.5,
                color=col,
                ms=5,
                mec="white",
                mew=0.9,
            )
        else:
            a.set(ylim=(0, 160), yticks=[0, 40, 80, 120, 160])
            a.plot(x, v, "s--", color=col, lw=1.4, ms=5, mec="white", mew=0.7)
        for i, y in enumerate(v):
            a.annotate(
                f"{y:.1f}" if not j else f"{y:.2f}",
                (i, hi[i] if not j else y),
                xytext=(0, -6 if j and i == 1 else 5.2),
                textcoords="offset points",
                ha="center",
                va="top" if j and i == 1 else "bottom",
                color=col,
                fontweight="bold",
                fontsize=8.1,
            )
    txt(
        b,
        197,
        141,
        r"Target dispersion $\delta$ by quartile, from lowest (Q1) to highest (Q4)",
        8.6,
    )
    finalize_figure(f, "dispersion")


def dense():
    t, _, paths, owners = records.trajectory(False)
    plan = paths[1]
    f, b = canvas(394, 209)
    a = area(f, 14, 17, 171, 171)
    txt(b, 99, 7, "(a) Optimal plan on the 20 × 20 grid", 9.35, INK, True)
    colors = [BLUE, RED, PINE, VIOLET, SKY, "#886019", "#8C3059", SLATE, "#3F477A", "#197076"]
    a.set(xlim=(-0.58, 19.58), ylim=(19.58, -0.58))
    a.set_xticks(range(0, 20, 4))
    a.set_yticks(range(0, 20, 4))
    a.tick_params(labelsize=7.2, length=1.75, pad=1.7)
    for s in a.spines.values():
        s.set_visible(True)
        s.set_linewidth(0.65)
    for n in np.arange(0.5, 19):
        a.axhline(n, lw=0.35, color="#D4DDE6", zorder=0)
        a.axvline(n, lw=0.35, color="#D4DDE6", zorder=0)
    for j, p in enumerate(plan.transpose(1, 0, 2)):
        y, x = p.T
        col = colors[j]
        a.plot(x, y, color=col, lw=1.47, zorder=2)
        a.plot(x[-1], y[-1], "s", mfc=col, mec=INK, ms=5.4, mew=0.42, zorder=3)
        a.plot(x[0], y[0], "o", mfc=col, mec="white", ms=8.55, mew=0.42, zorder=4)
        txt(a, x[0], y[0], str(j), 7.25, "white", True, zorder=5)
    a.scatter(
        t[:, 1], t[:, 0], marker="o", s=7.3, facecolor="white", edgecolor=INK, lw=0.6, zorder=4
    )
    leg = [
        Line2D([], [], marker="o", mfc=INK, mec=INK, ms=6, lw=0, label="Start (ID)"),
        Line2D([], [], marker="o", mfc="white", mec=INK, ms=3.5, lw=0, label="Target"),
        Line2D([], [], marker="s", mfc=INK, mec=INK, ms=4.5, lw=0, label="Finish"),
    ]
    f.legend(
        handles=leg,
        loc="lower center",
        bbox_to_anchor=(0.253, -0.003),
        bbox_transform=f.transFigure,
        ncol=3,
        borderaxespad=0,
        borderpad=0.25,
        columnspacing=1.3,
        handlelength=1,
        fontsize=7.55,
    )
    txt(b, 305, 7, "(b) Targets covered over time", 9.35, INK, True)
    prog = area(f, 226, 18, 160, 56)
    ts = np.arange(len(plan))
    counts = [sum(t <= i for t, j in owners.values()) for i in ts]
    prog.step(ts, counts, where="post", color=BLUE, lw=1.6)
    prog.set(
        xlim=(0, 15.35),
        ylim=(0, 53),
        xticks=[0, 3, 6, 9, 12, 15],
        yticks=[0, 10, 20, 30, 40, 50],
        xlabel="Time step",
        ylabel="Targets",
    )
    prog.plot(ts[-1], counts[-1], marker="o", color=BLUE, ms=4, clip_on=False)
    prog.grid(axis="y", lw=0.4, color=LINE)
    prog.set_axisbelow(True)
    txt(b, 305, 109, "(c) Targets first covered per agent", 9.3, INK, True)
    a = area(f, 226, 123, 160, 60)
    ids = np.arange(10)
    loads = [sum(a == i for t, a in owners.values()) for i in ids]
    assert loads == [5, 5, 5, 5, 5, 5, 5, 3, 7, 5]
    a.bar(ids, loads, color=colors, edgecolor=INK, linewidth=0.55, width=0.76)
    a.axhline(5, ls=(0, (3, 2)), color=INK, lw=0.8)
    txt(a, 1.6, 6.22, "Mean = 5", 7.55, INK)
    a.set(
        xlim=(-0.6, 9.6),
        ylim=(0, 8),
        xticks=ids,
        yticks=[0, 2, 4, 6, 8],
        xlabel="Agent ID",
        ylabel="Targets",
    )
    finalize_figure(f, "trajectory_dense_certified")


def draw_map(a, grid, plan, targets, selected):

    h, w = grid.shape
    a.set(xlim=(-0.5, w - 0.5), ylim=(h - 0.5, -0.5))
    a.set_aspect("equal")
    a.axis("off")
    shade = "#D7DFE5"
    for y, row in enumerate(grid):
        for i, j in np.where(np.diff(np.r_[False, row, False]))[0].reshape(-1, 2):
            a.add_patch(
                Rectangle((i - 0.5, y - 0.5), j - i, 1, fc=shade, ec="none", antialiased=False)
            )
    for j, p in enumerate(plan.transpose(1, 0, 2)):
        if j in selected:
            continue
        a.plot(p[:, 1], p[:, 0], color="#8694A2", lw=0.54, zorder=2)
    for j in selected:
        y, x = plan[:, j, :].T
        a.plot(x, y, lw=1.28, color=BLUE, zorder=3)
        a.plot(x[0], y[0], "o", mfc="white", mec=BLUE, ms=3.7, mew=0.84, zorder=5)
        a.plot(x[-1], y[-1], "s", ms=3.25, mfc=BLUE, mec=INK, mew=0.32, zorder=5)
    a.scatter(
        targets[:, 1],
        targets[:, 0],
        marker="x",
        s=8.5,
        lw=0.72,
        color=RED,
        zorder=4,
        path_effects=[pe.withStroke(linewidth=1.12, foreground="white")],
    )
    a.add_patch(
        Rectangle((-0.5, -0.5), w, h, fill=False, ec=SLATE, lw=0.6, zorder=6, clip_on=False)
    )


def warehouse():
    t, grid, plans, _ = records.trajectory(True)
    f, b = canvas(394, 241)
    init, last = plans
    score = np.any(init[: len(last)] != last, axis=2).sum(axis=0) + len(init) - len(last)
    selected = np.argsort(-score, kind="stable")[:6]
    assert list(selected) == [0, 1, 3, 5, 6, 9]
    assert score.max() == 28 and (score == 28).sum() == 14
    for i, plan in enumerate(plans):
        y = 2 + i * 123
        a = area(f, 1.5, y, 291, 291 * 63 / 161)
        draw_map(a, grid, plan, t, selected)
        txt(b, 302, y + 8, ["(d) Initial plan", "(e) Validated plan"][i], 9.25, INK, True, "left")
        txt(b, 302, y + 25, ["28 steps", "27 steps"][i], 11.5, BLUE, True, "left")
        if i == 0:
            txt(b, 302, 48, "Warehouse map", 8.1, SLATE, False, "left")
            txt(b, 302, 59, "30 agents, 40 targets", 8.1, SLATE, False, "left")
            for j, (color, name, lw) in enumerate(
                [(BLUE, "Selected agents", 1.5), ("#8694A2", "Other agents", 0.7)]
            ):
                yp = 83 + 17 * j
                b.plot([303, 315], [yp] * 2, lw=lw, color=color)
                txt(b, 320, yp, name, 8.45, INK, False, "left")
        else:
            txt(b, 302, 171, "Highlighted IDs", 8, SLATE, False, "left")
            txt(b, 302, 182, "0, 1, 3, 5, 6 and 9", 8, SLATE, False, "left")
            for j, (mrk, name, c) in enumerate(
                [("o", "Start", BLUE), ("s", "Finish", BLUE), ("x", "Target", RED)]
            ):
                yp = 199 + 15 * j
                b.plot(309, yp, marker=mrk, mfc=("white" if j == 0 else c), mec=c, ms=4.6, mew=1)
                txt(b, 320, yp, name, 8.45, INK, False, "left")
    b.plot([1, 392], [120] * 2, lw=0.55, color=LINE)
    finalize_figure(f, "trajectory_improvement")


if __name__ == "__main__":
    apply_publication_style()
    print("Typeface:", FONT)
    flow()
    toy()
    ns, ws, M, pairs, rows = records.analyses()
    make_heatmap(ns, ws, M)
    paired_bar(pairs)
    dense()
    warehouse()
    make_trend(records.dispersion(rows))
