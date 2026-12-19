"""make_figures_0518.py -- the three figures of Paper 4 (vector PDF with rasterised box maps; single thread, < 1 min).
Nothing is recomputed: Figures 2 and 3(a) read the final partition gate_v2/L2_0.5180_mid1_dec1_dr.dumpf of the
directed run (29 067 boxes; columns a1-, a1+, a2-, a2+, W, level, stop, dec, five terms of dec, region), Figure 3(b)
the records of all levels in the checkpoint gate_v2/L2_0.5180_mid1_dec1_dr.ckpt (checked against the level totals printed in the
.err file); Figure 1 is a diagram.
The region boundaries are those of Paper 1, Section 4.1, at theta = 0.518.
Usage:  python make_figures_0518.py          (writes tex/fig1_decision_tree_mid_dec.pdf, tex/fig2_partition_0518.pdf,
                                               tex/fig3_mid_share_levels.pdf and prints the numbers it checks)
"""
import os, re, math
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import matplotlib
matplotlib.use("pdf")
matplotlib.rcParams.update({"pdf.fonttype": 42, "font.family": "serif", "mathtext.fontset": "cm", "font.size": 9,
                            "axes.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False})
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.patches import FancyBboxPatch, Patch
from matplotlib.collections import PolyCollection
from matplotlib.colors import LogNorm, Normalize, LinearSegmentedColormap

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "tex")
G2 = os.path.join(HERE, "gate_v2")
TAG = "L2_0.5180_mid1_dec1_" + os.environ.get("FIG_RUN", "drl")   # 2026-12-16: the run with levels rounded down (FIG_RUN=dr: the earlier run)

TH = 0.518; KAP = 1 - TH; W = 2 * TH - 1; B0 = 0.5 * (3 * TH - 1); GAM = 242 / 3375
INK, INK2, HAIR = "#191919", "#666666", "#c2c2c2"
# categorical: slots blue, aqua, yellow, green, red of the reference palette (all pairs: CVD dE >= 8.3, normal >= 17.2)
C_STOP2, C_FOUR, C_SIX, C_MID, C_REV = "#257de0", "#00b894", "#f2a600", "#008a17", "#ec4647"
ZERO = "#e7e7e7"
VIOLETS = LinearSegmentedColormap.from_list("violet", ["#f1eefd", "#c3b5f5", "#9887ef", "#6a4ce2", "#2f1f7a"])   # (a): a hue not used in (b)
GREENS = LinearSegmentedColormap.from_list("green", ["#eef7ef", "#a9dcae", "#4fb45a", "#008a17", "#00500d"])


def nu(a):
    h = max(1, math.ceil((0.5 - a) / W - 1e-12))
    return min(2 * (TH - a) / (2 * h - 1), GAM)


def regions(x):
    """lower and upper boundary curves of the regions A-F of Paper 1, Section 4.1, over the array x of alpha_1"""
    lo_dom = np.array([nu(t) for t in x]); up_dom = np.minimum(x, (1 - x) / 2)
    r = {}
    r["A"] = ((1 - x) / 3, np.minimum(np.minimum(x, B0), 1 - 2 * x), (x >= 0.25) & (x <= 0.4))
    r["B"] = (np.maximum(x / 2, 1 - 2 * x), np.minimum(B0, (1 - x) / 2), (x >= 0.75 * KAP) & (x <= 0.5))
    r["E"] = (np.full_like(x, B0), np.minimum(x, 1 - 2 * x), (x >= B0) & (x <= 0.75 * KAP))
    r["F"] = (np.maximum(1 - 2 * x, B0), (1 - x) / 2, (x >= 1 / 3) & (x <= 2 - 3 * TH))
    return r, lo_dom, up_dom


def outline(ax, lw=0.8, col=INK, inner="white", labels=True, dark=""):
    x = np.linspace(nu(0.0), 0.5, 4000); r, lo, up = regions(x)
    ax.plot(x, up, color=col, lw=lw, zorder=6); ax.plot(x, lo, color=col, lw=lw, zorder=6); ax.plot([0.5, 0.5], [nu(0.5), 0.25], color=col, lw=lw, zorder=6)
    for k in "ABEF":
        l, u, m = r[k]; ok = m & (u > l)
        ax.plot(x[ok], l[ok], color=inner, lw=0.6, zorder=5); ax.plot(x[ok], u[ok], color=inner, lw=0.6, zorder=5)
    if labels:
        for k, (px, py) in {"A": (0.325, 0.25), "B": (0.455, 0.252), "C": (0.2, 0.125), "D": (0.42, 0.125), "E": (0.318, 0.296), "F": (0.378, 0.292)}.items():
            ax.text(px, py, "$%s$" % k, ha="center", va="center", fontsize=8.5, color="white" if k in dark else INK, zorder=7)
    ax.set_xlabel(r"$\alpha_1$"); ax.set_ylabel(r"$\alpha_2$"); ax.set_xlim(0.03, 0.52); ax.set_ylim(0.03, 0.35); ax.set_aspect("equal")


def read_partition():
    B = []
    for ln in open(os.path.join(G2, TAG + ".dumpf")):
        t = ln.split()
        B.append([float(x) for x in t[0:5]] + [float(t[6]), float(t[7])] + [float(x) for x in t[8:13]])
    return np.array(B)


def boxes_collection(B, mask, **kw):
    verts = [[(x0, y0), (x1, y0), (x1, y1), (x0, y1)] for x0, x1, y0, y1 in B[mask, :4]]
    return PolyCollection(verts, linewidths=0, rasterized=True, **kw)


def classify(B):
    """the term which carries the bound of each box: 0 two-fold stop, 1 four-fold F*, 2 six-fold stops,
    3 Mid (reversed five-fold terms), 4 role reversal of three-fold terms (with Dec) and cross-hyperplane cells, -1 bound 0"""
    Wt, st, de = B[:, 4], B[:, 5], B[:, 6]; bd = B[:, 7:12]
    U = np.minimum(st, de)
    parts = np.stack([bd[:, 0], bd[:, 1] - bd[:, 4], bd[:, 4], bd[:, 2] + bd[:, 3]], axis=1)
    cls = np.where(st <= de, 0, 1 + np.argmax(parts, axis=1))
    cls[U == 0] = -1
    return cls, U, parts


def fig1():
    fig, ax = plt.subplots(figsize=(7.2, 5.0)); ax.axis("off"); ax.set_xlim(0, 100); ax.set_ylim(0, 72)

    def box(x, y, w, h, text, ec=INK, fc="white", fs=7.2, lw=0.9, ls="-"):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.2", fc=fc, ec=ec, lw=lw, ls=ls))
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs, color=INK)

    def arrow(x0, y0, x1, y1, c=INK, lw=0.9):
        ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", color=c, lw=lw, shrinkA=0, shrinkB=0))

    def tag(x, y, text, c):
        ax.text(x, y, text, ha="left", va="center", fontsize=6.6, color=INK, fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=c, lw=1.2))
    g = "#f2f2f2"
    box(30, 64, 40, 5.5, r"two-fold term $T(p_1p_2,p_2)$ on a box $Q$ of $(\alpha_1,\alpha_2)$")
    box(1, 52, 25, 6.5, "stop: " + r"$\mathrm{stop}(Q)$" + "\n" + r"$F^*(1-\alpha_1-\alpha_2,\alpha_2;\mathcal{G}^0)$", fc=g, ec=C_STOP2, lw=1.3)
    box(37, 52, 26, 6.5, "third step, level " + r"$\nu_1$" + "\n" + r"$-\,T(p_1p_2p_3,p_3)$, every cell")
    box(74, 52, 25, 6.5, r"in $\mathcal{G}$: asymptotic formula" + "\n(loss 0)", fc=g)
    arrow(38, 64, 14, 59.1); arrow(50, 64, 50, 59.1); arrow(62, 64, 86, 59.1)
    box(5, 39, 32, 6.5, "forward: fourth step\n" + r"$+\,T(p_1\cdots p_4,p_4)$")
    box(62, 39, 34, 6.5, "role reversal of $p_1$ (Lemma 3.2, $r=3$)\n" + r"$+\,S(\mathcal{A}_{hp_2p_3q},q)$")
    arrow(45, 52, 24, 46.1); arrow(55, 52, 77, 46.1)
    ax.text(50, 47.6, r"cut by $\alpha_1+\alpha_3=\frac{1}{2}$: max of both", ha="center", va="center", fontsize=6.4, color=INK2)
    box(0.5, 25, 17, 7, "stop\n" + r"$F^*(1-s_4,\alpha_4;\cdot)$", fc=g, ec=C_FOUR, lw=1.3)
    box(21, 25, 22, 7, "fifth step, level " + r"$\nu_4$" + "\n" + r"$-\,T(p_1\cdots p_5,p_5)$;" + "\neach cell of " + r"$\alpha_5$:")
    arrow(15, 39, 9, 32.6); arrow(27, 39, 31, 32.6)
    box(53, 25, 20, 7, "product bound (5.1)\n" + r"$\alpha_1F^*(c,\alpha_3)\,F^*(\alpha_1-|q|,|q|)$", fc=g, ec=C_REV, lw=1.3, fs=6.6)
    box(77, 25, 22.5, 7, "Dec (Theorem 5.1): two\nBuchstab steps in $k$, then\n" + r"$\alpha_1F^*(c,\alpha_3)\iint\omega(\cdot)$   (5.2)", fc=g, ec=C_REV, lw=2.0, fs=6.4)
    arrow(72, 39, 63, 32.6); arrow(84, 39, 88, 32.6)
    ax.text(76, 22.2, "on each cell of $|q|$ the smaller of the two", ha="center", va="center", fontsize=6.4, color=INK2)
    tag(91.5, 35.2, "new", C_REV)
    box(3, 8, 15, 7, "(a) in " + r"$\mathcal{G}$" + "\n(loss 0)", fc=g, fs=6.8)
    box(21, 8, 22, 7, "(b) sixth step;\nsix-fold terms stopped\n" + r"$F^*(1-s_6,\alpha_6;\mathcal{G}^0_7)$", fc=g, ec=C_SIX, lw=1.3, fs=6.6)
    box(47, 8, 30, 7, "(c) Mid (Theorem 4.1): role reversal\nof $p_1$ with five blocks, then\n" + r"$\alpha_1F^*(\gamma,\alpha_5)\,F^*(\alpha_1-|q|,|q|)$  (4.1)", fc=g, ec=C_MID, lw=2.0, fs=6.4)
    arrow(27, 25, 11, 15.6); arrow(32, 25, 32, 15.6); arrow(38, 25, 58, 15.6, C_MID, 1.1)
    tag(71.0, 17.9, "new", C_MID)
    ax.text(0.5, 3.6, "(c) is used on the cells of $\\alpha_5$ where (b) fails; if a cell admits none of (a)-(c), the four-fold term is stopped.",
            ha="left", va="center", fontsize=6.2, color=INK2)
    ax.text(99.5, 0.2, "each box: " + r"$\min(\mathrm{stop}(Q),\mathrm{dec}(Q))$", ha="right", fontsize=6.6, color=INK2)
    fig.savefig(os.path.join(OUT, "fig1_decision_tree_mid_dec.pdf"), bbox_inches="tight"); plt.close(fig)


def fig2(B):
    cls, U, parts = classify(B)
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.05))
    dens = B[:, 4] * U / ((B[:, 1] - B[:, 0]) * (B[:, 3] - B[:, 2]))
    pos = dens > 0
    pc = boxes_collection(B, pos, array=dens[pos], cmap=VIOLETS, norm=LogNorm(vmin=1e-2, vmax=dens[pos].max()))
    a.add_collection(pc); a.add_collection(boxes_collection(B, ~pos, facecolors=ZERO))
    outline(a, dark="ACDE")
    cb = fig.colorbar(pc, ax=a, fraction=0.046, pad=0.03); cb.set_label(r"$W(Q)\min(\mathrm{stop},\mathrm{dec})/\mathrm{area}(Q)$", fontsize=6.8)
    cb.ax.tick_params(labelsize=6); a.set_title("(a)", loc="left", fontsize=9)
    cols = {0: C_STOP2, 1: C_FOUR, 2: C_SIX, 3: C_MID, 4: C_REV, -1: ZERO}
    b.add_collection(boxes_collection(B, np.ones(len(B), bool), facecolors=[cols[c] for c in cls]))
    outline(b)
    names = {0: "two-fold stop", 1: "four-fold stop", 2: "six-fold stop", 3: "Mid", 4: "reversal (+Dec)", -1: "bound 0"}
    share = {k: float((B[:, 4] * U)[cls == k].sum()) for k in names}
    nbox = {k: int((cls == k).sum()) for k in names}
    b.legend(handles=[Patch(fc=cols[k], ec="none", label="%s (%d)" % (names[k], nbox[k])) for k in (0, 1, 2, 3, 4, -1)],
             loc="upper left", bbox_to_anchor=(1.02, 1.0), fontsize=6.4, frameon=False, handlelength=1.0, handleheight=0.9, borderaxespad=0.0,
             title="carried by (boxes)", title_fontsize=6.6, alignment="left")
    b.set_title("(b)", loc="left", fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig2_partition_0518.pdf"), bbox_inches="tight", dpi=600); plt.close(fig)
    return nbox, share


def level_totals(fn):
    err = open(os.path.join(G2, fn), encoding="utf8", errors="replace").read()
    d = dict((int(a), (int(b), float(c))) for a, b, c in re.findall(r"level (\d): (\d+) boxes, total ([\d.]+)", err))
    return [d[k] for k in sorted(d)]


def box_terms(Wt, st, de, bd):
    """contribution of one box split by the term which carries it (order of classify); bd = the five columns of the dumpf"""
    if st <= de: return [Wt * st, 0.0, 0.0, 0.0, 0.0]
    return [0.0, Wt * bd[0], Wt * (bd[1] - bd[4]), Wt * bd[4], Wt * (bd[2] + bd[3])]


def level_composition():
    """running total after each refinement level, split by term: final boxes of the earlier levels (dumpf, column 6)
    plus all records of the level (bit-exact checkpoint; its terms are columns 12-16 of a B record)"""
    fin = [ln.split() for ln in open(os.path.join(G2, TAG + ".dumpf"))]
    lev = np.array([int(t[5]) for t in fin])
    F = np.array([box_terms(float(t[4]), float(t[6]), float(t[7]), [float(x) for x in t[8:13]]) for t in fin])
    ck = {}
    for ln in open(os.path.join(G2, TAG + ".ckpt")).read().splitlines()[1:]:
        t = ln.split(); v = [float.fromhex(x) for x in t[3:10]]; b = [float.fromhex(x) for x in t[11:17]]
        ck.setdefault(int(t[1]), []).append(box_terms(v[4], v[5], v[6], b[1:6]))
    return [(len(ck[L]), F[lev < L].sum(0) + np.array(ck[L]).sum(0)) for L in sorted(ck)]


def fig3(B):
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.05), gridspec_kw={"width_ratios": [1.3, 1]})
    dc = (B[:, 6] < B[:, 5]) & (B[:, 6] > 0)
    sh = np.where(dc, B[:, 11] / np.where(dc, B[:, 6], 1), 0.0)
    pc = boxes_collection(B, dc, array=sh[dc], cmap=GREENS, norm=Normalize(0, 1))
    a.add_collection(pc)
    a.add_collection(boxes_collection(B, ~dc, facecolors="white", edgecolors="#9c9c9c", hatch="//////"))
    outline(a, inner=INK2)
    cb = fig.colorbar(pc, ax=a, fraction=0.046, pad=0.03); cb.set_label(r"share of Mid in $\mathrm{dec}(Q)$", fontsize=6.8); cb.ax.tick_params(labelsize=6)
    a.text(0.035, 0.335, "hatched: stopped, or bound 0", fontsize=6.4, color=INK2, va="top")
    a.set_title("(a)", loc="left", fontsize=9)
    comp = level_composition(); dr = level_totals(TAG + ".err")
    cols = [C_STOP2, C_FOUR, C_SIX, C_MID, C_REV]
    names = ["two-fold stop", "four-fold stop", "six-fold stop", "Mid", "reversal (+Dec)"]
    for L, (n, parts) in enumerate(comp):
        y = 0.0
        for k in range(5):
            b.bar(L, parts[k], bottom=y, width=0.58, color=cols[k], edgecolor="white", linewidth=1.0, label=names[k] if L == 0 else None)
            y += parts[k]
        b.text(L, y + 0.015, "%.5f" % y, ha="center", va="bottom", fontsize=6.8, color=INK)
        b.text(L, -0.02, "%d boxes" % n, ha="center", va="top", fontsize=6.2, color=INK2)
    b.axhline(1.0, color=INK, lw=0.7, ls="--", zorder=3)
    b.set_xticks(range(len(comp))); b.set_xticklabels(["level %d" % L for L in range(len(comp))], fontsize=7)
    b.tick_params(axis="x", pad=11); b.set_ylim(0, 1.32); b.set_xlim(-0.5, 2.5)
    b.set_ylabel(r"running total of $\sum W\min(\mathrm{stop},\mathrm{dec})$", fontsize=7.4); b.tick_params(axis="y", labelsize=7)
    b.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=6.4, frameon=False, handlelength=1.0, handleheight=0.9, borderaxespad=0.0,
             reverse=True)
    b.set_title("(b)", loc="left", fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig3_mid_share_levels.pdf"), bbox_inches="tight", dpi=600); plt.close(fig)
    for L, (n, parts) in enumerate(comp):
        assert abs(parts.sum() - dr[L][1]) < 6e-6 and n == dr[L][0], "level %d does not reproduce the printed total" % L
    return float((B[:, 4] * B[:, 11])[dc].sum()), int((sh >= 0.25).sum()), comp

if __name__ == "__main__":
    B = read_partition()
    print("partition: %d boxes, sum W min(stop, dec) = %.12f" % (len(B), float((B[:, 4] * np.minimum(B[:, 5], B[:, 6])).sum())))
    fig1()
    nbox, share = fig2(B)
    for k, v in share.items(): print("  fig. 2(b) class %2d: %5d boxes, %.5f of the total" % (k, nbox[k], v))
    mid, n25, comp = fig3(B)
    print("fig. 3(a): Mid part of the decomposed boxes %.5f; boxes with Mid share >= 1/4: %d" % (mid, n25))
    for L, (n, parts) in enumerate(comp): print("fig. 3(b): level %d, %5d records: total %.5f = %s" % (L, n, parts.sum(), " + ".join("%.5f" % v for v in parts)))
