"""crosscheck_inner_v2.py -- inner cells of dec(Q) at theta = 0.518: the directed program bhp_gm_p3_v2_dr.cpp against a
second implementation in Python, for 24 outer boxes of the final partition L2_0.5180_mid1_dec1_dr.dumpf, including the
two new branches Mid (Theorem 4.1) and Dec (Theorem 5.1).  Counterpart, for dec(Q), of crosscheck_inner.py of Paper 1.

C++ side.  A copy of bhp_gm_p3_v2_dr.cpp with four inserted pieces of code and nothing else changed (build(), below):
a mode "inner=<file>" which calls the program's own function outer() on the listed boxes, and three print statements
(every alpha_3 cell with its value and its breakdown; every q-cell of a reversal on which Dec is tried, with the
product bound, the h-factor and the value of dec_k; every alpha_5 cell treated by Mid, with the value of mid5).  The
copy must reproduce the recorded dec(Q), the number of alpha_3 cells and the breakdown of every box BIT FOR BIT
(checked below against the checkpoint of the run); otherwise the comparison is void.

Python side.  For every alpha_3 cell which the program evaluated, the bound of the cell is recomputed from the
formulas:
  groupings (M | N1 | N2) of a set of blocks on a cell: all 3^r assignments, conditions D0, D1, D2 of Paper 1,
      Lemma 2.11, and D3 (Lemma 2.12) read from the Proposition D table; level = inf of nu over the range of |M|;
      for Dec the admissible groupings of Theorem 5.1 (D0 not allowed with the restricted block h~ in N1);
  region G: (II-9) for any number of blocks; (II-18) and Proposition C (II-C) for four and five blocks;
  four-fold stop F*(1 - s_4, a_4; G^0); the forward expansion to six-fold terms (deduction by (II-9), eight blocks);
  Mid: reversed five-fold terms, alpha_1 F*(gamma, a_5; G_h^0) F*(a_1 - |q|, |q|; G_k^0)        ((4.1), second line);
  role reversal of three-fold terms, product bound (5.1), and Dec: the double integral of (5.2) at the fixed levels
      z = min(level, q^-), z' = min(level, q'^-);
  cross-hyperplane rule of Paper 1, Proposition 5.4.
All tests carry the margin EM = 4 eps0 = 4e-5.  The sum over the leaf cells is the reference value dec_ref(Q).

What is shared with the program, and what is not.  NOT shared: any code.  The Python side uses stop_independent.py of
Paper 1 (theta replaced by 0.518: its table of F, cut/union, Proposition C on a box with the secant bound and the
marching in s) and the code below, written from the formulas of Paper 1 and of this paper.  SHARED: (1) the
Proposition D table D_0.5180_dr.bin is read as data (D3 is "every cube meeting the range is accepted"; the table
itself is not recomputed here); (2) the cells of alpha_3 are those printed by the program (any subdivision is
legitimate; it is checked that they tile [level, top] and that the program's bisection rule, applied to the Python
values, gives the same tree); (3) the discretisation parameters (numbers of cells, slices, pieces) and the documented
conventions of Paper 1, Section 6.4-6.5: h(alpha) from a quotient rounded up, sup of alpha* at the break points
+-1e-11, level w when h is not constant on the range, the tolerance 1e-12 in the closed test of D0, left value F(1-) = 0
in the top g-cell.  Inside an alpha_3 cell every subdivision (alpha_4 with its bisections, alpha_5, alpha_6, q, q', q'',
g) is formed by the Python code itself.

Arithmetic: ordinary double precision, no directed rounding (as stop_independent.py: a check of the algorithm, not a
second certificate); numpy only for ranges of affine forms.  Where the program selects one alternative of a maximum in
(II-18), all alternatives are taken, so that the reference can only be smaller.  mpmath is used for the logarithmic
measures of the alpha_3 cells and for the final sums (50 digits).

Usage:  python crosscheck_inner_v2.py [procs]        -> crosscheck_inner_v2.log   (exit code 0 iff all checks pass)
        python crosscheck_inner_v2.py selftest       (self-tests of the vectorised helpers only)
"""
import hashlib, importlib.util, itertools, math, os, random, subprocess, sys, time
from multiprocessing import Pool
import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
spec = importlib.util.spec_from_file_location("v0518", os.path.join(HERE, "verify_0.5180.py")); V = importlib.util.module_from_spec(spec); spec.loader.exec_module(V)
_p = os.path.join(V.TMP, "stop_independent_0518.py")          # stop_independent.py of Paper 1 with TH = 0.52 -> 0.518 (as V.make_si)
_s = open(os.path.join(V.REL, "stop_independent.py"), encoding="utf8").read()
assert _s.count("\nTH = 0.52\n") == 1
_s = _s.replace("\nTH = 0.52\n", "\nTH = 0.518\n")
if not os.path.exists(_p) or open(_p, encoding="utf8").read() != _s:      # (not rewritten by the worker processes)
    os.makedirs(V.TMP, exist_ok=True); open(_p, "w", encoding="utf8").write(_s)
SI = V.si()

TAG = "L2_0.5180_mid1_dec1_dr"
NAME = "bhp_gm_p3_v2_dr"
# 2026-12-16 (referee report): XCHK_RUN=drl checks the run of the program with levels rounded down (make_v2_drl_cpp.py);
# XCHK_TOP=K adds the K boxes of largest contribution W dec(Q) outside the sample (no limit on the number of cells).
if os.environ.get("XCHK_RUN") == "drl": TAG, NAME = "L2_0.5180_mid1_dec1_drl", "bhp_gm_p3_v2_drl"
# 2026-12-21 (second referee report): XCHK_RUN=drm checks the run of the program of make_v2_drm_cpp.py (range of |M| enlarged before
# the level is computed).  The reference below still computes its levels in ordinary floating point (nu_inf): this script is no
# test of the levels, which are verified in exact arithmetic by levels_pad_check.py and levels_ledger_check.py.
if os.environ.get("XCHK_RUN") == "drm": TAG, NAME = "L2_0.5180_mid1_dec1_drm", "bhp_gm_p3_v2_drm"
# 2026-12-24 (third referee report): XCHK_RUN=drx checks the run of the program of make_v2_drx_cpp.py (|M| <= 1/2 decided exactly).
if os.environ.get("XCHK_RUN") == "drx": TAG, NAME = "L2_0.5180_mid1_dec1_drx", "bhp_gm_p3_v2_drx"
XTOP = int(os.environ.get("XCHK_TOP", "0"))
ARGS = "0.51800 mt=6 tol=5e-6 prune=0 propc=1 gm=1 propd=1 gmd=1 hd=0.0025 dref=2 eps0=1e-5 ceps=4 p12=1 p12up=0 maxlev=2 maxref=5000 use_mid=1 use_multiblock=0 loadD=D_0.5180_dr.bin use_dec=1 dec_no_d0_n1=1 dec_fixed_level=1".split()
SEED = 20261214
NCMAX = 600                                   # boxes are drawn among those with at most this many alpha_3 cells
TH, KAP, WW, GAM, EM = SI.TH, SI.KAP, SI.WW, SI.GAM, SI.EM
assert TH == 0.518 and EM == 4e-5
B0 = 0.5 * (3 * TH - 1) - EM
TOL, TOL3F, MAX3, MAX4 = 5e-6, 0.25, 7, 2
N3, N4, N5, N6, NQ, GQ, GQM, NQM, ND1, ND2, GQ6, BAND = 12, 16, 10, 64, 32, 128, 32, 16, 6, 8, 8, 16
BIG = 1e30
INF = float("inf")
DUST = 1e-9      # densities below this are compared in absolute terms: the directed program gives a cell which lies in G
                 # entirely a measure of about 1e-15 (upward rounding) and so a bound of that size where the exact bound is 0
ADUST = 1e-11    # absolute tolerance for small densities (see band2 in main())
SMALL = 1e-4     # densities below this are reported in absolute terms
DECMIN = 1e-3    # boxes with dec(Q) below this (the whole range of alpha_3 lies in G up to such cells) are not sampled

# ===================================================================================================== C++ side
MAIN_ANCHOR = "    double lo1 = std::floor(nu(0.0, th, P.Gam) * 1000) / 1000;\n"
DECL_ANCHOR = "static const double BIG = 1e30;\n"
DECL = DECL_ANCHOR + ("static int XCON = 0;      // inserted by crosscheck_inner_v2.py: 1 = print inner cells\n"
                      "static thread_local unsigned XB[16];      // inserted: per alpha_5 cell, bits 0-3 band reached, bits 4-7 deduction applied in its last cell\n")
H3_OLD = "        } else { dec += c; for (int i = 0; i < 6; i++) r.bd[i] += CBD[i]; }\n    }\n    r.dec = dec;\n"
H3_NEW = ("        } else { dec += c; for (int i = 0; i < 6; i++) r.bd[i] += CBD[i]; }\n"
          "        if (XCON) std::printf(\"XC3 %a %a %d %d %a %a %a %a %a %a\\n\", x, y, d, (int)(c > tol3 && d < max3), c, CBD[1], CBD[2], CBD[3], CBD[4], CBD[5]);   // inserted\n"
          "    }\n    r.dec = dec;\n")
HD_OLD = "                double dk = dec_k(W, P, ql, qh, capd);\n"
HD_NEW = HD_OLD + "                if (XCON) std::printf(\"XDK %a %a %a %a %a %a\\n\", lo[2], ql, qh, best, besth, dk);   // inserted\n"
HM_OLD = "            double mv = mid5(W, P, capm);\n            if (mv < 0) {\n"
HM_NEW = ("            double mv = mid5(W, P, capm);\n"
          "            if (XCON) std::printf(\"XMID %a %a %a %a %a %a %a\\n\", lo[2], lo[3], hi[3], lo[4], hi[4], capm, mv);   // inserted\n"
          "            if (mv < 0) {\n")
HL_OLD = "    double lw3f = logr_up(y, x), lw3i = sub_up(lw3f, cov(W.IV3, m3, x, y, true));\n"
HL_NEW = HL_OLD + "    if (XCON) std::printf(\"XL3 %a\\n\", lw3i);   // inserted: uncertified measure of the alpha_3 cell\n"
HQ_OLD = "        double mm = mul_up(lw3u, un);\n        if (mm <= 0.0) continue;\n        double cl = std::max(cl0, lo[2]);\n"
HQ_NEW = ("        double mm = mul_up(lw3u, un);\n        if (mm <= 0.0) continue;\n"
          "        if (XCON) std::printf(\"XQC %a %a %a\\n\", ql, qh, un);   // inserted: uncertified measure of the q-cell\n"
          "        double cl = std::max(cl0, lo[2]);\n")
H6A_OLD = "    SIXMID = 0.0;\n    double v4 = adm(4, lo, hi, P);\n"
H6A_NEW = "    SIXMID = 0.0;\n    for (int q = 0; q < 16; q++) XB[q] = 0;   // inserted\n    double v4 = adm(4, lo, hi, P);\n"
H6B_OLD = "            double st6 = uw_over_r(Rl, Rh, lo[5]);\n"
H6B_NEW = H6B_OLD + ("            if (XCON && (j % step6 == step6 - 1 || j == n6 - 1)) XB[i] |= ((m7 > 0 && gtop7 > hi[5] * (1 + 1e-9) && gtop7 <= 0.5 * Rl) ? 0x11u : 0x01u) << (j / step6);"
                     "   // inserted: last cell of a band, is the deduction of the seventh block applied\n")
H4_OLD = "        double smid = SIXMID;\n"
H4_NEW = H4_OLD + ("        if (XCON) std::printf(\"X4 %a %a %d %a %a %a %a %x %x %x %x %x %x %x %x %x %x\\n\", x, y, d, st, sx, smid, mm, XB[0], XB[1], XB[2], XB[3], XB[4], XB[5], XB[6], XB[7], XB[8], XB[9]);"
                   "   // inserted\n")
BLOCK = r'''    { std::string inf; for (int i = 2; i < argc; i++) { std::string a(argv[i]); if (a.rfind("inner=", 0) == 0) inf = a.substr(6); }
      if (!inf.empty()) {                     // inserted by crosscheck_inner_v2.py: outer() on listed boxes, single thread
        WS* W = new WS(); XCON = 1; int id, lev; double a1l, a1h, a2l, a2h, Wt;
        FILE* fp = std::fopen(inf.c_str(), "r");
        while (fp && std::fscanf(fp, "%d %lf %lf %lf %lf %lf %d", &id, &a1l, &a1h, &a2l, &a2h, &Wt, &lev) == 7) {
          fp_init();
          double tol3 = tol3f * tol / (Wt * std::pow(4.0, lev));
          std::printf("XBOX %d %a %a %a %a %a\n", id, a1l, a1h, a2l, a2h, tol3);
          Res r = outer(*W, a1l, a1h, a2l, a2h, P, GQ, n3, n4, n5, n6, nq, tol3, max3, max4);
          std::printf("XQ %d %a %a %lld %a %a %a %a %a %a %d\n", id, r.stop, r.dec, r.ncell, r.bd[0], r.bd[1], r.bd[2], r.bd[3], r.bd[4], r.bd[5], (int)fp_ok());
        }
        delete W;
        return 0;
      } }
'''


def sha(fn):
    h = hashlib.sha256()
    with open(fn, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""): h.update(blk)
    return h.hexdigest()


def build():
    src = open(os.path.join(ROOT, NAME + ".cpp"), encoding="utf8").read()
    for a in (MAIN_ANCHOR, DECL_ANCHOR, H3_OLD, HD_OLD, HM_OLD, H6A_OLD, H6B_OLD, H4_OLD, HL_OLD, HQ_OLD): assert src.count(a) == 1, a
    out = (src.replace(DECL_ANCHOR, DECL).replace(H3_OLD, H3_NEW).replace(HD_OLD, HD_NEW).replace(HM_OLD, HM_NEW).replace(H6A_OLD, H6A_NEW).replace(HL_OLD, HL_NEW).replace(HQ_OLD, HQ_NEW)
           .replace(H6B_OLD, H6B_NEW).replace(H4_OLD, H4_NEW).replace(MAIN_ANCHOR, BLOCK + MAIN_ANCHOR))
    cpp = os.path.join(HERE, "xcheck_inner_v2_" + NAME + ".cpp")
    open(cpp, "w", encoding="utf8", newline="\n").write(out)
    if not os.path.exists(os.path.join(HERE, "ia_core.h")) or sha(os.path.join(HERE, "ia_core.h")) != sha(os.path.join(ROOT, "ia_core.h")):
        open(os.path.join(HERE, "ia_core.h"), "wb").write(open(os.path.join(ROOT, "ia_core.h"), "rb").read())
    subprocess.check_call(["g++", "-O3", "-std=c++17", "-fopenmp", "-ffp-contract=off", "-frounding-math", "-fsignaling-nans",
                           "xcheck_inner_v2_" + NAME + ".cpp", "-o", "xcheck_inner_v2_" + NAME + ".exe"], cwd=HERE)
    return len(out.splitlines()) - len(src.splitlines())


# ===================================================================================================== Python side
# ---- nu, alpha*, h (Paper 1, (2.9)); conventions of Paper 1, Section 6.4 item 5 and Lemma 6.5 (a)
def hof(a):
    h = math.ceil(math.nextafter(math.nextafter(0.5 - a, INF) / WW, INF))
    return max(h, 1)


def astar(a):
    h = hof(a)
    return max((2 * h * KAP - a) / (2 * h - 1), (2 * (h - 1) * TH + a) / (2 * h - 1))


def nu(a):
    return min(2 * (TH - a) / (2 * hof(a) - 1), GAM)


def nu_inf(lo, hi):
    hi = min(hi, 0.5); lo = min(lo, hi)
    if hof(lo) != hof(hi) or hi >= 0.5 - 1e-12: return WW
    return min(nu(lo), nu(hi))


def _nu_inf_v(lo, hi):
    """nu_inf for arrays (self-test in selftest())"""
    hi = np.minimum(hi, 0.5); lo = np.minimum(lo, hi)
    def hv(a): return np.maximum(np.ceil(np.nextafter(np.nextafter(0.5 - a, INF) / WW, INF)), 1.0)
    hl, hh = hv(lo), hv(hi)
    v = np.minimum(np.minimum(2 * (TH - lo) / (2 * hl - 1), GAM), np.minimum(2 * (TH - hi) / (2 * hh - 1), GAM))
    return np.where((hl != hh) | (hi >= 0.5 - 1e-12), WW, v)


def astar_sup(lo, hi):
    s = max(astar(lo), astar(hi))
    k0, k1 = math.floor((0.5 - hi) / WW), math.ceil((0.5 - lo) / WW)
    for k in range(max(k0 - 1, 0), k1 + 2):
        b = 0.5 - k * WW
        if lo < b < hi: s = max(s, astar(b - 1e-11), astar(b + 1e-11), astar(b))
    return s


# ---- Proposition D table (data)
_D = {}


def dtable():
    if not _D:
        raw = open(os.path.join(HERE, "D_0.5180_dr.bin"), "rb").read()
        nl = raw.index(b"\n"); t = raw[:nl].split()
        assert t[0] == b"PROPD" and abs(float(t[2]) - 0.0025) < 1e-15 and abs(float(t[3]) - TH) < 1e-12 and int(t[4]) == 1
        nd = int(t[1]); body = np.frombuffer(raw, dtype=np.uint8, offset=nl + 1)
        assert body.size == nd ** 3
        _D["nd"] = nd; _D["acc"] = body.reshape(nd, nd, nd)
    return _D


def d3(m0, m1, b0, b1, c0, c1):
    """every cube of the table which meets [m0,m1] x [b0,b1] x [c0,c1], enlarged by 1e-6, is accepted"""
    D = dtable(); nd = D["nd"]; e, h = 1e-6, 0.0025
    x0, x1 = max(math.floor((m0 - e) / h), 0), math.floor((m1 + e) / h)
    y0, y1 = max(math.floor((b0 - e) / h), 0), math.floor((b1 + e) / h)
    z0, z1 = max(math.floor((c0 - e) / h), 0), math.floor((c1 + e) / h)
    if x1 >= nd or y1 >= nd or z1 >= nd or x1 < x0 or y1 < y0 or z1 < z0: return False
    return bool(D["acc"][x0:x1 + 1, y0:y1 + 1, z0:z1 + 1].all())


# ---- groupings
_CODES = {}


def _codes(r):
    if r not in _CODES:
        dig = np.array(list(itertools.product(range(3), repeat=r)), dtype=np.int64)
        _CODES[r] = (dig, [(dig == g).astype(float) for g in range(3)])
    return _CODES[r]


def grouping(T, lo, hi, no_d0_n1=False):
    """level of the best grouping (M | N1 | N2) of the blocks T (rows: affine forms, constant last) on the box, or -1.
    no_d0_n1: D0 is not used when block 0 lies in N1 (admissible groupings of Theorem 5.1)."""
    T = np.asarray(T, dtype=float); r, nv = T.shape[0], T.shape[1] - 1
    lo = np.asarray(lo, dtype=float)[:nv]; hi = np.asarray(hi, dtype=float)[:nv]
    dig, oh = _codes(r)
    rng = []
    for g in range(3):
        Fm = oh[g] @ T; P = np.maximum(Fm[:, :nv], 0.0); N = np.minimum(Fm[:, :nv], 0.0)
        rng.append((Fm[:, nv] + P @ lo + N @ hi, Fm[:, nv] + P @ hi + N @ lo))
    ML = np.maximum(rng[0][0], 0.0); MH = rng[0][1]
    idx = np.nonzero(MH <= 0.5)[0]
    if not len(idx): return -1.0
    lev = _nu_inf_v(ML[idx], MH[idx]); o = np.argsort(-lev, kind="stable")       # candidates in decreasing order of the level
    cand = [(float(lev[j]), int(idx[j])) for j in o]
    c1, c2, c3 = 0.25 * (1 + 3 * TH), 0.5 * (1 + TH), 0.25 * (3 + TH)
    for v, i in cand:
        ml, mh = ML[i], MH[i]; bl, bh = max(rng[1][0][i], 0.0), rng[1][1][i]; cl, ch = max(rng[2][0][i], 0.0), rng[2][1][i]
        s = astar_sup(ml, mh)
        ok = False
        if not (dig[i] == 2).any():                                                               # D0: N2 empty
            ok = bh <= min(0.5 * (3 * TH + 1 - 4 * s), 0.2 * (3 + TH - 4 * s)) + 1e-12 - EM
            if ok and no_d0_n1 and dig[i][0] == 1: ok = False
        if not ok: ok = ch <= c1 - s - EM and bh + 0.5 * ch <= c2 - s - EM and bh + 1.5 * ch <= c3 - s - EM      # D1
        if not ok: ok = bh <= 0.5 * (1 - TH) - EM and ch <= 0.125 * (1 + 3 * TH) - 0.5 * s - EM                  # D2
        if not ok: ok = d3(ml, s + EM, bl, bh, cl, ch)                                                            # D3
        if ok: return v
    return -1.0


# ---- region G: (II-9) for any number of blocks, vectorised (self-test against stop_independent.ii9_general)
_SIGNS = {}


def _signs(m):
    if m not in _SIGNS:
        _SIGNS[m] = np.array([s + (-1.0,) for s in itertools.product((1.0, -1.0), repeat=m - 1) if any(x == 1.0 for x in s)])
    return _SIGNS[m]


def _cutv(a, b, base, c, A):
    """vector form of stop_independent.cut: the part of [a, b] on which base + c t > A"""
    with np.errstate(divide="ignore", invalid="ignore"): x = (A - base) / c
    a2 = np.where(c > 0, np.maximum(a, x), a); b2 = np.where(c < 0, np.minimum(b, x), b)
    dead = (c == 0) & ~(base > A)
    return np.where(dead, 1.0, a2), np.where(dead, 0.0, b2)


def union_np(A, Bv):
    keep = Bv > A
    if not keep.any(): return []
    A, Bv = A[keep], Bv[keep]; o = np.argsort(A, kind="stable"); A, Bv = A[o], Bv[o]
    cm = np.maximum.accumulate(Bv); start = np.ones(len(A), dtype=bool); start[1:] = A[1:] > cm[:-1]
    si = np.nonzero(start)[0]; ei = np.append(si[1:] - 1, len(A) - 1)
    return [(float(A[s]), float(cm[e])) for s, e in zip(si, ei)]


def _ranges(Fm, lo, hi, tv):
    nv = Fm.shape[1] - 1; X = Fm[:, :nv].copy(); X[:, tv] = 0.0
    P = np.maximum(X, 0.0); N = np.minimum(X, 0.0)
    return Fm[:, nv] + P @ lo + N @ hi, Fm[:, nv] + P @ hi + N @ lo, Fm[:, tv]


def ii9_iv(Bm, lo, hi, tv, t0, t1):
    """(II-9): a single block L with EM < a_L < Gamma - EM, the other blocks in two non-empty groups M, N with
    |a_M - a_N| < w - EM.  Returns arrays (a, b) of intervals of the variable tv (not merged)."""
    nb = Bm.shape[0]; S = _signs(nb - 1); As, Bs = [], []
    mnL, mxL, cL = _ranges(Bm, lo, hi, tv)
    for L in range(nb):
        a, b = SI.cut(t0, t1, mnL[L], cL[L], EM); a, b = SI.cut(a, b, -mxL[L], -cL[L], -GAM + EM)
        if a >= b: continue
        Fm = S @ np.delete(Bm, L, axis=0)
        mn, mx, c = _ranges(Fm, lo, hi, tv)
        a2, b2 = _cutv(np.full(len(c), a), np.full(len(c), b), mn, c, -WW + EM); a2, b2 = _cutv(a2, b2, -mx, -c, -WW + EM)
        As.append(a2); Bs.append(b2)
    if not As: return np.zeros(0), np.zeros(0)
    return np.concatenate(As), np.concatenate(Bs)


# ---- (II-18) for nb blocks in four groups, d = 4, 5, every alternative of every maximum (self-test against ii18)
_A4 = {}


def _assign4(nb):
    if nb not in _A4:
        dig = np.array(list(itertools.product(range(4), repeat=nb)), dtype=np.int64)
        _A4[nb] = np.stack([(dig == g).astype(float) for g in range(4)], axis=1)       # (ncode, 4, nb)
    return _A4[nb]


def ii18_iv(Bm, lo, hi, tv, t0, t1):
    nb = Bm.shape[0]; GC = _assign4(nb) @ Bm                                           # (ncode, 4, nv+1)
    As, Bs = [], []
    for d in (4, 5):
        e = 0.5 / d; l1, l2, l3 = 13.0 / 24 - e / 2, 7.0 / 12 - e, 0.625 - 1.5 * e
        single = [((0, 0, 0, 1), KAP / d), ((0, l2, 0, 0), (1.0 / 3 - e) * KAP), ((l1, 0, 0, 0), (7.0 / 12 - e) * KAP), ((0, 0, l3, 0), (0.25 - e) * KAP)]
        alts = [([(0, l2, 0.5, 0), (0, 0.5, l3, 0)], (0.5 - e) * KAP), ([(0.5, 0, l3, 0), (l1, 0, 0.5, 0)], (0.75 - e) * KAP),
                ([(0.5, l2, 0, 0), (l1, 0.5, 0, 0)], (5.0 / 6 - e) * KAP), ([(0.5, 0.5, l3, 0), (l1, 0.5, 0.5, 0), (0.5, l2, 0.5, 0)], (1 - e) * KAP)]
        a = np.full(GC.shape[0], t0); b = np.full(GC.shape[0], t1)
        for ws, rhs in single:
            mn, _, c = _ranges(np.tensordot(GC, np.array(ws, dtype=float), axes=([1], [0])), lo, hi, tv)
            a, b = _cutv(a, b, mn, c, rhs + EM)
        live = np.nonzero(a < b)[0]
        if not len(live): continue
        G2 = GC[live]; a, b = a[live], b[live]
        pre = [[_ranges(np.tensordot(G2, np.array(ws, dtype=float), axes=([1], [0])), lo, hi, tv) + (rhs,) for ws in opts] for opts, rhs in alts]
        for choice in itertools.product(*pre):
            a2, b2 = a, b
            for mn, _, c, rhs in choice: a2, b2 = _cutv(a2, b2, mn, c, rhs + EM)
            As.append(a2); Bs.append(b2)
    if not As: return np.zeros(0), np.zeros(0)
    return np.concatenate(As), np.concatenate(Bs)


# ---- Proposition C (II-C) on a box, for the set partitions of the blocks into three or more groups
_PARTS = {}


def _parts(nb):
    if nb not in _PARTS:
        res = []
        for code in itertools.product(range(nb), repeat=nb):
            if code[0] != 0 or any(code[i] > max(code[:i]) + 1 for i in range(1, nb)): continue
            k = max(code) + 1
            if k >= 3: res.append(np.array([[1.0 if code[b] == j else 0.0 for b in range(nb)] for j in range(k)]))
        _PARTS[nb] = (np.concatenate(res, axis=0), [len(x) for x in res])
    return _PARTS[nb]


# Proposition C for fixed groups: the functions branch, branch_at, env_sum, propC_groups of stop_independent.py,
# transcribed line by line for the numba compiler (the marching in s takes three quarters of the running time in pure
# Python).  selftest() compares them with the originals on random groups.
import numba as nb
_KAP, _CC, _GMAX, _K0 = SI.KAP, SI.CC, SI.GMAX, SI.K0


@nb.njit(cache=True)
def _branch(a, s, gmx, gm):
    m = 1e9; fam = 0; gb = 1; q = 0
    for g in range(1, gmx + 1):
        mv = (_KAP - s) / (2 * g) - a / 2; hx = (_KAP - s) / (6 * g) - a / 3
        x = max(-s / (2 * g), min(mv, hx))
        if x < m: m = x; fam = 1; gb = g; q = 0 if mv <= hx else 1
    if gm:
        for g in range(1, gmx + 1):
            x = max(-s / (2 * g), -a / 10 - s / (4 * g), (_KAP - s) / (4 * g) - 0.4 * a)
            if x < m: m = x; fam = 2; gb = g; q = 0
        for g in range(1, gmx + 1):
            A = g * a
            if A < 5.0 * _KAP / 6 or A > _KAP: continue
            bk = 1e9; kb = 1
            for k in range(1, _K0 + 1):
                v = max((_KAP - 2 * A) / 6 - (k + 1) * s / (6.0 * k), -A / 6 + _KAP / (12.0 * k) - (4 * k + 3) * s / (24.0 * k))
                if v < bk: bk = v; kb = k
            x = max(-0.3 * A, -s / 2, _KAP / 8 - A / 4 - s / 4, bk) / g
            if x < m: m = x; fam = 3; gb = g; q = kb
    r = max(-a / 2, m)
    if r >= 0: return 0.0, 0, 1, 0
    return r, fam, gb, q


@nb.njit(cache=True)
def _branch_at(fam, g, q, a, s):
    if fam == 1:
        x = max(-s / (2 * g), (_KAP - s) / (2 * g) - a / 2 if q == 0 else (_KAP - s) / (6 * g) - a / 3)
    elif fam == 2:
        x = max(-s / (2 * g), -a / 10 - s / (4 * g), (_KAP - s) / (4 * g) - 0.4 * a)
    else:
        A = g * a
        x = max(-0.3 * A, -s / 2, _KAP / 8 - A / 4 - s / 4,
                max((_KAP - 2 * A) / 6 - (q + 1) * s / (6.0 * q), -A / 6 + _KAP / (12.0 * q) - (4 * q + 3) * s / (24.0 * q))) / g
    return max(-a / 2, x)


@nb.njit(cache=True)
def _env_sum(am, amx, s, gx, gm):
    k = len(am); tot = 0.0; D = 1.0; wsum = 0.0
    mu = np.zeros(k); w = np.zeros(k)
    for j in range(k):
        v, fam, g, q = _branch(am[j], s, gx[j], gm); tot += v; D -= am[j]; w[j] = max(amx[j] - am[j], 0.0)
        if fam != 0 and w[j] > 1e-12: mu[j] = max((v - _branch_at(fam, g, q, amx[j], s)) / w[j], 0.0)
    for j in range(k): wsum += w[j]
    if D <= 0 or D > wsum: return tot
    used = np.zeros(k, dtype=np.bool_); corr = 0.0
    for _ in range(k):                                    # in increasing order of (mu, w)
        jb = -1
        for j in range(k):
            if not used[j] and (jb < 0 or mu[j] < mu[jb] or (mu[j] == mu[jb] and w[j] < w[jb])): jb = j
        used[jb] = True
        d = min(w[jb], D); corr += mu[jb] * d; D -= d
        if D <= 0: break
    return tot - corr


@nb.njit(cache=True)
def _propC_groups(am, amx):
    k = len(am); sig = 0.0; v0 = _KAP; gx = np.zeros(k, dtype=np.int64)
    for j in range(k):
        g = max(1, int(math.ceil(_KAP / (2 * am[j]) - 1e-12))); s0 = g * am[j] - _KAP / 2
        if s0 < 2e-4: g += 1; s0 = g * am[j] - _KAP / 2
        sig += 1.0 / (2 * g); v0 = min(v0, s0); gx[j] = min(_GMAX, g + 4)
    if sig < 1 + _CC: return False
    u = v0
    for _ in range(20000):
        if u >= _KAP: return True
        v = (u - (u + _env_sum(am, amx, u, gx, False))) / (1 + _CC)
        if v > u + 1e-7: u = v; continue
        v = u - (u + _env_sum(am, amx, u, gx, True)) - _CC
        if v > u + 1e-7: u = v; continue
        return False
    return False


def propC_box(Bm, lo, hi):
    M, ks = _parts(Bm.shape[0]); nv = Bm.shape[1] - 1
    Fm = M @ Bm; P = np.maximum(Fm[:, :nv], 0.0); N = np.minimum(Fm[:, :nv], 0.0)
    mn = Fm[:, nv] + P @ lo + N @ hi; mx = Fm[:, nv] + P @ hi + N @ lo
    p = 0
    for k in ks:
        r0 = mn[p:p + k]; r1 = mx[p:p + k]; p += k
        smn, smx = float(r0.sum()), float(r1.sum())
        am = [max(float(x), 1.0 - (smx - float(y))) for x, y in zip(r0, r1)]
        if min(am) < 0.02: continue
        amx = [min(float(y), 1.0 - (smn - float(x))) for x, y in zip(r0, r1)]
        if _propC_groups(np.array(am), np.array(amx)): return True
    return False


def cov_lin(iv, a, b): return sum(max(0.0, min(b, y) - max(a, x)) for x, y in iv)


def cov_log(iv, a, b):
    t = 0.0
    for x, y in iv:
        x, y = max(a, x), min(b, y)
        if y > x: t += math.log(y / x)
    return t


def certified(blocks, lo, hi, tv, t0, t1):
    """the certified set of the variable tv in [t0, t1] (other variables in the box): (II-9); for four and five
    blocks also (II-18) and Proposition C on sub-intervals (bisection to depth 6, as in Paper 1, Section 5.1)"""
    Bm = np.asarray(blocks, dtype=float); nb = Bm.shape[0]
    lo = np.array(lo, dtype=float); hi = np.array(hi, dtype=float)
    a, b = ii9_iv(Bm, lo, hi, tv, t0, t1)
    if nb < 4 or nb > 5: return union_np(a, b)
    a2, b2 = ii18_iv(Bm, lo, hi, tv, t0, t1)
    base = union_np(np.concatenate([a, a2]), np.concatenate([b, b2]))
    if not t1 > t0 * (1 + 1e-12): return base
    extra, stack = [], [(t0, t1, 0)]
    while stack:
        x, y, d = stack.pop()
        if y <= x * (1 + 1e-12) or cov_lin(base, x, y) >= (y - x) * (1 - 1e-9): continue
        lo[tv] = x; hi[tv] = y
        if propC_box(Bm, lo, hi): extra.append((x, y)); continue
        if d < 6:
            m = math.sqrt(x * y); stack.append((m, y, d + 1)); stack.append((x, m, d + 1))
    return SI.union(base + extra)


# ---- the stopping operator: main term (5.1) minus deduction (5.2) of Paper 1 on 16 pieces of R (vectorised F)
_FT = np.array(SI._FT)


def Fv(u):
    x = (np.maximum(u, 1.0) - 1.0) / SI._H; j = np.minimum(x.astype(np.int64), len(_FT) - 2)
    return np.where(u < 1.0, 0.0, _FT[j] + (x - j) * (_FT[j + 1] - _FT[j]))


def net(rl, rh, al, cells):
    """sup over R in [rl, rh], a >= al of F(R/a)/R minus the deduction; cells = [(length, upper end g1)]; in the top
    cell the left value F(1-) = 0 is taken (convention of the program: Paper 1, Section 6.6)"""
    if cells: return _net(_FT, SI._H, rl, rh, al, np.array([c[0] for c in cells]), np.array([c[1] for c in cells]))
    return _net(_FT, SI._H, rl, rh, al, _EMPTY, _EMPTY)


_EMPTY = np.zeros(0)


@nb.njit(cache=True)
def _F(FT, H, u):
    if u < 1.0: return 0.0
    x = (u - 1.0) / H; j = min(int(x), len(FT) - 2)
    return FT[j] + (x - j) * (FT[j + 1] - FT[j])


@nb.njit(cache=True)
def _net(FT, H, rl, rh, al, cv, g1):
    """stop_independent.net_bound with left = True, transcribed for the numba compiler (self-test in selftest())"""
    K = 1 if rh <= rl * (1 + 1e-12) else 16
    best = 0.0
    for k in range(K):
        r0 = rl + k * (rh - rl) / K; r1 = rh if k == K - 1 else rl + (k + 1) * (rh - rl) / K
        s = 0.0
        for c in range(len(cv)):
            u = (r0 - g1[c]) / g1[c]
            s += cv[c] * (0.0 if u < 1.0 + 1e-12 else _F(FT, H, u)) / (g1[c] * max(r1 - g1[c], 1e-15))
        best = max(best, _F(FT, H, r1 / al) / r0 - s)
    return best


def geom(a, b, n):
    lw = math.log(b / a) / n
    return [(a * math.exp(i * lw), b if i == n - 1 else a * math.exp((i + 1) * lw)) for i in range(n)]


def ded_cells(blocks, lo, hi, tv, g0, g1, gq):
    """deduction cells of a cofactor split as g (R - g): certified g in [g0, g1] by (II-9) (six or more blocks)"""
    if not g1 > g0 * (1 + 1e-9): return []
    assert len(blocks) >= 6
    lo = np.array(list(lo) + [g0], dtype=float); hi = np.array(list(hi) + [g1], dtype=float)
    iv = union_np(*ii9_iv(np.asarray(blocks, dtype=float), lo, hi, tv, g0, g1))
    if not iv: return []
    out = []
    for x, y in geom(g0, g1, gq):
        cv = cov_lin(iv, x, min(y, g1))
        if cv > 0: out.append((cv, min(y, g1)))
    return out


def unit(n, i): return tuple(1.0 if j == i else 0.0 for j in range(n)) + (0.0,)
def rest(n, m): return tuple([-1.0] * m + [0.0] * (n - m)) + (1.0,)              # 1 - (first m variables)
def fwd_blocks(n): return [unit(n, i) for i in range(n)] + [rest(n, n)]          # alpha_1..alpha_n, cofactor


def fstar4(lo, hi):
    """F*(1 - s_4, alpha_4; G^0) on a box of (alpha_1..alpha_4): blocks alpha_1..alpha_4, g, R - g ((II-9) only)"""
    al, ah = lo[3], hi[3]
    Rl, Rh = max(1 - sum(hi), al), 1 - sum(lo)
    if Rh < al: return 0.0
    cells = ded_cells(fwd_blocks(5), lo, hi, 4, ah, 0.5 * Rl, GQ)
    J = 1 if ah <= al * (1 + 1e-12) else 4
    sl, sh, best = sum(lo[:3]), sum(hi[:3]), 0.0
    for j in range(J):
        a0 = al + j * (ah - al) / J; a1 = ah if j == J - 1 else al + (j + 1) * (ah - al) / J
        rl, rh = max(1 - sh - a1, a0, Rl), 1 - sl - a0
        if rh < a0 - 1e-12: continue
        best = max(best, net(rl, max(rh, rl), a0, cells))
    return best


# ---- Mid (Theorem 4.1 (c)): variables alpha_1..alpha_5, |q|, g
T_MID = [rest(5, 5)] + [unit(5, i) for i in range(1, 5)]
B_MIDQ = [rest(6, 5)] + [unit(6, i) for i in range(1, 6)] + [(1.0, 0, 0, 0, 0, -1.0, 0.0)]                               # h, p2..p5, q, k
B_MIDH = [unit(7, 6), (-1.0, -1.0, -1.0, -1.0, -1.0, 0, -1.0, 1.0)] + [unit(7, i) for i in range(1, 6)] + [(1.0, 0, 0, 0, 0, -1.0, 0, 0.0)]      # g, h - g, p2..p5, q, k
B_MIDK = [rest(7, 5)] + [unit(7, i) for i in range(1, 7)] + [(1.0, 0, 0, 0, 0, -1.0, -1.0, 0.0)]                         # h, p2..p5, q, g, k - g


def mid5(lo, hi):
    """bound for the reversed five-fold term on a box of (alpha_1..alpha_5), w.r.t. d alpha_5/alpha_5: the integral
    over |q| of alpha_1 F*(gamma, alpha_5; G_h^0) F*(alpha_1 - |q|, |q|; G_k^0); -1 if the five blocks have no grouping"""
    vr = grouping(T_MID, lo, hi)
    if vr < 0: return -1.0
    top = 0.5 * hi[0]
    if vr >= top: return 0.0
    s25l, s25h = sum(lo[1:5]), sum(hi[1:5])
    cl = max(1 - hi[0] - s25h, lo[4])
    certq = union_np(*ii9_iv(np.asarray(B_MIDQ), np.array(list(lo) + [vr]), np.array(list(hi) + [top]), 5, vr, top))
    tot = 0.0
    for ql, qh in geom(vr, top, NQM):
        un = math.log(qh / ql) - cov_log(certq, ql, qh)
        if un <= 0: continue
        L, H = list(lo) + [ql], list(hi) + [qh]
        kl = max(lo[0] - qh, ql)
        ch_ = ded_cells(B_MIDH, L, H, 6, hi[4], 0.5 * cl, GQM)
        ck_ = ded_cells(B_MIDK, L, H, 6, qh, 0.5 * kl, GQM)
        J = 1 if hi[0] <= lo[0] * (1 + 1e-12) else 4
        best = 0.0
        for j in range(J):
            a0 = lo[0] + j * (hi[0] - lo[0]) / J; a1 = hi[0] if j == J - 1 else lo[0] + (j + 1) * (hi[0] - lo[0]) / J
            c0, c1 = max(1 - a1 - s25h, lo[4], cl), 1 - a0 - s25l
            k0, k1 = max(a0 - qh, ql, kl), a1 - ql
            if c1 < lo[4] - 1e-12 or k1 < ql - 1e-12: continue
            best = max(best, a1 * net(c0, max(c1, c0), lo[4], ch_) * net(k0, max(k1, k0), ql, ck_))
        tot += un * best
    return tot


# ---- forward expansion of a four-fold cell to six-fold terms, with Mid on the alpha_5 cells without a forward step
I4 = [unit(4, i) for i in range(4)]
I5 = [unit(5, i) for i in range(5)]


def six(lo, hi, midlog, flags=None):
    """forward expansion of the four-fold cell.  Returns (bound, part of it from Mid, bound by the exact rules, number
    of conventions used); BIG if the expansion is not available.  The two bounds differ only through the conventions
    (C1), (C3) of the directed program (see main()); flags: per alpha_5 cell, the program's decision for (C3)."""
    v4 = grouping(I4, lo, hi)
    if v4 < 0: return BIG, 0.0, BIG, 0
    R4h = 1 - sum(lo); top5 = min(hi[3], 0.5 * R4h)
    if v4 >= top5: return 0.0, 0.0, 0.0, 0
    cert5 = union_np(*ii9_iv(np.asarray(fwd_blocks(5)), np.array(list(lo) + [v4]), np.array(list(hi) + [top5]), 4, v4, top5))
    ts = smid = tsx = 0.0; s5h = sum(hi); blocked = False; nconv = 0
    for i5, (l5, h5) in enumerate(geom(v4, top5, N5)):
        un5 = math.log(h5 / l5) - cov_log(cert5, l5, h5)
        L, H = list(lo) + [l5], list(hi) + [h5]
        if un5 <= 0:
            # the whole cell lies in G: nothing is needed.  (C1) the program rounds the measure of the cell up, to a
            # number of size 1e-15, and so still requires a treatment (b) or (c) of the cell
            if not blocked and grouping(I5, L, H) < 0 and grouping(T_MID, L, H) < 0: blocked = True; nconv += 1
            continue
        v5 = grouping(I5, L, H)
        if v5 < 0:
            mv = mid5(L, H)
            midlog.append((l5, h5, mv))
            if mv < 0: return BIG, 0.0, BIG, nconv
            ts += un5 * mv; smid += un5 * mv; tsx += un5 * mv
            continue
        R5h = R4h - l5; top6 = min(h5, 0.5 * R5h)
        if v5 >= top6: continue
        L6, H6 = np.array(L + [v5]), np.array(H + [top6])
        cert6 = union_np(*ii9_iv(np.asarray(fwd_blocks(6)), L6, H6, 5, v5, top6))
        if math.log(top6 / v5) - cov_log(cert6, v5, top6) <= 0: continue
        cells6 = geom(v5, top6, N6)
        for jb in range(0, N6, BAND):
            b0, b1 = cells6[jb][0], cells6[min(jb + BAND, N6) - 1][1]
            if math.log(b1 / b0) - cov_log(cert6, b0, b1) <= 0: continue
            iv7, G7 = [], None
            gtop7 = 0.5 * max(1 - s5h - h5 - b1, b0)
            if gtop7 > b0 * (1 + 1e-9):                    # seventh block g of the cofactor: (II-9) for eight blocks, whole band
                iv7 = union_np(*ii9_iv(np.asarray(fwd_blocks(7)), np.array(L + [b0, b0]), np.array(H + [b1, gtop7]), 6, b0, gtop7))
                G7 = geom(b0, gtop7, GQ6)
            for j6, (l6, h6) in enumerate(cells6[jb:jb + BAND]):
                un = math.log(h6 / l6) - cov_log(cert6, l6, h6)
                if un <= 0: continue
                Rl, Rh = max(1 - s5h - h5 - h6, l6), R5h - l6
                st6 = stx = net(Rl, Rh, l6, [])
                use = usex = bool(iv7) and gtop7 > h6 * (1 + 1e-9) and gtop7 <= 0.5 * Rl
                if j6 == BAND - 1 and flags is not None and (flags[i5] >> (jb // BAND)) & 1:
                    # (C3) in the last cell of a band g_top = R^-/2 exactly; after outward rounding the program's test
                    # g_top <= R^-/2 may fail, and then it applies no deduction.  Its decision is taken from the copy.
                    use = bool((flags[i5] >> (4 + jb // BAND)) & 1)
                    nconv += use != usex
                if use or usex:
                    cells = []
                    for x, y in G7:
                        if y <= h6: continue
                        cv = cov_lin(iv7, max(x, h6), y)
                        if cv > 0: cells.append((cv, y))
                    if cells:
                        sd = min(st6, net(Rl, Rh, l6, cells))
                        if use: st6 = sd
                        if usex: stx = sd
                ts += un5 * un * st6; tsx += un5 * un * stx
    return (BIG if blocked else ts), smid, tsx, nconv


MDUST = 1e-13    # measures below this are rounding dust of the directed program (a cell which lies in G entirely)


def _meas(stat, own, prog):
    """own: uncertified measure of a cell by the reference; prog: by the program.  The program must not certify more."""
    stat["mcells"] += 1
    if own > prog * (1 + 1e-9) + 1e-15: stat["mviol"] += 1
    elif own < prog * (1 - 1e-9) - 1e-15: stat["mless"] += 1


def four2(lo, hi, v3, lw3o, lw3c, tol4, stat, midlog, x4):
    """forward treatment of the alpha_3 cell: sum over the alpha_4 cells of min(F*, six-fold expansion).
    lw3o, lw3c: uncertified measure of the alpha_3 cell by the reference and by the program; x4: the program's lines
    for the alpha_4 cells (measures for (C4), bits for (C3), values for the comparison).
    Returns (value with the program's measures and conventions, breakdown, value with the reference's own measures
    and the exact rules)"""
    bd = [0.0] * 6
    ch = 1 - lo[0] - lo[1] - lo[2]; top = min(hi[2], 0.5 * ch)
    if v3 >= top: return 0.0, bd, 0.0
    cert4 = certified(fwd_blocks(4), list(lo) + [v3], list(hi) + [top], 3, v3, top)
    stack = [(x, y, 0) for x, y in geom(v3, top, N4)]; tot = totx = 0.0
    while stack:
        x, y, d = stack.pop()
        un = max(math.log(y / x) - cov_log(cert4, x, y), 0.0); mmo = lw3o * un
        hit = [q for q in x4 if q[2] == d and abs(q[0] / x - 1) < 1e-12 and abs(q[1] / y - 1) < 1e-12]
        if hit: mm = hit[0][6]; _meas(stat, mmo, mm)
        else:
            mm = lw3c * un
            if mm > MDUST: stat["unm4"] += 1
        if mm <= MDUST and mmo <= 0: continue
        L, H = list(lo) + [x], list(hi) + [y]
        st = fstar4(L, H)
        ml = []
        sx, smid, sxx, nconv = six(L, H, ml, hit[0][7] if hit else None)
        capped = bool(hit) and hit[0][4] >= hit[0][3]                                  # the program left six() at its cap
        midlog += [(x, y) + m + (capped,) for m in ml]
        stat["nconv"] += nconv
        if hit:
            stc, sxc = hit[0][3], hit[0][4]
            stat["st"].append(st / stc - 1 if stc > 0 else (0.0 if st == 0 else INF))
            if capped: stat["capbad"] += not sx >= stc * (1 - 1e-6)
            elif sxc > DUST: stat["sx"].append((sx / sxc - 1, sxc))
            else: stat["dustbad"] += not sx <= sxc + DUST
        c = mm * min(st, sx)
        if abs(c - tol4) < 1e-6 * tol4: stat["tie4"] += 1
        if c > tol4 and d < MAX4:
            m = math.sqrt(x * y); stack.append((x, m, d + 1)); stack.append((m, y, d + 1))
        else:
            tot += c; totx += mmo * min(st, sxx); stat["n4"] += 1
            if st <= sx: bd[1] += c
            else: bd[2] += c; bd[5] += mm * smid
    return tot, bd, totx


# ---- role reversal of the three-fold term (Paper 1, (4.5)-(4.7)), product bound (5.1) and Dec (5.2)
T_REV = [rest(3, 3), unit(3, 1), unit(3, 2)]
B_REVQ = [rest(4, 3), unit(4, 1), unit(4, 2), unit(4, 3), (1.0, 0, 0, -1.0, 0.0)]                                  # h, p2, p3, q, k
B_REVH = [unit(5, 4), (-1.0, -1.0, -1.0, 0, -1.0, 1.0), unit(5, 1), unit(5, 2), unit(5, 3), (1.0, 0, 0, -1.0, 0, 0.0)]   # g, h - g, p2, p3, q, k
B_REVK = [rest(5, 3), unit(5, 1), unit(5, 2), unit(5, 3), unit(5, 4), (1.0, 0, 0, -1.0, -1.0, 0.0)]                # h, p2, p3, q, g, k - g
T_DEC4 = [rest(5, 3), unit(5, 1), unit(5, 2), unit(5, 3)]                                                          # h~, p2, p3, q      (variables a1, a2, a3, q, q')
T_DEC5 = T_DEC4 + [unit(5, 4)]                                                                                     # ... and q'
B_DEC1 = [rest(5, 3), unit(5, 1), unit(5, 2), unit(5, 3), unit(5, 4), (1.0, 0, 0, -1.0, -1.0, 0.0)]                # h, p2, p3, q, q', k'
B_DEC2 = [rest(6, 3)] + [unit(6, i) for i in range(1, 6)] + [(1.0, 0, 0, -1.0, -1.0, -1.0, 0.0)]                   # h, p2, p3, q, q', q'', k''


def dec_k(lo, hi, ql, qh):
    """the double integral of (5.2) on a q-cell (density of the k-slot w.r.t. d|q|/|q|); -1 if (D1) or (D2) fails.
    Returns (value, z, number of q'-cells with a second grouping, value by the exact rule): the last differs from
    the first only through convention (C2) of the directed program (see main())"""
    L, H = list(lo) + [ql, 0.0], list(hi) + [qh, 0.0]
    z = grouping(T_DEC4, L, H, no_d0_n1=True)
    if z < 0: return -1.0, z, 0, -1.0
    z = min(z, ql)
    top1 = min(qh, 0.5 * (hi[0] - ql))
    if z >= top1: return 0.0, z, 0, 0.0
    L[4], H[4] = z, top1
    cert1 = union_np(*ii9_iv(np.asarray(B_DEC1), np.array(L), np.array(H), 4, z, top1))
    tot, n2, blocked = 0.0, 0, False
    for q1l, q1h in geom(z, top1, ND1):
        un1 = math.log(q1h / q1l) - cov_log(cert1, q1l, q1h)
        L[4], H[4] = q1l, q1h
        if un1 <= 0:
            # the six blocks lie in G on the whole cell: first alternative of (D2).  (C2) the program rounds the
            # measure of the cell up and still requires the grouping of the second alternative
            if not blocked and grouping(T_DEC5, L, H, no_d0_n1=True) < 0: blocked = True
            continue
        z2 = grouping(T_DEC5, L, H, no_d0_n1=True)
        if z2 < 0: return -1.0, z, n2, -1.0
        n2 += 1
        z2 = min(z2, q1l)
        top2 = min(q1h, 0.5 * (hi[0] - ql - q1l))
        if z2 >= top2: continue
        cert2 = union_np(*ii9_iv(np.asarray(B_DEC2), np.array(L + [z2]), np.array(H + [top2]), 5, z2, top2))
        for q2l, q2h in geom(z2, top2, ND2):
            un2 = math.log(q2h / q2l) - cov_log(cert2, q2l, q2h)
            if un2 <= 0: continue
            Rl, Rh = max(lo[0] - qh - q1h - q2h, q2l), hi[0] - ql - q1l - q2l
            if Rh < q2l - 1e-12: continue
            tot += un1 * un2 * net(Rl, max(Rh, Rl), q2l, [])
    return (-1.0 if blocked else tot), z, n2, tot


def rev2(lo, hi, vr, lw3o, lw3c, declog, stat, xq):
    """role reversal of the three-fold term on the alpha_3 cell: sum over the q-cells of min(product bound, Dec).
    xq: the program's uncertified measures of the q-cells.  Returns (value with the program's measures and
    conventions, value with the reference's own measures and the exact rules)"""
    top = 0.5 * hi[0]
    if vr >= top: return 0.0, 0.0
    certq = certified(B_REVQ, list(lo) + [vr], list(hi) + [top], 3, vr, top)
    cl = max(1 - hi[0] - hi[1] - hi[2], lo[2]); tot = totx = 0.0
    for ql, qh in geom(vr, top, NQ):
        un = max(math.log(qh / ql) - cov_log(certq, ql, qh), 0.0); mmo = lw3o * un
        hit = [q for q in xq if abs(q[0] / ql - 1) < 1e-12 and abs(q[1] / qh - 1) < 1e-12]
        if hit: mm = lw3c * hit[0][2]; _meas(stat, mmo, mm)
        else:
            mm = lw3c * un
            if mm > MDUST: stat["unmq"] += 1
        if mm <= MDUST and mmo <= 0: continue
        L, H = list(lo) + [ql], list(hi) + [qh]
        kl = max(lo[0] - qh, ql)
        ch_ = ded_cells(B_REVH, L, H, 4, hi[2], 0.5 * cl, GQ)
        ck_ = ded_cells(B_REVK, L, H, 4, qh, 0.5 * kl, GQ)
        J = 1 if hi[0] <= lo[0] * (1 + 1e-12) else 4
        best = besth = 0.0
        for j in range(J):
            a0 = lo[0] + j * (hi[0] - lo[0]) / J; a1 = hi[0] if j == J - 1 else lo[0] + (j + 1) * (hi[0] - lo[0]) / J
            c0, c1 = max(1 - a1 - hi[1] - hi[2], lo[2], cl), 1 - a0 - lo[1] - lo[2]
            k0, k1 = max(a0 - qh, ql, kl), a1 - ql
            if c1 < lo[2] - 1e-12 or k1 < ql - 1e-12: continue
            fh = a1 * net(c0, max(c1, c0), lo[2], ch_)
            best = max(best, fh * net(k0, max(k1, k0), ql, ck_)); besth = max(besth, fh)
        bx = best
        if best > 0 and besth > 0:
            dk, z, n2, dkx = dec_k(lo, hi, ql, qh)
            declog.append((ql, qh, best, besth, dk, z, n2))
            if dkx >= 0 and besth * dkx < best: bx = besth * dkx
            if dk >= 0 and besth * dk < best: best = besth * dk
            stat["nconv"] += dk != dkx
        tot += mm * best; totx += mmo * bx
    return tot, totx


I3 = [unit(3, i) for i in range(3)]
I2 = [unit(2, i) for i in range(2)]


def cell3(a1l, a1h, a2l, a2h, x, y, lw3o, lw3c, tol4, x4=(), xq=()):
    """bound of the alpha_3 cell [x, y] (Paper 1, Proposition 5.4, with Theorems 4.1 and 5.1); -1: no decomposition.
    lw3o, lw3c: uncertified logarithmic measure of the cell by the reference and by the program.
    Returns (value with the program's measures and conventions (C1)-(C4), breakdown[6], statistics, mid log, dec log,
    value with the reference's own measures and the exact rules)"""
    stat = {"n4": 0, "tie4": 0, "nconv": 0, "st": [], "sx": [], "capbad": 0, "unm4": 0, "unmq": 0, "dustbad": 0, "mcells": 0, "mviol": 0, "mless": 0}
    midlog, declog = [], []
    bd = [0.0] * 6
    if lw3c <= MDUST and lw3o <= 0: return 0.0, bd, stat, midlog, declog, 0.0
    lo, hi = [a1l, a2l, x], [a1h, a2h, y]
    best = bestx = BIG
    v3 = grouping(I3, lo, hi)
    if v3 >= 0: best, bd, bestx = four2(lo, hi, v3, lw3o, lw3c, tol4, stat, midlog, x4)
    vr = grouping(T_REV, lo, hi)
    if vr >= 0:
        rv, rvx = rev2(lo, hi, vr, lw3o, lw3c, declog, stat, xq)
        if rv < best: best = rv; bd = [0.0] * 6; bd[3] = rv
        bestx = min(bestx, rvx)
    elif best >= BIG:
        s13l, s13h = a1l + x, a1h + y
        if s13h >= 0.5 and a2h <= B0:                    # cross-hyperplane rule
            fw, _, fwx = four2(lo, hi, nu_inf(s13l, 0.5), lw3o, lw3c, tol4, stat, midlog, x4)
            rv, rvx = rev2(lo, hi, nu_inf(1.0 - s13h, 0.5), lw3o, lw3c, declog, stat, xq)
            best = max(fw, rv); bd = [0.0] * 6; bd[4] = best; bestx = max(fwx, rvx)
        else: return -1.0, bd, stat, midlog, declog, -1.0
    return best, bd, stat, midlog, declog, bestx


def box_setup(a1l, a1h, a2l, a2h):
    """level and range of alpha_3 on the box and the certified set of alpha_3 (four blocks: (II-9), (II-18), (II-C))"""
    lo, hi = [a1l, a2l], [a1h, a2h]
    if a1h > 0.5 or not a2h <= B0: return None
    v1 = grouping(I2, lo, hi)
    if v1 < 0: return None
    v1 = min(v1, a2l)
    top3 = min(a2h, 0.5 * (1 - a1l - a2l))
    if v1 >= top3: return v1, top3, []
    return v1, top3, certified(fwd_blocks(3), lo + [v1], hi + [top3], 2, v1, top3)


def _cell_job(job):
    b, x, y, lw3o, lw3c, tol4, x4, xq = job
    t = time.time()
    r = cell3(b[0], b[1], b[2], b[3], x, y, lw3o, lw3c, tol4, x4, xq)
    return r + (time.time() - t,)


def _setup_job(b): return box_setup(*b)


# ===================================================================================================== self-tests
def selftest(say):
    """the vectorised helpers against stop_independent.py (Paper 1) on random data"""
    rng = random.Random(SEED); ok = True
    # F
    us = np.array([rng.uniform(0.5, 20) for _ in range(2000)]); d = max(abs(Fv(us)[i] - SI.F(us[i])) for i in range(len(us)))
    ok &= d == 0.0
    # net against net_bound(left=True)
    w = 0.0
    for _ in range(300):
        al = rng.uniform(0.04, 0.15); rl = rng.uniform(al, 0.6); rh = rl + rng.uniform(0, 0.02)
        cells = sorted((rng.uniform(1e-4, 3e-3), rng.uniform(al, 0.5 * rl)) for _ in range(rng.randrange(0, 12)))
        a, b = net(rl, rh, al, cells), SI.net_bound(rl, rh, al, cells, left=True)
        w = max(w, abs(a - b) / max(b, 1e-9))
    ok &= w < 1e-12
    # (II-9) against ii9_general, forward blocks of 6, 7, 8 and the slot blocks
    n9 = bad9 = 0
    for _ in range(200):
        n = rng.choice((5, 6, 7)); blocks = fwd_blocks(n)
        lo = [rng.uniform(0.25, 0.45)] + sorted((rng.uniform(0.04, 0.12) for _ in range(n - 2)), reverse=True); hi = [x + rng.uniform(0, 0.004) for x in lo]
        t0 = lo[-1]; t1 = t0 + rng.uniform(0.005, 0.08)
        A = union_np(*ii9_iv(np.asarray(blocks), np.array(lo + [t0]), np.array(hi + [t1]), n - 1, t0, t1))
        Bv = SI.union(SI.ii9_general(blocks, lo + [t0], hi + [t1], n - 1, t0, t1))
        n9 += 1; bad9 += not (len(A) == len(Bv) and all(abs(p[0] - q[0]) < 1e-14 and abs(p[1] - q[1]) < 1e-14 for p, q in zip(A, Bv)))
    ok &= bad9 == 0
    # (II-18) against ii18 (four blocks alpha_1, alpha_2, g, R - g)
    n18 = bad18 = non18 = 0
    for _ in range(300):
        a1 = rng.uniform(0.38, 0.5); a2 = rng.uniform(0.1, 0.3); lo = [a1, a2, 0.0]; hi = [a1 + rng.uniform(0, 0.004), a2 + rng.uniform(0, 0.004), 0.0]
        t0 = rng.uniform(0.04, 0.2); t1 = t0 + rng.uniform(0.01, 0.1); lo[2], hi[2] = t0, t1
        A = union_np(*ii18_iv(np.asarray(SI.BLOCKS), np.array(lo), np.array(hi), 2, t0, t1)); Bv = SI.union(SI.ii18(lo, hi, t0, t1))
        n18 += 1; non18 += bool(Bv); bad18 += not (len(A) == len(Bv) and all(abs(p[0] - q[0]) < 1e-13 and abs(p[1] - q[1]) < 1e-13 for p, q in zip(A, Bv)))
    ok &= bad18 == 0 and non18 > 0
    # certified set, four blocks, against stop_independent.certified
    nc = badc = nonc = 0
    for _ in range(40):
        a1 = rng.uniform(0.1, 0.48); a2 = rng.uniform(0.05, min(a1, 0.25)); lo = [a1, a2]; hi = [a1 + 0.0024, a2 + 0.0019]
        t0 = hi[1]; t1 = 0.5 * max(1 - hi[0] - hi[1], lo[1])
        if t1 <= t0 * 1.01: continue
        A = certified(fwd_blocks(3), lo + [t0], hi + [t1], 2, t0, t1); Bv, _ = SI.certified(lo + [t0], hi + [t1], t0, t1)
        nc += 1; nonc += bool(Bv); badc += not (len(A) == len(Bv) and all(abs(p[0] - q[0]) < 1e-13 and abs(p[1] - q[1]) < 1e-13 for p, q in zip(A, Bv)))
    ok &= badc == 0 and nonc > 0
    # fstar4 and the reversal slots against fstar_inner / rev_slots (left = True)
    wf = 0.0
    for _ in range(25):
        lo = [rng.uniform(0.2, 0.4), rng.uniform(0.09, 0.14), rng.uniform(0.06, 0.09), rng.uniform(0.04, 0.06)]; hi = [x + rng.uniform(0.0005, 0.003) for x in lo]
        a, (b, _) = fstar4(lo, hi), SI.fstar_inner(lo, hi, left=True)
        wf = max(wf, abs(a - b) / max(b, 1e-9))
    ok &= wf < 1e-12
    xs = np.array([rng.uniform(0, 0.52) for _ in range(4000)] + [0.5 - k * WW for k in range(14)]); ys = xs + np.array([rng.choice((0.0, rng.uniform(0, 0.05))) for _ in range(len(xs))])
    okv = all(float(a) == nu_inf(float(x), float(y)) for a, x, y in zip(_nu_inf_v(xs, ys), xs, ys)); ok &= okv
    say("self-test of the vector form of the level inf nu on %d ranges (including the break points 1/2 - k w): %s" % (len(xs), "identical" if okv else "FAIL"))
    # Proposition C for fixed groups: compiled transcription against stop_independent.propC_groups / env_sum
    npc = badpc = truepc = 0; we = 0.0
    for it in range(3000):
        k = rng.choice((3, 3, 4, 5)); cutp = sorted(rng.uniform(0, 1) for _ in range(k - 1)); am = [b - a for a, b in zip([0.0] + cutp, cutp + [1.0])]
        if min(am) < 0.03: continue
        wd = [rng.choice((0.0, 0.002, 0.006)) for _ in range(k)]; am = [a - 0.5 * x for a, x in zip(am, wd)]; amx = [a + x for a, x in zip(am, wd)]
        r1, r2 = bool(_propC_groups(np.array(am), np.array(amx))), SI.propC_groups(am, amx)
        npc += 1; badpc += r1 != r2; truepc += r2
        s = rng.uniform(0, KAP); gx = [rng.randrange(1, 13) for _ in range(k)]
        for gm in (False, True): we = max(we, abs(_env_sum(np.array(am), np.array(amx), s, np.array(gx), gm) - SI.env_sum(am, amx, s, gx, gm)))
    ok &= badpc == 0 and truepc > 20 and npc - truepc > 20 and we < 1e-15
    say("self-test of the compiled transcription of Proposition C for fixed groups against stop_independent.py: %d random groupings (%d accepted, %d rejected), %d different verdicts; "
        "sup of the sum of psi (Lemma 5.1 of Paper 1), max difference %.1e: %s" % (npc, truepc, npc - truepc, badpc, we, "ok" if badpc == 0 and we < 1e-15 else "FAIL"))
    say("self-tests of the vectorised helpers against stop_independent.py (Paper 1, theta := 0.518): F at 2000 points, max difference %.1e; "
        "net bound (5.1)-(5.2), 300 cases, max rel. difference %.1e; (II-9) on 6-8 blocks, %d cases, %d different; (II-18), %d cases (%d non-empty), %d different; "
        "certified set of four blocks ((II-9), (II-18), Proposition C), %d cases (%d non-empty), %d different; four-fold stop, 25 cells, max rel. difference %.1e: %s"
        % (d, w, n9, bad9, n18, non18, bad18, nc, nonc, badc, wf, "ok" if ok else "FAIL"))
    return ok


# ===================================================================================================== driver
def read_run():
    ck = {}
    for ln in open(os.path.join(HERE, TAG + ".ckpt")).read().splitlines()[1:]:
        t = ln.split()
        if len(t) != 18 or t[-1] != "E": continue
        v = [float.fromhex(x) for x in t[3:10]]
        ck[tuple(v[0:4])] = dict(lev=int(t[1]), W=v[4], stop=v[5], dec=v[6], ncell=int(t[10]), bd=[float.fromhex(x) for x in t[11:17]])
    boxes = []
    for ln in open(os.path.join(HERE, TAG + ".dumpf")):
        f = ln.split(); b = tuple(float(x) for x in f[0:4]); c = ck[b]
        assert c["lev"] == int(f[5]) and c["dec"] == float(f[7]) and c["W"] == float(f[4]) and c["stop"] == float(f[6])
        boxes.append(dict(c, box=b, reg=f[13]))
    return boxes


def select(boxes):
    """24 boxes carried by dec(Q), drawn with a fixed seed among those with at most NCMAX alpha_3 cells, in strata:
    8 with a Mid part of at least 10% of dec(Q), 8 carried mainly (> 50%) by the role reversal (where Dec acts),
    4 with a cross-hyperplane part, 4 others; in the first two strata 3 + 3 + 2 from the regions A, C, D resp. C, D, A
    as far as available"""
    rng = random.Random(SEED)
    pool = [b for b in boxes if b["dec"] < b["stop"] and b["ncell"] <= NCMAX and b["dec"] >= DECMIN]
    chosen, seen = [], set()

    def take(cands, n, why):
        cands = [b for b in cands if b["box"] not in seen]
        for b in rng.sample(cands, min(n, len(cands))): seen.add(b["box"]); chosen.append(dict(b, why=why))
    mid = [b for b in pool if b["bd"][5] >= 0.1 * b["dec"]]
    rev = [b for b in pool if b["bd"][3] > 0.5 * b["dec"]]
    for reg, n in (("A", 3), ("C", 3), ("D", 2)): take([b for b in mid if b["reg"] == reg], n, "Mid")
    take(mid, 8 - sum(1 for b in chosen if b["why"] == "Mid"), "Mid")
    for reg, n in (("A", 3), ("D", 3), ("C", 2)): take([b for b in rev if b["reg"] == reg], n, "Dec")
    take(rev, 8 - sum(1 for b in chosen if b["why"] == "Dec"), "Dec")
    take([b for b in pool if b["bd"][4] > 0], 4, "cross")
    take(pool, 24 - len(chosen), "other")
    if XTOP:
        top = sorted((b for b in boxes if b["dec"] < b["stop"] and b["box"] not in seen), key=lambda b: -b["W"] * b["dec"])
        for b in top[:XTOP]: seen.add(b["box"]); chosen.append(dict(b, why="top"))
    return chosen, len(pool), sum(1 for b in boxes if b["dec"] < b["stop"])


def hexs(s): return float.fromhex(s)


LO_REL, HI_REL = -1e-6, 1e-7     # relative band ref/dr - 1 (used by band/band2 in main() and by the Mid diagnostics)


def _mid_hit(cl, x4_, y4_, l5, h5):
    """the program's XMID line for the alpha_5 cell (x4_, y4_, l5, h5) of the alpha_3 cell cl, or None"""
    for m in cl["mid"]:
        if abs(m[1] / x4_ - 1) < 1e-12 and abs(m[2] / y4_ - 1) < 1e-12 and abs(m[3] / l5 - 1) < 1e-12 and abs(m[4] / h5 - 1) < 1e-12: return m
    return None


CONS_ABS = 2e-9  # 2026-12-19: a Mid cell with value below SMALL on which the program exceeds the reference by at most this is accepted
                 # and counted separately (one-sided: the program is the larger; a program value below the reference is never accepted here)


def _mid_out(ref, dr):
    """a Mid comparison outside the tolerance of band2: relative band missed and |ref - dr| > ADUST"""
    r = ref / dr - 1
    return not (LO_REL <= r <= HI_REL) and abs(r) * dr > ADUST


def _mid_cons(ref, dr):
    """outside band2, but a small cell on which the program is above the reference by at most CONS_ABS"""
    return _mid_out(ref, dr) and dr < SMALL and dr > ref and dr - ref <= CONS_ABS


def _mid_bad(ref, dr): return _mid_out(ref, dr) and not _mid_cons(ref, dr)


def _mid_fmt(n, cl, x4_, y4_, l5, h5, ref, dr):
    d = dr - ref
    return ("box %2d  alpha_3 [%.9f, %.9f]  alpha_4 [%.9f, %.9f]  alpha_5 [%.9f, %.9f]  ref %.12e  dr %.12e  dr - ref %+.3e  dr/ref - 1 %+.3e  %s"
            % (n, cl["x"], cl["y"], x4_, y4_, l5, h5, ref, dr, d, dr / ref - 1 if ref > 0 else INF,
               "dr > ref (conservative)" if d > 0 else ("dr < ref (POSSIBLE UNDERESTIMATE)" if d < 0 else "equal")))


def main():
    # 2026-12-18: XCHK_WORKERS overrides the number of processes; XCHK_LOGTAG is appended to the log name, and an existing log is never overwritten
    procs = int(os.environ.get("XCHK_WORKERS") or (sys.argv[1] if len(sys.argv) > 1 else 12))
    t0 = time.time(); L = []; ok = True
    pilot = sys.argv[2] if len(sys.argv) > 2 else ""          # development aid: indices of the sample to run
    logf = os.path.join(HERE, "crosscheck_inner_v2" + ("_drl" if NAME.endswith("_drl") else "_drm" if NAME.endswith("_drm") else "_drx" if NAME.endswith("_drx") else "") + ("_top%d" % XTOP if XTOP else "") + ("_pilot" if pilot else "")
                        + os.environ.get("XCHK_LOGTAG", "") + ".log")
    if os.path.exists(logf): sys.exit("log %s exists; set XCHK_LOGTAG to write a new one" % logf)
    livef = logf[:-4] + "_mid_live.txt"                       # out-of-tolerance Mid cells, written as the cells are finished
    open(livef, "w", encoding="utf8").write("Mid cells outside the tolerance of (Mid) (relative band [%g, %g] missed and |ref - dr| > %g), in the order the cells finish\n" % (LO_REL, HI_REL, ADUST))

    def say(s=""):
        L.append(s); print(s, flush=True)
        open(logf, "w", encoding="utf8").write("\n".join(L) + "\n")
    say("crosscheck_inner_v2.py  started %s  (%d processes); command: python crosscheck_inner_v2.py %d" % (time.strftime("%Y-%m-%dT%H:%M:%S"), procs, procs))
    say("inner cells of dec(Q), theta = 0.518: directed program (copy with an inner-cell mode and three print statements, single thread) against a second implementation in Python")
    ok &= selftest(say)
    added = build()
    say("C++ copy xcheck_inner_v2_%s.cpp: %d lines inserted into %s.cpp, nothing else changed; arguments of the run (threads=1, no dump/ckpt)" % (NAME, added, NAME))
    for fn in ("../" + NAME + ".cpp", "../ia_core.h", "xcheck_inner_v2_" + NAME + ".cpp", "D_0.5180_dr.bin", TAG + ".dumpf", TAG + ".ckpt",
               "crosscheck_inner_v2.py", "verify_0.5180.py", os.path.join(V.REL, "stop_independent.py")):
        p = os.path.join(HERE, fn); say("  sha256 %s  %9d  %s" % (sha(p), os.path.getsize(p), fn))
    boxes = read_run()
    sel, npool, ndec = select(boxes)
    if pilot: sel = [sel[int(i)] for i in pilot.split(",")]; say("PILOT RUN on the boxes %s of the sample only (log crosscheck_inner_v2_pilot.log)" % pilot)
    say("sample: %d boxes drawn with seed %d among the %d boxes carried by dec(Q) which have at most %d cells of alpha_3 and dec(Q) >= %g (of %d boxes carried by dec(Q)); strata: %s; regions: %s; levels: %s"
        % (len(sel), SEED, npool, NCMAX, DECMIN, ndec, ", ".join("%d %s" % (sum(1 for b in sel if b["why"] == w), w) for w in ("Mid", "Dec", "cross", "other", "top")),
           ", ".join("%d %s" % (sum(1 for b in sel if b["reg"] == r), r) for r in sorted(set(b["reg"] for b in sel))),
           [sum(1 for b in sel if b["lev"] == k) for k in range(3)]))
    with open(os.path.join(HERE, "xcheck_inner_v2.tmp"), "w") as fp:
        for n, b in enumerate(sel): fp.write("%d %r %r %r %r %r %d\n" % ((n,) + b["box"] + (b["W"], b["lev"])))
    t1 = time.time()
    outf = os.path.join(HERE, "xcheck_inner_v2_" + NAME + ".out")
    with open(outf, "w") as fo:
        subprocess.run([os.path.join(HERE, "xcheck_inner_v2_" + NAME + ".exe")] + ARGS + ["threads=1", "inner=xcheck_inner_v2.tmp"], cwd=HERE, stdout=fo, stderr=subprocess.PIPE, text=True, check=True)
    tc = time.time() - t1
    # ---- parse: the lines XL3, X4, XMID, XQC, XDK of an alpha_3 cell precede its line XC3
    C = [dict(cells=[]) for _ in sel]; cur = None; x4, xm, xd, xq, l3 = [], [], [], [], None; nline = [0, 0, 0, 0]
    with open(outf) as fo:
        for ln in fo:
            p = ln.split()
            if p[0] == "X4": x4.append((hexs(p[1]), hexs(p[2]), int(p[3]), hexs(p[4]), hexs(p[5]), hexs(p[6]), hexs(p[7]), tuple(int(q, 16) for q in p[8:18]))); nline[0] += 1
            elif p[0] == "XMID": xm.append(tuple(hexs(q) for q in p[1:8])); nline[1] += 1
            elif p[0] == "XDK": xd.append(tuple(hexs(q) for q in p[1:7])); nline[2] += 1
            elif p[0] == "XQC": xq.append(tuple(hexs(q) for q in p[1:4])); nline[3] += 1
            elif p[0] == "XL3": l3 = hexs(p[1])
            elif p[0] == "XC3":
                cur["cells"].append(dict(x=hexs(p[1]), y=hexs(p[2]), d=int(p[3]), split=int(p[4]), c=hexs(p[5]), bd=[0.0] + [hexs(q) for q in p[6:11]], x4=x4, mid=xm, dk=xd, xq=xq, lw3=l3))
                x4, xm, xd, xq, l3 = [], [], [], [], None
            elif p[0] == "XBOX": cur = C[int(p[1])]; cur["tol3"] = hexs(p[6]); cur["boxc"] = tuple(hexs(x) for x in p[2:6])
            elif p[0] == "XQ": cur["q"] = dict(stop=hexs(p[2]), dec=hexs(p[3]), ncell=int(p[4]), bd=[hexs(q) for q in p[5:11]], fp=int(p[11]))
    outsha, outsize = sha(outf), os.path.getsize(outf)
    os.remove(outf)
    # ---- the copy reproduces the run bit for bit
    same = all(c["boxc"] == b["box"] and c["q"]["dec"] == b["dec"] and c["q"]["stop"] == b["stop"] and c["q"]["ncell"] == b["ncell"] == len(c["cells"])
               and c["q"]["bd"] == b["bd"] and c["q"]["fp"] == 1 for c, b in zip(C, sel))
    ok &= same
    say("C++ copy on the %d boxes (%.0f s, one thread): stop(Q), dec(Q), the number of alpha_3 cells and the six entries of the breakdown are %s the records of the run (checkpoint, hexadecimal); "
        "its output: %d alpha_3 cells, %d alpha_4 cells, %d alpha_5 cells treated by Mid, %d q-cells of reversals, Dec tried on %d (%d bytes, sha256 %s; not kept, it is reproduced by this script)"
        % (len(sel), tc, "bit for bit" if same else "NOT", sum(len(c["cells"]) for c in C), nline[0], nline[1], nline[3], nline[2], outsize, outsha))
    # ---- Python: set-up of the boxes, then every alpha_3 cell
    with Pool(procs) as pool:
        setups = pool.map(_setup_job, [b["box"] for b in sel], chunksize=1)
        jobs, where = [], []
        mp.mp.dps = 50
        for n, (b, c, su) in enumerate(zip(sel, C, setups)):
            if su is None: continue
            v1, top3, cert3 = su
            for k, cl in enumerate(c["cells"]):
                lw = float(mp.log(mp.mpf(cl["y"]) / mp.mpf(cl["x"])) - sum(mp.log(mp.mpf(min(cl["y"], q)) / mp.mpf(max(cl["x"], p))) for p, q in cert3 if min(cl["y"], q) > max(cl["x"], p)))
                cl["lw3o"] = max(lw, 0.0)
                jobs.append((b["box"], cl["x"], cl["y"], cl["lw3o"], cl["lw3"], 0.25 * c["tol3"], cl["x4"], cl["xq"])); where.append((n, k))
        order = sorted(range(len(jobs)), key=lambda i: -len(jobs[i][6]))                 # most expensive cells first
        say("Python: %d cells of alpha_3 to evaluate (set-up of the boxes %.0f s)" % (len(jobs), time.time() - t1 - tc))
        res = [None] * len(jobs); done = 0; t2 = time.time()
        for i, r in pool.imap_unordered(_indexed, [(i, jobs[i]) for i in order], chunksize=1):
            res[i] = r; done += 1
            n_, k_ = where[i]; cl_ = C[n_]["cells"][k_]; live = []
            for (x4_, y4_, l5, h5, mv, capped) in r[3]:
                m = _mid_hit(cl_, x4_, y4_, l5, h5)
                if m is None or mv < 0 or m[6] < 0 or m[6] >= m[5] or m[6] <= DUST: continue
                if _mid_bad(mv, m[6]): live.append(_mid_fmt(n_, cl_, x4_, y4_, l5, h5, mv, m[6]))
            if live: open(livef, "a", encoding="utf8").write("\n".join(live) + "\n")
            if done % 200 == 0: print("  ... %d / %d cells, %.0f s" % (done, len(jobs), time.time() - t2), flush=True)
    tp = time.time() - t2
    # ---- comparison
    say("")
    say("Two reference values are formed for every cell and every box.  'ref' follows four conventions of the directed program, each of which makes the program's bound larger, never smaller;")
    say("'exact' is the reference with its own measures and the rules as stated in the paper.  ref must agree with the program; exact must not exceed it.")
    say("  (C1) a cell of alpha_5 which lies in G entirely has uncertified measure 0; the program rounds this measure up (to about 1e-15) and still requires a forward grouping or Mid on the cell,")
    say("       otherwise it stops the four-fold cell.  (C2) the same for a cell of q' in Dec: the program still requires the five-block grouping, otherwise it does not use Dec on the q-cell.")
    say("  (C3) forward expansion, deduction of the seventh block: in the last of the 16 cells of alpha_6 of a band the upper end of the range of g equals R^-/2 exactly; with R^- rounded down the")
    say("       program's test g_top <= R^-/2 may fail by one unit in the last place, and then no deduction is made in that cell.  The decision is read from the copy (one bit per band).")
    say("  (C4) uncertified measures of the cells of alpha_3 (four blocks), alpha_4 and q (five blocks): the program tries (II-18) only for the assignments and alternatives which hold at one of six")
    say("       sample points of the range (a pre-filter: it affects what is tried, never what is accepted) and rounds measures outwards; the reference takes all assignments and alternatives.")
    say("       ref uses the program's measures (printed by the copy); it is checked below, cell by cell, that the reference's own uncertified measure never exceeds the program's.")
    say("")
    say("columns: box (alpha_1, alpha_2 ranges), region, level, stratum; dec_dr(Q) of the run; dec_ref(Q); ref/dr - 1; exact/dr - 1; cells of alpha_3 (leaves / all);")
    say("         largest |ref/dr - 1| over the cells with value > 1e-9 tol_3; breakdown ref/dr - 1 for: four-fold F*, six-fold branch, of which Mid, role reversal, cross-hyperplane ('-': both zero)")
    R = dict(rel=[], relx=[], cellrel=[], mid=[], midbad=[], midcons=[], dk=[], st=[], sx=[])
    tot = dict(nleaf=0, ncell=0, tie3=0, tie4=0, treebad=0, tilebad=0, nmid=0, nmid_none=0, ndk=0, ndk_avail=0, ndk_win=0, ndk_cap=0, unm_mid=0, unm_dk=0, unm4=0, unmq=0, capbad=0, availbad=0,
               secs=0.0, nconv=0, n4=0, nodec=0, win_c=0, dustbad=0, dkdust=0, mid_after_cap=0, dk_cap_unavail=0, mcells=0, mviol=0, mless=0, m3viol=0, m3less=0, xabove=0)
    byres = {}
    for i, (n, k) in enumerate(where): byres.setdefault(n, {})[k] = res[i]
    per_box = []
    for n, (b, c, su) in enumerate(zip(sel, C, setups)):
        if su is None: ok = False; say("box %d: the Python code finds no grouping of {p1, p2} (FAIL)" % n); continue
        v1, top3, cert3 = su; cells = c["cells"]; rr = byres[n]
        leaves = sorted((cl for cl in cells if not cl["split"]), key=lambda q: q["x"])
        # 2026-12-22: for the run drm the program's level may be LOWER than the level of this reference (which is computed in
        # ordinary floating point from the double nearest to theta, for the computed range) by up to 2 * LV_PAD + 2 (theta^ - theta_-) + rounding < 9e-15: the range of |M| is
        # enlarged by LV_PAD = 4e-15 at each end before the level is computed (make_v2_drm_cpp.py).  One-sided allowance.
        lvshift = 9e-15 if NAME.endswith(("_drm", "_drx")) else 0.0
        tile = (leaves[0]["x"] <= v1 * (1 + 1e-13) and leaves[0]["x"] >= v1 * (1 - 1e-13) - lvshift
                and abs(leaves[-1]["y"] / top3 - 1) < 1e-13 and all(p["y"] == q["x"] for p, q in zip(leaves, leaves[1:])))
        if abs(leaves[0]["x"] / v1 - 1) >= 1e-13:
            say("box %d: first cell of alpha_3 starts at %r, level of the reference %r: program - reference = %.3e (relative %.2e)%s"
                % (n, leaves[0]["x"], v1, leaves[0]["x"] - v1, leaves[0]["x"] / v1 - 1, "; within the allowance %.1e for the enlarged range of |M|" % lvshift if tile else ""))
        tot["tilebad"] += not tile
        dref = mp.mpf(0); dex = mp.mpf(0); bdr = [mp.mpf(0)] * 6; crel = 0.0; nleaf = 0
        for k, cl in enumerate(cells):
            val, bd, stat, midlog, declog, valx, secs = rr[k]
            tot["secs"] += secs
            for key in ("tie4", "nconv", "unm4", "unmq", "capbad", "n4", "dustbad", "mcells", "mviol", "mless"): tot[key] += stat[key]
            tot["nodec"] += val < 0
            tot["m3viol"] += cl["lw3o"] > cl["lw3"] * (1 + 1e-9) + 1e-15; tot["m3less"] += cl["lw3o"] < cl["lw3"] * (1 - 1e-9) - 1e-15
            tot["xabove"] += valx > val * (1 + 1e-9) + 1e-15
            R["st"] += stat["st"]; R["sx"] += stat["sx"]
            tie = abs(val - c["tol3"]) < 1e-6 * c["tol3"]; tot["tie3"] += tie
            split = int(val > c["tol3"] and cl["d"] < MAX3)
            if split != cl["split"] and not tie: tot["treebad"] += 1
            if cl["c"] > 1e-9 * c["tol3"] or val > 1e-9 * c["tol3"]:
                q = val / cl["c"] - 1 if cl["c"] > 0 else INF
                crel = max(crel, abs(q)); R["cellrel"].append(q)
            if not cl["split"]:
                nleaf += 1; dref += mp.mpf(val); dex += mp.mpf(valx); bdr = [p + mp.mpf(q) for p, q in zip(bdr, bd)]
            for (x4_, y4_, l5, h5, mv, capped) in midlog:
                tot["nmid"] += 1; tot["nmid_none"] += mv < 0
                hit = _mid_hit(cl, x4_, y4_, l5, h5)
                if hit is None: tot["unm_mid"] += not capped; tot["mid_after_cap"] += capped; continue      # after its cap the program does not reach the cell
                capm, mvc = hit[5], hit[6]
                if mvc < 0 or mv < 0: tot["availbad"] += (mvc < 0) != (mv < 0); continue
                if mvc >= capm: tot["capbad"] += not mv >= capm * (1 - 1e-6); continue          # early exit of mid5: only mv >= cap is known
                if mvc > DUST:
                    R["mid"].append((mv / mvc - 1, mvc))
                    if _mid_bad(mv, mvc): R["midbad"].append((n, cl, x4_, y4_, l5, h5, mv, mvc))
                    elif _mid_cons(mv, mvc): R["midcons"].append((n, cl, x4_, y4_, l5, h5, mv, mvc))
                else: tot["dustbad"] += not mv <= mvc + DUST
            for (ql, qh, best, besth, dk, z, n2) in declog:
                tot["ndk"] += 1; tot["ndk_avail"] += dk >= 0; tot["ndk_win"] += dk >= 0 and besth * dk < best
                hit = [q for q in cl["dk"] if abs(q[1] / ql - 1) < 1e-12 and abs(q[2] / qh - 1) < 1e-12]
                if not hit: tot["unm_dk"] += 1; continue
                bc, bhc, dkc = hit[0][3], hit[0][4], hit[0][5]
                if dkc < 0 and dk >= 0: tot["availbad"] += 1; continue
                if dk < 0 and dkc >= 0:
                    # the program leaves dec_k at its cap as soon as the partial sum reaches it, possibly before the q'-cell on which (D2) fails
                    if dkc >= bc / bhc: tot["dk_cap_unavail"] += 1
                    else: tot["availbad"] += 1
                    continue
                if dk < 0: continue
                if dkc >= bc / bhc: tot["ndk_cap"] += 1; tot["capbad"] += not dk >= (bc / bhc) * (1 - 1e-6); continue      # early exit of dec_k at its cap
                tot["win_c"] += 1
                if dkc > DUST: R["dk"].append((dk / dkc - 1, best / bc - 1, besth / bhc - 1, dkc))
                else: tot["dustbad"] += not dk <= dkc + DUST; tot["dkdust"] += 1
        dref = float(dref); dex = float(dex); bdr = [float(v) for v in bdr]
        rel = dref / b["dec"] - 1; relx = dex / b["dec"] - 1; R["rel"].append(rel); R["relx"].append(relx)
        tot["nleaf"] += nleaf; tot["ncell"] += len(cells)

        def rr_(p, q): return "-" if p == 0 and q == 0 else ("%+.1e" % (p / q - 1) if q > 0 else "inf")
        per_box.append((b, dref, rel, bdr, crel, dex))
        say("box %2d [%.6f,%.6f]x[%.6f,%.6f] %s lev %d %-5s  dec_dr %.12f  dec_ref %.12f  %+.2e  exact %+.2e  cells %4d /%4d  max cell %.1e  F4 %s  six %s  Mid %s  rev %s  cross %s%s"
            % (n, b["box"][0], b["box"][1], b["box"][2], b["box"][3], b["reg"], b["lev"], b["why"], b["dec"], dref, rel, relx, nleaf, len(cells), crel,
               rr_(bdr[1], b["bd"][1]), rr_(bdr[2], b["bd"][2]), rr_(bdr[5], b["bd"][5]), rr_(bdr[3], b["bd"][3]), rr_(bdr[4], b["bd"][4]), "" if tile else "  TILING FAILS"))
    say("")
    LO, HI = LO_REL, HI_REL

    def band(v): return bool(v) and all(LO <= r <= HI for r in v)

    def band2(v):
        """pairs (ref/dr - 1, dr): the relative band, or |ref - dr| <= ADUST (a sum of cells which lie in G entirely, to
        which the program gives measures of about 1e-15, is of this size)"""
        return bool(v) and all(LO <= r <= HI or abs(r) * d <= ADUST for r, d in v)

    def rng2(v):
        big = [r for r, d in v if d >= SMALL]; sm = [abs(r) * d for r, d in v if d < SMALL]
        return (len(big), mn(big), mx(big), len(sm), max(sm, default=0.0))

    def mn(v): return min(v) if v else 0.0

    def mx(v): return max(v) if v else 0.0
    nmidbox = sum(1 for t in per_box if t[3][5] > 0); ncross = sum(1 for t in per_box if t[3][4] > 0); nrev = sum(1 for t in per_box if t[3][3] > 0)
    okrel = len(per_box) == len(sel) and band(R["rel"]) and all(r <= HI for r in R["relx"]) and tot["xabove"] == 0; ok &= okrel
    say("(Q) dec_ref(Q) / dec_dr(Q) - 1 over the %d boxes: in [%+.2e, %+.2e]; required: not above +1e-7 (the directed program is not below the reference, up to the rounding of the reference, "
        "which is not rounded outwards) and not below -1e-6 (the two implementations agree): %s" % (len(R["rel"]), mn(R["rel"]), mx(R["rel"]), "ok" if okrel else "FAIL"))
    say("    exact / dec_dr - 1 (own measures, exact rules; same cells of alpha_3): in [%+.2e, %+.2e]; cells of alpha_3 in which exact exceeds ref: %d; the conventions (C1)-(C4) cost the program at most %.2f%% on a box of the sample"
        % (mn(R["relx"]), mx(R["relx"]), tot["xabove"], -100 * mn(R["relx"])))
    say("    sums over the sample: dec_dr %.12f, dec_ref %.12f, exact %.12f; weighted by W(Q): %.9f, %.9f, %.9f; boxes with a Mid part %d, with a reversal part %d, with a cross-hyperplane part %d"
        % (sum(t[0]["dec"] for t in per_box), sum(t[1] for t in per_box), sum(t[5] for t in per_box), sum(t[0]["W"] * t[0]["dec"] for t in per_box), sum(t[0]["W"] * t[1] for t in per_box),
           sum(t[0]["W"] * t[5] for t in per_box), nmidbox, nrev, ncross))
    cr = R["cellrel"]; okc = band(cr) and tot["nodec"] == 0; ok &= okc
    say("(C3) cells of alpha_3: %d evaluated (%d leaves, %d bisected by the program); value ref/dr - 1 over the %d cells above 1e-9 tol_3: in [%+.2e, %+.2e]: %s; the leaves tile [level, top] of every box "
        "(end points against the Python level and range within 1e-13): %s; the program's bisection rule applied to the Python values reproduces its tree: %s (%d cells within 1e-6 of the threshold, not counted)"
        % (tot["ncell"], tot["nleaf"], tot["ncell"] - tot["nleaf"], len(cr), mn(cr), mx(cr), "ok" if okc else "FAIL", "ok" if not tot["tilebad"] else "FAIL (%d boxes)" % tot["tilebad"],
           "ok" if not tot["treebad"] else "FAIL (%d cells)" % tot["treebad"], tot["tie3"]))
    ok &= not tot["tilebad"] and not tot["treebad"]
    okme = tot["mviol"] == 0 and tot["m3viol"] == 0 and tot["unm4"] == 0 and tot["unmq"] == 0; ok &= okme
    say("(M) uncertified measures (C4): cells of alpha_3: the reference's measure exceeds the program's in %d cells, is smaller in %d of %d; cells of alpha_4 and of q (%d compared): exceeds in %d, smaller in %d; "
        "cells of the Python tree not found among the program's cells: %d (alpha_4), %d (q): %s"
        % (tot["m3viol"], tot["m3less"], tot["ncell"], tot["mcells"], tot["mviol"], tot["mless"], tot["unm4"], tot["unmq"], "ok" if okme else "FAIL"))
    ok4 = band(R["st"]) and band2(R["sx"]); ok &= ok4
    say("(Q4) cells of alpha_4 (formed by the Python code, with its own bisections; %d leaves, %d within 1e-6 of the bisection threshold): four-fold stop F*(1 - s_4, alpha_4; G^0), ref/dr - 1 on %d cells: in [%+.2e, %+.2e]; "
        "forward expansion (six-fold stops and Mid) on the cells where the program did not stop at its cap: ref/dr - 1 on the %d cells with value >= %g: in [%+.2e, %+.2e]; |ref - dr| on the %d cells with smaller value: at most %.1e: %s; "
        "uses of (C1)-(C3) which change a value: %d"
        % ((tot["n4"], tot["tie4"], len(R["st"]), mn(R["st"]), mx(R["st"])) + (lambda t: (t[0], SMALL, t[1], t[2], t[3], t[4]))(rng2(R["sx"])) + ("ok" if ok4 else "FAIL", tot["nconv"])))
    mr = R["mid"]; okm = bool(mr) and not R["midbad"] and tot["unm_mid"] == 0; ok &= okm      # band2, with the one-sided exception CONS_ABS (listed below)
    say("(Mid) cells of alpha_5 without a forward grouping, treated by Theorem 4.1 (c): %d in the Python tree (on %d of them the five blocks {h, p2, ..., p5} have no grouping either, and the four-fold term is stopped), "
        "%d lie in four-fold cells which the program left at its cap before reaching them, %d others not matched with a line of the program; value of the reversed five-fold term, "
        "on the cells where the program did not stop at its cap: ref/dr - 1 on the %d cells with value >= %g: in [%+.2e, %+.2e]; |ref - dr| on the %d cells with smaller value: at most %.1e: %s"
        % ((tot["nmid"], tot["nmid_none"], tot["mid_after_cap"], tot["unm_mid"]) + (lambda t: (t[0], SMALL, t[1], t[2], t[3], t[4]))(rng2(mr)) + ("ok" if okm else "FAIL",)))
    mc = R["midcons"]
    say("    cells with value below %g which miss the relative band and have |ref - dr| > %g, accepted because the program is ABOVE the reference by at most %g (one-sided; decided 2026-12-19, "
        "see crosscheck_inner_v2_drl_top13_v2.log): %d; of these the reference is exactly 0 on %d; largest dr - ref %.3e%s"
        % (SMALL, ADUST, CONS_ABS, len(mc), sum(1 for t in mc if t[6] == 0), max((t[7] - t[6] for t in mc), default=0.0), ":" if mc else ""))
    for t in sorted(mc, key=lambda t: -(t[7] - t[6]))[:25]: say("      " + _mid_fmt(*t))
    mb = R["midbad"]
    if mb:
        nup = sum(1 for t in mb if t[7] > t[6]); ndn = sum(1 for t in mb if t[7] < t[6])
        say("    Mid cells outside the tolerance: %d (dr > ref, conservative: %d; dr < ref, possible underestimate: %d); the %d largest by |dr - ref|:"
            % (len(mb), nup, ndn, min(25, len(mb))))
        for t in sorted(mb, key=lambda t: -abs(t[7] - t[6]))[:25]: say("      " + _mid_fmt(*t))
    dr_ = [(t[0], t[3]) for t in R["dk"]]; okd = band2(dr_) and tot["unm_dk"] == 0
    okp = all(abs(t[1]) <= 1e-6 and abs(t[2]) <= 1e-6 for t in R["dk"]); ok &= okd and okp
    say("(Dec) q-cells of reversed three-fold terms on which Theorem 5.1 is tried: %d in the Python tree (hypotheses (D1), (D2) hold on %d; Dec smaller than the product bound (5.1) on %d), %d not matched with a line "
        "of the program; on %d further cells the program left dec_k at its cap before reaching the q'-cell on which (D2) fails (Dec is not used there by either); double integral of (5.2) on the cells where the program "
        "did not stop at its cap: ref/dr - 1 on the %d cells with value >= %g: in [%+.2e, %+.2e]; |ref - dr| on the %d cells with smaller value: at most %.1e: %s; product bound and h-factor on the same cells: "
        "largest |ref/dr - 1| %.1e, %.1e: %s"
        % ((tot["ndk"], tot["ndk_avail"], tot["ndk_win"], tot["unm_dk"], tot["dk_cap_unavail"]) + (lambda t: (t[0], SMALL, t[1], t[2], t[3], t[4]))(rng2(dr_)) + ("ok" if okd else "FAIL",
           max((abs(t[1]) for t in R["dk"]), default=0), max((abs(t[2]) for t in R["dk"]), default=0), "ok" if okp else "FAIL")))
    okl = tot["availbad"] == 0 and tot["capbad"] == 0 and tot["dustbad"] == 0; ok &= okl
    say("(L) admissibility: cells on which the two implementations disagree whether Mid or Dec is available (groupings of five blocks; (D1), (D2) with D0 excluded when h~ is in N1): %d; "
        "cells where the program stopped at its cap and the Python value is below the cap: %d; cells where the program's value is below %g (compared in absolute terms) and the Python value exceeds it by more than %g: %d: %s"
        % (tot["availbad"], tot["capbad"], DUST, DUST, tot["dustbad"], "ok" if okl else "FAIL"))
    okn = bool(pilot) or (nmidbox >= 8 and ncross >= 1 and sum(1 for b in sel if b["why"] == "Dec") >= 8 and tot["ndk_win"] > 0 and len(sel) == 24 + XTOP); ok &= okn
    say("(N) coverage of the sample: %d boxes, %d with Mid cells (>= 8 required), %d of the stratum Dec (>= 8), %d with cross-hyperplane cells (>= 1): %s"
        % (len(sel), nmidbox, sum(1 for b in sel if b["why"] == "Dec"), ncross, "ok" if okn else "FAIL"))
    say("NOT covered: the Proposition D table is read, not recomputed; the reference is not rounded outwards (it is a check of the algorithm, not a second certificate); the cells of alpha_3, the measures of (C4) and the bit "
        "of (C3) are taken from the program; the sample is %d of the %d boxes carried by dec(Q) (contribution %.5f of 0.62673 to the total), drawn among the boxes with at most %d cells of alpha_3 and dec(Q) >= %g."
        % (len(sel), ndec, sum(b["W"] * b["dec"] for b in sel), NCMAX, DECMIN))
    say("RESULT: %s   [C++ %.0f s; Python %.0f s wall, %.0f s in the cells; total %.0f s]" % ("all checks passed" if ok else "FAILURES (see above)", tc, tp, tot["secs"], time.time() - t0))
    return ok


def _indexed(t): return t[0], _cell_job(t[1])


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "selftest": sys.exit(0 if selftest(print) else 1)
    sys.exit(0 if main() else 1)
