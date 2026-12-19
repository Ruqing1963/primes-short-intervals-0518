"""stop_independent.py -- a second implementation, in pure Python, of the bound stop(Q) for the stopping operator
F*(1 - alpha_1 - alpha_2, alpha_2; G^0) on an outer box Q, written from the formulas of the paper:

  Definition 2.14  (II-9), (II-18), (II-C)           -> certified set I(B) of the variable g      (Section 5.1)
  Proposition 2.7, Lemma 5.1 and the marching in s   -> Proposition C on a box                    (Section 5.3)
  (5.1), (5.2)                                       -> main term and deduction: 4 slices of alpha_2, 16 pieces of
                                                        R, 128 geometric cells of g               (Section 5.2)
  Section 4.6                                        -> the margin EM = 4e-5 in every test

It shares no code with the C++ programs and uses its own table of F(u) = u omega(u).  It works in ordinary floating
point (no directed rounding): it is a check of the algorithm, not a second certificate.  Where the C++ program makes
a choice among alternatives (which alternative of a maximum in (II-18) is solved for), this implementation takes the
union over all alternatives, so its certified set can only be larger and its bound only smaller.
imported by crosscheck_boxes.py

Second part (functions after stop_bound, used by crosscheck_inner.py): the same operator on inner cells,
  fstar_inner(lo, hi)        F*(1 - s_n, alpha_n; G^0) on a box of (alpha_1..alpha_n); for n = 4 the deduction has
                             six blocks and uses (II-9) only (Definition 2.14: (II-18), (II-C) need r <= 5)
  rev_slots(lo, hi, ql, qh)  the two slot bounds F*(c, alpha_3; G_h^0), F*(alpha_1 - |q|, |q|; G_k^0) of (4.5) and
                             alpha_1^+ times their product, on each of the four slices of alpha_1 (Section 5.2)
  propD_lp(...), propD_point(...)   Proposition D (Proposition 2.9): the polyhedron of Section 2.5 with the
                             right-hand sides of Lemma 5.2 on a cube, or the exact ones at a point, and the maximum
                             of sum y_i over it, solved exactly in rational arithmetic (simplex on the dual, optimality
                             proved by a primal point of the same value)
"""
import math
from fractions import Fraction
from itertools import permutations, product

TH = 0.52
KAP = 1 - TH
WW = 2 * TH - 1
GAM = max(min(4 * TH - 2, ((8 * g - 4) * TH - (4 * g - 3)) / (4 * g - 1), (24 * g * TH - (12 * g + 1)) / (4 * g - 1)) for g in range(1, 41))
EM = 4e-5
CC = 1e-4 + EM          # c and delta of Proposition C
GMAX, K0 = 12, 40
BLOCKS = [(1.0, 0.0, 0.0, 0.0), (0.0, 1.0, 0.0, 0.0), (0.0, 0.0, 1.0, 0.0), (-1.0, -1.0, -1.0, 1.0)]   # alpha_1, alpha_2, g, R - g

# ---- own table of F(u) = u omega(u): F = 1 on [1, 2], F'(u) = F(u - 1)/(u - 1); trapezoid rule, h = 2^-12
_H = 1.0 / 4096
_FT = [1.0] * (25 * 4096 + 1)
for _k in range(4096, len(_FT) - 1):
    _FT[_k + 1] = _FT[_k] + 0.5 * _H * (_FT[_k - 4096] / (_k * _H) + _FT[_k + 1 - 4096] / ((_k + 1) * _H))


def F(u):
    if u < 1.0: return 0.0
    x = (u - 1.0) / _H; j = min(int(x), len(_FT) - 2)
    return _FT[j] + (x - j) * (_FT[j + 1] - _FT[j])


# ---- affine forms in (alpha_1, alpha_2, g)
def comb(ws, groups):
    return tuple(sum(w * BLOCKS[b][i] for w, grp in zip(ws, groups) for b in grp) for i in range(4))


def rng(f, lo, hi, skip=None):
    mn = mx = f[3]
    for i in range(3):
        if i == skip or f[i] == 0.0: continue
        if f[i] > 0: mn += f[i] * lo[i]; mx += f[i] * hi[i]
        else: mn += f[i] * hi[i]; mx += f[i] * lo[i]
    return mn, mx


def cut(a, b, base, c, A):
    """the part of [a, b] on which base + c g > A"""
    if c == 0.0: return (a, b) if base > A else (1.0, 0.0)
    x = (A - base) / c
    return (max(a, x), b) if c > 0 else (a, min(b, x))


def union(iv):
    iv = sorted(tuple(i) for i in iv if i[1] > i[0]); out = []
    for a, b in iv:
        if out and a <= out[-1][1]: out[-1][1] = max(out[-1][1], b)
        else: out.append([a, b])
    return [tuple(i) for i in out]


def covered(iv, a, b):
    return sum(max(0.0, min(b, y) - max(a, x)) for x, y in iv)


# ---- (II-9): one block L with EM < a_L < Gamma - EM, the other three split into M, N with |a_M - a_N| < w - EM
def ii9(lo, hi, t0, t1):
    out = []
    for L in range(4):
        mn, mx = rng(BLOCKS[L], lo, hi, 2); c = BLOCKS[L][2]
        a, b = cut(t0, t1, mn, c, EM); a, b = cut(a, b, -mx, -c, -GAM + EM)
        if a >= b: continue
        o = [j for j in range(4) if j != L]
        for sg in ((1, -1, -1), (-1, 1, -1), (1, 1, -1)):
            f = comb(sg, [(o[0],), (o[1],), (o[2],)])
            mn2, mx2 = rng(f, lo, hi, 2)
            a2, b2 = cut(a, b, mn2, f[2], -WW + EM); a2, b2 = cut(a2, b2, -mx2, -f[2], -WW + EM)
            out.append((a2, b2))
    return out


# ---- (II-18): four groups (here: the four blocks in any order), d = 4, 5, every alternative of every maximum
def ii18(lo, hi, t0, t1):
    out = []
    for d in (4, 5):
        e = 0.5 / d; l1, l2, l3 = 13.0 / 24 - e / 2, 7.0 / 12 - e, 0.625 - 1.5 * e
        single = [((0, 0, 0, 1), KAP / d), ((0, l2, 0, 0), (1.0 / 3 - e) * KAP), ((l1, 0, 0, 0), (7.0 / 12 - e) * KAP), ((0, 0, l3, 0), (0.25 - e) * KAP)]
        alts = [([(0, l2, 0.5, 0), (0, 0.5, l3, 0)], (0.5 - e) * KAP), ([(0.5, 0, l3, 0), (l1, 0, 0.5, 0)], (0.75 - e) * KAP),
                ([(0.5, l2, 0, 0), (l1, 0.5, 0, 0)], (5.0 / 6 - e) * KAP), ([(0.5, 0.5, l3, 0), (l1, 0.5, 0.5, 0), (0.5, l2, 0.5, 0)], (1 - e) * KAP)]
        for perm in permutations(range(4)):
            groups = [(perm[0],), (perm[1],), (perm[2],), (perm[3],)]
            a, b = t0, t1
            for ws, rhs in single:
                f = comb(ws, groups); mn, _ = rng(f, lo, hi, 2); a, b = cut(a, b, mn, f[2], rhs + EM)
            if a >= b: continue
            pre = [[(comb(ws, groups), rhs) for ws in opts] for opts, rhs in alts]
            for choice in product(*pre):
                a2, b2 = a, b
                for f, rhs in choice:
                    mn, _ = rng(f, lo, hi, 2); a2, b2 = cut(a2, b2, mn, f[2], rhs + EM)
                    if a2 >= b2: break
                out.append((a2, b2))
    return out


# ---- Proposition C on a box: psi with the branch attaining it (for the secant bound of Lemma 5.1)
def branch(a, s, gmx, gm):
    m, br = 1e9, None
    for g in range(1, gmx + 1):
        mv, hx = (KAP - s) / (2 * g) - a / 2, (KAP - s) / (6 * g) - a / 3
        x = max(-s / (2 * g), min(mv, hx))
        if x < m: m, br = x, (1, g, 0 if mv <= hx else 1)
    if gm:
        for g in range(1, gmx + 1):
            x = max(-s / (2 * g), -a / 10 - s / (4 * g), (KAP - s) / (4 * g) - 0.4 * a)
            if x < m: m, br = x, (2, g, 0)
        for g in range(1, gmx + 1):
            A = g * a
            if A < 5.0 * KAP / 6 or A > KAP: continue
            bk, kb = 1e9, 1
            for k in range(1, K0 + 1):
                v = max((KAP - 2 * A) / 6 - (k + 1) * s / (6.0 * k), -A / 6 + KAP / (12.0 * k) - (4 * k + 3) * s / (24.0 * k))
                if v < bk: bk, kb = v, k
            x = max(-0.3 * A, -s / 2, KAP / 8 - A / 4 - s / 4, bk) / g
            if x < m: m, br = x, (3, g, kb)
    r = max(-a / 2, m)
    return (0.0, None) if r >= 0 else (r, br)


def branch_at(br, a, s):
    fam, g, q = br
    if fam == 1: x = max(-s / (2 * g), (KAP - s) / (2 * g) - a / 2 if q == 0 else (KAP - s) / (6 * g) - a / 3)
    elif fam == 2: x = max(-s / (2 * g), -a / 10 - s / (4 * g), (KAP - s) / (4 * g) - 0.4 * a)
    else:
        A = g * a
        x = max(-0.3 * A, -s / 2, KAP / 8 - A / 4 - s / 4,
                max((KAP - 2 * A) / 6 - (q + 1) * s / (6.0 * q), -A / 6 + KAP / (12.0 * q) - (4 * q + 3) * s / (24.0 * q))) / g
    return max(-a / 2, x)


def env_sum(am, amx, s, gx, gm):
    """upper bound for sup sum_j psi(a_j, s) over am <= a <= amx, sum a = 1 (Lemma 5.1)"""
    tot, D, mus = 0.0, 1.0, []
    for a, ax, g in zip(am, amx, gx):
        v, br = branch(a, s, g, gm); tot += v; D -= a; w = max(ax - a, 0.0); mu = 0.0
        if br is not None and w > 1e-12: mu = max((v - branch_at(br, ax, s)) / w, 0.0)
        mus.append((mu, w))
    if D <= 0 or D > sum(w for _, w in mus): return tot
    corr = 0.0
    for mu, w in sorted(mus):
        d = min(w, D); corr += mu * d; D -= d
        if D <= 0: break
    return tot - corr


def propC_groups(am, amx):
    sig, v0, gx = 0.0, KAP, []
    for a in am:
        g = max(1, math.ceil(KAP / (2 * a) - 1e-12)); s0 = g * a - KAP / 2
        if s0 < 2e-4: g += 1; s0 = g * a - KAP / 2
        sig += 1.0 / (2 * g); v0 = min(v0, s0); gx.append(min(GMAX, g + 4))
    if sig < 1 + CC: return False                      # (i) on (0, v0]
    u = v0
    for _ in range(20000):
        if u >= KAP: return True
        v = (u - (u + env_sum(am, amx, u, gx, False))) / (1 + CC)          # (i) on [u, v]
        if v > u + 1e-7: u = v; continue
        v = u - (u + env_sum(am, amx, u, gx, True)) - CC                   # (ii) on [u, v]
        if v > u + 1e-7: u = v; continue
        return False
    return False


def set_partitions():
    res = []
    for code in product(range(4), repeat=4):
        if code[0] != 0 or any(code[i] > max(code[:i]) + 1 for i in range(1, 4)): continue
        k = max(code) + 1
        if k >= 3: res.append([tuple(b for b in range(4) if code[b] == j) for j in range(k)])
    return res


PARTS = set_partitions()


def propC_box(lo, hi):
    for groups in PARTS:
        fs = [comb([1.0] * len(groups), [grp if i == j else () for i in range(len(groups))]) for j, grp in enumerate(groups)]
        r = [rng(f, lo, hi) for f in fs]
        smn, smx = sum(x[0] for x in r), sum(x[1] for x in r)
        amx = [min(x[1], 1.0 - (smn - x[0])) for x in r]
        am = [max(x[0], 1.0 - (smx - x[1])) for x in r]
        if min(am) < 0.02: continue
        if propC_groups(am, amx): return True
    return False


def certified(lo, hi, t0, t1):
    """the set I(B) of Section 5.1 for the variable g in [t0, t1], other variables in the box"""
    base = union(ii9(lo, hi, t0, t1) + ii18(lo, hi, t0, t1))
    extra, stack = [], [(t0, t1, 0)]
    while stack:
        a, b, d = stack.pop()
        if b <= a * (1 + 1e-12) or covered(base, a, b) >= (b - a) * (1 - 1e-9): continue
        if propC_box([lo[0], lo[1], a], [hi[0], hi[1], b]): extra.append((a, b)); continue
        if d < 6:
            m = math.sqrt(a * b); stack.append((m, b, d + 1)); stack.append((a, m, d + 1))
    return union(base + extra), covered(base, t0, t1)


def stop_bound(a1l, a1h, a2l, a2h, gq=128, slices=4, pieces=16):
    """returns (bound for F*, Lebesgue measure of the certified g, of which by (II-9)/(II-18), length of the g-range)"""
    Rl, Rh = max(1 - a1h - a2h, a2l), 1 - a1l - a2l
    if Rh < a2l: return 0.0, 0.0, 0.0, 0.0
    top, cells, meas, meas0 = 0.5 * Rl, [], 0.0, 0.0
    if top > a2h * (1 + 1e-9):
        iv, meas0 = certified([a1l, a2l, a2h], [a1h, a2h, top], a2h, top)
        meas = covered(iv, a2h, top); lw = math.log(top / a2h) / gq
        for c in range(gq):
            g0, g1 = a2h * math.exp(c * lw), min(a2h * math.exp((c + 1) * lw), top)
            cv = covered(iv, g0, g1)
            if cv > 0: cells.append((cv, g1))
    best = 0.0
    for j in range(slices):
        a0 = a2l + j * (a2h - a2l) / slices; a1 = a2h if j == slices - 1 else a2l + (j + 1) * (a2h - a2l) / slices
        rl, rh = max(1 - a1h - a1, a0, Rl), 1 - a1l - a0
        if rh < a0: continue
        rh = max(rh, rl)
        for k in range(pieces):
            r0 = rl + k * (rh - rl) / pieces; r1 = rh if k == pieces - 1 else rl + (k + 1) * (rh - rl) / pieces
            v = F(r1 / a0) / r0 - sum(cv * F((r0 - g1) / g1) / (g1 * max(r1 - g1, 1e-15)) for cv, g1 in cells)     # (5.1) - (5.2)
            best = max(best, v)
    return best, meas, meas0, max(top - a2h, 0.0)


# =====================================================================================================================
# Inner cells.  Affine forms are tuples (c_0, ..., c_{m-1}, const) in the variables of the box; the last variable is g.
def arange(f, lo, hi, skip=None):
    mn = mx = f[-1]
    for i, c in enumerate(f[:-1]):
        if i == skip or c == 0.0: continue
        if c > 0: mn += c * lo[i]; mx += c * hi[i]
        else: mn += c * hi[i]; mx += c * lo[i]
    return mn, mx


def ii9_general(blocks, lo, hi, tv, t0, t1):
    """(II-9) for any number of blocks: a single block L with EM < a_L < Gamma - EM, the others split into two
    non-empty groups M, N with |a_M - a_N| < w - EM; returns the intervals of t (variable tv) on which this holds
    at every point of the box"""
    out = []
    for L, fl in enumerate(blocks):
        mn, mx = arange(fl, lo, hi, tv); c = fl[tv]
        a, b = cut(t0, t1, mn, c, EM); a, b = cut(a, b, -mx, -c, -GAM + EM)
        if a >= b: continue
        others = [f for j, f in enumerate(blocks) if j != L]
        for signs in product((1, -1), repeat=len(others)):
            if all(x == 1 for x in signs) or all(x == -1 for x in signs): continue
            f = tuple(sum(sg * o[i] for sg, o in zip(signs, others)) for i in range(len(fl)))
            mn2, mx2 = arange(f, lo, hi, tv)
            a2, b2 = cut(a, b, mn2, f[tv], -WW + EM); a2, b2 = cut(a2, b2, -mx2, -f[tv], -WW + EM)
            out.append((a2, b2))
    return out


def deduction_cells(blocks, lo, hi, g0, g1, gq=128):
    """certified g in [g0, g1] (the last variable), as (length, upper end) of the geometric cells; and its measure"""
    tv = len(lo)
    if len(blocks) < 6: raise ValueError("only six or more blocks here")
    iv = union(ii9_general(blocks, list(lo) + [g0], list(hi) + [g1], tv, g0, g1))
    cells, lw = [], math.log(g1 / g0) / gq
    for c in range(gq):
        x, y = g0 * math.exp(c * lw), min(g0 * math.exp((c + 1) * lw), g1)
        cv = covered(iv, x, y)
        if cv > 0: cells.append((cv, y))
    return cells, covered(iv, g0, g1)


def net_bound(rl, rh, al, cells, pieces=16, left=False):
    """(5.1) - (5.2): sup over R in [rl, rh], a >= al of F(R/a)/R minus the deduction, on 16 pieces of R.
    In the top cell g_1 = R^-/2 and the argument (r_0 - g_1)/g_1 of F in (5.2) is exactly 1, where F jumps from 0 to
    F(1) = 1.  left=True takes the left value 0 there (as the directed program does: it cannot certify u >= 1 after
    rounding); left=False the exact value, which gives a larger deduction."""
    Fd = (lambda u: 0.0 if u < 1.0 + 1e-12 else F(u)) if left else F
    K = 1 if rh <= rl * (1 + 1e-12) else pieces
    best = 0.0
    for k in range(K):
        r0 = rl + k * (rh - rl) / K; r1 = rh if k == K - 1 else rl + (k + 1) * (rh - rl) / K
        best = max(best, F(r1 / al) / r0 - sum(cv * Fd((r0 - g1) / g1) / (g1 * max(r1 - g1, 1e-15)) for cv, g1 in cells))
    return best


def unit(n, i):
    return tuple(1.0 if j == i else 0.0 for j in range(n)) + (0.0,)


def fstar_inner(lo, hi, gq=128, slices=4, left=False):
    """F*(1 - s_n, alpha_n; G^0) on the box prod [lo_i, hi_i] of (alpha_1, ..., alpha_n), n >= 4: the cofactor
    R = 1 - s_n is split as g (R - g), blocks alpha_1, ..., alpha_n, g, R - g.  Returns (bound, certified measure).
    left: see net_bound."""
    n = len(lo); al, ah = lo[-1], hi[-1]
    Rl, Rh = max(1 - sum(hi), al), 1 - sum(lo)
    if Rh < al: return 0.0, 0.0
    cells, meas, top = [], 0.0, 0.5 * Rl
    if top > ah * (1 + 1e-9):
        blocks = [unit(n + 1, i) for i in range(n + 1)] + [tuple([-1.0] * (n + 1)) + (1.0,)]
        cells, meas = deduction_cells(blocks, lo, hi, ah, top, gq)
    J = 1 if ah <= al * (1 + 1e-12) else slices
    sl, sh, best = sum(lo[:-1]), sum(hi[:-1]), 0.0
    for j in range(J):
        a0 = al + j * (ah - al) / J; a1 = ah if j == J - 1 else al + (j + 1) * (ah - al) / J
        rl, rh = max(1 - sh - a1, a0, Rl), 1 - sl - a0
        if rh < a0 - 1e-12: continue
        best = max(best, net_bound(rl, max(rh, rl), a0, cells, left=left))
    return best, meas


def rev_slots(lo, hi, ql, qh, gq=128, slices=4, left=False):
    """role reversal (4.5) on the cell (alpha_1, alpha_2, alpha_3) in prod [lo_i, hi_i], |q| in [ql, qh]:
    n = h p_2 p_3 q k with h of size c = 1 - alpha_1 - alpha_2 - alpha_3 (no prime factor below p_3) and k of size
    alpha_1 - |q| (none below q).  Variables (alpha_1, alpha_2, alpha_3, |q|, g).
      h-slot: h = g (c - g), blocks g, c - g, alpha_2, alpha_3, q, k;   g in [alpha_3^+, c^-/2]
      k-slot: k = g (k - g), blocks h, alpha_2, alpha_3, q, g, k - g;   g in [|q|^+, k^-/2]
    Returns the slices [(a1_lo, a1_hi, F_h, F_k, a1_hi F_h F_k)], and the certified measures of the two slots."""
    L, H = list(lo) + [ql], list(hi) + [qh]
    one = lambda *c: tuple(c)
    h_ = one(-1.0, -1.0, -1.0, 0.0, 0.0, 1.0)
    blocks_h = [one(0, 0, 0, 0, 1.0, 0), one(-1.0, -1.0, -1.0, 0, -1.0, 1.0), one(0, 1.0, 0, 0, 0, 0), one(0, 0, 1.0, 0, 0, 0),
                one(0, 0, 0, 1.0, 0, 0), one(1.0, 0, 0, -1.0, 0, 0)]
    blocks_k = [h_, one(0, 1.0, 0, 0, 0, 0), one(0, 0, 1.0, 0, 0, 0), one(0, 0, 0, 1.0, 0, 0), one(0, 0, 0, 0, 1.0, 0),
                one(1.0, 0, 0, -1.0, -1.0, 0)]
    cl = max(1 - hi[0] - hi[1] - hi[2], lo[2]); kl = max(lo[0] - qh, ql)
    ch_, mh = ([], 0.0)
    if 0.5 * cl > hi[2] * (1 + 1e-9): ch_, mh = deduction_cells(blocks_h, L, H, hi[2], 0.5 * cl, gq)
    ck_, mk = ([], 0.0)
    if 0.5 * kl > qh * (1 + 1e-9): ck_, mk = deduction_cells(blocks_k, L, H, qh, 0.5 * kl, gq)
    J = 1 if hi[0] <= lo[0] * (1 + 1e-12) else slices
    out = []
    for j in range(J):
        a0 = lo[0] + j * (hi[0] - lo[0]) / J; a1 = hi[0] if j == J - 1 else lo[0] + (j + 1) * (hi[0] - lo[0]) / J
        c0, c1 = max(1 - a1 - hi[1] - hi[2], lo[2], cl), 1 - a0 - lo[1] - lo[2]
        k0, k1 = max(a0 - qh, ql, kl), a1 - ql
        if c1 < lo[2] - 1e-12 or k1 < ql - 1e-12: continue        # h < p_3 or k < q: empty slice
        fh = net_bound(c0, max(c1, c0), lo[2], ch_, left=left); fk = net_bound(k0, max(k1, k0), ql, ck_, left=left)
        out.append((a0, a1, fh, fk, a1 * fh * fk))
    return out, mh, mk


# ---- Proposition D (Section 2.5) ------------------------------------------------------------------------------------
DG = 12


def gcap(a):
    """the range of g used for a row of size a (the program's choice g <= ceil(kap/2a) + 4, at most 12)"""
    return DG if a < 1e-9 else min(DG, math.ceil(KAP / (2 * a) - 1e-12) + 4)


def psi(a, s, gmx, gm):
    return branch(a, s, gmx, gm)[0]


MIX = [e for e in product(range(3), repeat=4) if 2 <= sum(e) <= 3 and sum(x > 0 for x in e) >= 2]
WATT = [e for e in product(range(3), repeat=3) if 1 <= sum(e) <= 3]


def cube_vertices(c):
    """vertices (a_0, a_1, a_2) of the cube intersected with {k = 1 - a_0 - a_1 - a_2 >= 0}"""
    (x0, x1), (y0, y1), (z0, z1) = c
    V = [p for p in product((x0, x1), (y0, y1), (z0, z1)) if sum(p) <= 1]
    for i in range(3):                                   # edges in direction i crossing k = 0
        for p in product(*[c[j] for j in range(3) if j != i]):
            t = 1 - sum(p)
            if c[i][0] < t < c[i][1]: V.append(tuple(list(p[:i]) + [t] + list(p[i:])))
    return V


def lp_max_sum(u, rows):
    """max sum y over {y_i <= u_i, sum_i R_ri y_i <= b_r} (R >= 0), exactly: with z = u - y this is
    sum u - min { sum z : R z >= d, z >= 0 },  d_r = R_r u - b_r.  Simplex on the dual (Bland's rule) in rational
    arithmetic; the optimum is certified by a primal z of the same value.  Returns a float."""
    U = [Fraction(x) for x in u]
    R = [[Fraction(x) for x in r] for r, _ in rows]
    d = [sum(ri * ui for ri, ui in zip(r, U)) - Fraction(b) for r, (_, b) in zip(R, rows)]
    act = [i for i in range(len(rows)) if d[i] > 0]
    n = len(act)
    if n == 0: return float(sum(U))
    # dual: max sum d_r lam_r, sum_r R_ri lam_r <= 1 (i = 0..3), lam >= 0; columns 0..n-1 lam, n..n+3 slacks
    T = [[R[act[r]][i] for r in range(n)] + [Fraction(int(i == j)) for j in range(4)] + [Fraction(1)] for i in range(4)]
    cost = [d[act[r]] for r in range(n)] + [Fraction(0)] * 4
    basis = [n + i for i in range(4)]
    while True:
        red = [cost[j] - sum(cost[basis[i]] * T[i][j] for i in range(4)) for j in range(n + 4)]
        q = next((j for j in range(n + 4) if red[j] > 0), None)
        if q is None: break
        cand = [(T[i][-1] / T[i][q], basis[i], i) for i in range(4) if T[i][q] > 0]
        _, _, p = min(cand)
        piv = T[p][q]; T[p] = [x / piv for x in T[p]]
        for i in range(4):
            if i != p and T[i][q] != 0: f = T[i][q]; T[i] = [x - f * y for x, y in zip(T[i], T[p])]
        basis[p] = q
    lam = [Fraction(0)] * n
    for i in range(4):
        if basis[i] < n: lam[basis[i]] = T[i][-1]
    val = sum(d[act[r]] * lam[r] for r in range(n))
    z = [-red[n + i] for i in range(4)]                   # dual prices of the four constraints = optimal primal z
    assert all(x >= 0 for x in z) and all(sum(R[r][i] * z[i] for i in range(4)) >= d[r] for r in range(len(rows)))
    assert sum(z) == val and all(sum(R[act[r]][i] * lam[r] for r in range(n)) <= 1 for i in range(4))
    return float(sum(U) - val)


def _propD_rows(lo, hi, s, full, gm, point=None):
    """the bounds u and the rows of P(s) on the cube [lo, hi] of (a_0, a_1, a_2) (Lemma 5.2), or, if point is given,
    at that point of the cube (exact sizes) with the row set and the ranges of g of the cube"""
    c = list(zip(lo, hi)); V = cube_vertices(c)
    km = max(0.0, 1 - sum(hi))
    am = list(lo) + [km]
    a = am if point is None else list(point) + [1 - sum(point)]
    u = [psi(a[i], s, gcap(am[i]), gm) for i in range(4)]
    if full: u[3] = min(u[3], 0.25 * (KAP - s - 2 * a[3]))
    rows = []
    for e in MIX:
        ap = min(sum(e[i] * v[i] for i in range(3)) + e[3] * (1 - sum(v)) for v in V)          # exact infimum
        if ap < KAP / (2 * DG): continue                                                      # row dropped
        at = ap if point is None else sum(e[i] * a[i] for i in range(4))
        rows.append((tuple(float(x) for x in e), psi(at, s, gcap(ap), gm)))
    if full:
        for e in WATT:
            if max(sum(e[i] * v[i] for i in range(3)) for v in V) >= KAP - EM: continue     # a_X^+ < kap - EM only
            g = lambda v: -2 * (1 - sum(v)) + max(-sum(e[i] * v[i] for i in range(3)), sum(e[i] * v[i] for i in range(3)) - KAP / 2)
            rhs = KAP - s + (max(g(v) for v in V) if point is None else g(point))           # exact supremum (convex)
            rows.append((tuple(2.0 * x for x in e) + (4.0,), rhs))
    return u, rows


def propD_lp(lo, hi, s, full, gm=True):
    """E^C(s) of Lemma 5.2 on the cube: s + max sum y over the enlarged polyhedron (exact LP value)"""
    u, rows = _propD_rows(lo, hi, s, full, gm and full)
    return s + lp_max_sum(u, rows)


def propD_point(lo, hi, pt, s, full, gm=True):
    """E(s) at a point of the cube (exact sizes), with the rows and ranges of g of the cube"""
    u, rows = _propD_rows(lo, hi, s, full, gm and full, point=pt)
    return s + lp_max_sum(u, rows)
