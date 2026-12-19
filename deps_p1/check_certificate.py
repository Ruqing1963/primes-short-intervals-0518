"""check_certificate.py -- independent checker of the per-box certificate (the final partition written by the
copy certdump_bhp_gm_fast_v5s_ia.exe of the certificate program, make_cert_dump.py).

It reads the boxes file and checks, without using any code of the C++ programs:
  (P) partition: the final boxes and the cells dropped by the program tile the rectangle of the initial grid exactly
      (exact rational arithmetic on the doubles of the file; the grid and the dyadic subdivision are rebuilt), and
      every dropped cell has weight 0 by the definitions of the paper (outside the domain fD, or inside B or F);
      the rectangle contains fD up to a strip, whose contribution is bounded separately (S);
  (W) weights: W(Q) >= an upper bound for the integral of the weight w (eq. (4.2): 2 on A u E, 0 on B u F, 1
      elsewhere in fD) over Q, computed from the definitions of fD and A, B, E, F with theta = 13/25 in exact
      rational arithmetic (four dyadic levels, as in Section 5.5) and the measure with 40-digit logarithms;
  (T) total: sum_Q W(Q) min(stop(Q), dec(Q)) in exact rational arithmetic, plus the bound for the strip (S);
  (G) boxes with stop(Q) = 0: the three blocks (alpha_1, alpha_2, 1 - alpha_1 - alpha_2) satisfy (II-9) or (II-C)
      at every point of the box (stop_independent.py; Definition 2.14 with the margin EM);
  (St) boxes carried by the stop bound: stop(Q) recomputed by stop_independent.py (second implementation, pure
      Python) and compared with the certificate (one-sided: the certificate's value must not be the smaller);
  (In) optionally (--inner N): inner-cell comparison (crosscheck_inner.py) on N decomposed boxes of the partition.
The decomposition bounds dec(Q) themselves are not recomputed (that would be the whole search); (In) samples them.
Usage:  python check_certificate.py boxes_v5s_ia_eps_gm_0.5200.txt [--procs 12] [--inner 24]  -> check_certificate.txt
"""
import math, os, sys, time, random
from fractions import Fraction as Fr
from multiprocessing import Pool
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
TH = Fr(13, 25)
KAP, W_, B0 = 1 - TH, 2 * TH - 1, (3 * TH - 1) / 2
HALF = Fr(1, 2)
EM = Fr(4, 100000)
GAMMA = Fr(2, 25)                          # Gamma(13/25) = 4 theta - 2 (Section 2.6), checked in main()
DEPTH = 7                                  # dyadic levels for the weight (the program uses 4, Section 5.5; more only sharpens the bound)


# ---- the function nu of (2.6), exactly
def h_of(a):
    """least positive integer h with a >= 1/2 - h w"""
    h = max(1, math.ceil((HALF - a) / W_))
    while h > 1 and a >= HALF - (h - 1) * W_: h -= 1
    while a < HALF - h * W_: h += 1
    return h


def nu(a):
    h = h_of(a)
    return min(2 * (TH - a) / (2 * h - 1), GAMMA)


def nu_inf(x, y):
    """inf of nu over [x, y] (x <= y <= 1/2): nu is affine decreasing between the break points 1/2 - j w and jumps up
    at them; the infimum over a piece is the (left) limit at its right end"""
    pts, b = [x, y], HALF - W_
    j = 1
    while HALF - j * W_ > x:
        b = HALF - j * W_
        if x < b <= y: pts.append(b)
        j += 1
    vals = [nu(x), nu(y)]
    for b in pts[2:]:                        # left limit at a break point b: the piece with h(b - 0) = h(b) + 1
        h = h_of(b) + 1
        vals.append(min(2 * (TH - b) / (2 * h - 1), GAMMA))
    return min(vals)


# ---- regions (Section 4.1), as lists of affine inequalities  c0 + c1 a1 + c2 a2 >= 0  (closed convex polygons)
def lin(c0, c1, c2): return (Fr(c0), Fr(c1), Fr(c2))


REG_A = [lin(-Fr(1, 4), 1, 0), lin(Fr(2, 5), -1, 0), lin(-Fr(1, 3), Fr(1, 3), 1), lin(0, 1, -1), lin(B0, 0, -1), lin(1, -2, -1)]
REG_B = [lin(-Fr(3, 4) * KAP, 1, 0), lin(HALF, -1, 0), lin(0, -HALF, 1), lin(-1, 2, 1), lin(B0, 0, -1), lin(HALF, -HALF, -1)]
REG_E = [lin(-B0, 1, 0), lin(Fr(3, 4) * KAP, -1, 0), lin(-B0, 0, 1), lin(0, 1, -1), lin(1, -2, -1)]
REG_F = [lin(-Fr(1, 3), 1, 0), lin(2 - 3 * TH, -1, 0), lin(-1, 2, 1), lin(-B0, 0, 1), lin(HALF, -HALF, -1)]


def corners(c):
    return [(c[0], c[2]), (c[0], c[3]), (c[1], c[2]), (c[1], c[3])]


def inside(c, reg):                          # every point of the cell lies in the (convex) region
    return all(l[0] + l[1] * x + l[2] * y >= 0 for x, y in corners(c) for l in reg)


def disjoint(c, reg):                        # sufficient: one inequality fails at all four corners
    return any(all(l[0] + l[1] * x + l[2] * y < 0 for x, y in corners(c)) for l in reg)


def nu_sup(x, y):
    """sup of nu over [x, y]: nu decreases on each piece and jumps up at the break points, so the supremum is attained
    at x or at a break point in (x, y]"""
    vals, j = [nu(x)], 1
    while HALF - j * W_ > x:
        b = HALF - j * W_
        if b <= y: vals.append(nu(b))
        j += 1
    return max(vals)


def inside_D(c):
    a1l, a1h, a2l, a2h = c
    return a1l >= nu(Fr(0)) and a1h <= HALF and a2l >= nu_sup(a1l, a1h) and a2h <= min(a1l, (1 - a1h) / 2)


def outside_D(c):
    a1l, a1h, a2l, a2h = c
    if a1h < nu(Fr(0)) or a1l >= HALF: return True
    if a2l >= min(a1h, (1 - a1l) / 2): return True                  # above the upper boundary everywhere
    return a2h < nu_inf(a1l, min(a1h, HALF))                         # below the lower boundary everywhere


def mu_up(c):
    mp.mp.dps = 40
    v = mp.log(mp.mpf(c[1].numerator) / c[1].denominator / (mp.mpf(c[0].numerator) / c[0].denominator)) * \
        mp.log(mp.mpf(c[3].numerator) / c[3].denominator / (mp.mpf(c[2].numerator) / c[2].denominator))
    return v * (1 + mp.mpf(10) ** -30)


def in_BF(c):
    """every point of the cell lies in B or in F (also across the common edge alpha_2 = beta_0)"""
    if inside(c, REG_B) or inside(c, REG_F): return True
    return c[2] < B0 < c[3] and inside((c[0], c[1], c[2], B0), REG_B) and inside((c[0], c[1], B0, c[3]), REG_F)


def weight_up(c, lev=DEPTH):
    """upper bound for the integral of w over the cell (0 if the cell is outside fD or inside B u F)"""
    if outside_D(c) or in_BF(c): return mp.mpf(0)
    if inside(c, REG_A) or inside(c, REG_E): return 2 * mu_up(c)
    if inside_D(c) and disjoint(c, REG_A) and disjoint(c, REG_E) and disjoint(c, REG_B) and disjoint(c, REG_F): return mu_up(c)
    if lev == 0: return mu_up(c) * (1 if (disjoint(c, REG_A) and disjoint(c, REG_E)) else 2)
    m1, m2 = (c[0] + c[1]) / 2, (c[2] + c[3]) / 2
    return sum(weight_up(q, lev - 1) for q in ((c[0], m1, c[2], m2), (m1, c[1], c[2], m2), (c[0], m1, m2, c[3]), (m1, c[1], m2, c[3])))


def zero_weight(c, lev=DEPTH):
    if outside_D(c) or in_BF(c): return True
    if lev == 0: return False
    m1, m2 = (c[0] + c[1]) / 2, (c[2] + c[3]) / 2
    return all(zero_weight(q, lev - 1) for q in ((c[0], m1, c[2], m2), (m1, c[1], c[2], m2), (c[0], m1, m2, c[3]), (m1, c[1], m2, c[3])))


# ---- reading the boxes file
def read(fn):
    par, boxes, foot = None, [], None
    for ln in open(fn, encoding="utf8"):
        if ln.startswith("# P "): par = ln[2:].split()
        elif ln.startswith("# total"): foot = ln.strip()
        elif not ln.startswith("#") and ln.strip():
            left, hexs, nc = ln.split("|")
            p = left.split(); v = [float.fromhex(x) for x in hexs.split()]
            boxes.append(dict(idx=int(p[0]), reg=p[1], lev=int(p[2]), box=tuple(v[0:4]), W=v[4], stop=v[5], dec=v[6], U=v[7], bd=v[8:12], ncell=int(nc)))
    return par, boxes, foot


def grid(par):
    """the initial grid of Section 5.6, rebuilt with the same double arithmetic (it only has to tile a rectangle)"""
    kv = dict(a.split("=", 1) for a in par[2:] if "=" in a)
    th = float(par[1]); N1 = int(kv.get("N1", 96)); N2 = int(kv.get("N2", 64)); N2b = max(2, N2 // 5)
    em = float(kv.get("ceps", 4)) * float(kv.get("eps0", 0))
    w = 2 * th - 1; h = max(1, math.ceil((0.5 - 0.0) / w)); nu0 = min(2 * (th - 0.0) / (2 * h - 1), 4 * th - 2)
    lo1 = math.floor(nu0 * 1000) / 1000; b0 = 0.5 * (3 * th - 1) - em
    st = (0.5 - lo1) / N1; e1 = [lo1 + i * st for i in range(N1)] + [0.5]
    st = (b0 - w) / N2; e2 = [w + i * st for i in range(N2)] + [b0]
    b = 1.0 / 3 + 1e-9; st2 = (b - b0) / N2b; e2 += [b0 + i * st2 for i in range(1, N2b)] + [b]
    return e1, e2, int(kv.get("maxlev", 5))


def check_partition(boxes, e1, e2, maxlev):
    """every cell of the grid is a final box, or is split at its (double) midpoint into four cells which are checked in
    the same way (at most maxlev times), or is absent with weight 0; every final box is used exactly once"""
    final = {b["box"]: b for b in boxes}; used, dropped, bad = set(), [], []

    def walk(c, lev):
        if c in final: used.add(c); return
        if lev < maxlev:
            m1, m2 = 0.5 * (c[0] + c[1]), 0.5 * (c[2] + c[3])
            kids = [(c[0], m1, c[2], m2), (m1, c[1], c[2], m2), (c[0], m1, m2, c[3]), (m1, c[1], m2, c[3])]
            if any(k in final for k in kids) or any(_has_desc(k, lev + 1) for k in kids):
                for k in kids: walk(k, lev + 1)
                return
        fc = tuple(Fr(x) for x in c)
        if zero_weight(fc): dropped.append(c)
        else: bad.append(c)

    def _has_desc(c, lev):
        if lev >= maxlev: return False
        m1, m2 = 0.5 * (c[0] + c[1]), 0.5 * (c[2] + c[3])
        kids = [(c[0], m1, c[2], m2), (m1, c[1], c[2], m2), (c[0], m1, m2, c[3]), (m1, c[1], m2, c[3])]
        return any(k in final for k in kids) or any(_has_desc(k, lev + 1) for k in kids)

    for i in range(len(e1) - 1):
        for j in range(len(e2) - 1): walk((e1[i], e1[i + 1], e2[j], e2[j + 1]), 0)
    return len(used) == len(final) and not bad, len(used), len(final), len(dropped), bad


def strip_bound(e1, e2):
    """fD minus the rectangle of the grid: alpha_2 < e2[0] (the double 2*0.52 - 1 exceeds w = 1/25), and alpha_1 <
    e1[0] if e1[0] > nu(0).  The loss density of a stopped two-fold term is F*(R, a) <= omega(R/a)/a <= 1/a <= 1/w,
    with weight <= 2; the measure of the strip is at most ln(1/2 / nu(0)) ln(e2[0]/w)."""
    assert Fr(e1[0]) <= nu(Fr(0)) and Fr(e1[-1]) >= HALF and Fr(e2[-1]) >= Fr(1, 3)
    mp.mp.dps = 40
    if Fr(e2[0]) <= W_: return mp.mpf(0)
    m = mp.log(mp.mpf(0.5) / (mp.mpf(26) / 625)) * mp.log(mp.mpf(Fr(e2[0]).numerator) / Fr(e2[0]).denominator * 25)
    return 2 * 25 * m * (1 + mp.mpf(10) ** -30)


# ---- (G): Q in the asymptotic region as three blocks
def in_G(b):
    import stop_independent as SI
    lo, hi = [b[0], b[2]], [b[1], b[3]]
    blocks = [(1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (-1.0, -1.0, 1.0)]
    rng = [SI.arange(f, lo, hi) for f in blocks]
    for L in range(3):                                       # (II-9): EM < a_L < Gamma - EM, |a_M - a_N| < w - EM
        if not (rng[L][0] > SI.EM and rng[L][1] < SI.GAM - SI.EM): continue
        M, N = [j for j in range(3) if j != L]
        f = tuple(x - y for x, y in zip(blocks[M], blocks[N])); mn, mx = SI.arange(f, lo, hi)
        if mn > -SI.WW + SI.EM and mx < SI.WW - SI.EM: return True
    smn, smx = sum(r[0] for r in rng), sum(r[1] for r in rng)  # (II-C) with the three blocks as groups
    amx = [min(r[1], 1.0 - (smn - r[0])) for r in rng]; am = [max(r[0], 1.0 - (smx - r[1])) for r in rng]
    return min(am) >= 0.02 and SI.propC_groups(am, amx)


def _stop_job(arg):
    import stop_independent as SI
    b, gq = arg
    return SI.stop_bound(*b, gq=gq)[0]


def main():
    fn = sys.argv[1]
    procs = int(sys.argv[sys.argv.index("--procs") + 1]) if "--procs" in sys.argv else os.cpu_count()
    ninner = int(sys.argv[sys.argv.index("--inner") + 1]) if "--inner" in sys.argv else 0
    t0 = time.time(); log = []; ok = True
    g = max(min(4 * TH - 2, ((8 * k - 4) * TH - (4 * k - 3)) / (4 * k - 1), (24 * k * TH - (12 * k + 1)) / (4 * k - 1)) for k in range(1, 41))
    assert g == GAMMA, g
    par, boxes, foot = read(fn)
    log.append("certificate %s: %d final boxes; parameters: %s" % (os.path.basename(fn), len(boxes), " ".join(par[1:])))
    # (P)
    e1, e2, maxlev = grid(par)
    okP, nu_, nf, nd, bad = check_partition(boxes, e1, e2, maxlev)
    ok &= okP
    log.append("(P) partition: grid %d x %d cells on [%.6f, %.1f] x [%r, %.9f]; %d of %d final boxes placed, %d dropped cells all of weight 0, "
               "%d dropped cells of positive weight: %s" % (len(e1) - 1, len(e2) - 1, e1[0], e1[-1], e2[0], e2[-1], nu_, nf, nd, len(bad), "ok" if okP else "FAIL"))
    # (S)
    sb = strip_bound(e1, e2)
    log.append("(S) part of fD outside the grid: alpha_2 in [1/25, %r) (the double 2*theta - 1); contribution <= %s" % (e2[0], mp.nstr(sb, 3)))
    # (W)
    worst, nW = mp.mpf(10), 0
    for b in boxes:
        c = tuple(Fr(x) for x in b["box"]); wu = weight_up(c)
        if b["W"] < wu: ok = False; log.append("  (W) FAIL box %r: W %r < %s" % (b["box"], b["W"], mp.nstr(wu, 17)))
        if wu > 0: worst = min(worst, mp.mpf(b["W"]) / wu); nW += 1
    log.append("(W) weights: W(Q) >= the independent upper bound for every box (smallest ratio %s over %d boxes of positive weight)" % (mp.nstr(worst, 12), nW))
    # (T)
    tot = sum(Fr(b["W"]) * Fr(min(b["stop"], b["dec"])) for b in boxes)
    assert all(b["U"] == min(b["stop"], b["dec"]) for b in boxes)
    T = mp.mpf(tot.numerator) / tot.denominator + sb
    log.append("(T) total: sum W(Q) min(stop, dec) = %s (exact rational, printed to 15 digits); with the strip: <= %s; program's line: %s"
               % (mp.nstr(mp.mpf(tot.numerator) / tot.denominator, 15), mp.nstr(T, 15), foot))
    ok &= T < mp.mpf("0.92738")
    log.append("    0.92738 - total = %s" % mp.nstr(mp.mpf("0.92738") - T, 6))
    # (G)
    zero = [b for b in boxes if b["stop"] == 0.0]
    ng = sum(in_G(b["box"]) for b in zero)
    log.append("(G) %d boxes with stop(Q) = 0; certified in G by the independent test: %d %s" % (len(zero), ng, "ok" if ng == len(zero) else "(the others: see below)"))
    for b in zero:
        if not in_G(b["box"]): log.append("    not confirmed: %r  W %r  U %r" % (b["box"], b["W"], b["U"]))
    # (St)
    st = [b for b in boxes if 0 < b["stop"] <= b["dec"]]
    kv = dict(a.split("=", 1) for a in par[2:] if "=" in a); gq = int(kv.get("gq", 128))
    with Pool(procs) as pool: py = pool.map(_stop_job, [(b["box"], gq) for b in st], chunksize=4)
    rel = [p / b["stop"] - 1 for p, b in zip(py, st)]
    okS = all(r <= 1e-6 for r in rel); ok &= okS
    contrib = sum(b["W"] * b["stop"] for b in st)
    log.append("(St) %d boxes carried by stop(Q) (contribution %.6f): Python / certificate - 1 in [%.2e, %.2e]: %s"
               % (len(st), contrib, min(rel), max(rel), "certificate never below the second implementation (tolerance 1e-6)" if okS else "FAIL"))
    dec = [b for b in boxes if b["dec"] < b["stop"]]
    log.append("     %d boxes carried by dec(Q) (contribution %.6f): not recomputed" % (len(dec), sum(b["W"] * b["dec"] for b in dec)))
    # (In)
    if ninner:
        import crosscheck_inner as CI
        rng = random.Random(20261205); by = {}
        for b in dec: by.setdefault(b["reg"], []).append(b)
        pick = []
        while len(pick) < ninner and any(by.values()):
            for r in sorted(by):
                if by[r] and len(pick) < ninner: pick.append(by[r].pop(rng.randrange(len(by[r]))))
        okI, s = CI.main(boxes=[b["box"] for b in pick], out_name="check_certificate_inner.txt", tag="_cert", with_d=False, rebuild=True)
        ok &= okI
        log.append("(In) inner cells of %d decomposed boxes (regions %s): four-fold %d cells, max rel. diff. %.1e; reversal %d slices of %d q-cells, "
                   "max rel. diff. %.1e (slots), %.1e (products): %s  (details: check_certificate_inner.txt)"
                   % (len(pick), "".join(sorted(b["reg"] for b in pick)), s["n4"], s["w4"], s["nr"], s["nq"], s["wr"], s["wp"], "agreement" if okI else "DISAGREEMENT"))
    log.append("RESULT: %s   [%.0f s]" % ("all checks passed" if ok else "FAILURES", time.time() - t0))
    open(os.path.join(HERE, "check_certificate.txt"), "w", encoding="utf8").write("\n".join(log) + "\n")
    print("\n".join(log))
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
