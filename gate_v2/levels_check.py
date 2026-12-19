"""levels_check.py -- referee report 2026-12-16, point 1: the sieving levels of bhp_gm_p3_v2_dr.cpp.

(a) Exact check of the example of the report: final box 29066 (line of L2_0.5180_mid1_dec1_dr.dumpf), the level v1 of
    the outer expansion as computed by the old program (v2_dr) and by the new one (v2_drl, make_v2_drl_cpp.py), both
    compared in exact rational arithmetic with inf over the box of nu(alpha_1) for theta = 259/500 (grouping M = p1).
(b) Exact check of nu_inf_dn on random and adversarial intervals against the exact infimum (Fractions).
(c) Both programs on a sample of final boxes (box-evaluation mode inserted as in crosscheck_inner_v2.py): the old one
    must reproduce the recorded stop/dec bit for bit; the new one is compared with it.
Usage: python levels_check.py [nbox] [procs]      -> levels_check.log
"""
import math, os, random, subprocess, sys, time
from fractions import Fraction as Fr
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
TAG = "L2_0.5180_mid1_dec1_dr"
ARGS = "0.51800 mt=6 tol=5e-6 prune=0 propc=1 gm=1 propd=1 gmd=1 hd=0.0025 dref=2 eps0=1e-5 ceps=4 p12=1 p12up=0 maxlev=2 maxref=5000 use_mid=1 use_multiblock=0 loadD=D_0.5180_dr.bin use_dec=1 dec_no_d0_n1=1 dec_fixed_level=1".split()
TH = Fr(259, 500)
W = 2 * TH - 1
MAIN_ANCHOR = "    double lo1 = std::floor(nu(0.0, th, P.Gam) * 1000) / 1000;\n"
V1_OLD = "    double v1 = adm(2, lo, hi, P);\n"
V1_NEW = V1_OLD + "    if (XEV) std::printf(\"XV1 %a\\n\", v1);   // inserted\n"
DECL_ANCHOR = "static const double BIG = 1e30;\n"
DECL = DECL_ANCHOR + "static int XEV = 0;   // inserted by levels_check.py\n"
BLOCK = r'''    { std::string inf; for (int i = 2; i < argc; i++) { std::string a(argv[i]); if (a.rfind("inner=", 0) == 0) inf = a.substr(6); }
      if (!inf.empty()) {                     // inserted by levels_check.py: outer() on listed boxes, single thread
        WS* W = new WS(); XEV = 1; int id, lev; double a1l, a1h, a2l, a2h, Wt;
        FILE* fp = std::fopen(inf.c_str(), "r");
        while (fp && std::fscanf(fp, "%d %lf %lf %lf %lf %lf %d", &id, &a1l, &a1h, &a2l, &a2h, &Wt, &lev) == 7) {
          fp_init();
          double tol3 = 0.25 * tol / (Wt * std::pow(4.0, lev));
          std::printf("XBOX %d\n", id);
          Res r = outer(*W, a1l, a1h, a2l, a2h, P, GQ, n3, n4, n5, n6, nq, tol3, max3, max4);
          std::printf("XQ %d %a %a %lld %d\n", id, r.stop, r.dec, r.ncell, (int)fp_ok());
          std::fflush(stdout);
        }
        delete W;
        return 0;
      } }
'''
NAMES = ("bhp_gm_p3_v2_dr", "bhp_gm_p3_v2_drl")


def build():
    for nm in NAMES:
        src = open(os.path.join(ROOT, nm + ".cpp"), encoding="utf8").read()
        for a in (MAIN_ANCHOR, V1_OLD, DECL_ANCHOR): assert src.count(a) == 1, (nm, a)
        out = src.replace(DECL_ANCHOR, DECL).replace(V1_OLD, V1_NEW).replace(MAIN_ANCHOR, BLOCK + MAIN_ANCHOR)
        open(os.path.join(HERE, "lvchk_" + nm + ".cpp"), "w", encoding="utf8", newline="\n").write(out)
        if not os.path.exists(os.path.join(HERE, "ia_core.h")):
            open(os.path.join(HERE, "ia_core.h"), "wb").write(open(os.path.join(ROOT, "ia_core.h"), "rb").read())
        subprocess.check_call(["g++", "-O3", "-std=c++17", "-fopenmp", "-ffp-contract=off", "-frounding-math", "-fsignaling-nans",
                               "lvchk_" + nm + ".cpp", "-o", "lvchk_" + nm + ".exe"], cwd=HERE)


def h_of(a):                       # least h >= 1 with a <= 1/2 - (h - 1) w, i.e. ceil((1/2 - a)/w)
    return max(1, math.ceil((Fr(1, 2) - a) / W))


def nu_exact(a):
    gam = Fr(242, 3375)
    return min(2 * (TH - a) / (2 * h_of(a) - 1), gam)


def nu_inf_exact(lo, hi):
    """exact inf of nu over [lo, hi] (hi <= 1/2): nu decreases on each interval of constant h; at a jump of h from
    k (at a = 1/2 - k w) to k + 1 (just below) the value tends to w; the inf is w if a jump point lies in (lo, hi]."""
    lo, hi = Fr(lo), Fr(hi)
    k_lo, k_hi = h_of(lo), h_of(hi)
    if k_lo != k_hi: return W
    return nu_exact(hi)


def run_part(args):
    nm, fn = args
    r = subprocess.run([os.path.join(HERE, "lvchk_" + nm + ".exe")] + ARGS + ["threads=1", "inner=" + fn], cwd=HERE,
                       capture_output=True, text=True, check=True)
    return nm, r.stdout


def main():
    nbox = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    procs = int(sys.argv[2]) if len(sys.argv) > 2 else 13
    log = []
    def P(s=""):
        print(s); log.append(s)
    t0 = time.time()
    build()
    rows = [l.split() for l in open(os.path.join(HERE, TAG + ".dumpf"))]
    # ---- (b) nu_inf_dn against the exact infimum: the C++ function is mirrored here through the same double operations
    import struct
    def up1(x): return math.nextafter(x, math.inf)
    def dn1(x): return math.nextafter(x, -math.inf)
    TH_DN = dn1(0.518); W_DN = dn1(TH_DN + TH_DN - 1.0)
    best = -1.0
    for g in range(1, 41):
        t1 = dn1(dn1(4.0 * TH_DN) - 2.0)
        t2 = dn1(dn1(dn1((8.0 * g - 4) * TH_DN) - (4.0 * g - 3)) / (4.0 * g - 1))
        t3 = dn1(dn1(dn1(24.0 * g * TH_DN) - (12.0 * g + 1)) / (4.0 * g - 1))
        best = max(best, min(t1, t2, t3))
    GAM_DN = best
    assert Fr(TH_DN) <= TH and Fr(W_DN) <= W and Fr(GAM_DN) <= Fr(242, 3375)
    P(f"(b) TH_DN = {TH_DN!r} (259/500 - TH_DN = {float(TH - Fr(TH_DN)):.3e}), W_DN = {W_DN!r} (w - W_DN = {float(W - Fr(W_DN)):.3e}), "
      f"GAM_DN = {GAM_DN!r} (242/3375 - GAM_DN = {float(Fr(242, 3375) - Fr(GAM_DN)):.3e})")
    def hof_lv(a): return max(1, math.ceil(up1(up1(0.5 - a) / W_DN)))
    def nu_inf_dn(lo, hi):
        hi = min(hi, 0.5); lo = min(lo, hi)
        H = hof_lv(hi)
        if hof_lv(lo) != H or hi >= 0.5 - 1e-12: return W_DN
        return min(dn1(dn1(2.0 * dn1(TH_DN - hi)) / (2.0 * H - 1)), GAM_DN)
    def nu_inf_old(lo, hi):        # the old program: nu_inf with theta^ = 0.518, round to nearest
        th = 0.518
        def hof(a): return max(1, math.ceil(up1(up1(0.5 - a) / (2 * th - 1))))
        def nu(a): return min(2 * (th - a) / (2 * hof(a) - 1), GAM_OLD)
        hi = min(hi, 0.5); lo = min(lo, hi)
        if hof(lo) != hof(hi) or hi >= 0.5 - 1e-12: return 2 * th - 1
        return min(nu(hi), nu(lo))
    GAM_OLD = max(min(4 * 0.518 - 2, ((8 * g - 4) * 0.518 - (4 * g - 3)) / (4 * g - 1), (24 * g * 0.518 - (12 * g + 1)) / (4 * g - 1)) for g in range(1, 41))
    rnd = random.Random(20261216)
    pts = []
    for k in range(1, 15):          # adversarial: end points at and next to the jump points 1/2 - k w (as doubles)
        b = float(Fr(1, 2) - k * W)
        for x in (dn1(dn1(b)), dn1(b), b, up1(b), up1(up1(b))):
            if 0 <= x <= 0.5: pts.append(x)
    for _ in range(20000): pts.append(rnd.uniform(0.0, 0.5))
    nbad_new = nbad_old = 0; maxold = Fr(0); minslack = None
    for i in range(len(pts)):
        lo = pts[i]; hi = pts[i] if rnd.random() < 0.3 else min(0.5, lo + rnd.choice([0.0, 1e-15, 1e-9, 1e-4, 3e-3, 0.03]))
        ex = nu_inf_exact(lo, hi)
        n_new, n_old = Fr(nu_inf_dn(lo, hi)), Fr(nu_inf_old(lo, hi))
        if n_new > ex: nbad_new += 1
        if n_old > ex: nbad_old += 1; maxold = max(maxold, n_old - ex)
        s = ex - n_new
        minslack = s if minslack is None or s < minslack else minslack
    P(f"    {len(pts)} intervals (incl. end points at and next to the jump points of h): nu_inf_dn above the exact inf: {nbad_new}; "
      f"old nu_inf above it: {nbad_old} (largest excess {float(maxold):.3e}); smallest slack of nu_inf_dn {float(minslack):.3e}")
    # ---- (a) + (c): boxes
    sel = [29066, 882]
    dec_rows = [i + 1 for i, r in enumerate(rows) if float(r[7]) < float(r[6])]
    sel += rnd.sample([i for i in dec_rows if i not in sel], nbox)
    os.makedirs(os.path.join(HERE, "lvchk_tmp"), exist_ok=True)
    parts = [sel[k::procs] for k in range(procs)]
    jobs = []
    for k, part in enumerate(parts):
        if not part: continue
        fn = os.path.join("lvchk_tmp", f"boxes_{k}.txt")
        with open(os.path.join(HERE, fn), "w") as f:
            for i in part:
                r = rows[i - 1]
                f.write(f"{i} {r[0]} {r[1]} {r[2]} {r[3]} {r[4]} {r[5]}\n")
        for nm in NAMES: jobs.append((nm, fn))
    with Pool(procs) as pool: outs = pool.map(run_part, jobs)
    res = {nm: {} for nm in NAMES}
    for nm, out in outs:
        cur, v1 = None, None
        for l in out.splitlines():
            t = l.split()
            if t[0] == "XBOX": cur = int(t[1]); v1 = None
            elif t[0] == "XV1": v1 = float.fromhex(t[1])
            elif t[0] == "XQ":
                assert int(t[1]) == cur and t[5] == "1"
                res[nm][cur] = (float.fromhex(t[2]), float.fromhex(t[3]), int(t[4]), v1)
    # (a)
    r = rows[29066 - 1]
    a1l, a1h, a2l, a2h = (float(x) for x in r[:4])
    Y = Fr(a1h)
    ex = min(nu_inf_exact(a1l, a1h), Fr(a2l))     # M = p1 (the grouping of the report), level capped at alpha_2^-
    P(f"(a) box 29066: alpha_1 in [{a1l!r}, {a1h!r}], Y = {Y}")
    for nm in NAMES:
        v1 = res[nm][29066][3]
        P(f"    {nm}: v1 = {v1!r} = {v1.hex()};  v1 - 2(259/500 - Y) = {Fr(v1) - 2 * (TH - Y)}  ({float(Fr(v1) - 2 * (TH - Y)):.3e})")
    P(f"    the old v1 exceeds the exact level: {Fr(res[NAMES[0]][29066][3]) > 2 * (TH - Y)}; the new v1 exceeds it: {Fr(res[NAMES[1]][29066][3]) > 2 * (TH - Y)}")
    # (c)
    nrep = 0; dmax = 0.0; dsum_old = dsum_new = 0.0; worse = 0
    P(f"(c) {len(sel)} final boxes (29066, 882 and {nbox} random boxes carried by dec(Q)); old program against the record, new against old")
    for i in sel:
        rr = rows[i - 1]
        so, do_, nco, _ = res[NAMES[0]][i]; sn, dn, ncn, _ = res[NAMES[1]][i]
        rec_stop, rec_dec = float(rr[6]), float(rr[7])
        if so == rec_stop and do_ == rec_dec: nrep += 1
        wgt = float(rr[4])
        dsum_old += wgt * min(so, do_); dsum_new += wgt * min(sn, dn)
        rel = (dn - do_) / do_ if do_ > 0 else (0.0 if dn == do_ else math.inf)
        dmax = max(dmax, abs(rel))
        if dn > do_: worse += 1
        P(f"    box {i:5d}: stop {'=' if sn == so else '!='}, dec old {do_:.17g} new {dn:.17g} (rel. {rel:+.2e}), cells {nco} / {ncn}")
    P(f"    old program reproduces the recorded stop and dec bit for bit on {nrep} of {len(sel)} boxes")
    P(f"    new against old: largest relative change of dec {dmax:.2e}; new larger on {worse} boxes; sum W min(stop,dec): old {dsum_old:.15g}, new {dsum_new:.15g}")
    P(f"time {time.time() - t0:.0f} s")
    open(os.path.join(HERE, "levels_check.log"), "w", encoding="utf8").write("\n".join(log) + "\n")


if __name__ == "__main__":
    main()
