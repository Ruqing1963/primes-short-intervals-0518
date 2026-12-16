"""verify_final_0.5180.py -- checks on the FINAL partition L2_0.5180_mid1_dec1_safe_dumpf.dumpf (29061 boxes) written by
bhp_gm_p3_v2_dumpf.exe (v2 + dumpf=).  Same independent definitions as verify_0.5180.py (which see for the limits:
floating-point program, dec(Q) not recomputed, Proposition D table not recomputed).
Usage:  python verify_final_0.5180.py [procs]   -> verify_final_0.5180.log
"""
import importlib.util, math, os, re, sys, time
from fractions import Fraction as Fr
from multiprocessing import Pool
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("v0518", os.path.join(HERE, "verify_0.5180.py")); V = importlib.util.module_from_spec(spec); spec.loader.exec_module(V)
CC = V.CC; TAG = "L2_0.5180_mid1_dec1_safe_dumpf"; MAXLEV = 2


def _w_job(b): return mp.nstr(CC["weight_up"](tuple(Fr(x) for x in b)), 25)
def _stop_job(b): return V.si().stop_bound(*b, gq=128)[0]
def _g_job(b): return V.in_G(b)


def main():
    procs = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    t0 = time.time(); L = []; ok = True
    def say(s): L.append(s); print(s, flush=True)
    say("verify_final_0.5180.py  started %s  (%d processes); command: python verify_final_0.5180.py %d" % (time.strftime("%Y-%m-%dT%H:%M:%S"), procs, procs))
    for fn in ("../bhp_gm_p3_v2_dumpf.cpp", "../bhp_gm_p3_v2_dumpf.exe", "D_0.5180.bin", TAG + ".dumpf", TAG + ".dump", TAG + ".dumpx", TAG + ".out", TAG + ".err"):
        p = os.path.join(HERE, fn); say("  sha256 %s  %9d  %s" % (V.sha(p), os.path.getsize(p), fn))
    boxes = []
    for ln in open(os.path.join(HERE, TAG + ".dumpf")):
        f = ln.split(); v = [float(x) for x in f[0:5]]
        boxes.append(dict(box=tuple(v[0:4]), W=v[4], lev=int(f[5]), stop=float(f[6]), dec=float(f[7]), bd=[float(x) for x in f[8:13]], reg=f[13]))
    out = open(os.path.join(HERE, TAG + ".out")).read()
    say("final partition: %d boxes, levels %s" % (len(boxes), [sum(1 for b in boxes if b["lev"] == k) for k in range(MAXLEV + 1)]))
    # ---- (P) partition of the grid rectangle
    th = V.THF; w = 2 * th - 1; gam = float(CC["GAMMA"]); h = max(1, math.ceil(0.5 / w)); nu0 = min(2 * th / (2 * h - 1), gam)
    N1, N2 = 96, 64; N2b = max(2, N2 // 5); lo1 = math.floor(nu0 * 1000) / 1000; b0 = 0.5 * (3 * th - 1) - V.EMF
    st = (0.5 - lo1) / N1; e1 = [lo1 + i * st for i in range(N1)] + [0.5]
    st = (b0 - w) / N2; e2 = [w + i * st for i in range(N2)] + [b0]
    b = 1.0 / 3 + 1e-9; st2 = (b - b0) / N2b; e2 += [b0 + i * st2 for i in range(1, N2b)] + [b]
    final = {bx["box"]: bx for bx in boxes}; used = set(); dropped = []; bad = []; levbad = []
    assert len(final) == len(boxes)
    def kids(c):
        m1, m2 = 0.5 * (c[0] + c[1]), 0.5 * (c[2] + c[3])
        return [(c[0], m1, c[2], m2), (m1, c[1], c[2], m2), (c[0], m1, m2, c[3]), (m1, c[1], m2, c[3])]
    def has_desc(c, lev):
        if lev >= MAXLEV: return False
        return any(k in final or has_desc(k, lev + 1) for k in kids(c))
    def walk(c, lev):
        if c in final:
            used.add(c)
            if final[c]["lev"] != lev: levbad.append(c)
            return
        if lev < MAXLEV and has_desc(c, lev):
            for k in kids(c): walk(k, lev + 1)
            return
        (dropped if CC["zero_weight"](tuple(Fr(x) for x in c)) else bad).append(c)
    for i in range(N1):
        for j in range(len(e2) - 1): walk((e1[i], e1[i + 1], e2[j], e2[j + 1]), 0)
    okP = len(used) == len(final) and not bad and not levbad; ok &= okP
    say("(P) partition: grid %d x %d on [%r, %r] x [%r, %r], dyadic subdivision at double midpoints to level %d: %d of %d final boxes placed (each once, at its recorded level), "
        "%d absent cells all of weight 0 (exact rational test), %d absent cells of positive weight: %s"
        % (N1, len(e2) - 1, e1[0], e1[-1], e2[0], e2[-1], MAXLEV, len(used), len(final), len(dropped), len(bad), "ok" if okP else "FAIL"))
    for c in bad[:10]: say("      missing cell of positive weight %r" % (c,))
    # ---- (S)
    mp.mp.dps = 40; W_ = CC["W_"]; sb = mp.mpf(0)
    if Fr(e2[0]) > W_:
        q = Fr(e2[0]) / W_; nq = Fr(1, 2) / CC["nu"](Fr(0))
        sb = 2 * (mp.mpf(W_.denominator) / W_.numerator) * mp.log(mp.mpf(nq.numerator) / nq.denominator) * mp.log(mp.mpf(q.numerator) / q.denominator) * (1 + mp.mpf(10) ** -30)
    say("(S) domain outside the grid: contribution <= %s" % mp.nstr(sb, 3))
    # ---- (W)
    with Pool(procs) as pool: wu = [mp.mpf(x) for x in pool.map(_w_job, [bx["box"] for bx in boxes], chunksize=64)]
    ratios = [mp.mpf(bx["W"]) / u for bx, u in zip(boxes, wu) if u > 0]
    okW = min(ratios) >= 1 - mp.mpf(10) ** -12; ok &= okW
    say("(W) weights: W(Q) / independent upper bound (7 levels, exact rational regions, 40-digit logarithms): minimum %s over %d boxes of positive weight, %d boxes of independent weight 0; "
        "ratios below 1 are double rounding of the program (tolerance 1e-12; not a rigorous inequality): %s" % (mp.nstr(min(ratios), 17), len(ratios), len(boxes) - len(ratios), "ok" if okW else "FAIL"))
    wmax = max((u / mp.mpf(bx["W"]) - 1) for bx, u in zip(boxes, wu) if u > 0)
    tot_w = sum(Fr(max(mp.mpf(bx["W"]), u * (1 + mp.mpf(10) ** -30)).__float__()) * 0 for bx, u in zip(boxes, wu)) if False else None
    # ---- (T)
    tot = sum(Fr(bx["W"]) * Fr(min(bx["stop"], bx["dec"])) for bx in boxes)
    T = mp.mpf(tot.numerator) / tot.denominator
    Tw = sum(max(mp.mpf(bx["W"]), u) * mp.mpf(min(bx["stop"], bx["dec"])) for bx, u in zip(boxes, wu))     # with W replaced by max(W, independent bound)
    total = float(re.search(r"TOTAL loss <= ([\d.]+)", out).group(1))
    okT = T + sb < 1 and abs(float(T) - total) < 6e-6 and Tw + sb < 1; ok &= okT
    say("(T) total: sum_Q W(Q) min(stop(Q), dec(Q)) over the %d final boxes = %s (exact rational sum of the doubles of the file); with W replaced by max(W, independent bound): %s; "
        "plus the strip: %s; program prints %.5f; 1 - total = %s: %s"
        % (len(boxes), mp.nstr(T, 15), mp.nstr(Tw, 15), mp.nstr(Tw + sb, 15), total, mp.nstr(1 - Tw - sb, 6), "ok" if okT else "FAIL"))
    # ---- by region / by term from the file
    regs = {}
    for bx in boxes:
        g = regs.setdefault(bx["reg"], [0, 0.0, 0.0, 0]); g[0] += 1; g[1] += bx["W"] * bx["stop"]; g[2] += bx["W"] * min(bx["stop"], bx["dec"]); g[3] += bx["dec"] < bx["stop"]
    pr = {r[0]: r for r in re.findall(r"^  ([A-F\-])\s+(\d+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)%", out, re.M)}
    okR = all(k in pr and int(pr[k][1]) == g[0] and abs(float(pr[k][2]) - g[1]) < 6e-6 and abs(float(pr[k][3]) - g[2]) < 6e-6 and abs(float(pr[k][4]) - 100.0 * g[3] / g[0]) < 0.051 for k, g in regs.items()) and len(pr) == len(regs)
    ok &= okR
    say("(Rg) region table recomputed from the file: " + "  ".join("%s %d %.5f %.5f %.1f%%" % (k, g[0], g[1], g[2], 100.0 * g[3] / g[0]) for k, g in sorted(regs.items())) + ": %s" % ("agrees with the printout" if okR else "DIFFERS from the printout"))
    bs = [0.0] * 5; m5 = 0.0
    for bx in boxes:
        if bx["dec"] < bx["stop"]:
            for q in range(4): bs[q + 1] += bx["W"] * bx["bd"][q]
            m5 += bx["W"] * bx["bd"][4]
        else: bs[0] += bx["W"] * bx["stop"]
    bt = [float(x) for x in re.search(r"by term: 2-fold stop ([\d.]+), 4-fold F\* ([\d.]+), six-fold branch ([\d.]+), role reversal ([\d.]+), cross-hyperplane ([\d.]+)", out).groups()]
    okB = all(abs(x - y) < 6e-6 for x, y in zip(bs, bt)); ok &= okB
    say("(Tm) terms recomputed from the file: 2-fold stop %.5f, 4-fold F* %.5f, six-fold branch %.5f (six-fold stops %.5f, Mid %.5f), role reversal %.5f, cross-hyperplane %.5f, sum %.5f: %s"
        % (bs[0], bs[1], bs[2], bs[2] - m5, m5, bs[3], bs[4], sum(bs), "agrees with the printout" if okB else "DIFFERS from the printout"))
    # ---- (G), (St)
    zero = [bx for bx in boxes if bx["stop"] == 0.0]
    stb = [bx for bx in boxes if 0 < bx["stop"] <= bx["dec"]]
    with Pool(procs) as pool:
        g = pool.map(_g_job, [bx["box"] for bx in zero], chunksize=4)
        py = pool.map(_stop_job, [bx["box"] for bx in stb], chunksize=4)
    ok &= all(g)
    say("(G) %d boxes with stop(Q) = 0; inside the asymptotic region by the independent test: %d %s" % (len(zero), sum(g), "ok" if all(g) else "(NOT all confirmed)"))
    rel = [p / bx["stop"] - 1 for p, bx in zip(py, stb)]
    okS = all(r <= 1e-6 for r in rel); ok &= okS
    say("(St) %d boxes carried by stop(Q) (contribution %.6f; with the second implementation %.6f): second implementation / program - 1 in [%.2e, %.2e]: %s"
        % (len(stb), sum(bx["W"] * bx["stop"] for bx in stb), sum(bx["W"] * p for p, bx in zip(py, stb)), min(rel), max(rel),
           "program never below the second implementation (tolerance 1e-6)" if okS else "FAIL"))
    for r, bx in sorted(zip(rel, stb), key=lambda q: -q[0])[:5]:
        if r > 1e-6: say("      box %r: program %r, ratio - 1 = %.3e" % (bx["box"], bx["stop"], r))
    dec = [bx for bx in boxes if bx["dec"] < bx["stop"]]
    say("     %d boxes carried by dec(Q) (contribution %.6f): NOT recomputed" % (len(dec), sum(bx["W"] * bx["dec"] for bx in dec)))
    say("NOT CHECKED: dec(Q) (%.1f%% of the total); rounding errors of the program (plain double arithmetic); the Proposition D table; run-to-run reproducibility (see the comparison of the two runs)."
        % (100 * sum(bx["W"] * bx["dec"] for bx in dec) / float(T)))
    say("RESULT: %s   [%.0f s]" % ("all checks passed (partition, weights, exact total, stop-carried boxes); this is not a rigorous certificate" if ok else "FAILURES (see above)", time.time() - t0))
    open(os.path.join(HERE, "verify_final_0.5180.log"), "w", encoding="utf8").write("\n".join(L) + "\n")
    return ok


if __name__ == "__main__":
    V.make_si()
    sys.exit(0 if main() else 1)
