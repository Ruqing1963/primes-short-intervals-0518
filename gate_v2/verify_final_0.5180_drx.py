"""verify_final_0.5180_drx.py -- checks on the run L2_0.5180_mid1_dec1_drx (bhp_gm_p3_v2_drx.exe: the directed program of
make_v2_dr_cpp.py with the sieving levels rounded down by make_v2_drl_cpp.py, referee report 2026-12-16, point 1, and the range of |M| enlarged before the level is computed
by make_v2_drm_cpp.py, second referee report 2026-12-19, point 1; and the condition |M| <= 1/2 decided exactly by
make_v2_drx_cpp.py, third referee report 2026-12-22, point 3).
Derived from verify_final_0.5180_dr.py; changes: file names; the digest of the executable is reported only if the file
is present (it is not part of the release); the log is written to a NEW file (never overwritten): verify_final_0.5180_drx.log,
or verify_final_0.5180_drx.<time>.log if that exists; option --stdout: write no file at all.
Run checked: final partition .dumpf (29067 boxes), bit-exact checkpoint .ckpt (all boxes of all levels), .out, .err.
Same independent definitions as verify_0.5180.py / verify_final_0.5180.py, plus checks which the checkpoint makes possible.
  (F)  files and digests
  (C)  checkpoint: one record per box of every level; level totals; the refinement rule of the program re-applied to the
       records reproduces the next level and the final partition; the .dumpf agrees with the records
  (P)  the final boxes tile the grid (exact), (S) strip outside the grid, (W) weights against an independent upper bound
  (T)  total in exact rational arithmetic against the printed bound
  (Rg), (Tm) printed tables recomputed from the file
  (G)  boxes with stop = 0 lie in the asymptotic region; (St) stop-carried boxes by the second implementation
  (X)  comparison with the floating-point run (level 0 box by box; totals)
  (H)  the exact test |M| <= 1/2: lines X of the ledger; (R) records compared with the run drm, if its files are present
NOT covered: dec(Q) is not recomputed (no second implementation of the decomposition bounds exists).
Usage:  python verify_final_0.5180_drx.py [procs] [--stdout]   -> verify_final_0.5180_drx.log (a new file)
"""
import importlib.util, math, os, re, sys, time
from fractions import Fraction as Fr
from multiprocessing import Pool
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("v0518", os.path.join(HERE, "verify_0.5180.py")); V = importlib.util.module_from_spec(spec); spec.loader.exec_module(V)
CC = V.CC; TAG = "L2_0.5180_mid1_dec1_drx"; FTAG = "L2_0.5180_mid1_dec1_safe_dumpf"; MAXLEV = 2
TOL = 5e-6; NEAR = 1.5; MAXREF = 5000
FILES = ["../make_v2_dr_cpp.py", "../make_v2_drl_cpp.py", "../make_v2_drm_cpp.py", "../bhp_gm_p3_v2_dr.cpp", "../bhp_gm_p3_v2_drl.cpp", "../bhp_gm_p3_v2_drm.cpp", "../make_v2_drx_cpp.py", "../bhp_gm_p3_v2_drx.cpp", "../ia_core.h", "../bhp_gm_p3_v2_drx.exe", "../bhp_gm_p3_v2_dumpf.cpp", "D_0.5180_dr.bin", "run_v2_L2_0.5180_drx.ps1",
         TAG + ".dumpf", TAG + ".ckpt", TAG + ".levels", TAG + ".dump", TAG + ".dumpx", TAG + ".out", TAG + ".err"]


def _w_job(b): return mp.nstr(CC["weight_up"](tuple(Fr(x) for x in b)), 25)
def _stop_job(b): return V.si().stop_bound(*b, gq=128)[0]
def _g_job(b): return V.in_G(b)


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    procs = int(args[0]) if args else 12
    t0 = time.time(); L = []; ok = True
    def say(s): L.append(s); print(s, flush=True)
    say("verify_final_0.5180_drx.py  started %s  (%d processes); command: python verify_final_0.5180_drx.py %d" % (time.strftime("%Y-%m-%dT%H:%M:%S"), procs, procs))
    for fn in FILES:
        p = os.path.join(HERE, fn)
        if not os.path.exists(p) and fn.endswith(".exe"): say("  (executable %s not present: not part of the release, digest not reported)" % fn); continue
        say("  sha256 %s  %9d  %s" % (V.sha(p), os.path.getsize(p), fn))
    dsame = open(os.path.join(HERE, "D_0.5180_dr.bin"), "rb").read() == open(os.path.join(HERE, "D_0.5180.bin"), "rb").read()
    say("(F) Proposition D table D_0.5180_dr.bin (built by the directed program) is %s the table D_0.5180.bin of the floating-point runs" % ("byte-identical to" if dsame else "DIFFERENT from"))
    boxes = []
    for ln in open(os.path.join(HERE, TAG + ".dumpf")):
        f = ln.split(); v = [float(x) for x in f[0:5]]
        boxes.append(dict(box=tuple(v[0:4]), W=v[4], lev=int(f[5]), stop=float(f[6]), dec=float(f[7]), bd=[float(x) for x in f[8:13]], bds=f[8:13], reg=f[13]))
    out = open(os.path.join(HERE, TAG + ".out")).read(); err = open(os.path.join(HERE, TAG + ".err")).read()
    say("final partition: %d boxes, levels %s; exit line of the run: %s" % (len(boxes), [sum(1 for b in boxes if b["lev"] == k) for k in range(MAXLEV + 1)], out.strip().splitlines()[-1].strip()))
    # ---- (H) the exact test |M| <= 1/2
    xl = [ln.split() for ln in open(os.path.join(HERE, TAG + ".levels")) if ln.startswith("X ")]
    say("(H) exact test |M| <= 1/2: %d outer boxes with a line X in the ledger, %d groupings rejected; lines of the program: %s"
        % (len(xl), sum(int(t[3]) for t in xl if len(t) == 4), " | ".join(l.strip() for l in out.splitlines() if "DRX" in l or "rejected" in l)))
    # ---- (R) records of the previous run (program without the exact test)
    PT = "L2_0.5180_mid1_dec1_drm"
    if os.path.exists(os.path.join(HERE, PT + ".ckpt")):
        a = sorted(open(os.path.join(HERE, TAG + ".ckpt")).read().splitlines()[1:]); b = sorted(open(os.path.join(HERE, PT + ".ckpt")).read().splitlines()[1:])
        fa = open(os.path.join(HERE, TAG + ".dumpf"), "rb").read(); fb = open(os.path.join(HERE, PT + ".dumpf"), "rb").read()
        la = sorted(l for l in open(os.path.join(HERE, TAG + ".levels")) if l.startswith("V ")); lb = sorted(l for l in open(os.path.join(HERE, PT + ".levels")) if l.startswith("V "))
        say("(R) against the run %s (same program without the exact test): checkpoint records %s (%d / %d), final table .dumpf %s, ledger lines V %s (%d / %d)"
            % (PT, "identical as sets" if a == b else "DIFFERENT", len(a), len(b), "byte-identical" if fa == fb else "DIFFERENT", "identical as sets" if set(la) == set(lb) else "DIFFERENT", len(set(la)), len(set(lb))))
        if not xl and not (a == b and fa == fb and set(la) == set(lb)): ok = False; say("    FAIL: nothing was rejected, so the records must be those of the previous run")
    # ---- (C) checkpoint
    ck = [dict() for _ in range(MAXLEV + 1)]; lines = open(os.path.join(HERE, TAG + ".ckpt")).read().splitlines(); dup = 0
    say("(C) checkpoint header: %s" % lines[0])
    for ln in lines[1:]:
        t = ln.split()
        if len(t) != 18 or t[0] != "B" or t[-1] != "E": ok = False; say("    malformed record: %r" % ln[:80]); continue
        v = [float.fromhex(x) for x in t[3:10]]; lev, idx = int(t[1]), int(t[2])
        dup += idx in ck[lev]
        ck[lev][idx] = dict(box=tuple(v[0:4]), W=v[4], stop=v[5], dec=v[6], ncell=int(t[10]), bd=[float.fromhex(x) for x in t[11:17]])
    perr = dict((int(a), (int(b), float(c))) for a, b, c in re.findall(r"level (\d): (\d+) boxes, total ([\d.]+)", err))
    cur = [ck[0][i] for i in range(len(ck[0]))]; done = []; okC = dup == 0 and all(sorted(ck[l]) == list(range(len(ck[l]))) for l in range(MAXLEV + 1)); ncell = 0
    def kids(c):
        m1, m2 = 0.5 * (c[0] + c[1]), 0.5 * (c[2] + c[3])
        return [(c[0], m1, c[2], m2), (m1, c[1], c[2], m2), (c[0], m1, m2, c[3]), (m1, c[1], m2, c[3])]
    for lev in range(MAXLEV + 1):
        U = [b["W"] * min(b["stop"], b["dec"]) for b in cur]; ncell += sum(b["ncell"] for b in cur)
        dsum = 0.0
        for b in done: dsum += b["W"] * min(b["stop"], b["dec"])
        csum = 0.0
        for u in U: csum += u
        tl = dsum + csum
        okl = lev in perr and perr[lev][0] == len(cur) and abs(perr[lev][1] - tl) < 6e-6; okC &= okl
        say("    level %d: %d records, running total %.12f (program printed %d boxes, %.5f): %s" % (lev, len(cur), tl, perr.get(lev, (0, 0))[0], perr.get(lev, (0, 0))[1], "ok" if okl else "FAIL"))
        idx = [i for i, b in enumerate(cur) if U[i] > TOL and lev < MAXLEV and b["dec"] < NEAR * b["stop"]]
        idx.sort(key=lambda i: -U[i])                     # the program sorts by decreasing contribution and keeps the first MAXREF
        cut = idx[MAXREF - 1:MAXREF + 1]
        tie = len(cut) == 2 and U[cut[0]] == U[cut[1]]
        if tie: say("    level %d: tie at the cut-off of the %d largest boxes (order not reproducible from the values)" % (lev, MAXREF)); okC = False
        ref = set(idx[:MAXREF]); nxt = []
        for i, b in enumerate(cur):
            if i not in ref: done.append(dict(b, lev=lev)); continue
            nxt += [k for k in kids(b["box"])]
        if lev == MAXLEV: break
        # the children of positive weight are the records of the next level, in this order
        recs = [ck[lev + 1][i] for i in range(len(ck[lev + 1]))]; pos = set(r["box"] for r in recs)
        seq = [k for k in nxt if k in pos]
        okn = [r["box"] for r in recs] == seq; okC &= okn
        zero = [k for k in nxt if k not in pos]; zbad = [k for k in zero if not CC["zero_weight"](tuple(Fr(x) for x in k))]
        okC &= not zbad
        say("    level %d -> %d: refinement rule (W min(stop,dec) > %g, dec < %g stop, the %d largest) selects %d boxes; their %d children: %d are the records of level %d in the same order (%s), "
            "%d have no record, all of weight 0 by the exact test (%s)" % (lev, lev + 1, TOL, NEAR, MAXREF, len(ref), len(nxt), len(seq), lev + 1, "ok" if okn else "FAIL", len(zero), "ok" if not zbad else "FAIL: %d" % len(zbad)))
        cur = recs
    fin = {b["box"]: b for b in boxes}; dn = {b["box"]: b for b in done}
    same = len(fin) == len(dn) == len(boxes) and all(k in dn and dn[k]["lev"] == b["lev"] and dn[k]["W"] == b["W"] and dn[k]["stop"] == b["stop"] and dn[k]["dec"] == b["dec"]
                                                     and ["%.9g" % x for x in dn[k]["bd"][1:6]] == b["bds"] for k, b in fin.items())
    order = [b["box"] for b in boxes] == [b["box"] for b in done]
    ac = int(re.search(r"(\d+) alpha_3 cells", out).group(1))
    okC &= same and order and ac == ncell; ok &= okC
    say("    final partition rebuilt from the records: %d boxes; identical to the .dumpf (boxes, levels, W, stop, dec bit for bit; breakdown to the 9 digits written; same order): %s; alpha_3 cells %d (printed %d): %s"
        % (len(done), "ok" if same and order else "FAIL", ncell, ac, "ok" if ac == ncell else "FAIL"))
    # ---- (P) partition of the grid rectangle
    th = V.THF; w = 2 * th - 1; gam = float(CC["GAMMA"]); h = max(1, math.ceil(0.5 / w)); nu0 = min(2 * th / (2 * h - 1), gam)
    N1, N2 = 96, 64; N2b = max(2, N2 // 5); lo1 = math.floor(nu0 * 1000) / 1000; b0 = 0.5 * (3 * th - 1) - V.EMF
    st = (0.5 - lo1) / N1; e1 = [lo1 + i * st for i in range(N1)] + [0.5]
    st = (b0 - w) / N2; e2 = [w + i * st for i in range(N2)] + [b0]
    b = 1.0 / 3 + 1e-9; st2 = (b - b0) / N2b; e2 += [b0 + i * st2 for i in range(1, N2b)] + [b]
    final = fin; used = set(); dropped = []; bad = []; levbad = []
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
    okW = min(ratios) >= 1; ok &= okW
    say("(W) weights: W(Q) / independent upper bound (7 levels, exact rational regions, 40-digit logarithms): minimum %s, maximum %s over %d boxes of positive weight, %d boxes of independent weight 0; "
        "required: W(Q) >= independent bound for every box (the directed program computes W on the box enlarged by 1e-12 with upward logarithms): %s"
        % (mp.nstr(min(ratios), 17), mp.nstr(max(ratios), 12), len(ratios), len(boxes) - len(ratios), "ok" if okW else "FAIL"))
    # ---- (T)
    tot = sum(Fr(bx["W"]) * Fr(min(bx["stop"], bx["dec"])) for bx in boxes)
    T = mp.mpf(tot.numerator) / tot.denominator
    total = float(re.search(r"TOTAL loss <= ([\d.]+)", out).group(1))
    up = float.fromhex(re.search(r"total: [\d.]+;  upward-rounded sum [\d.]+ = (0x[0-9a-fp.+-]+)", out).group(1))
    t12 = float.fromhex(re.search(r"TOTAL with 12 decimals [\d.]+ = (0x[0-9a-fp.+-]+)", out).group(1))
    okT = T <= up and Fr(up) * (1 + Fr(1, 10 ** 9)) <= Fr(t12) and T + sb <= t12 and t12 <= total < 1 and "(< 1: PASS)" in out; ok &= okT
    say("(T) total: sum_Q W(Q) min(stop(Q), dec(Q)) over the %d final boxes = %s (exact rational sum of the doubles of the file) <= upward-rounded sum of the program %s; "
        "times (1 + 1e-9) <= %s (exact rational comparison); exact sum plus the strip %s <= that value; program prints TOTAL loss <= %.5f (rounded up); 1 - %.5f = %.5f: %s"
        % (len(boxes), mp.nstr(T, 15), mp.nstr(mp.mpf(up), 15), mp.nstr(mp.mpf(t12), 15), mp.nstr(T + sb, 15), total, total, 1 - total, "ok" if okT else "FAIL"))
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
    okS = all(r <= 1e-7 for r in rel); ok &= okS
    say("(St) %d boxes carried by stop(Q) (contribution %.6f; with the second implementation %.6f): second implementation / program - 1 in [%.2e, %.2e]: %s"
        % (len(stb), sum(bx["W"] * bx["stop"] for bx in stb), sum(bx["W"] * p for p, bx in zip(py, stb)), min(rel), max(rel),
           "agreement within 1e-7 from above (Paper 1: [-1.4e-8, +1.8e-9]; the second implementation is not rounded outwards)" if okS else "FAIL"))
    for r, bx in sorted(zip(rel, stb), key=lambda q: -q[0])[:5]:
        if r > 1e-7: say("      box %r: program %r, ratio - 1 = %.3e" % (bx["box"], bx["stop"], r))
    dec = [bx for bx in boxes if bx["dec"] < bx["stop"]]
    say("     %d boxes carried by dec(Q) (contribution %.6f): NOT recomputed" % (len(dec), sum(bx["W"] * bx["dec"] for bx in dec)))
    # ---- (X) comparison with the floating-point run
    fx = {}
    for ln in open(os.path.join(HERE, FTAG + ".dumpx")):
        t = ln.split(); fx[tuple(float(x) for x in t[1:5])] = (float(t[5]), float(t[6]), float(t[7]))
    r0 = [(b["W"] * min(b["stop"], b["dec"])) / (fx[b["box"]][0] * min(fx[b["box"]][1], fx[b["box"]][2])) for b in ck[0].values() if b["box"] in fx and fx[b["box"]][0] * min(fx[b["box"]][1], fx[b["box"]][2]) > 0]
    below = sum(1 for x in r0 if x < 1); s0d = sum(b["W"] * min(b["stop"], b["dec"]) for b in ck[0].values()); s0f = sum(v[0] * min(v[1], v[2]) for v in fx.values())
    wlow = sum(1 for b in ck[0].values() if b["W"] < fx[b["box"]][0])
    say("(X) against the floating-point run %s: level 0, %d boxes with the same edges: totals %.6f (directed) / %.6f (float) = %.6f; per-box ratio of W min(stop, dec) in [%.6f, %.6f], "
        "below 1 in %d boxes (not analysed box by box; known causes of a smaller directed value: the float program reads its table of F at the upper node of a 1e-3 grid and adds 1e-6, "
        "and the adaptive subdivision of the inner cells differs between the two programs); directed W < float W in %d boxes; "
        "final totals %.5f / 0.99079 = %.6f" % (FTAG, len(r0), s0d, s0f, s0d / s0f, min(r0), max(r0), below, wlow, float(T), float(T) / 0.9907942531546))
    say("NOT CHECKED: dec(Q) (%.1f%% of the total) has no second implementation; the legality tests are protected by the margin 4 eps0 and the error budget, not by interval evaluation; "
        "the Proposition D table is not recomputed (see verify_supplement_0.5180.log for the point sample on the identical table)." % (100 * sum(bx["W"] * bx["dec"] for bx in dec) / float(T)))
    say("RESULT: %s   [%.0f s]" % ("all checks passed (checkpoint and refinement, partition, weights, exact total, stop-carried boxes)" if ok else "FAILURES (see above)", time.time() - t0))
    if "--stdout" not in sys.argv:
        lp = os.path.join(HERE, "verify_final_0.5180_drx.log")
        if os.path.exists(lp): lp = os.path.join(HERE, "verify_final_0.5180_drx.%s.log" % time.strftime("%Y%m%d-%H%M%S"))
        with open(lp, "x", encoding="utf8") as f: f.write("\n".join(L) + "\n")
        print("log written to", lp)
    return ok


if __name__ == "__main__":
    V.make_si()
    sys.exit(0 if main() else 1)
