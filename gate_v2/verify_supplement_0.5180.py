"""verify_supplement_0.5180.py -- supplementary checks for the run at theta = 0.518 (see verify_final_0.5180.py).
  (1) run-to-run comparison of the two full runs (level-0 dumps and printed totals);
  (2) dec(Q): NOT recomputed here (no second implementation of the Mid / Dec branches exists) -- the script only lists
      the 30 largest dec-carried boxes so that a later check knows where to look;
  (3) Proposition D table: pointwise necessary condition at sample points of accepted cells, exact rational LP of
      stop_independent.py (theta = 0.518); rejected cells are on the safe side and are only described;
  (4) SHA256SUMS.txt.
Floating-point checks; nothing here turns the run into a rigorous certificate.
Usage:  python verify_supplement_0.5180.py [procs]   -> verify_supplement_0.5180.log
"""
import importlib.util, os, random, re, sys, time, itertools
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("v0518", os.path.join(HERE, "verify_0.5180.py")); V = importlib.util.module_from_spec(spec); spec.loader.exec_module(V)
A, B = "L2_0.5180_mid1_dec1_safe", "L2_0.5180_mid1_dec1_safe_dumpf"
TH = 0.518; KAP = 1 - TH; EM = 4e-5; DEL = 1e-4 + EM; DH = 0.0025; ND = 202; NS = 40; TOLP = 1e-9


def _cell_job(arg):
    """worst value over the sample points and s of  min(E_full + delta, E_cl + c s)  (must be <= 0 at every point of an accepted cell)"""
    iM, i1, i2 = arg
    SI = V.si(); SI.gcap = lambda a: SI.DG            # every g <= 12 allowed (most favourable valid choice)
    lo = (iM * DH, i1 * DH, i2 * DH); hi = ((iM + 1) * DH, (i1 + 1) * DH, (i2 + 1) * DH)
    pts = [p for p in itertools.product(*zip(lo, hi))] + [tuple(0.5 * (a + b) for a, b in zip(lo, hi))]
    worst = -1e9; npt = 0
    for p in pts:
        k = 1 - sum(p)
        if k <= 0 or k >= KAP + EM: continue          # no configuration / sup-norm case: nothing to check at this point
        npt += 1
        for j in range(1, NS):
            s = KAP * j / NS
            ef = SI.propD_point(p, p, p, s, True) + DEL
            v = ef if ef <= TOLP else min(ef, SI.propD_point(p, p, p, s, False) + DEL * s)
            worst = max(worst, v)
    return npt, worst


def main():
    procs = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    t0 = time.time(); L = []
    def say(s=""): L.append(s); print(s, flush=True)
    say("verify_supplement_0.5180.py  started %s  (%d processes); command: python verify_supplement_0.5180.py %d" % (time.strftime("%Y-%m-%dT%H:%M:%S"), procs, procs))
    # ------------------------------------------------------------------ (1)
    say("(1) RUN-TO-RUN COMPARISON  (%s = run of 2026-12-10, %s = run of 2026-12-11/12; same arguments, 14 threads)" % (A, B))
    have = all(os.path.exists(os.path.join(HERE, t + e)) for t in (A, B) for e in (".dumpx", ".dump", ".out", ".err"))
    say("    both sets of files present: %s.  NOTE: dump/dumpx hold the LEVEL-0 boxes only; the final partition exists for the second run only (.dumpf)," % have)
    say("    so the comparison box by box is possible at level 0 only; later levels are compared through the printed totals.")
    ra = [ln.split() for ln in open(os.path.join(HERE, A + ".dumpx"))]; rb = [ln.split() for ln in open(os.path.join(HERE, B + ".dumpx"))]
    geo = sum(1 for x, y in zip(ra, rb) if x[0:6] != y[0:6]); stp = sum(1 for x, y in zip(ra, rb) if x[6] != y[6]); lab = sum(1 for x, y in zip(ra, rb) if x[13] != y[13])
    dd = [(abs(float(x[7]) - float(y[7])), abs(float(x[7]) - float(y[7])) / max(abs(float(x[7])), 1e-300), int(x[0])) for x, y in zip(ra, rb) if x[7] != y[7]]
    la = [float(x[5]) * min(float(x[6]), float(x[7])) for x in ra]; lb = [float(y[5]) * min(float(y[6]), float(y[7])) for y in rb]
    say("    level 0: %d and %d boxes; index/edges/weight differ in %d boxes, stop(Q) in %d, region label in %d;" % (len(ra), len(rb), geo, stp, lab))
    if dd:
        ma = max(dd); mr = max(dd, key=lambda q: q[1])
        say("    dec(Q) differs in %d boxes: largest absolute difference %.3e (box %d), largest relative difference %.3e (box %d);" % (len(dd), ma[0], ma[2], mr[1], mr[2]))
    else: say("    dec(Q) identical in all boxes;")
    say("    level-0 totals %.12f and %.12f (difference %.3e); largest change of a box's loss W min(stop, dec): %.3e" % (sum(la), sum(lb), sum(lb) - sum(la), max(abs(x - y) for x, y in zip(la, lb))))
    for t in (A, B):
        err = open(os.path.join(HERE, t + ".err")).read(); out = open(os.path.join(HERE, t + ".out")).read()
        say("    %s: %s; alpha_3 cells %s" % (t, "; ".join("level %s: %s boxes, total %s" % m for m in re.findall(r"level (\d): (\d+) boxes, total ([\d.]+)", err)), re.search(r"(\d+) alpha_3 cells", out).group(1)))
    ds = [(abs(float(x[6]) - float(y[6])) / max(abs(float(x[6])), 1e-300)) for x, y in zip(ra, rb) if x[6] != y[6]]
    say("    stop(Q) differs in %d boxes, largest relative difference %.3e." % (len(ds), max(ds) if ds else 0.0))
    say("    CONCLUSION: the two runs are NOT bit-identical.  The boxes, weights and region labels agree exactly; stop(Q) and dec(Q) differ in the boxes")
    say("    counted above (sizes as printed); the level-0 totals differ by 6e-8, the level-1 totals in the fifth decimal, the final totals")
    say("    and all printed tables agree to the five decimals printed.")
    say("    CAUSE (experiments of 2026-12-12, files fpenv_test.cpp and the test described here): in this MinGW-w64 build the OpenMP worker threads run with x87")
    say("    control word 0x027f (53-bit precision) and the main thread with 0x037f (64-bit); the library exp() and pow() then differ in the last bit for")
    say("    17% and 32% of 200000 random arguments (log, sqrt: none).  The dynamic schedule decides which thread treats a box, and the adaptive bisections")
    say("    (c > tol tests) amplify a last-bit difference into a different cell subdivision.  With one thread the program is deterministic (box 877: the")
    say("    same dec in four single-thread runs); a copy of the source with the control word set to 0x037f at the start of the parallel region gives")
    say("    identical results with 1, 3, 4 and 14 threads on boxes 870-877.  It is therefore not a data race.  Each run evaluates a valid upper bound")
    say("    of the same kind; the published numbers should name ONE run (the second, which has the final partition).  The same effect can change")
    say("    single cells of the Proposition D table from run to run (the table is built in a parallel loop); the table file used is fixed by its hash.")
    say()
    # ------------------------------------------------------------------ (2)
    say("(2) dec(Q): NOT RECOMPUTED.")
    say("    A second implementation of dec(Q) would have to reproduce the whole decomposition (four-fold F*, six-fold branch with the Mid reversal,")
    say("    role reversal with Dec, cross-hyperplane case) with its adaptive cell search; no such implementation exists for the v2 program, and it is")
    say("    not something a short script can supply.  (For Paper 1 the inner cells of 24 boxes were compared with stop_independent.py through a")
    say("    harness copy of the C++ source, crosscheck_inner.py; that harness covers the four-fold term and the reversal slots, NOT Mid and NOT Dec.)")
    fin = []
    for ln in open(os.path.join(HERE, B + ".dumpf")):
        f = ln.split(); W, stop, dec = float(f[4]), float(f[6]), float(f[7])
        if dec < stop: fin.append((W * dec, f[13], int(f[5]), [float(x) for x in f[0:4]], dec, [W * float(x) for x in f[8:13]]))
    fin.sort(reverse=True); totd = sum(x[0] for x in fin)
    say("    For reference: %d boxes are carried by dec(Q), contribution %.6f.  The 30 largest contribute %.6f (%.2f%%): regions %s; %d of them have a Mid part."
        % (len(fin), totd, sum(x[0] for x in fin[:30]), 100 * sum(x[0] for x in fin[:30]) / totd, {r: sum(1 for x in fin[:30] if x[1] == r) for r in "ABCD-"}, sum(1 for x in fin[:30] if x[5][4] > 0)))
    say("    The loss is spread thinly: no sample of 30 boxes covers a relevant share of it.  first five (W dec, region, level, box, four-fold, six-fold, reversal, cross, Mid part):")
    for x in fin[:5]: say("      %.6f %s L%d [%.6f, %.6f] x [%.6f, %.6f]  %.6f %.6f %.6f %.6f  %.6f" % (x[0], x[1], x[2], x[3][0], x[3][1], x[3][2], x[3][3], x[5][0], x[5][1], x[5][2], x[5][3], x[5][4]))
    say("    Rounding: the margin 4 eps0 = 4e-5 protects the legality TESTS (comparisons of affine forms of the box corners, errors ~1e-15); it does not")
    say("    protect the accumulated VALUES.  For those the only protection is the distance 1 - 0.99079 = 0.0092; in Paper 1 (theta = 0.52) the directed-")
    say("    rounding program gave 0.92737 against 0.92689 in plain doubles (+0.0005).  No directed-rounding build of the v2 program exists.")
    say()
    # ------------------------------------------------------------------ (3)
    say("(3) PROPOSITION D TABLE  D_0.5180.bin")
    d = open(os.path.join(HERE, "D_0.5180.bin"), "rb").read(); k0 = d.index(b"\n") + 1; T = d[k0:]
    say("    header %r; %d cells = 202^3 (three-dimensional, cell width 0.0025, symmetric in the last two indices); accepted %d = %.4f" % (d[:k0].decode().strip(), len(T), sum(T), sum(T) / len(T)))
    sym = all(T[(a * ND + b) * ND + c] == T[(a * ND + c) * ND + b] for a in range(0, ND, 3) for b in range(ND) for c in range(b))
    say("    symmetry T[iM][i1][i2] = T[iM][i2][i1] on every third layer: %s" % ("ok" if sym else "FAIL"))
    rng = random.Random(20261212)
    def nontrivial(c):
        kp = 1 - (c[0] + c[1] + c[2]) * DH; km = 1 - (c[0] + c[1] + c[2] + 3) * DH
        return kp > 0 and km < KAP + EM
    acc, rej = [], []
    while len(acc) < 30 or len(rej) < 20:
        c = (rng.randrange(ND), rng.randrange(ND), rng.randrange(ND))
        if not nontrivial(c) or c in acc or c in rej: continue
        v = T[(c[0] * ND + c[1]) * ND + c[2]]
        if v and len(acc) < 30: acc.append(c)
        elif not v and len(rej) < 20:
            nb = [(c[0] + e[0], c[1] + e[1], c[2] + e[2]) for e in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))]
            if any(all(0 <= x < ND for x in q) and T[(q[0] * ND + q[1]) * ND + q[2]] for q in nb): rej.append(c)      # rejected with an accepted neighbour
    with Pool(procs) as pool: res = pool.map(_cell_job, acc + rej, chunksize=1)
    ra_, rr_ = res[:30], res[30:]
    bad = [(c, r) for c, r in zip(acc, ra_) if r[1] > TOLP]
    say("    test at a point p of a cell (theta = 0.518, exact rational LP of stop_independent.py with exact sizes at p, every g <= 12, margin EM = 4e-5):")
    say("      for s = kappa j/40, j = 1..39 (at s = 0 both E vanish):  E_full(p, s) <= -delta  or  E_cl(p, s) + c s <= 0   (c = delta = 1.4e-4).  This must hold at EVERY point of an")
    say("      accepted cell; it is a necessary condition, tested at the 8 corners and the centre (points with k <= 0 or k >= kappa are skipped).")
    say("    30 random accepted cells (seed 20261212, cells with 0 < k somewhere and k < kappa): %d points tested; largest value of min(E_full + delta, E_cl + c s) = %.3e;"
        % (sum(r[0] for r in ra_), max(r[1] for r in ra_)))
    say("      cells with a violation (> 1e-9): %d %s" % (len(bad), "ok" if not bad else "-> " + "; ".join("cell %r: %.3e" % (c, r[1]) for c, r in bad)))
    nv = sum(1 for r in rr_ if r[1] > TOLP)
    say("    20 random rejected cells with an accepted neighbour: a rejected cell is on the SAFE side (the program then does not use Proposition D there),")
    say("      so no agreement is required.  For information: in %d of the 20 the condition fails at one of the 9 points (the rejection is forced); in the other %d"
        " it holds at all 9 points (rejected by the cell bound, or failing elsewhere in the cell)." % (nv, 20 - nv))
    say("    This is a sample of a necessary condition at points, in floating point with exact LP solutions; it is not a proof that the accepted cells are")
    say("    correct (that needs the bound on the whole cell: Lemma 5.2 / crosscheck_inner.py (D) of Paper 1, not repeated here).")
    say()
    # ------------------------------------------------------------------ (4)
    okD = not bad
    say("RESULT: (1) runs not bit-identical, cause identified, totals agree to 5 decimals; (2) dec(Q) not recomputed; (3) Proposition D sample: %s   [%.0f s]" % ("no violation" if okD else "VIOLATIONS", time.time() - t0))
    open(os.path.join(HERE, "verify_supplement_0.5180.log"), "w", encoding="utf8").write("\n".join(L) + "\n")
    files = ["../bhp_gm_p3_v2.cpp", "../bhp_gm_p3_v2.exe", "../bhp_gm_p3_v2_dumpf.cpp", "../bhp_gm_p3_v2_dumpf.exe", "D_0.5180.bin", "D_0.5180.err",
             A + ".dump", A + ".dumpx", A + ".out", A + ".err", B + ".dump", B + ".dumpx", B + ".dumpf", B + ".out", B + ".err",
             "run_v2_L2_0.5180.ps1", "run_v2_L2_0.5180_dumpf.ps1", "fpenv_test.cpp",
             "verify_0.5180.py", "verify_0.5180.log", "verify_final_0.5180.py", "verify_final_0.5180.log", "verify_supplement_0.5180.py", "verify_supplement_0.5180.log"]
    with open(os.path.join(HERE, "SHA256SUMS.txt"), "w", encoding="utf8", newline="\n") as fp:
        for fn in files:
            p = os.path.join(HERE, fn)
            if os.path.exists(p): fp.write("%s  %s\n" % (V.sha(p), fn))
    print("SHA256SUMS.txt written (%d files)" % sum(os.path.exists(os.path.join(HERE, f)) for f in files))
    return okD


if __name__ == "__main__":
    V.make_si()
    sys.exit(0 if main() else 1)
