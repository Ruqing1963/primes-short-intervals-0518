"""verify_0.5180.py -- what can be checked independently of bhp_gm_p3_v2.exe about the run L2_0.5180_mid1_dec1_safe
from the files that exist.  It reuses, with theta = 259/500 substituted for 13/25, the definitions of
bhp_audit/release_bhp_0.5200/check_certificate.py (domain, regions, weights: exact rational arithmetic) and
stop_independent.py (second, pure-Python implementation of the stop bound).

IMPORTANT LIMITS (also printed in the log):
  * the program is a floating-point build (its source says "FLOATING POINT EXPERIMENT ONLY - not a certificate");
    there is no directed-rounding build of v2 (Mid + Dec);
  * dump= / dumpx= are written at LEVEL 0 ONLY: the files hold the 4405 level-0 boxes (total 1.20963), not the
    29061 final boxes whose total is 0.99079.  The final partition was never written to disk, so the final total
    cannot be re-added or re-checked box by box; only the level-0 boxes that were never refined are final boxes.
Usage:  python verify_0.5180.py [procs]   -> verify_0.5180.log
"""
import math, os, re, sys, time, tempfile, hashlib
from fractions import Fraction as Fr
from multiprocessing import Pool
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
REL = next(p for p in (os.environ.get("P1_RELEASE", ""), os.path.normpath(os.path.join(HERE, "..", "..", "bhp_audit", "release_bhp_0.5200")),   # Paper 1: see ../deps_p1/README.md
                       os.path.normpath(os.path.join(HERE, "..", "deps_p1"))) if p and os.path.exists(os.path.join(p, "stop_independent.py")))
TAG = "L2_0.5180_mid1_dec1_safe"
TMP = os.path.join(tempfile.gettempdir(), "verify_05180_mod")
THF = 0.518; TOL = 5e-6; NEAR = 1.5; EMF = 4e-5

# ---- definitions of check_certificate.py (everything before the file reader), theta = 259/500
src = open(os.path.join(REL, "check_certificate.py"), encoding="utf8").read()
src = src[src.index("HERE = "):src.index("# ---- reading the boxes file")]
assert "TH = Fr(13, 25)" in src and "GAMMA = Fr(2, 25)" in src
src = src.replace("TH = Fr(13, 25)", "TH = Fr(259, 500)")
src = re.sub(r"GAMMA = Fr\(2, 25\)[^\n]*", "GAMMA = max(min(4 * TH - 2, ((8 * k - 4) * TH - (4 * k - 3)) / (4 * k - 1), (24 * k * TH - (12 * k + 1)) / (4 * k - 1)) for k in range(1, 41))", src)
CC = {"math": math, "os": os, "Fr": Fr, "mp": mp, "__file__": os.path.join(REL, "check_certificate.py")}
exec(src, CC)


def si():
    """stop_independent.py with the single substitution TH = 0.52 -> TH = 0.518"""
    if TMP not in sys.path: sys.path.insert(0, TMP)
    import stop_independent_0518 as SI
    return SI


def make_si():
    os.makedirs(TMP, exist_ok=True)
    s = open(os.path.join(REL, "stop_independent.py"), encoding="utf8").read()
    assert s.count("\nTH = 0.52\n") == 1
    open(os.path.join(TMP, "stop_independent_0518.py"), "w", encoding="utf8").write(s.replace("\nTH = 0.52\n", "\nTH = 0.518\n"))


def in_G(b):
    SI = si(); lo, hi = [b[0], b[2]], [b[1], b[3]]
    blocks = [(1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (-1.0, -1.0, 1.0)]
    rng = [SI.arange(f, lo, hi) for f in blocks]
    for L in range(3):
        if not (rng[L][0] > SI.EM and rng[L][1] < SI.GAM - SI.EM): continue
        M, N = [j for j in range(3) if j != L]
        f = tuple(x - y for x, y in zip(blocks[M], blocks[N])); mn, mx = SI.arange(f, lo, hi)
        if mn > -SI.WW + SI.EM and mx < SI.WW - SI.EM: return True
    smn, smx = sum(r[0] for r in rng), sum(r[1] for r in rng)
    amx = [min(r[1], 1.0 - (smn - r[0])) for r in rng]; am = [max(r[0], 1.0 - (smx - r[1])) for r in rng]
    return min(am) >= 0.02 and SI.propC_groups(am, amx)


def _stop_job(b):
    return si().stop_bound(*b, gq=128)[0]


def _w_job(b):
    return mp.nstr(CC["weight_up"](tuple(Fr(x) for x in b)), 25)


def sha(fn):
    h = hashlib.sha256()
    with open(fn, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""): h.update(blk)
    return h.hexdigest()


def main():
    procs = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    t0 = time.time(); L = []; ok = True
    def say(s): L.append(s); print(s, flush=True)
    say("verify_0.5180.py  started %s  (python %s, mpmath %s, %d processes)" % (time.strftime("%Y-%m-%dT%H:%M:%S"), sys.version.split()[0], mp.__version__, procs))
    say("command: python verify_0.5180.py %d      (in %s)" % (procs, "paper4_short_intervals_plus/gate_v2"))
    say("SCOPE: floating-point run, no directed rounding; %s.dump/.dumpx contain the LEVEL-0 boxes only." % TAG)
    say("       The 29061 final boxes (total 0.99079) are not on disk: the bound 0.99079 is NOT re-derived here.")
    for fn in ("../bhp_gm_p3_v2.cpp", "../bhp_gm_p3_v2.exe", "D_0.5180.bin", TAG + ".dump", TAG + ".dumpx", TAG + ".out", TAG + ".err"):
        p = os.path.join(HERE, fn); say("  sha256 %s  %9d  %s" % (sha(p), os.path.getsize(p), fn))
    TH, GAMMA, B0, W_ = CC["TH"], CC["GAMMA"], CC["B0"], CC["W_"]
    say("theta = %s, Gamma = %s = %.9f, beta0 = (3 theta - 1)/2 = %s (program: minus EM = 4e-5 -> %.5f), w = 2 theta - 1 = %s, nu(0) = %s"
        % (TH, GAMMA, float(GAMMA), B0, float(B0) - EMF, W_, CC["nu"](Fr(0))))
    # ---- (F) the two dumps
    dx = []
    for ln in open(os.path.join(HERE, TAG + ".dumpx")):
        f = ln.split(); dx.append((int(f[0]),) + tuple(float(x) for x in f[1:8]) + tuple(float(x) for x in f[8:13]) + (f[13],))
    dd = [tuple(float(x) for x in ln.split()) for ln in open(os.path.join(HERE, TAG + ".dump"))]
    okF = len(dx) == len(dd) and all(a[0] == i and a[1:8] == b for i, (a, b) in enumerate(zip(dx, dd)))
    ok &= okF
    say("(F) dump and dumpx: %d and %d lines, indices 0..%d in order, the seven common fields identical as doubles: %s" % (len(dd), len(dx), len(dx) - 1, "ok" if okF else "FAIL"))
    boxes = [dict(idx=a[0], box=a[1:5], W=a[5], stop=a[6], dec=a[7], bd=a[8:13], reg=a[13]) for a in dx]
    # ---- (P) level-0 partition
    th = THF; w = 2 * th - 1; gam = float(GAMMA); h = max(1, math.ceil(0.5 / w)); nu0 = min(2 * th / (2 * h - 1), gam)
    N1, N2 = 96, 64; N2b = max(2, N2 // 5); lo1 = math.floor(nu0 * 1000) / 1000; b0 = 0.5 * (3 * th - 1) - EMF
    st = (0.5 - lo1) / N1; e1 = [lo1 + i * st for i in range(N1)] + [0.5]
    st = (b0 - w) / N2; e2 = [w + i * st for i in range(N2)] + [b0]
    b = 1.0 / 3 + 1e-9; st2 = (b - b0) / N2b; e2 += [b0 + i * st2 for i in range(1, N2b)] + [b]
    final = {bx["box"]: bx for bx in boxes}; used = 0; dropped = []; bad = []
    for i in range(N1):
        for j in range(len(e2) - 1):
            c = (e1[i], e1[i + 1], e2[j], e2[j + 1])
            if c in final: used += 1
            elif CC["zero_weight"](tuple(Fr(x) for x in c)): dropped.append(c)
            else: bad.append(c)
    okP = used == len(final) and not bad; ok &= okP
    say("(P) level-0 partition: grid %d x %d cells on [%r, %r] x [%r, %r] rebuilt; %d of %d dumped boxes are grid cells, %d other cells all of weight 0 "
        "(outside the domain or inside B u F, exact rational test, %d dyadic levels), %d cells of positive weight missing: %s"
        % (N1, len(e2) - 1, e1[0], e1[-1], e2[0], e2[-1], used, len(final), len(dropped), CC["DEPTH"], len(bad), "ok" if okP else "FAIL"))
    for c in bad[:10]: say("      missing cell %r" % (c,))
    # ---- (S) strip of the domain outside the grid
    assert Fr(e1[0]) <= CC["nu"](Fr(0)) and Fr(e1[-1]) >= Fr(1, 2) and Fr(e2[-1]) >= Fr(1, 3)
    mp.mp.dps = 40
    sb = mp.mpf(0)
    if Fr(e2[0]) > W_:
        q = Fr(e2[0]) / W_; nq = Fr(1, 2) / CC["nu"](Fr(0))
        sb = 2 * (mp.mpf(W_.denominator) / W_.numerator) * mp.log(mp.mpf(nq.numerator) / nq.denominator) * mp.log(mp.mpf(q.numerator) / q.denominator) * (1 + mp.mpf(10) ** -30)
    say("(S) domain outside the grid: alpha_2 in [w, %r) only; contribution <= %s (weight 2, density <= 1/w)" % (e2[0], mp.nstr(sb, 3)))
    # ---- (W) weights
    with Pool(procs) as pool: wu = [mp.mpf(x) for x in pool.map(_w_job, [bx["box"] for bx in boxes], chunksize=16)]
    ratios = [mp.mpf(bx["W"]) / u for bx, u in zip(boxes, wu) if u > 0]
    nzero = sum(1 for bx, u in zip(boxes, wu) if u == 0)
    okW = min(ratios) >= 1 - mp.mpf(10) ** -12; ok &= okW      # boxes with independent weight 0 and W > 0 are on the safe side
    say("(W) weights: W(Q) / (independent upper bound for the integral of the weight over Q, %d levels) has minimum %s, maximum %s over %d boxes; "
        "%d boxes with independent weight 0.  The program computes W in plain double arithmetic at 4 levels, so ratios below 1 by rounding "
        "(tolerance 1e-12) are accepted and are NOT a rigorous inequality: %s" % (CC["DEPTH"], mp.nstr(min(ratios), 17), mp.nstr(max(ratios), 6), len(ratios), nzero, "ok" if okW else "FAIL"))
    # ---- (T0) level-0 total
    tot0 = sum(Fr(bx["W"]) * Fr(min(bx["stop"], bx["dec"])) for bx in boxes)
    err = open(os.path.join(HERE, TAG + ".err")).read(); out = open(os.path.join(HERE, TAG + ".out")).read()
    lv = [(int(a), int(b_), float(c), int(d)) for a, b_, c, d in re.findall(r"level (\d): (\d+) boxes, total ([\d.]+), (\d+)s", err)]
    okT = abs(float(tot0) - lv[0][2]) < 6e-6 and lv[0][1] == len(boxes); ok &= okT
    say("(T0) level-0 total: sum W min(stop, dec) over the %d dumped boxes = %s (exact rational sum of the doubles); program: level 0: %d boxes, total %.5f: %s"
        % (len(boxes), mp.nstr(mp.mpf(tot0.numerator) / tot0.denominator, 12), lv[0][1], lv[0][2], "ok" if okT else "FAIL"))
    # ---- (R) which level-0 boxes are final boxes of the run (refinement rule of the program)
    fin0 = [bx for bx in boxes if not (bx["W"] * min(bx["stop"], bx["dec"]) > TOL and bx["dec"] < NEAR * bx["stop"])]
    levs = [int(x) for x in re.search(r"levels \[(\d+), (\d+), (\d+)\]", out).groups()]
    nfin = int(re.search(r"(\d+) final outer boxes", out).group(1))
    okR = len(fin0) == levs[0] and sum(levs) == nfin and 4 * (len(boxes) - len(fin0)) >= lv[1][1]; ok &= okR
    s_fin0 = sum(Fr(bx["W"]) * Fr(min(bx["stop"], bx["dec"])) for bx in fin0)
    say("(R) refinement rule (W min > tol = 5e-6 and dec < 1.5 stop) applied to the dump: %d level-0 boxes are never refined; program: levels [%d, %d, %d], sum %d "
        "(= %d final boxes); %d refined boxes give at most %d children, program has %d at level 1: %s"
        % (len(fin0), levs[0], levs[1], levs[2], sum(levs), nfin, len(boxes) - len(fin0), 4 * (len(boxes) - len(fin0)), lv[1][1], "ok" if okR else "FAIL"))
    say("    these %d boxes contribute %.6f to the final total 0.99079; the other %.6f comes from %d boxes of levels 1, 2 that are not on disk"
        % (len(fin0), float(s_fin0), 0.99079 - float(s_fin0), levs[1] + levs[2]))
    # ---- (G) boxes with stop = 0
    zero = [bx for bx in boxes if bx["stop"] == 0.0]
    ng = sum(in_G(bx["box"]) for bx in zero)
    say("(G) %d level-0 boxes with stop(Q) = 0; inside the asymptotic region by the independent test: %d %s" % (len(zero), ng, "ok" if ng == len(zero) else "(NOT all confirmed)"))
    ok &= ng == len(zero)
    # ---- (St) stop bound of the final level-0 boxes carried by stop
    stb = [bx for bx in fin0 if 0 < bx["stop"] <= bx["dec"]]
    with Pool(procs) as pool: py = pool.map(_stop_job, [bx["box"] for bx in stb], chunksize=4)
    rel = [p / bx["stop"] - 1 for p, bx in zip(py, stb)]
    okS = all(r <= 1e-6 for r in rel); ok &= okS
    c_st = sum(bx["W"] * bx["stop"] for bx in stb); c_py = sum(bx["W"] * p for p, bx in zip(py, stb))
    say("(St) %d final level-0 boxes carried by stop(Q) (regions %s; contribution %.6f): second implementation / program - 1 in [%.2e, %.2e]; "
        "sum with the second implementation %.6f: %s"
        % (len(stb), " ".join("%s:%d" % (r, sum(1 for bx in stb if bx["reg"] == r)) for r in "ABCDEF-"), c_st, min(rel), max(rel), c_py,
           "program never below the second implementation (tolerance 1e-6)" if okS else "FAIL (program below the second implementation)"))
    for r, bx in sorted(zip(rel, stb), key=lambda q: -q[0])[:5]:
        if r > 1e-6: say("      box %d %r: program %r, second implementation ratio - 1 = %.3e" % (bx["idx"], bx["box"], bx["stop"], r))
    rest = [bx for bx in fin0 if bx["dec"] < bx["stop"]]
    say("     %d final level-0 boxes carried by dec(Q) (contribution %.6f): not recomputed" % (len(rest), sum(bx["W"] * bx["dec"] for bx in rest)))
    # ---- (O) internal consistency of the printed summary
    regs = re.findall(r"^  ([A-F\-])\s+(\d+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)%", out, re.M)
    sreg = sum(float(r[3]) for r in regs); nreg = sum(int(r[1]) for r in regs)
    bt = [float(x) for x in re.search(r"by term: 2-fold stop ([\d.]+), 4-fold F\* ([\d.]+), six-fold branch ([\d.]+), role reversal ([\d.]+), cross-hyperplane ([\d.]+)  \(sum ([\d.]+)\)", out).groups()]
    mid = [float(x) for x in re.search(r"of the six-fold branch ([\d.]+), six-fold stops ([\d.]+), Mid \(reversed five-fold terms\) ([\d.]+)", out).groups()]
    total = float(re.search(r"TOTAL loss <= ([\d.]+)", out).group(1))
    okO = nreg == nfin and abs(sreg - total) < 4e-5 and abs(sum(bt[:5]) - bt[5]) < 3e-5 and abs(bt[5] - total) < 1e-5 and abs(mid[1] + mid[2] - mid[0]) < 2e-5 and abs(lv[2][2] - total) < 1e-9
    ok &= okO
    say("(O) printed summary: region box counts add to %d (final boxes %d); region losses add to %.5f, terms add to %.5f (printed sum %.5f), six-fold stops + Mid = %.5f "
        "(six-fold branch %.5f), level-2 line %.5f, TOTAL %.5f: %s (rounded to 5 decimals; consistency of the printout only)"
        % (nreg, nfin, sreg, sum(bt[:5]), bt[5], mid[1] + mid[2], mid[0], lv[2][2], total, "ok" if okO else "FAIL"))
    # ---- (D) the Proposition D table: format, and comparison with the tables of the same parameters made on 2026-11-30 / 12-07
    d = open(os.path.join(HERE, "D_0.5180.bin"), "rb").read(); k = d.index(b"\n") + 1
    okD = d[:k] == b"PROPD 202 0.0025 0.518 1\n" and len(d) - k == 202 ** 3 and set(d[k:]) <= {0, 1}; ok &= okD
    acc = sum(d[k:])
    say("(D) D_0.5180.bin: header %r, %d = 202^3 cells with values 0/1, accepted %d = %.4f (program: 0.7019): %s" % (d[:k].decode().strip(), len(d) - k, acc, acc / (len(d) - k), "ok" if okD else "FAIL"))
    for fn in ("propd_p12_cells_0.518.bin", "propd_ju_cells_0.5180.bin"):
        p = os.path.join(HERE, "..", fn)
        if not os.path.exists(p): continue
        o = open(p, "rb").read(); ko = o.index(b"\n") + 1
        up = sum(1 for x, y in zip(d[k:], o[ko:]) if x > y); dn = sum(1 for x, y in zip(d[k:], o[ko:]) if x < y)
        say("    vs ../%s (older program, header %r): %d cells accepted only here, %d only there -- the tables are NOT identical, so this is no confirmation" % (fn, o[:ko].decode().strip(), up, dn))
    say("    no independent recomputation of the table was made (no cell was re-derived with the exact LP of stop_independent.propD_lp)")
    say("NOT CHECKED: dec(Q) of any box; the %d final boxes of levels 1 and 2 (partition, weights, values); the final total 0.99079 itself;" % (levs[1] + levs[2]))
    say("             rounding errors of the program (no directed rounding); the Proposition D table beyond the format check and byte comparison in (D).")
    say("RESULT: %s   [%.0f s]" % ("all checks that could be made passed; the bound 0.99079 remains a floating-point result of one program, not independently verified" if ok else "FAILURES (see above)", time.time() - t0))
    open(os.path.join(HERE, "verify_0.5180.log"), "w", encoding="utf8").write("\n".join(L) + "\n")
    return ok


if __name__ == "__main__":
    make_si()
    sys.exit(0 if main() else 1)
