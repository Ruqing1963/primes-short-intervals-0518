"""drx_replay_test.py -- regression test of bhp_gm_p3_v2_drx.exe (make_v2_drx_cpp.py: |M| <= 1/2 decided exactly)
against the records of the run L2_0.5180_mid1_dec1_drm.

Sample: final boxes of the drm run carried by dec(Q): NHALF with alpha_1^+ = 1/2 exactly (where the upper end of
|M| = alpha_1 equals 1/2 for the grouping (p_1 | p_2)), and NRAND drawn with a fixed seed among those with at most
MAXCELL cells of alpha_3.  Each box is replayed on one thread (lvreplay=); the replay must reproduce stop, dec and
the number of cells of the drm checkpoint and the number and the digest of the levels of the drm ledger, and must
report 0 groupings rejected by the exact test (line X).
Usage: python drx_replay_test.py [NHALF=3] [NRAND=5] [MAXCELL=120]      -> drx_replay_test.log (appended)
"""
import os, random, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
TAG = "L2_0.5180_mid1_dec1_drm"
ARGS = ("0.51800 mt=6 tol=5e-6 prune=0 propc=1 gm=1 propd=1 gmd=1 hd=0.0025 dref=2 eps0=1e-5 ceps=4 p12=1 p12up=0 maxlev=2 maxref=5000 "
        "use_mid=1 use_multiblock=0 loadD=D_0.5180_dr.bin use_dec=1 dec_no_d0_n1=1 dec_fixed_level=1 threads=1").split()
LOG = os.path.join(HERE, "drx_replay_test.log")


def say(s):
    print(s, flush=True); open(LOG, "a", encoding="utf8").write(s + "\n")


def main():
    nhalf = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    nrand = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    maxcell = int(sys.argv[3]) if len(sys.argv) > 3 else 120
    ck = {}
    for ln in open(os.path.join(HERE, TAG + ".ckpt")):
        t = ln.split()
        if len(t) == 18 and t[0] == "B" and t[17] == "E": ck[(int(t[1]), int(t[2]))] = t
    led = {}
    for ln in open(os.path.join(HERE, TAG + ".levels")):
        t = ln.split()
        if len(t) == 11 and t[0] == "V" and t[10] == "E": led[(int(t[1]), int(t[2]))] = (int(t[7]), int(t[8], 16))
    final = set()
    for l in open(os.path.join(HERE, TAG + ".dumpf")):
        if l.strip() and not l.startswith("#"): final.add(tuple(float(x) for x in l.split()[0:4]))
    fin = [k for k, t in ck.items() if tuple(float.fromhex(x) for x in t[3:7]) in final and float.fromhex(t[9]) < float.fromhex(t[8])]
    fin.sort()
    rnd = random.Random(20261222)
    half = [k for k in fin if float.fromhex(ck[k][4]) == 0.5 and int(ck[k][10]) <= 4 * maxcell]
    small = [k for k in fin if int(ck[k][10]) <= maxcell and k not in half]
    sel = [(k, "alpha_1^+ = 1/2") for k in rnd.sample(half, min(nhalf, len(half)))] + [(k, "random") for k in rnd.sample(small, min(nrand, len(small)))]
    say("drx_replay_test.py  %s  against %s: %d final boxes carried by dec, %d of them with alpha_1^+ = 1/2; sample %d boxes" %
        (time.strftime("%Y-%m-%dT%H:%M:%S"), TAG, len(fin), len([k for k in fin if float.fromhex(ck[k][4]) == 0.5]), len(sel)))
    allok = True; nlev = 0
    for n, (k, why) in enumerate(sel):
        t = ck[k]
        open(os.path.join(HERE, "drx_replay.tmp"), "w").write(" ".join(t[1:8]) + "\n")
        t0 = time.time()
        r = subprocess.run([os.path.join(HERE, "..", "bhp_gm_p3_v2_drx.exe")] + ARGS + ["lvreplay=drx_replay.tmp"], cwd=HERE, capture_output=True, text=True)
        R = X = None
        for ln in r.stdout.splitlines():
            u = ln.split()
            if u and u[0] == "R": R = u
            if u and u[0] == "X": X = u
        ok = (r.returncode == 0 and R is not None and X is not None and float.fromhex(R[3]) == float.fromhex(t[8]) and float.fromhex(R[4]) == float.fromhex(t[9])
              and int(R[5]) == int(t[10]) and (int(R[6]), int(R[7], 16)) == led[k] and int(X[3]) == 0)
        say("box %d: level %s index %s (%s), [%s, %s] x [%s, %s], %s cells, %d levels; replay %.0f s, exit %d; rejected by the exact test: %s; stop, dec, cells, number and digest of the levels %s"
            % (n, t[1], t[2], why, float.fromhex(t[3]), float.fromhex(t[4]), float.fromhex(t[5]), float.fromhex(t[6]), t[10], led[k][0], time.time() - t0, r.returncode,
               X[3] if X else "?", "IDENTICAL to the drm records" if ok else "DIFFER"))
        if not ok and r.stderr: say("    stderr: " + r.stderr.strip()[:300])
        nlev += led[k][0]; allok = allok and ok
    try: os.remove(os.path.join(HERE, "drx_replay.tmp"))
    except OSError: pass
    say("SUMMARY: %d boxes, %d levels; %s" % (len(sel), nlev, "all checks passed" if allok else "FAILURES"))


if __name__ == "__main__":
    main()
