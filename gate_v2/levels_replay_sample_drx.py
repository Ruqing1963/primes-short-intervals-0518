"""levels_replay_sample_drx.py -- exact verification of the sieving levels of the run L2_0.5180_mid1_dec1_drx on a sample
of its outer boxes (final boxes of the partition), by replay with a trace (options lvreplay=, lvtrace= of
bhp_gm_p3_v2_drx.exe) and ../levels_ledger_check.py.  This is levels_replay_sample.py (run drm) with the names of the
run changed and one more check: the number of groupings which the exact test |M| <= 1/2 rejects in the replay of a box
(line X of the replay) must equal the number in the ledger of the run (line X of the box; none = 0).

Sample: the four boxes in which the referee of the second round traced levels above the admissible bound in the
previous run (rows 5289, 6610, 5975, 5642 of L2_0.5180_mid1_dec1_drl.dumpf, counted from 1; located in the new run
by their end points), and NRAND final boxes carried by dec(Q), drawn with a fixed seed.
Then the fixed regression cases FIXED_ROWS (rows of the final table of this run).  Boxes may also be named on the
command line as level:index after NRAND; then only these are replayed.
For each box: the replay must reproduce stop, dec and the number of cells of the checkpoint and the digest of the
ledger of the run; then every level of the trace is checked in exact rational arithmetic.  The trace (about 300 bytes
per level) is deleted after the check.  One thread.
Usage: python levels_replay_sample_drx.py [NRAND=12]      -> levels_replay_sample_drx.log (appended)
"""
import os, random, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import levels_ledger_check as LC

TAG = "L2_0.5180_mid1_dec1_drx"
ARGS = ("0.51800 mt=6 tol=5e-6 prune=0 propc=1 gm=1 propd=1 gmd=1 hd=0.0025 dref=2 eps0=1e-5 ceps=4 p12=1 p12up=0 maxlev=2 maxref=5000 "
        "use_mid=1 use_multiblock=0 loadD=D_0.5180_dr.bin use_dec=1 dec_no_d0_n1=1 dec_fixed_level=1 threads=1").split()
REFEREE_ROWS = (5289, 6610, 5975, 5642)
# Fixed regression case (third referee report, end of Section 4): row 6411 of the final table of this run (level 1, index 7116),
# the box of the failed tiling check of crosscheck_inner_v2 on the run drm; its levels are checked against the exact bound.
FIXED_ROWS = (6411,)
LOG = os.path.join(HERE, "levels_replay_sample_drx.log")


def say(s):
    print(s, flush=True); open(LOG, "a", encoding="utf8").write(s + "\n")


def main():
    nrand = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    ck = {}
    for ln in open(os.path.join(HERE, TAG + ".ckpt")):
        t = ln.split()
        if len(t) == 18 and t[0] == "B" and t[17] == "E": ck[(int(t[1]), int(t[2]))] = t
    led, conflicts = LC.read_ledger(os.path.join(HERE, TAG + ".levels"))
    final = [l.split() for l in open(os.path.join(HERE, TAG + ".dumpf")) if l.strip() and not l.startswith("#")]
    bybox = {tuple(float.fromhex(x) for x in t[3:7]): k for k, t in ck.items()}
    def key_of(row):                        # a row of a .dumpf: a1l a1h a2l a2h (decimal, 17 digits) ...
        return bybox.get(tuple(float(x) for x in row[0:4]))
    old = [l.split() for l in open(os.path.join(HERE, "L2_0.5180_mid1_dec1_drl.dumpf")) if l.strip() and not l.startswith("#")]
    sel = []
    for r in REFEREE_ROWS:
        k = key_of(old[r - 1]); sel.append((k, "row %d of the previous final table" % r))
    rnd = random.Random(20261221)
    cand = [key_of(t) for t in final]
    cand = [k for k in cand if k is not None and float.fromhex(ck[k][9]) < float.fromhex(ck[k][8]) and k not in [s[0] for s in sel]]
    for k in rnd.sample(cand, nrand): sel.append((k, "random"))
    for r in FIXED_ROWS:                    # appended after the draw, so that the random sample does not depend on them
        k = key_of(final[r - 1])
        if k not in [q[0] for q in sel]: sel.append((k, "row %d of the final table of this run (fixed regression case)" % r))
    if len(sys.argv) > 2:      # explicit boxes "level:index" (fixed regression cases) instead of the sample
        sel = [((int(a.split(":")[0]), int(a.split(":")[1])), "named on the command line") for a in sys.argv[2:]]
    xled = {}
    for ln in open(os.path.join(HERE, TAG + ".levels")):
        u = ln.split()
        if len(u) == 4 and u[0] == "X": xled[(int(u[1]), int(u[2]))] = int(u[3])
    say("levels_replay_sample_drx.py  %s  run %s: %d records, %d final boxes, ledger %d boxes; sample: %d boxes" % (time.strftime("%Y-%m-%dT%H:%M:%S"), TAG, len(ck), len(final), len(led), len(sel)))
    allok = True; nlev = 0
    for n, (k, why) in enumerate(sel):
        if k is None: say("box %d (%s): NOT FOUND in the new run" % (n, why)); allok = False; continue
        t = ck[k]
        open(os.path.join(HERE, "lvs_replay.tmp"), "w").write("%s %s %s %s %s %s %s\n" % (t[1], t[2], t[3], t[4], t[5], t[6], t[7]))
        t0 = time.time()
        r = subprocess.run([os.path.join(HERE, "..", "bhp_gm_p3_v2_drx.exe")] + ARGS + ["lvreplay=lvs_replay.tmp", "lvtrace=lvs_trace.tmp"], cwd=HERE, capture_output=True, text=True)
        open(os.path.join(HERE, "lvs_replay.out"), "w").write(r.stdout)
        tr = time.time() - t0
        say("box %d: level %s index %s (%s), [%s, %s] x [%s, %s], %d levels in the ledger; replay %.0f s, exit %d" %
            (n, t[1], t[2], why, float.fromhex(t[3]), float.fromhex(t[4]), float.fromhex(t[5]), float.fromhex(t[6]), led[k][1], tr, r.returncode))
        import io, contextlib
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            ok = LC.cmd_trace([os.path.join(HERE, "lvs_trace.tmp"), os.path.join(HERE, TAG + ".levels"), "0.518", os.path.join(HERE, "lvs_replay.out"), os.path.join(HERE, TAG + ".ckpt")])
        for l in buf.getvalue().splitlines(): say("    " + l)
        xr = [int(u.split()[3]) for u in r.stdout.splitlines() if u.startswith("X ")]
        okx = len(xr) == 1 and xr[0] == xled.get(k, 0)
        say("    groupings rejected by the exact test |M| <= 1/2: replay %s, ledger of the run %d: %s" % (xr[0] if xr else "?", xled.get(k, 0), "ok" if okx else "DIFFER"))
        ok = ok and okx
        nlev += led[k][1]; allok = allok and ok and r.returncode == 0
        try: os.remove(os.path.join(HERE, "lvs_trace.tmp"))
        except OSError: pass
    say("SUMMARY: %d boxes, %d levels; %s" % (len(sel), nlev, "all checks passed" if allok and not conflicts else "FAILURES"))


if __name__ == "__main__":
    main()
