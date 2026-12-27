"""levels_ledger_check.py -- exact verification of the levels recorded by bhp_gm_p3_v2_drm (options levels=, lvreplay=,
lvtrace= of make_v2_drm_cpp.py).  Pure Python, exact rational arithmetic, one thread.

  python levels_ledger_check.py ledger <levels file> <ckpt file> [theta]
      every box of the checkpoint has a ledger line with the same end points; repeated lines of a box agree;
      the smallest level of every box is at least w - 1e-12.
  python levels_ledger_check.py trace <trace file> <levels file> [theta] [replay stdout] [ckpt file] [nox]
      for every box of the trace (written by lvreplay= with lvtrace=):
        - the digest and the number of levels recomputed from the trace equal those of the END line, of the ledger
          of the run and (if given) of the replay output, whose stop, dec, ncell are compared with the checkpoint;
        - for every level entered: the range of |M| recorded equals the range obtained by repeating the program's
          floating-point operations on the recorded end points for the recorded grouping; the level equals the
          level function of the program (the mirror tested by levels_pad_check.py); and the level does not exceed
          the EXACT infimum of nu over the EXACT range of |M| (theta = the decimal fraction, rational arithmetic).
      If a replay output is given, every box of the trace must have exactly one line R in it, and if a checkpoint is
      given, a record there; a missing, repeated or conflicting line is a failure.  (Until 2026-12-26 the files were
      read with the default encoding: a replay output beginning with a byte order mark, as PowerShell writes it, then
      gave no line R, and the comparison with the replay and the checkpoint was silently skipped.  Found by the
      referee of the fourth round.  The files are now read with or without the mark.)
      Rules added on 2026-12-27 (fifth referee report: the script accepted a repeated identical line R, a changed
      smallest level in the line R, and changed end points in the line BOX, which is not part of the digest):
        - the lines R and X are COUNTED by box; "exactly one" means one line, and two identical lines are a failure;
        - the four end points of the line BOX of the trace must equal those of the ledger line and of the
          checkpoint record of the box;
        - the smallest level is recomputed from the lines L and must equal the last field of the line R and the
          smallest level of the ledger line;
        - the line X (number of groupings which the exact test of |M| <= 1/2 rejected in the replay) is an
          acceptance condition and not only a display: the box must have exactly one line X, and its number must
          equal that of the ledger of the run (a line X there, or 0 if there is none; in the run of the paper there
          is none, so the number must be 0).  A replay output of a program without the exact test (drm) has no
          lines X; for it the last argument nox must be given, and then lines X are neither required nor allowed.
Sites: 1 adm (M = sum of the sizes with digit 0), 2 rev_adm, 3 mid_adm, 4 gadm with the blocks of Dec (h = 1 - a1 - a2 -
a3 ...), 5, 6 the cross-hyperplane rule (upper end 1/2: the level must not exceed w).
Exit code 1 on any failure.
"""
import math, os, struct, sys, time
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from levels_pad_check import Levels, T_REV, T_MID, T_DEC, HALF

M64 = (1 << 64) - 1


def mix(h, x):
    return (h ^ ((x + 0x9e3779b97f4a7c15 + ((h << 6) & M64) + (h >> 2)) & M64)) & M64


def bits(x):
    return struct.unpack("<Q", struct.pack("<d", x))[0]


def rd(fn):
    """text file, with or without a byte order mark (a file written by a redirection in PowerShell begins with one;
    read with the default encoding its first line would begin with the mark and would not be recognised)"""
    with open(fn, "rb") as fp: b = fp.read(2)
    return open(fn, encoding="utf-16" if b in (b"\xff\xfe", b"\xfe\xff") else "utf-8-sig")


def read_replay(fn):
    """lines R (stop, dec, ncell, number of levels, digest, smallest level) and X (groupings rejected by the exact
    test) of the output of a replay, by box.  Returns rep[box] = the LIST of the lines R of the box and rej[box] =
    the LIST of the numbers of its lines X: the caller requires lists of length one."""
    rep = {}; rej = {}
    for ln in rd(fn):
        t = ln.split()
        if len(t) == 9 and t[0] == "R":
            key = (int(t[1]), int(t[2]))
            rep.setdefault(key, []).append((float.fromhex(t[3]), float.fromhex(t[4]), int(t[5]), int(t[6]), int(t[7], 16), float.fromhex(t[8])))
        elif len(t) == 4 and t[0] == "X":
            rej.setdefault((int(t[1]), int(t[2])), []).append(int(t[3]))
    return rep, rej


def read_ledger_x(fn):
    """lines X of the ledger of a run (written only for a box with rejected groupings): box -> number"""
    x = {}
    for ln in rd(fn):
        t = ln.split()
        if len(t) == 4 and t[0] == "X": x[(int(t[1]), int(t[2]))] = x.get((int(t[1]), int(t[2])), 0) + int(t[3])
    return x


def read_ledger(fn):
    led = {}; conflicts = 0
    for ln in rd(fn):
        t = ln.split()
        if len(t) != 11 or t[0] != "V" or t[10] != "E": continue                 # a torn last line is ignored
        key = (int(t[1]), int(t[2])); val = (tuple(float.fromhex(x) for x in t[3:7]), int(t[7]), int(t[8], 16), float.fromhex(t[9]))
        if key in led and led[key] != val: conflicts += 1
        led[key] = val
    return led, conflicts


def read_ckpt(fn):
    ck = {}
    for ln in rd(fn):
        t = ln.split()
        if len(t) != 18 or t[0] != "B" or t[17] != "E": continue
        ck[(int(t[1]), int(t[2]))] = dict(box=tuple(float.fromhex(x) for x in t[3:7]), W=float.fromhex(t[7]), stop=float.fromhex(t[8]),
                                           dec=float.fromhex(t[9]), ncell=int(t[10]))
    return ck


def cmd_ledger(a):
    led, conflicts = read_ledger(a[0]); ck = read_ckpt(a[1]); L = Levels(a[2] if len(a) > 2 else "0.518")
    wmin = L.W - Fr(1, 10 ** 12)
    missing = [k for k in ck if k not in led]
    diff = [k for k in ck if k in led and led[k][0] != ck[k]["box"]]
    low = [k for k in led if led[k][1] > 0 and Fr(led[k][3]) < wmin]
    n = sum(v[1] for k, v in led.items() if k in ck)
    gmin = min((v[3] for v in led.values() if v[1] > 0), default=None)
    print(f"ledger {os.path.basename(a[0])}: {len(led)} boxes; checkpoint {os.path.basename(a[1])}: {len(ck)} boxes")
    print(f"  boxes of the checkpoint without a ledger line: {len(missing)}; with other end points: {len(diff)}; conflicting repeated lines: {conflicts}")
    print(f"  levels entered (boxes of the checkpoint): {n}; smallest level {gmin!r} = w - {float(L.W - Fr(gmin)):.3e}; boxes with a level below w - 1e-12: {len(low)}")
    ok = not missing and not diff and not conflicts and not low
    print("RESULT:", "all checks passed" if ok else "FAILURES")
    return ok


def exact_check(L, site, code, nblk, n, lo, hi, ml, mh, v, cache):
    """returns '' or a description of the failure"""
    if site == 7: return ""
    if site in (5, 6):
        if mh != 0.5: return "cross-hyperplane level with an upper end other than 1/2"
        if v != L.nu_pad(ml, mh): return "level differs from the level function"
        return "" if Fr(v) <= L.W else "level above w"
    if site == 1:
        idx = [i for i in range(n) if (code // 3 ** i) % 3 == 0]
        cml = cmh = 0.0; ML = MH = Fr(0)
        for i in idx: cml += lo[i]; cmh += hi[i]; ML += Fr(lo[i]); MH += Fr(hi[i])
    else:
        T = {2: T_REV, 3: T_MID, 4: T_DEC}[site]
        rows = [j for j in range(nblk) if (code // 3 ** j) % 3 == 0]
        f = [sum(T[j][i] for j in rows) for i in range(6)]
        cml = cmh = float(f[5]); ML = MH = Fr(f[5])
        for i in range(n):
            c = float(f[i])
            if c > 0: cml += c * lo[i]; cmh += c * hi[i]; ML += f[i] * Fr(lo[i]); MH += f[i] * Fr(hi[i])
            elif c < 0: cml += c * hi[i]; cmh += c * lo[i]; ML += f[i] * Fr(hi[i]); MH += f[i] * Fr(lo[i])
        if cml < 0.0: cml = 0.0
    if cml != ml or cmh != mh: return "recorded range of |M| differs from the recomputed one (%r, %r)" % (cml, cmh)
    if v != L.nu_pad(ml, mh): return "level differs from the level function (%s)" % L.nu_pad(ml, mh).hex()
    ML = max(ML, Fr(0))
    if MH < 0 or ML > MH: return "empty exact range"
    ex = L.inf_nu(ML, MH)
    cache["slack"] = min(cache.get("slack", Fr(1)), ex - Fr(v))
    cache["err"] = max(cache.get("err", Fr(0)), abs(Fr(mh) - MH))
    return "" if Fr(v) <= ex else "LEVEL ABOVE THE EXACT INFIMUM by %.3e" % float(Fr(v) - ex)


def cmd_trace(a):
    L = Levels(a[2] if len(a) > 2 else "0.518")
    nox = len(a) > 5 and a[5] == "nox"
    if len(a) > 5 and not nox: print("  UNKNOWN LAST ARGUMENT %r" % a[5]); return False
    led, ledconf = read_ledger(a[1]) if a[1] != "-" else ({}, 0)
    ledx = read_ledger_x(a[1]) if a[1] != "-" else {}
    use_rep = len(a) > 3 and a[3] != "-"; use_ck = len(a) > 4 and a[4] != "-"
    rep, rej = read_replay(a[3]) if use_rep else ({}, {})
    ck = read_ckpt(a[4]) if use_ck else {}
    ok = True; t0 = time.time(); cur = None; h = 0; n = 0; seen = {}; stats = {}; nbox = 0; nlev = 0; nfail = 0; bysite = {}
    nrep = 0; nck = 0; boxes = set(); curbox = None; vmin = None
    if use_rep and not rep: print("  NO LINE R IN THE REPLAY OUTPUT %s" % os.path.basename(a[3])); ok = False
    if ledconf: print("  CONFLICTING REPEATED LINES IN THE LEDGER: %d" % ledconf); ok = False
    if use_ck and not ck: print("  NO RECORD IN THE CHECKPOINT %s" % os.path.basename(a[4])); ok = False
    for ln in rd(a[0]):
        if ln.startswith("L "):
            t = ln.split(); site, code, nblk, nv = int(t[1]), int(t[2]), int(t[3]), int(t[4])
            vals = [float.fromhex(x) for x in t[5:5 + 2 * nv]]; ml, mh, v = (float.fromhex(x) for x in t[6 + 2 * nv:9 + 2 * nv])
            h = mix(h, (site * 1000003 + code * 101 + nblk) & M64)
            for x in vals: h = mix(h, bits(x))
            for x in (ml, mh, v): h = mix(h, bits(x))
            n += 1; bysite[site] = bysite.get(site, 0) + 1
            if vmin is None or v < vmin: vmin = v
            key = ln
            if key not in seen:
                seen[key] = exact_check(L, site, code, nblk, nv, vals[0::2], vals[1::2], ml, mh, v, stats)
                if len(seen) > 2000000: seen.clear()
            if seen.get(key):
                nfail += 1; ok = False
                if nfail <= 10: print("  FAIL box %s: %s\n      %s" % (cur, seen[key], ln.strip()[:300]))
        elif ln.startswith("BOX "):
            t = ln.split(); cur = (int(t[1]), int(t[2])); h = 0; n = 0; vmin = None
            curbox = tuple(float.fromhex(x) for x in t[3:7])
        elif ln.startswith("END "):
            t = ln.split(); key = (int(t[1]), int(t[2])); nbox += 1; nlev += n
            msg = []
            if key != cur or int(t[3]) != n or int(t[4], 16) != h: msg.append("digest of the trace differs from its END line")
            if led:
                if key not in led: msg.append("no ledger line")
                else:
                    if led[key][1] != n or led[key][2] != h: msg.append("ledger of the run differs (run %d levels %016x, trace %d %016x)" % (led[key][1], led[key][2], n, h))
                    if led[key][0] != curbox: msg.append("end points of the line BOX differ from the ledger")
                    if n > 0 and led[key][3] != vmin: msg.append("smallest level of the ledger %s differs from that of the trace %s" % (led[key][3].hex(), vmin.hex()))
            if key in boxes: msg.append("box occurs twice in the trace")
            boxes.add(key)
            note = ""
            if use_rep:                                                       # every box of the trace must have its line R
                if key not in rep: msg.append("no line R of this box in the replay output")
                elif len(rep[key]) != 1: msg.append("%d lines R of this box in the replay output (exactly one is required)" % len(rep[key]))
                else:
                    nrep += 1; r = rep[key][0]
                    if r[3] != n or r[4] != h: msg.append("replay output differs")
                    if n > 0 and r[5] != vmin: msg.append("smallest level of the line R %s differs from that of the trace %s" % (r[5].hex(), vmin.hex()))
                    if use_ck:                                                # ... and its record in the checkpoint
                        if key not in ck: msg.append("no record of this box in the checkpoint")
                        else:
                            nck += 1
                            if r[0] != ck[key]["stop"] or r[1] != ck[key]["dec"] or r[2] != ck[key]["ncell"]:
                                msg.append("replay does not reproduce stop/dec/ncell of the checkpoint")
                            if ck[key]["box"] != curbox: msg.append("end points of the line BOX differ from the checkpoint")
                xs = rej.get(key, [])
                if nox:
                    if xs: msg.append("line X in a replay output declared to have none (nox)")
                    note = "; no exact test in this replay (nox)"
                else:
                    want = ledx.get(key, 0)
                    if len(xs) != 1: msg.append("%d lines X of this box in the replay output (exactly one is required)" % len(xs))
                    elif xs[0] != want: msg.append("replay rejects %d groupings by the exact test, the run %d" % (xs[0], want))
                    note = "; groupings rejected by the exact test: %s (run: %d)" % (xs[0] if len(xs) == 1 else xs, want)
            elif use_ck:
                if key not in ck: msg.append("no record of this box in the checkpoint")
                elif ck[key]["box"] != curbox: msg.append("end points of the line BOX differ from the checkpoint")
            print(f"  box {key}: {n} levels, digest {h:016x}: " + ("ok" if not msg else "; ".join(msg).upper()) + note)
            ok = ok and not msg
    if use_rep:
        extra = sorted(k for k in rep if k not in boxes)
        print(f"  replay output {os.path.basename(a[3])}: {sum(len(v) for v in rep.values())} lines R, compared with the trace for {nrep} boxes"
              + (f", with the checkpoint {os.path.basename(a[4])} for {nck}" if use_ck else "")
              + (f"; LINES R WITHOUT A BOX IN THE TRACE: {extra}" if extra else ""))
        if extra: ok = False
        extrax = sorted(k for k in rej if k not in boxes)
        if extrax: print(f"  LINES X WITHOUT A BOX IN THE TRACE: {extrax}"); ok = False
    print(f"trace {os.path.basename(a[0])}: {nbox} boxes, {nlev} levels ({', '.join('site %d: %d' % kv for kv in sorted(bysite.items()))}), "
          f"levels above the exact infimum or otherwise wrong: {nfail}; {time.time() - t0:.0f} s")
    if "slack" in stats:
        print(f"  smallest slack inf nu - level: {float(stats['slack']):.3e}; largest |computed - exact| upper end of |M|: {float(stats['err']):.3e}")
    print("RESULT:", "all checks passed" if ok and nbox > 0 else "FAILURES")
    return ok and nbox > 0


if __name__ == "__main__":
    if len(sys.argv) < 4 or sys.argv[1] not in ("ledger", "trace"): sys.exit(__doc__)
    sys.exit(0 if (cmd_ledger if sys.argv[1] == "ledger" else cmd_trace)(sys.argv[2:]) else 1)
