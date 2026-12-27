"""trace_check_cases.py -- what levels_ledger_check.py trace accepts and what it rejects (fifth referee report,
2026-12-27).  The referee found, with a synthetic trace of one record, that the script accepted (a) a line R
repeated identically, (b) a changed smallest level in the line R, (c) changed end points in the line BOX of the
trace, and only displayed the line X.  This script repeats such tests after the correction.

A short trace is built from the first NL lines L of the shipped trace of row 5642 (level 1, index 5733): the line
BOX, these lines, and a line END with the number and the digest computed here.  A ledger line, a checkpoint record
(the real one of the box) and a replay output (lines R and X) consistent with it are written next to it; this is
case 0.  Every other case alters one thing.  All files are temporary.

  python trace_check_cases.py            (in gate_v2; about 10 s)
Exit code 1 if a case does not have the expected outcome.
"""
import contextlib, gzip, io, os, shutil, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import levels_ledger_check as LC

NL = 3000
KEY = ("1", "5733")


def build(tmp):
    box = None; ls = []
    with gzip.open(os.path.join(HERE, "trace_row5642_L1_5733_drx.txt.gz"), "rt", encoding="ascii") as f:
        for ln in f:
            if ln.startswith("BOX "): box = ln.split()
            elif ln.startswith("L "):
                ls.append(ln)
                if len(ls) == NL: break
    assert box is not None and tuple(box[1:3]) == KEY and len(ls) == NL
    h = 0; vmin = None
    for ln in ls:
        t = ln.split(); site, code, nblk, nv = int(t[1]), int(t[2]), int(t[3]), int(t[4])
        vals = [float.fromhex(x) for x in t[5:5 + 2 * nv]]; ml, mh, v = (float.fromhex(x) for x in t[6 + 2 * nv:9 + 2 * nv])
        h = LC.mix(h, (site * 1000003 + code * 101 + nblk) & LC.M64)
        for x in vals: h = LC.mix(h, LC.bits(x))
        for x in (ml, mh, v): h = LC.mix(h, LC.bits(x))
        if vmin is None or v < vmin: vmin = v
    ck = None
    for ln in LC.rd(os.path.join(HERE, "L2_0.5180_mid1_dec1_drx.ckpt")):
        t = ln.split()
        if len(t) == 18 and t[0] == "B" and tuple(t[1:3]) == KEY: ck = t
    assert ck is not None and ck[3:7] == box[3:7]
    base = dict(
        trace=["BOX %s\n" % " ".join(box[1:])] + ls + ["END 1 5733 %d %016x\n" % (NL, h)],
        ledger=["V 1 5733 %s %d %016x %s E\n" % (" ".join(box[3:7]), NL, h, vmin.hex())],
        ckpt=[" ".join(ck) + "\n"],
        replay=["R 1 5733 %s %s %s %d %016x %s\n" % (ck[8], ck[9], ck[10], NL, h, vmin.hex()), "X 1 5733 0\n"])
    return base, vmin


def run(tmp, files, enc="utf-8", extra=()):
    names = {}
    for k, lines in files.items():
        names[k] = os.path.join(tmp, k + ".txt")
        with open(names[k], "w", encoding=enc if k == "replay" else "utf-8", newline="\n") as f: f.writelines(lines)
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        ok = LC.cmd_trace([names["trace"], names["ledger"], "0.518", names["replay"], names["ckpt"]] + list(extra))
    return ok, buf.getvalue()


def main():
    tmp = tempfile.mkdtemp(prefix="trace_cases_")
    try:
        base, vmin = build(tmp)
        other = float.fromhex("0x1.26e978d4fdf1ep-5"); assert other != vmin
        def alt(**kw):
            d = {k: list(v) for k, v in base.items()}; d.update(kw); return d
        R, X = base["replay"]
        boxline = base["trace"][0].split(); boxline2 = boxline[:3] + ["0x1.1fc6a7ef9db24p-2"] + boxline[4:]
        assert boxline2 != boxline
        ckl = base["ckpt"][0].split(); ck2 = ckl[:6] + ["0x1.2956c0d6f544ep-3"] + ckl[7:]
        led = base["ledger"][0].split(); led2 = led[:9] + [other.hex()] + led[10:]
        Rt = R.split(); R2 = Rt[:8] + [other.hex()]
        cases = [
            ("0  consistent files", base, "utf-8", (), True),
            ("1  the same, replay output with a byte order mark", base, "utf-8-sig", (), True),
            ("2  the same, replay output in UTF-16", base, "utf-16", (), True),
            ("3  line R repeated identically", alt(replay=[R, R, X]), "utf-8", (), False),
            ("4  smallest level changed in the line R", alt(replay=[" ".join(R2) + "\n", X]), "utf-8", (), False),
            ("5  one end point changed in the line BOX of the trace", alt(trace=[" ".join(boxline2) + "\n"] + base["trace"][1:]), "utf-8", (), False),
            ("6  one end point changed in the record of the checkpoint", alt(ckpt=[" ".join(ck2) + "\n"]), "utf-8", (), False),
            ("7  smallest level changed in the ledger line", alt(ledger=[" ".join(led2) + "\n"]), "utf-8", (), False),
            ("8  line X removed", alt(replay=[R]), "utf-8", (), False),
            ("9  line X repeated identically", alt(replay=[R, X, X]), "utf-8", (), False),
            ("10 line X with 1 rejected grouping (the run has none)", alt(replay=[R, "X 1 5733 1\n"]), "utf-8", (), False),
            ("11 line X removed, last argument nox (replay of a program without the exact test)", alt(replay=[R]), "utf-8", ("nox",), True),
            ("12 line X present, last argument nox", base, "utf-8", ("nox",), False),
        ]
        allok = True; npass = nfail = 0
        print("short trace: the first %d levels of gate_v2/trace_row5642_L1_5733_drx.txt.gz, smallest level %s" % (NL, vmin.hex()))
        for name, files, enc, extra, want in cases:
            ok, out = run(tmp, files, enc, extra)
            good = ok == want; allok = allok and good
            npass += ok; nfail += not ok
            print("=== case %s -> %s (expected %s): %s" % (name, "accepted" if ok else "REJECTED", "accepted" if want else "rejected", "as expected" if good else "NOT AS EXPECTED"))
            for l in out.splitlines():
                if l.lstrip().startswith(("box ", "RESULT", "NO ", "UNKNOWN", "LINES", "CONFLICT")) or "LINES" in l: print("      " + l.strip().replace(tmp + os.sep, ""))
        print("SUMMARY: %d cases, %d accepted, %d rejected; %s" % (len(cases), npass, nfail, "all as expected" if allok else "FAILURES"))
        return allok
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
