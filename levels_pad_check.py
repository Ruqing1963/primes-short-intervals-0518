"""levels_pad_check.py -- exact regression test of the sieving levels, for the three programs
    theta = 0.518   bhp_gm_p3_v2_drm.cpp                      (make_v2_drm_cpp.py)
    theta = 0.52    certdump_bhp_gm_fast_v5s_ia_lv2.cpp       (make_levels_pad_cpp.py)
    theta = 0.5205  certdump_kumchev_ap_fast_v1s_ia_lv.cpp    (make_levels_dn_ap_cpp.py)
which share the level function nu_inf_dn.  Pure Python, exact rational arithmetic (fractions), one thread, < 1 min.

The level of a grouping (M | N1 | N2) must not exceed inf nu(|M|) over the EXACT range of |M| on the cell.  Three
versions of the level are mirrored here through the same double operations as in the C++ sources:
    old   nu_inf       (round to nearest, the double nearest to theta)             -- the programs before 2026-12-16
    lv    nu_inf_dn    (rounded down, for the interval it is given)                -- the programs of 2026-12-16/19
    pad   nu_inf_dn with the interval enlarged by LV_PAD = 4e-15 first             -- the present programs
and compared with the exact infimum, where the range of |M| is the exact value of the affine form which the
programs evaluate in rounding to nearest (plain sums in adm; frange in rev_adm, mid_adm, gadm).

(1) Witnesses of the two referee reports of 2026-12-19: the cell of the 0.518 certificate (final table row 5289) in
    which the level of the reversal exceeds the exact bound by 6.67e-17, and box 133 of the 0.5205 certificate
    (excess 1.97e-18), box 541 (level 2 theta^ - 1 < w).
(2) Random and adversarial cells: all groupings of the block systems of adm (sums of 2..6 sizes), rev_adm
    (h = 1 - a1 - a2 - a3, p2, p3), mid_adm (h = 1 - a1 - ... - a5, p2..p5) and Dec (h = 1 - a1 - a2 - a3, p2, p3, q, q');
    a third of the cells are moved so that an end of the exact range lies within a few units in the last place of a
    point 1/2 - k w (where h changes) or of 1/2.  Also checked: the computed ends differ from the exact ones by less
    than 1.8e-15 (the bound on which LV_PAD rests).
Result: 'pad' must never exceed the exact infimum.  Exit code 1 otherwise.
Usage: python levels_pad_check.py [0.518 | 0.52 | 0.5205 | all] [ncells]      -> levels_pad_check_<theta>.log
"""
import math, os, random, sys, time
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
PAD = 4e-15
up1 = lambda x: math.nextafter(x, math.inf)
dn1 = lambda x: math.nextafter(x, -math.inf)
HALF = Fr(1, 2)
T_REV = [(-1, -1, -1, 0, 0, 1), (0, 1, 0, 0, 0, 0), (0, 0, 1, 0, 0, 0)]
T_MID = [(-1, -1, -1, -1, -1, 1), (0, 1, 0, 0, 0, 0), (0, 0, 1, 0, 0, 0), (0, 0, 0, 1, 0, 0), (0, 0, 0, 0, 1, 0)]
T_DEC = [(-1, -1, -1, 0, 0, 1), (0, 1, 0, 0, 0, 0), (0, 0, 1, 0, 0, 0), (0, 0, 0, 1, 0, 0), (0, 0, 0, 0, 1, 0)]


class Levels:
    def __init__(self, dec):
        self.dec = dec; self.th = float(dec); self.TH = Fr(dec); self.W = 2 * self.TH - 1
        gam = lambda t: max(min(4 * t - 2, ((8 * g - 4) * t - (4 * g - 3)) / (4 * g - 1), (24 * g * t - (12 * g + 1)) / (4 * g - 1)) for g in range(1, 41))
        self.GAM = gam(self.TH)
        th = self.th
        self.w_fp = 2 * th - 1; self.GAM_fp = gam(th)                       # old program
        self.TH_DN = dn1(th); self.W_DN = dn1(self.TH_DN + self.TH_DN - 1.0)
        self.GAM_DN = max(min(dn1(dn1(4.0 * self.TH_DN) - 2.0), dn1(dn1(dn1((8.0 * g - 4) * self.TH_DN) - (4.0 * g - 3)) / (4.0 * g - 1)),
                              dn1(dn1(dn1(24.0 * g * self.TH_DN) - (12.0 * g + 1)) / (4.0 * g - 1))) for g in range(1, 41))
        assert Fr(self.TH_DN) <= self.TH and Fr(self.W_DN) <= self.W and Fr(self.GAM_DN) <= self.GAM
        self.W_FB = dn1(self.W_DN - 8.1e-15)
        assert Fr(self.W_FB) <= 2 * (self.TH - HALF - Fr(PAD))

    # ---- exact
    def h(self, a): return max(1, math.ceil((HALF - a) / self.W))
    def inf_nu(self, ML, MH):
        """exact infimum of nu over [ML, MH], 0 <= ML <= MH; for MH > 1/2 (only by the error of the range) h = 1"""
        if MH > HALF: return min(2 * (self.TH - MH), self.GAM)
        if self.h(ML) != self.h(MH): return self.W
        return min(2 * (self.TH - MH) / (2 * self.h(MH) - 1), self.GAM)

    # ---- mirrors of the programs
    def nu_old(self, lo, hi):
        th = self.th
        def hof(a): return max(1, math.ceil(up1(up1(0.5 - a) / (2 * th - 1))))
        def nu(a): return min(2 * (th - a) / (2 * hof(a) - 1), self.GAM_fp)
        hi = min(hi, 0.5); lo = min(lo, hi)
        if hof(lo) != hof(hi) or hi >= 0.5 - 1e-12: return 2 * th - 1
        return min(nu(hi), nu(lo))
    def hof_lv(self, a): return max(1, math.ceil(up1(up1(0.5 - a) / self.W_DN)))
    def nu_lv(self, lo, hi):
        hi = min(hi, 0.5); lo = min(lo, hi); H = self.hof_lv(hi)
        if self.hof_lv(lo) != H or hi >= 0.5 - 1e-12: return self.W_DN
        return min(dn1(dn1(2.0 * dn1(self.TH_DN - hi)) / (2.0 * H - 1)), self.GAM_DN)
    def nu_pad(self, lo, hi):
        hi = up1(hi + PAD); lo = dn1(lo - PAD)
        if lo < 0.0: lo = 0.0
        if hi > 0.5: return self.W_FB
        if lo > hi: lo = hi
        H = self.hof_lv(hi)
        if self.hof_lv(lo) != H or hi >= 0.5 - 1e-12: return self.W_DN
        return min(dn1(dn1(2.0 * dn1(self.TH_DN - hi)) / (2.0 * H - 1)), self.GAM_DN)


def frange(f, lo, hi):
    """mirror of frange(): f[0..nv-1] coefficients, f[nv] constant; returns the float range and the exact range"""
    nv = len(f) - 1
    mn = mx = float(f[nv]); MN = MX = Fr(f[nv])
    for i in range(nv):
        c = float(f[i])
        if c > 0: mn += c * lo[i]; mx += c * hi[i]; MN += f[i] * Fr(lo[i]); MX += f[i] * Fr(hi[i])
        elif c < 0: mn += c * hi[i]; mx += c * lo[i]; MN += f[i] * Fr(hi[i]); MX += f[i] * Fr(lo[i])
    return mn, mx, MN, MX


def sums(idx, lo, hi):
    """mirror of adm(): ml += lo[i], mh += hi[i] in the order of the indices"""
    ml = mh = 0.0; ML = MH = Fr(0)
    for i in idx: ml += lo[i]; mh += hi[i]; ML += Fr(lo[i]); MH += Fr(hi[i])
    return ml, mh, ML, MH


def run(dec, ncells, P):
    L = Levels(dec); ok = True
    P("=" * 110)
    P(f"theta = {dec} = {L.TH}; w = {L.W}; Gamma = {L.GAM}; theta^ - theta = {float(Fr(L.th) - L.TH):.3e}; w - W_DN = {float(L.W - Fr(L.W_DN)):.3e}; "
      f"Gamma - GAM_DN = {float(L.GAM - Fr(L.GAM_DN)):.3e}; LV_PAD = {PAD}; W_FB = w - {float(L.W - Fr(L.W_FB)):.3e}")
    # ---- (1) witnesses
    def witness(name, ml, mh, ML, MH, expect=None):
        nonlocal ok
        ex = L.inf_nu(max(ML, Fr(0)), MH)
        vo, vl, vp = L.nu_old(ml, mh), L.nu_lv(ml, mh), L.nu_pad(ml, mh)
        P(f"  {name}")
        P(f"    range of |M|: computed [{ml!r}, {mh!r}], exact upper end - computed = {float(MH - Fr(mh)):.3e}; exact inf nu = {float(ex)!r}")
        for nm, v in (("old", vo), ("lv ", vl), ("pad", vp)):
            d = Fr(v) - ex
            P(f"    {nm}: {v.hex()}  level - inf nu = {float(d):+.6e}  {'ABOVE' if d > 0 else 'ok'}")
        if expect is not None:
            nm, hx = expect
            got = {"old": vo, "lv": vl}[nm]
            P(f"    the level reported by the referee ({hx}) is reproduced by '{nm}': {got == float.fromhex(hx)}")
            ok = ok and got == float.fromhex(hx)
        ok = ok and Fr(vp) <= ex
    P("(1) witnesses")
    if dec == "0.518":
        lo = [0.26418749999999996, 0.14330250000000005, 0.10408579073135346]; hi = [0.26659374999999996, 0.14518500000000004, 0.10678473186296605]
        ml, mh, ML, MH = frange(T_REV[0][:3] + (1,), lo, hi)
        witness("report on the 0.518 paper, final table row 5289: reversal, M = h = 1 - a1 - a2 - a3", ml, mh, ML, MH, ("lv", "0x1.e491db7c72bddp-5"))
    elif dec == "0.5205":
        a1l, a1h = float.fromhex("0x1.79ba5e353f7cfp-3"), float.fromhex("0x1.83851eb851eb9p-3")
        witness("report on the 0.5205 paper, box 133: first level, M = p1", a1l, a1h, Fr(a1l), Fr(a1h), ("old", "0x1.69d8f39351c89p-5"))
        P(f"  report on the 0.5205 paper, box 541: the level 2 theta^ - 1 = {L.w_fp!r} is below w by {float(L.W - Fr(L.w_fp)):.3e}; the fall-back levels are now")
        P(f"    W_DN = w - {float(L.W - Fr(L.W_DN)):.3e} and W_FB = w - {float(L.W - Fr(L.W_FB)):.3e} (both >= w - 1e-12: the papers must work with w_* = w - 1e-12, not w)")
        ok = ok and Fr(L.W_FB) >= L.W - Fr(1, 10 ** 12)
    else:
        P("  (no referee witness at this theta; the defect of the report on the 0.518 paper is the same code)")
        lo = [0.26418749999999996, 0.14330250000000005, 0.10408579073135346]; hi = [0.26659374999999996, 0.14518500000000004, 0.10678473186296605]
        ml, mh, ML, MH = frange(T_REV[0][:3] + (1,), lo, hi)
        witness("the cell of the 0.518 report, evaluated at this theta: reversal, M = h", ml, mh, ML, MH)
    # ---- (2) random and adversarial cells
    rnd = random.Random(20261220 + int(round(float(dec) * 10000)))
    jumps = [float(HALF - k * L.W) for k in range(0, 14) if HALF - k * L.W > 0]
    n = 0; cnt = {"old": 0, "lv": 0, "pad": 0}; mx_ex = {"old": Fr(0), "lv": Fr(0), "pad": Fr(0)}
    slack = None; maxerr = Fr(0); nfb = nhalf = njump = 0; bysys = {}
    t0 = time.time()
    while n < ncells:
        a1 = rnd.uniform(0.04, 0.5)
        lo = [a1] + [rnd.uniform(0.03, 0.3) for _ in range(4)]
        if rnd.random() < 0.5: lo[1:] = sorted(lo[1:], reverse=True)
        hi = [x + rnd.choice([0.0, 1e-16, 1e-12, 1e-6, 1e-3, 5e-3, 3e-2]) for x in lo]
        kind = rnd.choice(("adm", "rev", "mid", "dec"))
        if kind == "adm":
            k = rnd.randint(2, 5); idx = rnd.sample(range(5), rnd.randint(1, k))
            getr = lambda: sums(idx, lo, hi); mvars = idx; sign = +1
        else:
            T = {"rev": T_REV, "mid": T_MID, "dec": T_DEC}[kind]
            rows = rnd.sample(range(len(T)), rnd.randint(1, len(T)))
            f = tuple(sum(T[r][i] for r in rows) for i in range(6))
            ff = f[:5] + (f[5],)
            getr = lambda: frange(ff, lo, hi)
            mvars = [i for i in range(5) if f[i] != 0]
            if not mvars and f[5] == 0: continue
        if mvars and rnd.random() < 0.34:                      # move one end of the exact range next to a jump point or to 1/2
            ml, mh, ML, MH = getr()
            tgt = rnd.choice(jumps); end = rnd.choice(("hi", "lo")); i = rnd.choice(mvars)
            c = 1 if kind == "adm" else f[i]
            cur = mh if end == "hi" else ml
            arr = (hi if (c > 0) == (end == "hi") else lo)
            arr[i] += (tgt - cur) / c
            for _ in range(rnd.randint(0, 6)): arr[i] = (up1 if rnd.random() < 0.5 else dn1)(arr[i])
            if any(not (0.0 <= lo[j] <= hi[j] <= 1.0) for j in range(5)): continue
        ml, mh, ML, MH = getr()
        if mh > 0.5 or mh < 0.0 or MH < 0 or ML > MH or sum(lo) > 1.2: continue      # the programs skip mh > 1/2
        if ml < 0.0: ml = 0.0
        ML = max(ML, Fr(0))
        if MH > HALF + Fr(PAD): continue                      # cannot happen if the error bound holds; counted below
        n += 1; bysys[kind] = bysys.get(kind, 0) + 1
        maxerr = max(maxerr, abs(Fr(mh) - MH), abs(Fr(ml) - ML) if ml > 0 else Fr(0))
        ex = L.inf_nu(ML, MH)
        nhalf += MH > HALF; njump += (MH <= HALF and L.h(ML) != L.h(MH))
        for nm, fn in (("old", L.nu_old), ("lv", L.nu_lv), ("pad", L.nu_pad)):
            d = Fr(fn(ml, mh)) - ex
            if d > 0: cnt[nm] += 1; mx_ex[nm] = max(mx_ex[nm], d)
            if nm == "pad":
                slack = -d if slack is None else min(slack, -d)
                nfb += fn(ml, mh) == L.W_FB
    P(f"(2) {n} cells ({', '.join('%s %d' % kv for kv in sorted(bysys.items()))}); exact range crosses a jump of h in {njump}, exceeds 1/2 in {nhalf}; {time.time() - t0:.0f} s")
    P(f"    largest |computed end - exact end| of the range of |M|: {float(maxerr):.3e}   (bound used: 1.8e-15; LV_PAD = {PAD})")
    for nm in ("old", "lv", "pad"):
        P(f"    {nm:3s}: level above the exact infimum on {cnt[nm]:6d} cells, largest excess {float(mx_ex[nm]):.3e}")
    P(f"    pad: smallest slack inf nu - level = {float(slack):.3e}; fall-back W_FB used on {nfb} cells")
    ok = ok and cnt["pad"] == 0 and maxerr < Fr(18, 10 ** 16)
    P(f"RESULT theta = {dec}: {'all checks passed' if ok else 'FAILURES'}")
    return ok


def main():
    arg = sys.argv[1] if len(sys.argv) > 1 else "all"
    ncells = int(sys.argv[2]) if len(sys.argv) > 2 else 60000
    allok = True
    for dec in (("0.518", "0.52", "0.5205") if arg == "all" else (arg,)):
        log = []
        def P(s=""): print(s, flush=True); log.append(s)
        allok = run(dec, ncells, P) and allok
        open(os.path.join(HERE, "levels_pad_check_%s.log" % dec), "w", encoding="utf8", newline="\n").write("\n".join(log) + "\n")
    sys.exit(0 if allok else 1)


if __name__ == "__main__":
    main()
