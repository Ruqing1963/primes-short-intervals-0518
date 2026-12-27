"""step4_regression.py -- exact check of the algebra of step (4) of Section 2.2 of the paper (groupings and the
removal of conditions), added after the fifth referee report (2026-12-27).  Pure Python, rational arithmetic.

Notation of the paper: theta, w = 2 theta - 1, kappa = 1 - theta; b = size of M at the witness, H = H(b) the least
positive integer with b >= 1/2 - H w, s = 2H - 1, alpha*_P = max((2H kappa - b)/s, (2(H-1) theta + b)/s);
a = size of M at a point of the product of dyadic ranges, |a - b| <= eta; t_1 >= ... >= t_k >= t_{k+1} > 0 the sizes
of the primes of the Buchstab iteration, all <= nu' <= nu(b) = min(2(theta - b)/s, Gamma);
gamma_1 = a + t_1 + ... + t_k, gamma_2 = 1 - gamma_1 - t_{k+1}.

  (A) The example of the referee: H = 1, b = 1/2 - w, a = b - eta, t_1 = w + 15 eta/8, t_2 = w + 3 eta/2 satisfies
      the hypotheses (3.15), (3.21) of Baker-Harman-Pintz and has gamma_1 - gamma_2 = w + 13 eta/4 > w + 2 eta.
      So the bound "w + 2 eta" of the previous version (and of Section B.4 of the 13/25 paper) is false.
      Also the variant of the referee: a = b - 7 eta/8, t_1 = w + 13 eta/8, difference w + 3 eta.
  (B) The claim of the paper: under the hypotheses, gamma_1 <= alpha*_P + eta and -w < gamma_1 - gamma_2 <= w + 4 eta.
      Tested on (i) the extremal configurations of the proof, in which the bound w + 4 eta/s is attained,
      (ii) a deterministic family of parameters at and next to the points b = 1/2 - j w, (iii) random rational
      parameters with a fixed seed.  A configuration which does not satisfy the hypotheses is skipped and counted.

This is a check of inequalities between real numbers.  It says nothing about the analytic inputs.
Exit code 1 on any failure.
"""
import random, sys
from fractions import Fraction as Fr

HALF = Fr(1, 2)


def Gamma(th):
    if th not in Gamma_cache: Gamma_cache[th] = Gamma_compute(th)
    return Gamma_cache[th]


def Gamma_compute(th):
    best = None
    for g in range(1, 400):
        m = min(4 * th - 2, ((8 * g - 4) * th - (4 * g - 3)) / (4 * g - 1), (24 * g * th - (12 * g + 1)) / (4 * g - 1))
        if best is None or m > best: best = m
    return best


def Hof(b, w):
    H = 1
    while b < HALF - H * w: H += 1
    return H


def check(th, b, a, eta, ts, nu1):
    """ts = [t_1, ..., t_k, t_{k+1}].  Returns None if the hypotheses do not hold, else (ok, diff - w, in units of eta,
    slack of gamma_1)."""
    w = 2 * th - 1; kap = 1 - th; G = Gamma(th)
    if not (0 <= b <= HALF) or abs(a - b) > eta or a < 0: return None
    H = Hof(b, w); s = 2 * H - 1
    nub = min(2 * (th - b) / s, G)
    if nu1 > nub: return None
    k = len(ts) - 1
    if any(t <= 0 or t > nu1 for t in ts): return None
    if any(ts[i] < ts[i + 1] for i in range(len(ts) - 1)): return None
    if k > 0 and a + sum(ts[:k - 1]) + ts[k - 1] / 2 > kap: return None            # (3.15)
    g1 = a + sum(ts[:k])
    if not g1 + ts[k] / 2 > kap: return None                                       # (3.21)
    g2 = 1 - g1 - ts[k]
    astar = max((2 * H * kap - b) / s, (2 * (H - 1) * th + b) / s)
    ok = astar <= HALF and g1 <= astar + eta and -w < g1 - g2 <= w + 4 * eta
    if k >= H: ok = ok and g1 - g2 <= w + 4 * eta / s
    else: ok = ok and g1 - g2 <= w + 2 * eta
    return ok, ((g1 - g2 - w) / eta if eta else None), astar + eta - g1, k, H


def main():
    ok = True
    th = Fr(259, 500); w = 2 * th - 1; kap = 1 - th
    print("theta = %s, w = %s, kappa = %s, Gamma = %s" % (th, w, kap, Gamma(th)))
    assert Gamma(th) == Fr(242, 3375)

    print("(A) the example of the referee (H = 1, b = 1/2 - w = %s)" % (HALF - w))
    for e in (8, 20, 100):
        eta = Fr(1, 10 ** e); b = HALF - w
        for name, a, t1, t2, want in (("a = b - eta, t1 = w + 15 eta/8, t2 = w + 3 eta/2", b - eta, w + Fr(15, 8) * eta, w + Fr(3, 2) * eta, Fr(13, 4)),
                                      ("a = b - 7 eta/8, t1 = w + 13 eta/8, t2 = w + 3 eta/2", b - Fr(7, 8) * eta, w + Fr(13, 8) * eta, w + Fr(3, 2) * eta, Fr(3))):
            r = check(th, b, a, eta, [t1, t2], Fr(1, 20))
            good = r is not None and r[0] and r[1] == want and r[1] > 2
            hyp = (a + t1 / 2 <= kap) and (a + t1 + t2 / 2 > kap)
            print("    eta = 1e-%d: %s: hypotheses %s; (gamma_1 - gamma_2 - w)/eta = %s (> 2: the bound w + 2 eta fails; <= 4: the bound of the paper holds): %s"
                  % (e, name, "hold" if hyp and r is not None else "FAIL", r[1] if r else None, "ok" if good else "FAILURE"))
            ok = ok and good and hyp

    print("(B) the claim: gamma_1 <= alpha*_P + eta, -w < gamma_1 - gamma_2 <= w + 4 eta (k >= H: w + 4 eta/s; k < H: w + 2 eta)")
    n = skipped = bad = 0; worst = Fr(0); worst_cfg = None; small = None
    def run(th_, b, a, eta, ts, nu1):
        nonlocal n, skipped, bad, worst, worst_cfg, small, ok
        r = check(th_, b, a, eta, ts, nu1)
        if r is None: skipped += 1; return
        n += 1
        if not r[0]: bad += 1; ok = False; print("    FAILURE: theta %s b %s a %s eta %s ts %s nu' %s" % (th_, b, a, eta, ts, nu1))
        if r[1] is not None and r[1] > worst: worst = r[1]; worst_cfg = (th_, r[4], r[3])
        if small is None or r[2] < small: small = r[2]
    # (i) extremal: b = 1/2 - H w, a = b - eta, k = H, t_1 = ... = t_{k+1} = 2 (kappa - a)/s = w + 2 eta/s
    n_ext = 0
    for th_ in (th, Fr(13, 25), Fr(1001, 2000), Fr(51, 100)):
        w_ = 2 * th_ - 1; kap_ = 1 - th_; G_ = Gamma(th_)
        for H in range(1, 6):
            b = HALF - H * w_
            if b < 0: continue
            s = 2 * H - 1
            for e in (6, 9, 30):
                eta = Fr(1, 10 ** e); a = b - eta; t = 2 * (kap_ - a) / s
                nub = min(2 * (th_ - b) / s, G_)
                if t > nub: continue
                r = check(th_, b, a, eta, [t] * (H + 1), nub)
                if r is None: print("    FAILURE: extremal configuration does not satisfy the hypotheses (theta %s, H %d)" % (th_, H)); ok = False; continue
                n_ext += 1
                if not (r[0] and r[1] == Fr(4, s)): print("    FAILURE at the extremal configuration theta %s H %d: %s" % (th_, H, r)); ok = False
                run(th_, b, a, eta, [t] * (H + 1), nub)
    print("    (i) extremal configurations b = 1/2 - H w, a = b - eta, k = H, all t_i = 2(kappa - a)/s: %d, each with (gamma_1 - gamma_2 - w)/eta = 4/s exactly" % n_ext)
    # (ii) deterministic family at and next to the points 1/2 - j w
    for th_ in (th, Fr(13, 25), Fr(1001, 2000)):
        w_ = 2 * th_ - 1; kap_ = 1 - th_; G_ = Gamma(th_)
        for j in range(0, 5):
            for db in (Fr(0), Fr(1, 10 ** 9), -Fr(1, 10 ** 9), Fr(1, 10 ** 4), -Fr(1, 10 ** 4), w_ / 2):
                b = HALF - j * w_ + db
                if not (0 <= b <= HALF): continue
                H = Hof(b, w_); s = 2 * H - 1; nub = min(2 * (th_ - b) / s, G_)
                for eta in (Fr(0), Fr(1, 10 ** 8), Fr(1, 10 ** 5)):
                    for da in (-1, Fr(-7, 8), Fr(-1, 2), 0, Fr(1, 2), 1):
                        a = b + da * eta
                        for k in range(0, 2 * H + 3):
                            for num in range(1, 9):
                                tk = nub * num / 8
                                # t_1 = ... = t_k = tk, then choose t_{k+1} in {tk, tk/2}; also the largest t allowed by (3.15)
                                cands = [tk]
                                if k > 0:
                                    tmax = (kap_ - a) / (k - HALF)
                                    if 0 < tmax <= nub: cands.append(tmax)
                                for t in cands:
                                    for last in (t, t / 2, t * Fr(4, 5)):
                                        run(th_, b, a, eta, [t] * k + [last], nub)
                                        if k >= 2: run(th_, b, a, eta, [nub] + [t] * (k - 1) + [last], nub)
    # (iii) random rationals, fixed seed
    rng = random.Random(20261227)
    for _ in range(200000):
        th_ = Fr(rng.randint(5005, 5200), 10000); w_ = 2 * th_ - 1; kap_ = 1 - th_
        G_ = Gamma(th_)
        b = Fr(rng.randint(0, 5000), 10000)
        if rng.random() < 0.5:
            j = rng.randint(0, 4); b = HALF - j * w_ + Fr(rng.randint(-3, 3), 10 ** 7)
        if not (0 <= b <= HALF): continue
        H = Hof(b, w_); s = 2 * H - 1; nub = min(2 * (th_ - b) / s, G_)
        eta = Fr(rng.randint(0, 100), 10 ** 7); a = b + Fr(rng.randint(-1000, 1000), 1000) * eta
        k = rng.randint(0, 2 * H + 2)
        nu1 = nub * Fr(rng.randint(500, 1000), 1000)
        ts = sorted((nu1 * Fr(rng.randint(1, 1000), 1000) for _i in range(k + 1)), reverse=True)
        if k > 0 and rng.random() < 0.7:                    # push (3.15) to equality: scale t_1..t_k
            cur = sum(ts[:k - 1]) + ts[k - 1] / 2
            if cur > 0:
                f = (kap_ - a) / cur
                ts2 = [t * f for t in ts[:k]] + [min(ts[k], ts[k - 1] * f)]
                if all(0 < t <= nu1 for t in ts2): ts = ts2
        run(th_, b, a, eta, ts, nu1)
    print("    configurations satisfying the hypotheses: %d (skipped as not satisfying them: %d); failures: %d" % (n, skipped, bad))
    print("    largest (gamma_1 - gamma_2 - w)/eta found: %s = %.4f (theta %s, H = %d, k = %d); smallest alpha*_P + eta - gamma_1: %s"
          % (worst, float(worst), worst_cfg[0], worst_cfg[1], worst_cfg[2], small))
    if worst > 4 or n < 10000: ok = False
    print("RESULT:", "all checks passed" if ok else "FAILURES")
    return ok


Gamma_cache = {}

if __name__ == "__main__":
    sys.exit(0 if main() else 1)
