// ia_core.h -- directed-rounding primitives, a self-validating log, and a rigorous enclosure of F(u) = u*omega(u)
// (Buchstab's function).  DEEP_WATER_THEORY.md sections 6 and 12.
//
// Directed operations: the operation is evaluated in the default mode (round to nearest; IEEE-754 guarantees the
// result is the correctly rounded exact value for + - * / sqrt), then moved one ulp outwards with nextafter.  The
// exact value lies within half an ulp of the rounded one, so it lies in [dn1(r), up1(r)].  This needs no change of
// the rounding mode and is therefore unaffected by threads.  It requires: round-to-nearest mode (checked at start),
// no x87 extended precision (x86-64 SSE2 code, checked by the compiler flag -mfpmath=sse which is the default on x86-64),
// and -ffp-contract=off (no fused multiply-add, which would change the rounding).
#pragma once
#include <cmath>
#include <cfenv>
#include <cstdio>
#include <vector>
#include <algorithm>

#include <cstdint>
#include <cstring>
// one ulp towards +inf / -inf for finite x (same values as std::nextafter, without the library call)
static inline double up1(double x) {
    if (x == 0.0) return 4.9406564584124654e-324;
    uint64_t b; std::memcpy(&b, &x, 8); if (x > 0) b++; else b--; std::memcpy(&x, &b, 8); return x;
}
static inline double dn1(double x) {
    if (x == 0.0) return -4.9406564584124654e-324;
    uint64_t b; std::memcpy(&b, &x, 8); if (x > 0) b--; else b++; std::memcpy(&x, &b, 8); return x;
}
static inline double add_up(double a, double b) { return up1(a + b); }
static inline double add_dn(double a, double b) { return dn1(a + b); }
static inline double sub_up(double a, double b) { return up1(a - b); }
static inline double sub_dn(double a, double b) { return dn1(a - b); }
static inline double mul_up(double a, double b) { return up1(a * b); }
static inline double mul_dn(double a, double b) { return dn1(a * b); }
static inline double div_up(double a, double b) { return up1(a / b); }
static inline double div_dn(double a, double b) { return dn1(a / b); }

struct Iv { double lo, hi; };
static inline Iv iv(double x) { return {x, x}; }
static inline Iv iadd(Iv a, Iv b) { return {add_dn(a.lo, b.lo), add_up(a.hi, b.hi)}; }
static inline Iv isub(Iv a, Iv b) { return {sub_dn(a.lo, b.hi), sub_up(a.hi, b.lo)}; }
static inline Iv imul(Iv a, Iv b) {
    double p[4] = {a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi};
    double lo = std::min(std::min(p[0], p[1]), std::min(p[2], p[3])), hi = std::max(std::max(p[0], p[1]), std::max(p[2], p[3]));
    return {dn1(lo), up1(hi)};
}
static inline Iv idiv_pos(Iv a, Iv b) {          // b > 0
    double p[4] = {a.lo / b.lo, a.lo / b.hi, a.hi / b.lo, a.hi / b.hi};
    double lo = std::min(std::min(p[0], p[1]), std::min(p[2], p[3])), hi = std::max(std::max(p[0], p[1]), std::max(p[2], p[3]));
    return {dn1(lo), up1(hi)};
}

// ln 2: the double nearest to ln 2 is 0.693147180559945286226763982995..., below the true value 0.6931471805599453094...
static const double LN2_DN = 0.69314718055994528622676398299518041312694549560546875;
static inline double ln2_up() { return up1(LN2_DN); }

// enclosure of ln(x), x > 0 finite.  x = m 2^e exactly, m in [sqrt(1/2), sqrt 2); ln m = 2 artanh(t), t = (m-1)/(m+1),
// |t| <= 0.1716; 2 sum_{j<12} t^{2j+1}/(2j+1) plus the tail, |tail| <= 2|t|^25/(25(1-t^2)) < 1e-19.
static inline Iv ilog(double x) {
    int e; double m = std::frexp(x, &e);           // exact
    if (m < 0.70710678118654752) { m *= 2; e -= 1; } // exact
    Iv num = iv(m - 1.0);                            // exact (Sterbenz: m in [1/2, 2])
    Iv den = {add_dn(m, 1.0), add_up(m, 1.0)};       // > 0
    Iv t = idiv_pos(num, den);                        // idiv_pos takes min / max over the four quotients: any sign of num
    Iv t2 = imul(t, t), p = t, s = {0.0, 0.0};
    for (int j = 0; j < 12; j++) {
        Iv term = idiv_pos(p, iv(2.0 * j + 1));
        s = iadd(s, term);
        p = imul(p, t2);
    }
    s = iadd(s, Iv{-1e-19, 1e-19});
    s = iadd(s, s);                                   // times 2 (exact up to the outward rounding already applied)
    Iv el = imul(iv((double)e), Iv{LN2_DN, ln2_up()});
    return iadd(el, s);
}
static inline double log_dn(double x) { return ilog(x).lo; }
static inline double log_up(double x) { return ilog(x).hi; }

// ---------------------------------------------------------------- F(u) = u omega(u), rigorous table on [1, 30]
// F = 1 on [1, 2];  F(u) = 1 + ln(u - 1) on [2, 3];  for u >= 3,  F'(u) = omega(u - 1) = F(u - 1)/(u - 1), so
//   F(u_{k+1}) = F(u_k) + int_{u_k}^{u_{k+1}} f,  f(t) = F(t - 1)/(t - 1),
// trapezoid rule with |f''| = |omega''(t - 1)| <= 1 for t - 1 >= 2 (omega'' <= 3/4 on (2,3), <= 5/18 beyond),
// error <= h^3/12.  h = 2^-13: every grid point u_k = 1 + k h is a double and t - 1 is again a grid point.
static const double FH = 1.0 / 8192.0;
static const int FN = 29 * 8192;                    // u in [1, 30]
static std::vector<double> FLO, FHI;
static void build_F() {
    FLO.assign(FN + 1, 1.0); FHI.assign(FN + 1, 1.0);
    for (int k = 8192 + 1; k <= 2 * 8192; k++) {      // u in (2, 3]
        double um1 = k * FH;                          // u - 1, exact
        Iv l = ilog(um1);
        FLO[k] = add_dn(1.0, l.lo); FHI[k] = add_up(1.0, l.hi);
    }
    const double E = FH * FH * FH / 12.0 * 1.0000001;  // h^3/12 (h a power of 2: exact) times a safety factor
    for (int k = 2 * 8192; k < FN; k++) {             // from u_k (>= 3) to u_{k+1}
        int j0 = k - 8192, j1 = k + 1 - 8192;          // t - 1 at both ends: grid points j0, j1 (>= 2)
        double d0 = k * FH, d1 = (k + 1) * FH;         // t - 1 at both ends (u_k - 1 = k h), exact; F(t - 1) = F at index j0, j1
        Iv f0 = idiv_pos(Iv{FLO[j0], FHI[j0]}, iv(d0)), f1 = idiv_pos(Iv{FLO[j1], FHI[j1]}, iv(d1));
        Iv tr = iadd(f0, f1);
        tr.lo *= 0.5 * FH; tr.hi *= 0.5 * FH;          // power of two: exact
        FLO[k + 1] = sub_dn(add_dn(FLO[k], tr.lo), E);
        FHI[k + 1] = add_up(add_up(FHI[k], tr.hi), E);
    }
}
// Enclosure of F at an arbitrary real u in [1, 30) (u given as a double; for an upper bound pass a value >= the true u,
// for a lower bound a value <= it).  With j = floor((u-1)/h), u_j = 1 + j h <= u < u_{j+1}:
//   F(u) = F(u_j) + int_{u_j}^{u} F',  F'(t) = omega(t - 1) = F(t - 1)/(t - 1) on [u_j, u_{j+1}] (for t >= 2;
//   F' = 1/(t - 1) on [2, 3] is the same formula with F(t - 1) = 1; F' = 0 on [1, 2]),
// and on [u_j, u_{j+1}]:  F(t - 1) in [FLO[j - 8192], FHI[j + 1 - 8192]] (monotone), t - 1 in [j h, (j + 1) h].
static inline void Fp_cell(long long j, double& lo, double& hi) {      // bounds for F' on [u_j, u_{j+1}]
    if (j < 8192) { lo = hi = 0.0; return; }
    double a = (j - 8192 >= 0) ? FLO[j - 8192] : 1.0, b = FHI[std::min<long long>(j + 1 - 8192, FN)];
    lo = div_dn(a, (j + 1) * FH); hi = div_up(b, j * FH);
}
static inline double UW_up(double u) {
    if (u < 1.0) return 0.0;                          // the programs use UW(u) = 0 for u < 1 (no configuration)
    double x = (u - 1.0) / FH;                        // u - 1 may round; the bound below adds one ulp-scale term for that
    long long j = (long long)std::floor(x);
    if (j >= FN) { std::fprintf(stderr, "UW_up: u = %.17g beyond the table\n", u); std::exit(4); }
    double d = (x - j) * FH;                          // u - u_j  (>= 0)
    d = up1(up1(d)) + 1e-13 * u;                      // outward: rounding of u - 1, of the products, and of the caller's u
    if (d > FH) { j += 1; d -= FH; if (d < 0) d = 0; if (j >= FN) { std::fprintf(stderr, "UW_up: beyond the table\n"); std::exit(4); } }
    double lo, hi; Fp_cell(j, lo, hi);
    return add_up(FHI[j], mul_up(d, hi));
}
static inline double UW_dn(double u) {
    if (u < 1.0) return 0.0;
    double x = (u - 1.0) / FH;
    long long j = (long long)std::floor(x);
    if (j >= FN) { std::fprintf(stderr, "UW_dn: u = %.17g beyond the table\n", u); std::exit(4); }
    double d = (x - j) * FH;
    d = dn1(dn1(d)) - 1e-13 * u;
    if (d < 0) { if (j > 0) { j -= 1; d += FH; } else d = 0; }
    double lo, hi; Fp_cell(j, lo, hi);
    return add_dn(FLO[j], mul_dn(d, lo));
}
// ---------------------------------------------------------------- ln(y/x) for 0 < x <= y, directed, cheap near 1
// t = (y - x)/x.  For 0 <= t <= 1/2 the series ln(1+t) = t - t^2/2 + t^3/3 - ... alternates with decreasing terms, so
// truncating after a negative term gives a lower bound and after a positive term an upper bound (error <= t^10/10 <
// 1e-4 t at t = 1/2; at the widths used here t <= 0.25, error < 1e-7 t).  Every term is rounded in the safe direction.
static inline double logr_dn(double y, double x) {
    if (!(y > x)) return 0.0;
    double t = div_dn(sub_dn(y, x), x);
    if (t > 0.5) return log_dn(div_dn(y, x));
    double pl = t, pu = t, s = t;                          // pl <= t^k <= pu
    for (int k = 2; k <= 10; k++) {                        // ... - t^10/10 (ends with a negative term)
        pl = mul_dn(pl, t); pu = mul_up(pu, t);
        if (k % 2 == 0) s = sub_dn(s, div_up(pu, k));      // subtracted: largest
        else            s = add_dn(s, div_dn(pl, k));      // added: smallest
    }
    return s > 0 ? s : 0.0;
}
static inline double logr_up(double y, double x) {
    if (!(y > x)) return 0.0;
    double t = div_up(sub_up(y, x), x);
    if (t > 0.5) return log_up(div_up(y, x));
    double pl = t, pu = t, s = t;
    for (int k = 2; k <= 9; k++) {                         // ... + t^9/9 (ends with a positive term)
        pl = mul_dn(pl, t); pu = mul_up(pu, t);
        if (k % 2 == 0) s = sub_up(s, div_dn(pl, k));      // subtracted: smallest
        else            s = add_up(s, div_up(pu, k));      // added: largest
    }
    return s;
}