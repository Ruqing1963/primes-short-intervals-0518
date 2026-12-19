"""make_v5s_ia_cpp.py -- generate bhp_gm_fast_v5s_ia.cpp from bhp_gm_fast_v5s.cpp (read only).  DEEP_WATER_THEORY.md 12.

What is made rigorous here, and what is left to the error-budget argument of 12.3:
  (1) leaves of the loss: F(u) = u omega(u) from the self-validating table of ia_core.h (UWup / UWlo); measures of
      cells (log-lengths) rounded up; certified (covered) measures rounded down (cov); the main-term / deduction
      arithmetic of the stop terms (net_env, uw_over_r) with directed rounding; the cofactor ranges R_l (down), R_h (up)
      and the upper ends of the integration ranges (up); the last cell of every partition ends exactly at the top;
  (2) skips: a cell is skipped only if its uncertified measure, computed rounded up, is <= 0 (was <= 1e-13);
  (3) the weight of an outer box is computed on the box enlarged by 1e-12 on every side (region tests and log-areas);
  (4) hof (the h of Lemma 10) from an upward-rounded quotient, without the 1e-12 tolerance (a larger h is admissible);
  (5) region edges a1 <= 1/2, a2 <= beta0 tested exactly (were +1e-12);
  (6) cover_lb: column loads rounded up, objective rounded down;
  (7) start-up: round-to-nearest mode checked; F table built; log enclosure compared with libm on random points.
Not changed (12.3): the legality tests (absorbed by the eps0 margin EM and by c, delta), the choice decisions, and the
+ * / chains of non-negative numbers (absorbed by the final factor 1 + 1e-9).
Usage: python make_v5s_ia_cpp.py
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, 'bhp_gm_fast_v5s.cpp'), encoding='utf8').read()


def rep(old, new, count=1):
    global src
    n = src.count(old)
    if n != count:
        sys.exit(f"replacement target found {n} times (expected {count}):\n{old[:240]}")
    src = src.replace(old, new)


SUBUP3 = "sub_up(sub_up(sub_up(1.0, lo[0]), lo[1]), lo[2])"
rep("#include <omp.h>\n", "#include <omp.h>\n#include \"ia_core.h\"\n")
# (1) F table
rep("static inline double UWup(double u) {\n    if (u < 1.0) return 0.0;\n    if (u <= 2.0) return 1.0;\n    if (u >= 9.99) return u * 0.56146 + 1e-6;\n    return UW[(int)((u - 1.0) * 1000.0) + 1] + 1e-6;\n}",
    "static inline double UWup(double u) {      // IA: rigorous upper bound of F(u) = u omega(u) (0 for u < 1, no configuration)\n"
    "    if (u < 1.0 - 1e-12) return 0.0;\n    return UW_up(std::max(u, 1.0));\n}")
rep("static inline double UWlo(double u) {\n    if (u < 1.0) return 0.0;\n    if (u <= 2.0) return 1.0;\n    if (u >= 9.99) return u * 0.56145;\n    return UW[(int)((u - 1.0) * 1000.0)] - 1e-6;\n}",
    "static inline double UWlo(double u) {      // IA: rigorous lower bound of F(u)\n"
    "    if (u < 1.0 + 1e-12) return (u >= 1.0 + 1e-12) ? 1.0 : 0.0;\n    return UW_dn(u);\n}")
# (4) hof
rep("static inline int hof(double a, double th) { int h = (int)std::ceil((0.5 - a) / (2 * th - 1) - 1e-12); return h < 1 ? 1 : h; }",
    "static inline int hof(double a, double th) { int h = (int)std::ceil(div_up(sub_up(0.5, a), 2 * th - 1)); return h < 1 ? 1 : h; }   // IA: h >= the least h")
# (1) stop-term arithmetic
for nm, cv, g1 in (("net_env_p", "CV", "G1"), ("net_env", "QCV", "QG1")):
    rep(f"        double v = UWup(r1 / al) / r0;\n        for (int c = 0; c < nc; c++) v -= {cv}[c] * UWlo((r0 - {g1}[c]) / {g1}[c]) / ({g1}[c] * std::max(r1 - {g1}[c], 1e-15));",
        f"        double v = div_up(UWup(div_up(r1, al)), r0);\n"
        f"        for (int c = 0; c < nc; c++) v = sub_up(v, div_dn(mul_dn({cv}[c], UWlo(div_dn(sub_dn(r0, {g1}[c]), {g1}[c]))), mul_up({g1}[c], std::max(sub_up(r1, {g1}[c]), 1e-15))));")
rep("    if (!QFIX || Rh <= Rl * (1 + 1e-12)) return UWup(Rh / al) / Rl;", "    if (!QFIX || Rh <= Rl * (1 + 1e-12)) return div_up(UWup(div_up(Rh, al)), Rl);")
rep("        double v = UWup(r1 / al) / r0;\n        if (v > best) best = v;", "        double v = div_up(UWup(div_up(r1, al)), r0);\n        if (v > best) best = v;")
# (6) cover_lb
rep("    for (int r = 0; r < n; r++) if (lam[r] > 0) { val += d[r] * lam[r]; for (int i = 0; i < 4; i++) load[i] += R[r][i] * lam[r]; }",
    "    for (int r = 0; r < n; r++) if (lam[r] > 0) { val = add_dn(val, mul_dn(d[r], lam[r])); for (int i = 0; i < 4; i++) load[i] = add_up(load[i], mul_up(R[r][i], lam[r])); }")
rep("    if (cj) for (int i = 0; i < 4; i++) cj[i] = load[i] / mx;\n    return val / mx * (1 - 1e-12);",
    "    if (cj) for (int i = 0; i < 4; i++) cj[i] = div_up(load[i], mx);\n    return mul_dn(div_dn(val, mx), 1 - 1e-12);")
# (1) cov rounded down
rep("        if (y > x) tot += logm ? std::log(y / x) : (y - x);\n    }\n    return tot;",
    "        if (y > x) tot = add_dn(tot, logm ? logr_dn(y, x) : sub_dn(y, x));\n    }\n    return tot > 0 ? tot : 0.0;")
# (1) fstar_fwd: cofactor ranges
rep("    for (int i = 0; i < n; i++) { sl += lo[i]; sh += hi[i]; }\n    double al = lo[n - 1], ah = hi[n - 1], Rl = std::max(1.0 - sh, al), Rh = 1.0 - sl;",
    "    for (int i = 0; i < n; i++) { sl = add_dn(sl, lo[i]); sh = add_up(sh, hi[i]); }\n    double al = lo[n - 1], ah = hi[n - 1], Rl = std::max(sub_dn(1.0, sh), al), Rh = sub_up(1.0, sl);")
rep("        for (int i = 0; i < n - 1; i++) { spl += lo[i]; sph += hi[i]; }", "        for (int i = 0; i < n - 1; i++) { spl = add_dn(spl, lo[i]); sph = add_up(sph, hi[i]); }")
rep("            double rl = std::max(1.0 - sph - a1, a0), rh = 1.0 - spl - a0;", "            double rl = std::max(sub_dn(sub_dn(1.0, sph), a1), a0), rh = sub_up(sub_up(1.0, spl), a0);")
# six
rep("    double R4h = 1.0 - lo[0] - lo[1] - lo[2] - lo[3], top5 = std::min(hi[3], 0.5 * R4h);",
    "    double R4h = sub_up(" + SUBUP3 + ", lo[3]), top5 = std::min(hi[3], 0.5 * R4h);")
rep("        lo[4] = v4 * std::exp(i * lw5); hi[4] = v4 * std::exp((i + 1) * lw5);\n        double un5 = lw5;\n        if (QFIX) { un5 = lw5 - cov(W.IV5, m5, lo[4], hi[4], true); if (un5 <= 1e-13) continue; }",
    "        lo[4] = v4 * std::exp(i * lw5); hi[4] = (i == n5 - 1) ? top5 : v4 * std::exp((i + 1) * lw5);\n"
    "        double un5 = logr_up(hi[4], lo[4]);\n        if (QFIX) { un5 = sub_up(un5, cov(W.IV5, m5, lo[4], hi[4], true)); if (un5 <= 0.0) continue; }")
rep("        double R5h = R4h - lo[4], top6 = std::min(hi[4], 0.5 * R5h);", "        double R5h = sub_up(R4h, lo[4]), top6 = std::min(hi[4], 0.5 * R5h);")
rep("        if (QFIX && cov(W.IV, m, v5, top6, true) >= (n6 * lw6) * (1 - 1e-12)) continue;",
    "        if (QFIX && sub_up(logr_up(top6, v5), cov(W.IV, m, v5, top6, true)) <= 0.0) continue;")
rep("                double unb = (jend - j) * lw6 - cov(W.IV, m, b0, b1, true);\n                if (unb <= 1e-13) { j = jend - 1; continue; }",
    "                double unb = sub_up(logr_up(b1, b0), cov(W.IV, m, b0, b1, true));\n                if (unb <= 0.0) { j = jend - 1; continue; }")
rep("                    gtop7 = 0.5 * std::max(1.0 - hi[0] - hi[1] - hi[2] - hi[3] - hi[4] - b1, b0);",
    "                    gtop7 = 0.5 * std::max(sub_dn(sub_dn(sub_dn(sub_dn(sub_dn(sub_dn(1.0, hi[0]), hi[1]), hi[2]), hi[3]), hi[4]), b1), b0);")
rep("            lo[5] = v5 * std::exp(j * lw6); hi[5] = v5 * std::exp((j + 1) * lw6);\n            double un = lw6 - cov(W.IV, m, lo[5], hi[5], true);\n            if (un <= 1e-13) continue;\n"
    "            double sh = hi[0] + hi[1] + hi[2] + hi[3] + hi[4] + hi[5];\n            double Rl = std::max(1.0 - sh, lo[5]), Rh = R5h - lo[5];",
    "            lo[5] = v5 * std::exp(j * lw6); hi[5] = (j == n6 - 1) ? top6 : v5 * std::exp((j + 1) * lw6);\n"
    "            double un = sub_up(logr_up(hi[5], lo[5]), cov(W.IV, m, lo[5], hi[5], true));\n            if (un <= 0.0) continue;\n"
    "            double sh = add_up(add_up(add_up(add_up(add_up(hi[0], hi[1]), hi[2]), hi[3]), hi[4]), hi[5]);\n"
    "            double Rl = std::max(sub_dn(1.0, sh), lo[5]), Rh = sub_up(R5h, lo[5]);")
rep("            if (m7 > 0 && gtop7 > hi[5] * (1 + 1e-9) && gtop7 <= 0.5 * Rl * (1 + 1e-12)) {",
    "            if (m7 > 0 && gtop7 > hi[5] * (1 + 1e-9) && gtop7 <= 0.5 * Rl) {")
# four2
rep("    double ch = 1.0 - lo[0] - lo[1] - lo[2], top = std::min(hi[2], 0.5 * ch);", "    double ch = " + SUBUP3 + ", top = std::min(hi[2], 0.5 * ch);")
rep("    for (int i = 0; i < n4; i++) { SX[sp] = v3 * std::exp(i * lw0); SY[sp] = v3 * std::exp((i + 1) * lw0); SD[sp] = 0; sp++; }",
    "    for (int i = 0; i < n4; i++) { SX[sp] = v3 * std::exp(i * lw0); SY[sp] = (i == n4 - 1) ? top : v3 * std::exp((i + 1) * lw0); SD[sp] = 0; sp++; }")
rep("        double lw = std::log(y / x), un = lw - cov(W.IV4, m4, x, y, true);\n        if (un <= 1e-13) continue;\n        double mm = lw3u * un;\n        if (mm <= 1e-15) continue;",
    "        double lw = logr_up(y, x), un = sub_up(lw, cov(W.IV4, m4, x, y, true));\n        if (un <= 0.0) continue;\n        double mm = mul_up(lw3u, un);\n        if (mm <= 0.0) continue;")
# rev2
rep("    double cl0 = 1.0 - hi[0] - hi[1] - hi[2], ch = 1.0 - lo[0] - lo[1] - lo[2];",
    "    double cl0 = sub_dn(sub_dn(sub_dn(1.0, hi[0]), hi[1]), hi[2]), ch = " + SUBUP3 + ";")
rep("        double ql = vr * std::exp(i * lw), qh = vr * std::exp((i + 1) * lw);\n        double un = lw - cov(W.IV4, mq, ql, qh, true);\n        if (un <= 1e-13) continue;",
    "        double ql = vr * std::exp(i * lw), qh = (i == nq - 1) ? top : vr * std::exp((i + 1) * lw);\n"
    "        double un = sub_up(logr_up(qh, ql), cov(W.IV4, mq, ql, qh, true));\n        if (un <= 0.0) continue;")
rep("        double mm = lw3u * un;\n        if (mm <= 1e-15) continue;\n        double cl = std::max(cl0, lo[2]);",
    "        double mm = mul_up(lw3u, un);\n        if (mm <= 0.0) continue;\n        double cl = std::max(cl0, lo[2]);")
rep("        double kl = std::max(lo[0] - qh, ql), kh = hi[0] - ql;", "        double kl = std::max(sub_dn(lo[0], qh), ql), kh = sub_up(hi[0], ql);")
rep("                double clj = std::max(1.0 - a1 - hi[1] - hi[2], lo[2]), chj = 1.0 - a0 - lo[1] - lo[2];\n                double klj = std::max(a0 - qh, ql), khj = a1 - ql;",
    "                double clj = std::max(sub_dn(sub_dn(sub_dn(1.0, a1), hi[1]), hi[2]), lo[2]), chj = sub_up(sub_up(sub_up(1.0, a0), lo[1]), lo[2]);\n"
    "                double klj = std::max(sub_dn(a0, qh), ql), khj = sub_up(a1, ql);")
# cell3
rep("    double lw3f = std::log(y / x), lw3i = lw3f - cov(W.IV3, m3, x, y, true);\n    if (lw3i <= 1e-13) return 0.0;",
    "    double lw3f = logr_up(y, x), lw3i = sub_up(lw3f, cov(W.IV3, m3, x, y, true));\n    if (lw3i <= 0.0) return 0.0;")
rep("        if (s13h >= 0.5 && a2h <= P.b0 + 1e-12) {", "        if (s13h >= 0.5 && a2h <= P.b0) {")
# outer
rep("    if (a1h > 0.5 + 1e-12) return r;\n    if (!(a2h <= P.b0 + 1e-12)) return r;", "    if (a1h > 0.5) return r;\n    if (!(a2h <= P.b0)) return r;")
rep("    double Rh = 1.0 - a1l - a2l, top3 = std::min(a2h, 0.5 * Rh);", "    double Rh = sub_up(sub_up(1.0, a1l), a2l), top3 = std::min(a2h, 0.5 * Rh);")
rep("    for (int i = 0; i < n3; i++) { SX[sp] = v1 * std::exp(i * lw0); SY[sp] = v1 * std::exp((i + 1) * lw0); SD[sp] = 0; sp++; }",
    "    for (int i = 0; i < n3; i++) { SX[sp] = v1 * std::exp(i * lw0); SY[sp] = (i == n3 - 1) ? top3 : v1 * std::exp((i + 1) * lw0); SD[sp] = 0; sp++; }")
# (3) box weight on the enlarged box
rep("static double box_weight_log(double a1l, double a1h, double a2l, double a2h, double th, double Gam, int lev) {\n",
    "static double box_weight_log(double a1l, double a1h, double a2l, double a2h, double th, double Gam, int lev) {\n"
    "    a1l -= 1e-12; a1h += 1e-12; a2l -= 1e-12; a2h += 1e-12;     // IA: every region test and the log-area on the enlarged box\n")
rep("    double m = std::log(a1h / a1l) * std::log(a2h / a2l);", "    double m = mul_up(logr_up(a1h, a1l), logr_up(a2h, a2l));")
# (7) start-up
rep("    build_tables();\n",
    "    build_tables();\n"
    "    if (std::fegetround() != FE_TONEAREST) { std::fprintf(stderr, \"IA: rounding mode is not round-to-nearest\\n\"); return 5; }\n"
    "    build_F();\n"
    "    {   unsigned long long z = 1442695040888963407ULL; int bad = 0;\n"
    "        auto rnd = [&]() { z ^= z << 13; z ^= z >> 7; z ^= z << 17; return (z >> 11) * (1.0 / 9007199254740992.0); };\n"
    "        for (int i = 0; i < 20000; i++) { double x = 0.01 + rnd(), y = x * (1 + 2 * rnd()); long double l = logl((long double)y / (long double)x);   // 80-bit reference (sanity check; the enclosure itself is proved)\n"
    "            if (!((long double)logr_dn(y, x) <= l + 1e-18L && l <= (long double)logr_up(y, x) + 1e-18L)) bad++; }\n"
    "        if (bad) { std::fprintf(stderr, \"IA: log enclosure check failed at %d points\\n\", bad); return 6; }\n"
    "    }\n")
rep("    tot *= (1 + 1e-9);", "    tot *= (1 + 1e-9);\n    txt += \"  IA build (make_v5s_ia_cpp.py): rigorous F table, directed measures, stop terms and cofactor ranges; see DEEP_WATER_THEORY.md 12\\n\";")
open(os.path.join(HERE, 'bhp_gm_fast_v5s_ia.cpp'), 'w', encoding='utf8', newline='\n').write(src)
print('wrote bhp_gm_fast_v5s_ia.cpp', len(src), 'bytes')
