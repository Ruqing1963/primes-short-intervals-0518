"""make_v2_drl_cpp.py -- generate bhp_gm_p3_v2_drl.cpp from bhp_gm_p3_v2_dr.cpp (read only, SHA-256 checked).

Reason (referee report of 2026-12-16, point 1).  In bhp_gm_p3_v2_dr.cpp the sieving levels are computed from the
double theta^ = 0.518 (which exceeds 259/500 by 1.6e-17) in round-to-nearest:
    nu(a) = min(2 (theta^ - a)/(2h - 1), Gamma(theta^)),   w = 2 theta^ - 1   (nu_inf, hof, Gamma).
The level enters the decomposition as the LOWER end of a Buchstab range, and the inputs require it NOT to exceed
the exact infimum inf nu(alpha) for theta = 259/500.  The margin 4 eps0 protects the tests of admissibility, not the
level.  Hence a level could exceed the admissible one by a few units in the last place (example of the report:
final box 29066, level exceeds 2 (259/500 - Y) by 9/281474976710656000).

Change ("drl" = directed levels).  Every level used by the decomposition is replaced by a rigorous LOWER bound for
the exact infimum, computed with the directed operations of ia_core.h (round to nearest + one ulp outwards):
    TH_DN  = dn1(theta^)           <= theta_dec (the decimal theta of the command line; |theta^ - theta_dec| <= ulp/2)
    W_DN   = sub_dn(2 TH_DN, 1)    <= w = 2 theta_dec - 1
    GAM_DN = max_{g<=40} min(4 TH_DN - 2, ((8g-4) TH_DN - (4g-3))/(4g-1), (24g TH_DN - (12g+1))/(4g-1)), all rounded
             down (each term increases with theta; a max over fewer g is smaller)          <= Gamma(theta_dec)
    hof_lv(a) = max(1, ceil(div_up(sub_up(1/2, a), W_DN)))   >= h(a) = ceil((1/2 - a)/w)
    nu_inf_dn(lo, hi): if hof_lv(lo) = hof_lv(hi) = H then h(alpha) <= H on [lo, hi] (hof_lv is non-increasing), so
             nu(alpha) >= min(2 (theta - hi)/(2H - 1), Gamma) >= min(div_dn(mul_dn(2, sub_dn(TH_DN, hi)), 2H - 1), GAM_DN);
             otherwise (or hi >= 1/2 - 1e-12) the bound nu >= w gives W_DN.
nu_inf_dn replaces nu_inf at the seven places where a level is produced (adm, rev_adm, mid_adm, gadm, the two
levels of the cross-hyperplane rule).  The remaining call of nu_inf (the domain test of the weight function) and
every test of admissibility are unchanged.  The levels can only decrease, by at most a few ulps.

Usage: python make_v2_drl_cpp.py [--build]
"""
import hashlib, os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
DR_SHA = '0bacec3c5808b44db63b2ed2dddda42f22f3036adef9686ea2c494f915bffe9e'

src_path = os.path.join(HERE, 'bhp_gm_p3_v2_dr.cpp')
if hashlib.sha256(open(src_path, 'rb').read()).hexdigest() != DR_SHA:
    sys.exit('bhp_gm_p3_v2_dr.cpp: unexpected SHA-256 (regenerate it with make_v2_dr_cpp.py)')
src = open(src_path, encoding='utf8').read()
NREP = 0


def rep(old, new, count=1):
    global src, NREP
    n = src.count(old)
    if n != count:
        sys.exit(f"replacement target found {n} times (expected {count}):\n{old[:240]}")
    src = src.replace(old, new)
    NREP += 1


LEVELS = r'''
// ---- DRL (make_v2_drl_cpp.py): sieving levels rounded DOWN for the exact decimal theta of the command line.
// TH_DN <= theta, W_DN <= w = 2 theta - 1, GAM_DN <= Gamma(theta); nu_inf_dn(lo, hi) <= inf_{[lo,hi]} nu.
static double TH_DN = 0.0, W_DN = 0.0, GAM_DN = 0.0;
static void levels_init(double th) {
    TH_DN = dn1(th);                                   // th = theta rounded to nearest: |th - theta| <= ulp/2
    W_DN = sub_dn(TH_DN + TH_DN, 1.0);                 // TH_DN + TH_DN is exact
    double best = -1.0;
    for (int g = 1; g <= 40; g++) {
        double t1 = sub_dn(mul_dn(4.0, TH_DN), 2.0);
        double t2 = div_dn(sub_dn(mul_dn(8.0 * g - 4, TH_DN), 4.0 * g - 3), 4.0 * g - 1);
        double t3 = div_dn(sub_dn(mul_dn(24.0 * g, TH_DN), 12.0 * g + 1), 4.0 * g - 1);
        best = std::max(best, std::min(t1, std::min(t2, t3)));
    }
    GAM_DN = best;
}
static inline int hof_lv(double a) { int h = (int)std::ceil(div_up(sub_up(0.5, a), W_DN)); return h < 1 ? 1 : h; }   // >= h(a)
static double nu_inf_dn(double lo, double hi, double, double) {
    if (hi > 0.5) hi = 0.5;
    if (lo > hi) lo = hi;
    int H = hof_lv(hi);
    if (hof_lv(lo) != H || hi >= 0.5 - 1e-12) return W_DN;          // nu >= w everywhere
    return std::min(div_dn(mul_dn(2.0, sub_dn(TH_DN, hi)), 2.0 * H - 1), GAM_DN);
}
'''
rep("struct Par { double th, Gam, b0; };\n", LEVELS + "struct Par { double th, Gam, b0; };\n")
rep("        if (dtest(bh, ch, s, P.th) || (USE_D && propD_query(ml, s + EM, bl, bh, cl, ch))) { double v = nu_inf(ml, mh, P.th, P.Gam);",
    "        if (dtest(bh, ch, s, P.th) || (USE_D && propD_query(ml, s + EM, bl, bh, cl, ch))) { double v = nu_inf_dn(ml, mh, P.th, P.Gam);")
rep("        if (ok) { double v = nu_inf(ml, mh, P.th, P.Gam); if (v > best) best = v; }",
    "        if (ok) { double v = nu_inf_dn(ml, mh, P.th, P.Gam); if (v > best) best = v; }", count=3)
rep("            v3 = nu_inf(s13l, 0.5, P.th, P.Gam);", "            v3 = nu_inf_dn(s13l, 0.5, P.th, P.Gam);")
rep("            vr = nu_inf(1.0 - s13h, 0.5, P.th, P.Gam);", "            vr = nu_inf_dn(1.0 - s13h, 0.5, P.th, P.Gam);")
rep("    fp_init();   // DR\n    double th = std::atof(argv[1]);\n",
    "    fp_init();   // DR\n    double th = std::atof(argv[1]);\n    levels_init(th);   // DRL\n")
rep("    txt += \"  DR build (make_v2_dr_cpp.py):",
    "    { std::snprintf(line, sizeof line, \"  DRL build (make_v2_drl_cpp.py): levels rounded down for the exact theta: TH_DN = %a, W_DN = %a, GAM_DN = %a\\n\", TH_DN, W_DN, GAM_DN); txt += line; }\n"
    "    txt += \"  DR build (make_v2_dr_cpp.py):")
rep("// bhp_gm_p3_v2_dr.cpp -- GENERATED by make_v2_dr_cpp.py",
    "// bhp_gm_p3_v2_drl.cpp -- GENERATED by make_v2_drl_cpp.py from bhp_gm_p3_v2_dr.cpp (sha256 0bacec3c...5bffe9e): the\n"
    "// sieving levels are rigorous lower bounds for the exact theta (nu_inf_dn); everything else is unchanged.\n"
    "// bhp_gm_p3_v2_dr.cpp -- GENERATED by make_v2_dr_cpp.py")

# every remaining nu_inf( call must be the domain test of the weight function
rest = [l for l in src.splitlines() if 'nu_inf(' in l and 'static double nu_inf(' not in l]
if len(rest) != 1 or 'a2h < nu_inf(a1l, a1h, th, Gam)' not in rest[0]:
    sys.exit('unexpected remaining nu_inf calls:\n' + '\n'.join(rest))

out = os.path.join(HERE, 'bhp_gm_p3_v2_drl.cpp')
open(out, 'w', encoding='utf8', newline='\n').write(src)
print(f'wrote bhp_gm_p3_v2_drl.cpp, {len(src)} bytes; {NREP} replacements')
if '--build' in sys.argv:
    cmd = ['g++', '-O3', '-std=c++17', '-fopenmp', '-ffp-contract=off', '-frounding-math', '-fsignaling-nans', 'bhp_gm_p3_v2_drl.cpp', '-o', 'bhp_gm_p3_v2_drl.exe']
    subprocess.check_call(cmd, cwd=HERE)
    print('built bhp_gm_p3_v2_drl.exe:', ' '.join(cmd))
