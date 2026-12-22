"""make_v2_drm_cpp.py -- generate bhp_gm_p3_v2_drm.cpp from bhp_gm_p3_v2_drl.cpp (read only, SHA-256 checked): the
level function nu_inf_dn first ENLARGES the interval it is given, then computes the level.

Reason (second referee report of 2026-12-19, point 1).  nu_inf_dn(lo, hi) is a lower bound for inf nu over [lo, hi],
but the interval which adm, rev_adm, mid_adm and gadm pass to it is the range of the size of the group M computed in
rounding to nearest: plain sums in adm, the affine forms of frange in the other three (for M = h the upper end is
1 - a1 - a2 - a3 - ..., formed by successive subtractions).  The computed upper end can be smaller than the exact one
by a few units in the last place, and the level, which decreases in that end point, can then exceed inf nu over the
exact range.  Example of the report: the cell alpha_1 >= 0.26418749999999996, alpha_2 >= 0.14330250000000005,
alpha_3 >= 0.10408579073135346 has H = 1 - a1 - a2 - a3 with H - fl(H) = 5/2^55, and the level 0x1.e491db7c72bddp-5
exceeds 2 (259/500 - H) by 6.67e-17.

Change.  nu_inf_dn(lo, hi) replaces hi by add_up(hi, LV_PAD) and lo by max(0, sub_dn(lo, LV_PAD)), LV_PAD = 4e-15,
before anything else.  Every interval passed is formed from end points of cells (doubles in [0, 1]) by at most 8
additions or subtractions with coefficients 0, +1, -1 and the constants 0, 1, all partial sums of absolute value below
4; each such operation has a rounding error of at most 2^-52, so each end is within 8 * 2^-52 < 1.8e-15 < LV_PAD of
the exact one, and the enlarged interval contains the exact range of M (which is contained in [0, 1/2] up to the same
error; sizes are non-negative).  If the enlarged upper end exceeds 1/2 (the callers accept a group whose computed
upper end is <= 1/2, so the exact one can exceed 1/2 by that error; the sieve asymptotic formulae hold for
M <= 1/2 + eta with h = 1), the level returned is W_DN - 8.1e-15 rounded down, which is at most
2 (theta - 1/2 - LV_PAD) = inf of nu over [1/2 - w, 1/2 + LV_PAD].  Nothing else is changed: the tests of admissibility keep their margin 4 eps0, which
covers errors of this size (Section 6 of the 13/25 paper), and the two levels of the cross-hyperplane rule are called
with the upper end 1/2 and return W_DN as before.  A level decreases by at most 2 * 4e-15 / (2H - 1), or falls back to
W_DN if the enlarged interval meets a point 1/2 - k w which the original one did not.

The ledger of the levels (requested by the referee: "record all selected groupings and their levels").  Every level
which adm, rev_adm, mid_adm, gadm and the cross-hyperplane rule produce is entered, at the place where it is produced,
into a digest of the current outer box: site, grouping (the code of the assignment of the blocks to M | N1 | N2), the
end points of the variables of the cell, the computed range of |M| and the level.  New options:
    levels=<file>    one line per outer box, written before its checkpoint record:
                     V level idx a1l a1h a2l a2h <number of levels> <digest> <smallest level> E
    lvreplay=<file>  instead of the run: evaluate the boxes listed (lines "level idx a1l a1h a2l a2h W", as in the
                     checkpoint) with the program's own function, single thread, and print
                     R level idx stop dec ncell <number of levels> <digest> <smallest level>
    lvtrace=<file>   with lvreplay: write every level entered (L site code nblk n lo hi ... | ml mh v), so that
                     levels_ledger_check.py can verify each of them in exact arithmetic and recompute the digest.
The digest ties a trace to the box of the run: a replay which reproduces stop, dec, the number of cells and the digest
of the ledger has gone through the same sequence of levels.  The ledger does not enter the computation (integer
operations on the bit patterns; no floating-point operation is added or changed).

Usage: python make_v2_drm_cpp.py [--build]
"""
import hashlib, os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
SRC, OUT = 'bhp_gm_p3_v2_drl', 'bhp_gm_p3_v2_drm'
SRC_SHA = '2b448611fdd1edb09fe036346550ece45eb679b17b7ef5823f04ce8b36abc234'
FLAGS = ['-O3', '-std=c++17', '-fopenmp', '-ffp-contract=off', '-frounding-math', '-fsignaling-nans']

src_path = os.path.join(HERE, SRC + '.cpp')
if hashlib.sha256(open(src_path, 'rb').read()).hexdigest() != SRC_SHA:
    sys.exit(SRC + '.cpp: unexpected SHA-256 (regenerate it with make_v2_drl_cpp.py)')
src = open(src_path, encoding='utf8').read()
NREP = 0


def rep(old, new, count=1):
    global src, NREP
    n = src.count(old)
    if n != count:
        sys.exit(f"replacement target found {n} times (expected {count}):\n{old[:240]}")
    src = src.replace(old, new)
    NREP += 1


OLD_FN = '''static double nu_inf_dn(double lo, double hi, double, double) {
    if (hi > 0.5) hi = 0.5;
'''
NEW_FN = '''// DRM (make_v2_drm_cpp.py): [lo, hi] is the range of the size of M formed in rounding to nearest by at most 8 additions
// of numbers of absolute value < 4 (error < 1.8e-15 at each end); it is enlarged by LV_PAD before the level is computed.
static const double LV_PAD = 4e-15;
static double nu_inf_dn(double lo, double hi, double, double) {
    hi = add_up(hi, LV_PAD);
    lo = sub_dn(lo, LV_PAD);
    if (lo < 0.0) lo = 0.0;                                         // sizes are non-negative
    if (hi > 0.5) return sub_dn(W_DN, 8.1e-15);                     // M <= 1/2 + LV_PAD, h = 1 there: nu >= w - 2 LV_PAD
    if (hi > 0.5) hi = 0.5;
'''
rep(OLD_FN, NEW_FN)


def rep_after(anchor, old, new):
    """replace the first occurrence of old after the (unique) anchor"""
    global src, NREP
    if src.count(anchor) != 1: sys.exit("anchor found %d times:\n%s" % (src.count(anchor), anchor[:200]))
    i = src.index(anchor); j = src.find(old, i)
    if j < 0 or j - i > 6000: sys.exit("target not found after the anchor:\n" + old[:200])
    src = src[:j] + new + src[j + len(old):]
    NREP += 1


LEDGER = r"""
// ---- LEDGER (make_v2_drm_cpp.py): every level produced is entered into a digest of the current outer box.
// site: 1 adm, 2 rev_adm, 3 mid_adm, 4 gadm with the blocks of Dec, 7 gadm with other blocks (self-test only),
// 5, 6 the two levels of the cross-hyperplane rule.  code: the assignment of the blocks (digit 0 = the group M).
static thread_local unsigned long long LVH = 0;      // digest of the levels of the current box
static thread_local long long LVN = 0;               // their number
static thread_local double LVMIN = 2.0;              // the smallest of them
static FILE* LVT = nullptr;                          // trace (lvtrace=, single thread)
static FILE* LVF = nullptr;                          // ledger (levels=)
static long long LVTOT = 0;                          // levels entered in this session
static double LVGMIN = 2.0;                          // the smallest level of this session
static inline void lv_mix(unsigned long long& h, unsigned long long x) { h ^= x + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2); }
static inline unsigned long long lv_bits(double x) { unsigned long long u; std::memcpy(&u, &x, 8); return u; }
static inline void lv_reset() { LVH = 0; LVN = 0; LVMIN = 2.0; }
static void lv_note(int site, int code, int nblk, int n, const double* lo, const double* hi, double ml, double mh, double v) {
    unsigned long long h = LVH;
    lv_mix(h, (unsigned long long)site * 1000003ULL + (unsigned long long)code * 101ULL + (unsigned long long)nblk);
    for (int i = 0; i < n; i++) { lv_mix(h, lv_bits(lo[i])); lv_mix(h, lv_bits(hi[i])); }
    lv_mix(h, lv_bits(ml)); lv_mix(h, lv_bits(mh)); lv_mix(h, lv_bits(v));
    LVH = h; LVN++; if (v < LVMIN) LVMIN = v;
    if (LVT) {
        std::fprintf(LVT, "L %d %d %d %d", site, code, nblk, n);
        for (int i = 0; i < n; i++) std::fprintf(LVT, " %a %a", lo[i], hi[i]);
        std::fprintf(LVT, " | %a %a %a\n", ml, mh, v);
    }
}
"""
rep("struct Par { double th, Gam, b0; };\n", LEDGER + "struct Par { double th, Gam, b0; };\n")
rep("propD_query(ml, s + EM, bl, bh, cl, ch))) { double v = nu_inf_dn(ml, mh, P.th, P.Gam); if (v > best) best = v; }",
    "propD_query(ml, s + EM, bl, bh, cl, ch))) { double v = nu_inf_dn(ml, mh, P.th, P.Gam); lv_note(1, code, n, n, lo, hi, ml, mh, v); if (v > best) best = v; }")
OLD_OK = "        if (ok) { double v = nu_inf_dn(ml, mh, P.th, P.Gam); if (v > best) best = v; }"
rep_after("static double rev_adm(const double* lo, const double* hi, const Par& P, double* f) {", OLD_OK,
          "        if (ok) { double v = nu_inf_dn(ml, mh, P.th, P.Gam); lv_note(2, code, 3, 3, lo, hi, ml, mh, v); if (v > best) best = v; }")
rep_after("static double mid_adm(const double* lo, const double* hi, const Par& P, double* f) {", OLD_OK,
          "        if (ok) { double v = nu_inf_dn(ml, mh, P.th, P.Gam); lv_note(3, code, 5, 5, lo, hi, ml, mh, v); if (v > best) best = v; }")
rep_after("static double gadm(const double T[][6], int nblk, int nvv, const double* lo, const double* hi, const Par& P, double* f, bool no_d0_n1 = false) {", OLD_OK,
          "        if (ok) { double v = nu_inf_dn(ml, mh, P.th, P.Gam); lv_note(T == DEC_T ? 4 : 7, code, nblk, nvv, lo, hi, ml, mh, v); if (v > best) best = v; }")
rep("            v3 = nu_inf_dn(s13l, 0.5, P.th, P.Gam);\n", "            v3 = nu_inf_dn(s13l, 0.5, P.th, P.Gam); lv_note(5, 0, 0, 3, lo, hi, s13l, 0.5, v3);\n")
rep("            vr = nu_inf_dn(1.0 - s13h, 0.5, P.th, P.Gam);\n", "            vr = nu_inf_dn(1.0 - s13h, 0.5, P.th, P.Gam); lv_note(6, 0, 0, 3, lo, hi, 1.0 - s13h, 0.5, vr);\n")
if src.count("lv_note(") != 7: sys.exit("lv_note: %d occurrences (expected the definition and 6 calls)" % src.count("lv_note("))
# options
rep("""            if (a.rfind("ckpt=", 0) == 0) CKB = a.substr(5);
            else if (a.rfind("threads=", 0) != 0 && a.rfind("out=", 0) != 0) CKPAR += " " + a;""",
    """            if (a.rfind("ckpt=", 0) == 0) CKB = a.substr(5);
            else if (a.rfind("levels=", 0) == 0) LVB = a.substr(7);      // DRM
            else if (a.rfind("lvtrace=", 0) == 0) LVTB = a.substr(8);    // DRM
            else if (a.rfind("lvreplay=", 0) == 0) LVRP = a.substr(9);   // DRM
            else if (a.rfind("threads=", 0) != 0 && a.rfind("out=", 0) != 0) CKPAR += " " + a;""")
rep("    {   // ---- DR: option ckpt=; loading the checkpoint (as make_cert_dump.py of Paper 1)\n",
    "    std::string LVB, LVTB, LVRP;   // DRM: levels=, lvtrace=, lvreplay=\n"
    "    {   // ---- DR: option ckpt=; loading the checkpoint (as make_cert_dump.py of Paper 1)\n")
rep("    CC += EM; DD += EM; DC += EM; DDL += EM;\n",
    """    if (!LVB.empty()) { LVF = std::fopen(LVB.c_str(), "a"); if (!LVF) { std::fprintf(stderr, "levels %s: cannot open\\n", LVB.c_str()); return 7; } }   // DRM
    CC += EM; DD += EM; DC += EM; DDL += EM;
""")
# replay mode
MAIN_ANCHOR = "    double lo1 = std::floor(nu(0.0, th, P.Gam) * 1000) / 1000;\n"
REPLAY = r"""    if (!LVRP.empty()) {   // ---- DRM: replay of listed boxes with the ledger (and the trace) of their levels; single thread
        FILE* fp = std::fopen(LVRP.c_str(), "r");
        if (!fp) { std::fprintf(stderr, "lvreplay: cannot open %s\n", LVRP.c_str()); return 4; }
        if (!LVTB.empty()) { LVT = std::fopen(LVTB.c_str(), "w"); if (!LVT) { std::fprintf(stderr, "lvtrace: cannot open %s\n", LVTB.c_str()); return 4; } }
        omp_set_num_threads(1);
        WS* W = new WS(); char t[7][64];
        while (std::fscanf(fp, "%63s %63s %63s %63s %63s %63s %63s", t[0], t[1], t[2], t[3], t[4], t[5], t[6]) == 7) {
            int lev = std::atoi(t[0]); long long idx = std::atoll(t[1]);
            double a1l = std::strtod(t[2], nullptr), a1h = std::strtod(t[3], nullptr), a2l = std::strtod(t[4], nullptr), a2h = std::strtod(t[5], nullptr), Wt = std::strtod(t[6], nullptr);
            NBCUR = (NB6LAST && lev < maxlev) ? 5 : NBMAX;
            fp_init(); lv_reset();
            if (LVT) std::fprintf(LVT, "BOX %d %lld %a %a %a %a\n", lev, idx, a1l, a1h, a2l, a2h);
            double tol3 = tol3f * tol / (Wt * std::pow(4.0, lev));
            Res r = outer(*W, a1l, a1h, a2l, a2h, P, GQ, n3, n4, n5, n6, nq, tol3, max3, max4);
            if (!fp_ok()) { std::fprintf(stderr, "DR: floating-point environment changed\n"); return 9; }
            std::printf("R %d %lld %a %a %lld %lld %016llx %a\n", lev, idx, r.stop, r.dec, r.ncell, LVN, LVH, LVMIN);
            if (LVT) { std::fprintf(LVT, "END %d %lld %lld %016llx\n", lev, idx, LVN, LVH); std::fflush(LVT); }
            std::fflush(stdout);
        }
        if (LVT) std::fclose(LVT);
        return 0;
    }
"""
rep(MAIN_ANCHOR, REPLAY + MAIN_ANCHOR)
# the ledger line of a box, written before its checkpoint record
rep("                double tol3 = tol3f * tol / (b.W * std::pow(4.0, b.lev));\n                Res r = outer(*W, b.a1l, b.a1h, b.a2l, b.a2h, P, GQ, n3, n4, n5, n6, nq, tol3, max3, max4);\n",
    "                double tol3 = tol3f * tol / (b.W * std::pow(4.0, b.lev));\n                lv_reset();   // DRM\n                Res r = outer(*W, b.a1l, b.a1h, b.a2l, b.a2h, P, GQ, n3, n4, n5, n6, nq, tol3, max3, max4);\n")
rep("                if (CKF) {   // ---- DR: record of the box (bit-exact, flushed and committed)\n",
    """                if (LVF) {   // ---- DRM: ledger of the levels of the box, written before its checkpoint record
                    #pragma omp critical(ckpt)
                    {   std::fprintf(LVF, "V %d %lld %a %a %a %a %lld %016llx %a E\\n", level, i, b.a1l, b.a1h, b.a2l, b.a2h, LVN, LVH, LVMIN);
                        std::fflush(LVF); _commit(_fileno(LVF)); LVTOT += LVN; if (LVMIN < LVGMIN) LVGMIN = LVMIN; }
                }
                if (CKF) {   // ---- DR: record of the box (bit-exact, flushed and committed)
""")
rep('    { std::snprintf(line, sizeof line, "  DRL build (make_v2_drl_cpp.py):',
    '    { std::snprintf(line, sizeof line, "  DRM ledger: %lld levels entered in this session (boxes taken from the checkpoint are not counted), the smallest %a = w - %.3e\\n", LVTOT, LVGMIN, (2 * th - 1) - LVGMIN); txt += line; }\n'
    '    { std::snprintf(line, sizeof line, "  DRL build (make_v2_drl_cpp.py):')
rep('    { std::snprintf(line, sizeof line, "  DRL build (make_v2_drl_cpp.py):',
    '    { std::snprintf(line, sizeof line, "  DRM build (make_v2_drm_cpp.py): the range of M is enlarged by LV_PAD = %g at each end before the level is computed\\n", LV_PAD); txt += line; }\n'
    '    { std::snprintf(line, sizeof line, "  DRL build (make_v2_drl_cpp.py):')
rep("// bhp_gm_p3_v2_drl.cpp -- GENERATED by make_v2_drl_cpp.py",
    "// bhp_gm_p3_v2_drm.cpp -- GENERATED by make_v2_drm_cpp.py from bhp_gm_p3_v2_drl.cpp (sha256 2b448611...36abc234):\n"
    "// nu_inf_dn enlarges the range of M by LV_PAD before computing the level; everything else is unchanged.\n"
    "// bhp_gm_p3_v2_drl.cpp -- GENERATED by make_v2_drl_cpp.py")
# the six places where a level is produced must all go through nu_inf_dn, and nothing else may call it
calls = [l for l in src.splitlines() if 'nu_inf_dn(' in l and 'static double nu_inf_dn(' not in l and not l.lstrip().startswith('//')]
if len(calls) != 6:
    sys.exit('unexpected number of nu_inf_dn calls: %d\n' % len(calls) + '\n'.join(calls))
out = os.path.join(HERE, OUT + '.cpp')
open(out, 'w', encoding='utf8', newline='\n').write(src)
print(f'wrote {OUT}.cpp, {len(src)} characters; {NREP} replacements')
if '--build' in sys.argv:
    cmd = ['g++'] + FLAGS + [OUT + '.cpp', '-o', OUT + '.exe']
    subprocess.check_call(cmd, cwd=HERE)
    print('built ' + OUT + '.exe:', ' '.join(cmd))
