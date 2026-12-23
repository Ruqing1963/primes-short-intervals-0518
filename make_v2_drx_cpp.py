"""make_v2_drx_cpp.py -- generate bhp_gm_p3_v2_drx.cpp from bhp_gm_p3_v2_drm.cpp (read only, SHA-256 checked): the
condition |M| <= 1/2 of a grouping is decided EXACTLY.

Reason (third referee report, 2026-12-22, point 3).  The sieve asymptotic formulae (I) require the size of the group M
to be at most 1/2.  The programs up to bhp_gm_p3_v2_drm.cpp test this on the upper end of the range of |M| as it is
computed in rounding to nearest (plain sums in adm; the affine forms of frange in rev_adm, mid_adm and gadm), so that a
grouping can be accepted whose exact upper end exceeds 1/2 by the rounding error of that sum (< 1.8e-15).  Enlarging
the interval for the level (make_v2_drm_cpp.py) makes the level smaller, but it does not bring the exact upper end back
into the range of (I), and a fixed machine error cannot be absorbed by the epsilon of the statements, which has no
positive lower bound.

Change.  After the test "mh > 0.5" of the four functions, the exact upper end of |M| is formed in integer arithmetic
and compared with 1/2:
    every end point of a cell is a double x with |x| < 2^28 and x * 2^72 an integer (true for every double of absolute
    value >= 2^-19, and for 0); such numbers and their sums and differences with coefficients in {-7, ..., 7} are exact
    in __int128 with the unit 2^-72;
    adm:                     MH = sum of hi[i] over the variables of M;
    rev_adm, mid_adm, gadm:  MH = c + sum_{f_i > 0} f_i hi[i] + sum_{f_i < 0} f_i lo[i], f the integer coefficients of M;
    the grouping is kept iff MH <= 2^71 (that is, MH <= 1/2 exactly).  An end point which is not on the grid (this does
    not happen for sizes >= 2^-19) rejects the grouping.
The test can only REJECT groupings which the previous program accepted; nothing else is changed (no floating-point
operation of the computation is added or changed).  If no grouping is rejected, every record of the run (checkpoint,
ledger of the levels, final table, total) is identical bit for bit to that of bhp_gm_p3_v2_drm.cpp.
Record of the rejections: the number for the current box is written to the ledger file (levels=) as a line
    X level idx <number of rejected groupings>
after the line V of the box, only if it is positive; the replay (lvreplay=) prints it for every box; the total of the
session is printed in the output.  A run with no line X has rejected nothing.

Usage: python make_v2_drx_cpp.py [--build]
"""
import hashlib, os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
SRC, OUT = 'bhp_gm_p3_v2_drm', 'bhp_gm_p3_v2_drx'
SRC_SHA = 'f4badb4dbac3556dbbdebbb6f633f10cce964bde82e1eab4c5699bc881e32a6c'
FLAGS = ['-O3', '-std=c++17', '-fopenmp', '-ffp-contract=off', '-frounding-math', '-fsignaling-nans']

src_path = os.path.join(HERE, SRC + '.cpp')
if hashlib.sha256(open(src_path, 'rb').read()).hexdigest() != SRC_SHA:
    sys.exit(SRC + '.cpp: unexpected SHA-256 (regenerate it with make_v2_drm_cpp.py)')
src = open(src_path, encoding='utf8').read()
NREP = 0


def rep(old, new, count=1):
    global src, NREP
    n = src.count(old)
    if n != count:
        sys.exit(f"replacement target found {n} times (expected {count}):\n{old[:240]}")
    src = src.replace(old, new)
    NREP += 1


def rep_after(anchor, old, new):
    """replace the first occurrence of old after the (unique) anchor"""
    global src, NREP
    if src.count(anchor) != 1: sys.exit("anchor found %d times:\n%s" % (src.count(anchor), anchor[:200]))
    i = src.index(anchor); j = src.find(old, i)
    if j < 0 or j - i > 1600: sys.exit("target not found after the anchor:\n" + anchor[:120])
    src = src[:j] + new + src[j + len(old):]
    NREP += 1


EXACT = r"""
// ---- DRX (make_v2_drx_cpp.py): the condition |M| <= 1/2 decided exactly, in integer arithmetic with the unit 2^-72.
typedef __int128 xw_t;
static long long HALF_REJ = 0, HALF_OFFGRID = 0;     // groupings rejected in this session; of which with an end point off the grid
static thread_local long long HALF_REJ_BOX = 0;      // rejected in the current outer box
static inline bool xw_fix(double x, xw_t& r) {       // r = x * 2^72 if this is an integer and |x| < 2^28
    double a = x * 0x1p72;                           // exact (multiplication by a power of 2, no overflow)
    if (!(a > -0x1p100 && a < 0x1p100) || a != std::trunc(a)) return false;
    r = (xw_t)a; return true;                        // exact: an integer of absolute value < 2^100
}
static inline void half_rej(bool offgrid) {
    HALF_REJ_BOX++;
    #pragma omp atomic
    HALF_REJ++;
    if (offgrid) {
        #pragma omp atomic
        HALF_OFFGRID++;
    }
}
// adm: M = the variables with digit 0 of code; exact upper end = sum of their hi
static inline bool half_ok_adm(int n, int code, const double* hi) {
    xw_t s = 0, t;
    for (int i = 0; i < n; i++) { int d = code % 3; code /= 3; if (d == 0) { if (!xw_fix(hi[i], t)) { half_rej(true); return false; } s += t; } }
    if (s <= ((xw_t)1 << 71)) return true;
    half_rej(false); return false;
}
// rev_adm, mid_adm, gadm: M = the blocks T[j] with digit 0 of code (linear forms in nv variables, constant at index nv)
template <class TT> static inline bool half_ok_T(const TT& T, int nblk, int nv, int code, const double* lo, const double* hi) {
    long long f[8] = {0, 0, 0, 0, 0, 0, 0, 0};
    for (int j = 0; j < nblk; j++) { if (code % 3 == 0) for (int i = 0; i <= nv; i++) f[i] += (long long)T[j][i]; code /= 3; }
    xw_t s = (xw_t)f[nv] << 72, t;
    for (int i = 0; i < nv; i++) {
        if (f[i] == 0) continue;
        if (!xw_fix(f[i] > 0 ? hi[i] : lo[i], t)) { half_rej(true); return false; }
        s += (xw_t)f[i] * t;
    }
    if (s <= ((xw_t)1 << 71)) return true;
    half_rej(false); return false;
}
"""
rep("struct Par { double th, Gam, b0; };\n", EXACT + "struct Par { double th, Gam, b0; };\n")
OLD = "        if (mh > 0.5) continue;\n"
if src.count(OLD) != 4: sys.exit("tests 'mh > 0.5': %d (expected 4)" % src.count(OLD))
rep_after("static double adm(int n, const double* lo, const double* hi, const Par& P) {", OLD,
          OLD + "        if (!half_ok_adm(n, code, hi)) continue;   // DRX\n")
rep_after("static double rev_adm(const double* lo, const double* hi, const Par& P, double* f) {", OLD,
          OLD + "        if (!half_ok_T(T, 3, 3, code, lo, hi)) continue;   // DRX\n")
rep_after("static double mid_adm(const double* lo, const double* hi, const Par& P, double* f) {", OLD,
          OLD + "        if (!half_ok_T(T, 5, 5, code, lo, hi)) continue;   // DRX\n")
rep_after("static double gadm(const double T[][6], int nblk, int nvv, const double* lo, const double* hi, const Par& P, double* f, bool no_d0_n1 = false) {", OLD,
          OLD + "        if (!half_ok_T(T, nblk, nvv, code, lo, hi)) continue;   // DRX\n")
if src.count("   // DRX\n") != 4: sys.exit("DRX tests: %d (expected 4)" % src.count("   // DRX\n"))
# per-box counter: reset with the ledger, written after the ledger line of the box
rep("                lv_reset();   // DRM\n", "                lv_reset(); HALF_REJ_BOX = 0;   // DRM, DRX\n")
rep("fp_init(); lv_reset();", "fp_init(); lv_reset(); HALF_REJ_BOX = 0;")
V_LINE = '{   std::fprintf(LVF, "V %d %lld %a %a %a %a %lld %016llx %a E\\n", level, i, b.a1l, b.a1h, b.a2l, b.a2h, LVN, LVH, LVMIN);\n'
rep(V_LINE, V_LINE + '                        if (HALF_REJ_BOX) std::fprintf(LVF, "X %d %lld %lld\\n", level, i, HALF_REJ_BOX);   // DRX\n')
R_LINE = '            std::printf("R %d %lld %a %a %lld %lld %016llx %a\\n", lev, idx, r.stop, r.dec, r.ncell, LVN, LVH, LVMIN);\n'
rep(R_LINE, R_LINE + '            std::printf("X %d %lld %lld\\n", lev, idx, HALF_REJ_BOX);   // DRX\n')
rep('    { std::snprintf(line, sizeof line, "  DRM ledger:',
    '    { std::snprintf(line, sizeof line, "  DRX build (make_v2_drx_cpp.py): |M| <= 1/2 decided exactly; groupings rejected by the exact test in this session (boxes taken from the checkpoint are not counted; see the lines X of the ledger): %lld, of which with an end point off the 2^-72 grid: %lld\\n", HALF_REJ, HALF_OFFGRID); txt += line; }\n'
    '    { std::snprintf(line, sizeof line, "  DRM ledger:')
rep("// bhp_gm_p3_v2_drm.cpp -- GENERATED by make_v2_drm_cpp.py",
    "// bhp_gm_p3_v2_drx.cpp -- GENERATED by make_v2_drx_cpp.py from bhp_gm_p3_v2_drm.cpp (sha256 f4badb4d...81e32a6c):\n"
    "// the condition |M| <= 1/2 of a grouping is decided exactly; everything else is unchanged.\n"
    "// bhp_gm_p3_v2_drm.cpp -- GENERATED by make_v2_drm_cpp.py")
out = os.path.join(HERE, OUT + '.cpp')
open(out, 'w', encoding='utf8', newline='\n').write(src)
print(f'wrote {OUT}.cpp, {len(src)} characters; {NREP} replacements')
if '--build' in sys.argv:
    cmd = ['g++'] + FLAGS + [OUT + '.cpp', '-o', OUT + '.exe']
    subprocess.check_call(cmd, cwd=HERE)
    print('built ' + OUT + '.exe:', ' '.join(cmd))
