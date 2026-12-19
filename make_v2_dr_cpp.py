"""make_v2_dr_cpp.py -- generate bhp_gm_p3_v2_dr.cpp from bhp_gm_p3_v2_dumpf.cpp (read only).

Directed-rounding ("dr") build of the v2 program (Mid + Dec), by the method of Paper 1
(bhp_audit/release_bhp_0.5200: make_v5s_ia_cpp.py, ia_core.h, make_cert_dump.py).

Method (the same as Paper 1; see ia_core.h).  The rounding mode is round-to-nearest THROUGHOUT; a directed operation
is the correctly rounded IEEE result moved one ulp outwards (add_up, sub_dn, ...).  FE_UPWARD is never used: a global
upward mode would round the subtracted deduction terms the wrong way and would break ia_core.h.  Sign-reversed
terms are handled operation by operation: in  main - sum deductions  the main term is rounded up and every deduction
is rounded DOWN (certified measure down, F lower bound, numerator down, denominator up) before sub_up.

Part 1 (Paper 1, verbatim).  The replacement list of the release file make_v5s_ia_cpp.py (SHA-256 checked) is
executed unchanged on the v2 source; every target must occur exactly once.  It covers: rigorous F table (UWup/UWlo),
hof, the stop-term arithmetic (net_env_p, net_env, uw_over_r), cover_lb (Proposition D LP: loads up, objective
down), cov (certified measure, down), cofactor ranges and cell measures in fstar_fwd, six, four2, rev2, cell3,
outer, the box weight on the enlarged box, exact region edges, and the start-up checks.

Part 2 (new in v2).
  mid5 (Mid):   s25l down / s25h up; cofactor ranges of h and k (cl, kl, clj, klj down; chj, khj up); q-cells end
                exactly at the top; uncertified measure logr_up - cov rounded up; skip only if <= 0.
  dec_k (Dec):  tops of the q', q'' ranges rounded up; q', q'' uncertified measures rounded up, skip only if <= 0;
                range of k'' (Rl down, Rh up); the stop term is uw_over_r (directed in Part 1).
  early exits:  a capped (incomplete) value of mid5 / dec_k is never used as a bound (explicit guards).
  wmirror:      weight with directed logarithms (option not used in the certificate).
Part 3 (environment, bookkeeping).
  fp_init():    x87 control word 0x037f, MXCSR 0x1f80, fesetround(FE_TONEAREST) at program entry, at the start of
                every OpenMP parallel region and of every outer box; fp_ok() is checked after every box and after
                the Proposition D table (exit code 9 on any deviation).  Result independent of the thread count.
  ckpt=<file>   bit-exact checkpoint of the outer boxes (as make_cert_dump.py), resume by running the same command.
  totals:       sum over the final boxes with add_up/mul_up, times (1 + 1e-9) rounded up; the TOTAL line prints
                the value rounded UP to 5 decimals.
NOT changed (as in Paper 1, error-budget argument, paper 1 section 6 / DEEP_WATER_THEORY 12.3): the legality tests
(Lemmas 9, 18, Proposition C, Proposition D cells, D0-D3 groupings) are evaluated in round-to-nearest and are
protected by the margin EM = ceps * eps0 = 4e-5 (and c, delta = 1.4e-4), which exceeds the accumulated rounding
error (< 1e-10) by more than five orders of magnitude; products and sums of non-negative numbers are covered by
the final factor 1 + 1e-9.
Usage: python make_v2_dr_cpp.py [--build]
"""
import hashlib, os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
REL = next(p for p in (os.environ.get('P1_RELEASE', ''), os.path.join(HERE, '..', 'bhp_audit', 'release_bhp_0.5200'),   # Paper 1: deps_p1/README.md
                       os.path.join(HERE, 'deps_p1')) if p and os.path.exists(os.path.join(p, 'make_v5s_ia_cpp.py')))
P1_GEN_SHA = '71e0268ee57b0997b3b51069a595f1984f934c9de2a18f06e8d28d8a01851b05'
IA_SHA = 'c0cb6e2cdf4fe83e3ea818ac4fb8f5888407e632b7f4b53b6722e4f267f9bcb7'
SRC_SHA = '799e21b195d602fcbd79fa6d8436417c8edbb81a5b9b497b46abe7645d98995e'


def sha(path):
    return hashlib.sha256(open(path, 'rb').read()).hexdigest()


src_path = os.path.join(HERE, 'bhp_gm_p3_v2_dumpf.cpp')
if sha(src_path) != SRC_SHA: sys.exit('bhp_gm_p3_v2_dumpf.cpp: unexpected SHA-256')
src = open(src_path, encoding='utf8').read()
NREP = 0


def rep(old, new, count=1):
    global src, NREP
    n = src.count(old)
    if n != count:
        sys.exit(f"replacement target found {n} times (expected {count}):\n{old[:240]}")
    src = src.replace(old, new)
    NREP += 1


# ------------------------------------------------------------------ Part 1: Paper 1's replacement list, verbatim
p1_path = os.path.join(REL, 'make_v5s_ia_cpp.py')
if sha(p1_path) != P1_GEN_SHA: sys.exit('make_v5s_ia_cpp.py: not the release file')
p1 = open(p1_path, encoding='utf8').read()
i0 = p1.index('SUBUP3 = '); i1 = p1.index("open(os.path.join(HERE, 'bhp_gm_fast_v5s_ia.cpp'), 'w'")
exec(p1[i0:i1], {'rep': rep})
N_P1 = NREP
ia_dst = os.path.join(HERE, 'ia_core.h')
if not os.path.exists(ia_dst):
    open(ia_dst, 'wb').write(open(os.path.join(REL, 'ia_core.h'), 'rb').read())
if sha(ia_dst) != IA_SHA: sys.exit('ia_core.h: not the release file')

# ------------------------------------------------------------------ Part 2: Mid
rep("    double s25l = lo[1] + lo[2] + lo[3] + lo[4], s25h = hi[1] + hi[2] + hi[3] + hi[4];\n"
    "    double cl = std::max(1.0 - hi[0] - s25h, lo[4]);",
    "    double s25l = add_dn(add_dn(add_dn(lo[1], lo[2]), lo[3]), lo[4]), s25h = add_up(add_up(add_up(hi[1], hi[2]), hi[3]), hi[4]);   // DR\n"
    "    double cl = std::max(sub_dn(sub_dn(1.0, hi[0]), s25h), lo[4]);")
rep("        double ql = vr * std::exp(i * lw), qh = vr * std::exp((i + 1) * lw);\n"
    "        double un = lw - cov(W.IV6, mq, ql, qh, true);\n"
    "        if (un <= 1e-13) continue;\n"
    "        W.lo2[5] = ql; W.hi2[5] = qh;\n"
    "        double kl = std::max(lo[0] - qh, ql);",
    "        double ql = vr * std::exp(i * lw), qh = (i == NQM - 1) ? top : vr * std::exp((i + 1) * lw);\n"
    "        double un = sub_up(logr_up(qh, ql), cov(W.IV6, mq, ql, qh, true));   // DR: uncertified measure, rounded up\n"
    "        if (un <= 0.0) continue;\n"
    "        W.lo2[5] = ql; W.hi2[5] = qh;\n"
    "        double kl = std::max(sub_dn(lo[0], qh), ql);")
rep("            double clj = std::max(1.0 - a1 - s25h, lo[4]), chj = 1.0 - a0 - s25l;\n"
    "            double klj = std::max(a0 - qh, ql), khj = a1 - ql;",
    "            double clj = std::max(sub_dn(sub_dn(1.0, a1), s25h), lo[4]), chj = sub_up(sub_up(1.0, a0), s25l);   // DR\n"
    "            double klj = std::max(sub_dn(a0, qh), ql), khj = sub_up(a1, ql);")
# a capped value of mid5 is not a bound for the cell: leave six() with a value >= cap
rep("            double mv = mid5(W, P, (cap - ts) / un5);\n            if (mv < 0) {",
    "            double capm = (cap - ts) / un5;\n            double mv = mid5(W, P, capm);\n            if (mv < 0) {")
rep("            ts += un5 * mv; SIXMID += un5 * mv;\n            if (ts >= cap) return ts;\n            continue;",
    "            ts += un5 * mv; SIXMID += un5 * mv;\n"
    "            if (ts >= cap || mv >= capm) return std::max(ts, cap);   // DR: mv >= capm may be an early exit of mid5\n"
    "            continue;")
# ------------------------------------------------------------------ Part 2: Dec
rep("    double top1 = std::min(qh, 0.5 * (hi[0] - ql));", "    double top1 = std::min(qh, 0.5 * sub_up(hi[0], ql));   // DR")
rep("        double un1 = lw1 - cov(W.IV5, m1, q1l, q1h, true);\n        if (un1 <= 1e-13) continue;",
    "        double un1 = sub_up(logr_up(q1h, q1l), cov(W.IV5, m1, q1l, q1h, true));   // DR\n        if (un1 <= 0.0) continue;")
rep("        double top2 = std::min(q1h, 0.5 * (hi[0] - ql - q1l));", "        double top2 = std::min(q1h, 0.5 * sub_up(sub_up(hi[0], ql), q1l));   // DR")
rep("            double un2 = lw2 - cov(W.IV6, m2, q2l, q2h, true);\n            if (un2 <= 1e-13) continue;\n"
    "            double Rl = std::max(lo[0] - qh - q1h - q2h, q2l), Rh = hi[0] - ql - q1l - q2l;",
    "            double un2 = sub_up(logr_up(q2h, q2l), cov(W.IV6, m2, q2l, q2h, true));   // DR\n            if (un2 <= 0.0) continue;\n"
    "            double Rl = std::max(sub_dn(sub_dn(sub_dn(lo[0], qh), q1h), q2h), q2l), Rh = sub_up(sub_up(sub_up(hi[0], ql), q1l), q2l);")
rep("                double dk = dec_k(W, P, ql, qh, best / besth);", "                double capd = best / besth;\n                double dk = dec_k(W, P, ql, qh, capd);")
rep("                    if (besth * dk < best) {", "                    if (dk < capd && besth * dk < best) {   // DR: dk >= capd may be an early exit of dec_k")
rep("        return 2.0 * std::log(a1h / a1l) * std::log(a2h / a2l);", "        return 2.0 * mul_up(logr_up(a1h, a1l), logr_up(a2h, a2l));")

# ------------------------------------------------------------------ Part 3: floating-point environment
HEAD = r'''#include <xmmintrin.h>
#include <map>
#include <io.h>
extern "C" __declspec(dllimport) unsigned long __stdcall SetThreadExecutionState(unsigned long);
// ---- DR (make_v2_dr_cpp.py): the same floating-point environment in every thread.  x87: 64-bit precision, round to
// nearest, all exceptions masked (0x037f; MinGW's exp/log/pow use the x87 unit and OpenMP workers start with 0x027f);
// SSE: MXCSR 0x1f80 (round to nearest, no FTZ/DAZ).  ia_core.h requires round-to-nearest.
static inline unsigned short x87_cw() { unsigned short w; __asm__ volatile("fnstcw %0" : "=m"(w)); return w; }
static inline void fp_init() {
    unsigned short cw = 0x037f; __asm__ volatile("fldcw %0" : : "m"(cw));
    _mm_setcsr(0x1f80);
    std::fesetround(FE_TONEAREST);
}
static inline bool fp_ok() { return x87_cw() == 0x037f && (_mm_getcsr() & 0xffc0u) == 0x1f80u && std::fegetround() == FE_TONEAREST; }
static long long FP_BAD = 0;
// ---- DR: checkpoint of the outer boxes
static std::string CKB, CKPAR;
static FILE* CKF = nullptr;
struct CkRec { double a1l, a1h, a2l, a2h, W, stop, dec; long long ncell; double bd[6]; };
static std::map<std::pair<int, long long>, CkRec> CKMAP;
static long long CK_LOADED = 0, CK_USED = 0;
'''
rep('#include "ia_core.h"\n', '#include "ia_core.h"\n' + HEAD)
rep("    double th = std::atof(argv[1]);\n", "    fp_init();   // DR\n    double th = std::atof(argv[1]);\n")
rep("    #pragma omp parallel for schedule(dynamic, 4)\n    for (int ia = 0; ia < T3N; ia++)\n        for (int ib = 0; ib <= ia; ib++) {\n"
    "            double am[5] = {ia * T3H, ib * T3H, 1.0 - ia * T3H - ib * T3H, 0, 0};\n"
    "            if (am[2] < 0.02 || am[2] > am[1] + 1e-12) continue;\n"
    "            T3F[(size_t)ia * T3N + ib] = propC_groups(am, am, 3, kap) ? 1 : 0;\n        }\n",
    "    #pragma omp parallel\n    {\n    fp_init();   // DR\n    #pragma omp for schedule(dynamic, 4)\n    for (int ia = 0; ia < T3N; ia++)\n        for (int ib = 0; ib <= ia; ib++) {\n"
    "            double am[5] = {ia * T3H, ib * T3H, 1.0 - ia * T3H - ib * T3H, 0, 0};\n"
    "            if (am[2] < 0.02 || am[2] > am[1] + 1e-12) continue;\n"
    "            T3F[(size_t)ia * T3N + ib] = propC_groups(am, am, 3, kap) ? 1 : 0;\n        }\n    }\n")
rep("    #pragma omp parallel for schedule(dynamic, 1)\n    for (int iM = 0; iM < ND; iM++)\n",
    "    #pragma omp parallel\n    {\n    fp_init();   // DR\n    #pragma omp for schedule(dynamic, 1)\n    for (int iM = 0; iM < ND; iM++)\n")
rep("                DTAB[((size_t)iM * ND + i2) * ND + i1] = ok;\n            }\n",
    "                DTAB[((size_t)iM * ND + i2) * ND + i1] = ok;\n            }\n"
    "    if (!fp_ok()) {\n        #pragma omp atomic\n        FP_BAD++;\n    }\n    }\n")
rep("        build_dtable(th);\n", "        build_dtable(th);\n        if (FP_BAD) { std::fprintf(stderr, \"DR: floating-point environment changed while building the Proposition D table\\n\"); return 9; }\n")
OPTS = r'''    {   // ---- DR: option ckpt=; loading the checkpoint (as make_cert_dump.py of Paper 1)
        SetThreadExecutionState(0x80000000UL | 0x00000001UL);      // no sleep while running
        CKPAR = "P";
        for (int i = 1; i < argc; i++) {
            std::string a(argv[i]);
            if (a.rfind("ckpt=", 0) == 0) CKB = a.substr(5);
            else if (a.rfind("threads=", 0) != 0 && a.rfind("out=", 0) != 0) CKPAR += " " + a;
        }
        if (!CKB.empty()) {
            FILE* fp = std::fopen(CKB.c_str(), "r");
            if (fp) {
                static char cl[4096];
                if (!std::fgets(cl, sizeof cl, fp) || std::string(cl) != CKPAR + "\n") { std::fprintf(stderr, "checkpoint %s: other parameters, refusing to resume\n", CKB.c_str()); return 7; }
                while (std::fgets(cl, sizeof cl, fp)) {
                    int lev; long long idx; CkRec r; char e[8] = {0}; char a[13][64];
                    if (std::sscanf(cl, "B %d %lld %63s %63s %63s %63s %63s %63s %63s %lld %63s %63s %63s %63s %63s %63s %7s", &lev, &idx, a[0], a[1], a[2], a[3], a[4], a[5], a[6], &r.ncell,
                                    a[7], a[8], a[9], a[10], a[11], a[12], e) != 18 || std::string(e) != "E") continue;      // a torn last line is ignored
                    double v[13]; for (int q = 0; q < 13; q++) v[q] = std::strtod(a[q], nullptr);
                    r.a1l = v[0]; r.a1h = v[1]; r.a2l = v[2]; r.a2h = v[3]; r.W = v[4]; r.stop = v[5]; r.dec = v[6];
                    for (int q = 0; q < 6; q++) r.bd[q] = v[7 + q];
                    CKMAP[{lev, idx}] = r; CK_LOADED++;
                }
                std::fclose(fp);
                CKF = std::fopen(CKB.c_str(), "a");
            } else { CKF = std::fopen(CKB.c_str(), "w"); if (CKF) { std::fprintf(CKF, "%s\n", CKPAR.c_str()); std::fflush(CKF); _commit(_fileno(CKF)); } }
            if (!CKF) { std::fprintf(stderr, "checkpoint %s: cannot open\n", CKB.c_str()); return 7; }
            std::fprintf(stderr, "checkpoint %s: %lld boxes loaded\n", CKB.c_str(), CK_LOADED);
        }
    }
'''
rep("    EM = CEPS * EPS0;\n", "    EM = CEPS * EPS0;\n" + OPTS)
rep("            WS* W = new WS();\n            #pragma omp for schedule(dynamic, 4) reduction(+:nc)\n",
    "            WS* W = new WS();\n            fp_init();   // DR\n            #pragma omp for schedule(dynamic, 4) reduction(+:nc)\n")
SKIP = r'''                fp_init();   // DR: every box is computed in the same floating-point environment
                {   // ---- DR: a box of the checkpoint is not recomputed
                    auto it = CKMAP.find({level, i});
                    if (it != CKMAP.end()) {
                        const CkRec& c = it->second;
                        if (c.a1l != b.a1l || c.a1h != b.a1h || c.a2l != b.a2l || c.a2h != b.a2h || c.W != b.W) { std::fprintf(stderr, "checkpoint: box %d/%lld differs\n", level, i); std::exit(8); }
                        b.stop = c.stop; b.dec = c.dec; b.ncell = c.ncell; nc += c.ncell; for (int q = 0; q < 6; q++) b.bd[q] = c.bd[q];
                        #pragma omp atomic
                        CK_USED++;
                        continue;
                    }
                }
'''
rep("                Box& b = cur[i];\n                double tol3", "                Box& b = cur[i];\n" + SKIP + "                double tol3")
WRITE = r'''                if (!fp_ok()) {
                    #pragma omp atomic
                    FP_BAD++;
                }
                if (CKF) {   // ---- DR: record of the box (bit-exact, flushed and committed)
                    #pragma omp critical(ckpt)
                    {   std::fprintf(CKF, "B %d %lld %a %a %a %a %a %a %a %lld %a %a %a %a %a %a E\n", level, i, b.a1l, b.a1h, b.a2l, b.a2h, b.W, b.stop, b.dec, b.ncell, b.bd[0], b.bd[1], b.bd[2], b.bd[3], b.bd[4], b.bd[5]);
                        std::fflush(CKF); _commit(_fileno(CKF)); }
                }
'''
rep("                for (int q = 0; q < 6; q++) b.bd[q] = r.bd[q];\n", "                for (int q = 0; q < 6; q++) b.bd[q] = r.bd[q];\n" + WRITE)
rep("        ncell += nc;\n", "        ncell += nc;\n        if (FP_BAD) { std::fprintf(stderr, \"DR: floating-point environment changed in %lld boxes\\n\", FP_BAD); return 9; }\n")
# ------------------------------------------------------------------ Part 3: totals
FINAL = r'''    double dr_hu = 0.0;
    {   // ---- DR: totals with 12 decimals and with upward rounding (ia_core.h add_up / mul_up)
        double hs = 0.0, rs[8] = {0, 0, 0, 0, 0, 0, 0, 0}, ru[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        for (auto& b : done) {
            int k = (int)(std::strchr(regs, region(0.5 * (b.a1l + b.a1h), 0.5 * (b.a2l + b.a2h), th, P.Gam)) - regs);
            double u = std::min(b.stop, b.dec);
            hs += b.W * u; dr_hu = add_up(dr_hu, mul_up(b.W, u)); rs[k] += b.W * u; ru[k] = add_up(ru[k], mul_up(b.W, u));
        }
        for (int k = 0; k < 8; k++) if (ru[k] > 0) { std::snprintf(line, sizeof line, "  region %c: %.12f  (upward-rounded sum %.12f = %a)\n", regs[k], rs[k], ru[k], ru[k]); txt += line; }
        std::snprintf(line, sizeof line, "  total: %.12f;  upward-rounded sum %.12f = %a\n", hs, dr_hu, dr_hu); txt += line;
    }
'''
rep("    tot *= (1 + 1e-9);\n",
    FINAL + "    tot *= (1 + 1e-9);\n"
    "    { double tu = mul_up(dr_hu, 1 + 1e-9); if (tu > tot) tot = tu; }   // DR: the bound is the upward-rounded sum times (1 + 1e-9)\n"
    "    txt += \"  DR build (make_v2_dr_cpp.py): Paper 1 directed rounding (round-to-nearest + outward ulp steps) extended to Mid and Dec; x87 cw 0x037f / MXCSR 0x1f80 in every thread; TOTAL = upward-rounded sum * (1 + 1e-9), printed rounded UP\\n\";\n"
    "    { std::snprintf(line, sizeof line, \"  DR: TOTAL with 12 decimals %.12f = %a; checkpoint: %lld boxes loaded, %lld used%s\\n\", tot, tot, CK_LOADED, CK_USED, CK_USED ? \" (the Mid/Dec call counters above cover only the boxes computed in this process)\" : \"\"); txt += line; }\n")
rep("    std::snprintf(line, sizeof line, \"  TOTAL loss <= %.5f    %s\\n\", tot, tot < 1 ? \"(< 1: PASS)\" : \"(>= 1: FAIL)\"); txt += line;",
    "    std::snprintf(line, sizeof line, \"  TOTAL loss <= %.5f    %s\\n\", std::ceil(tot * 1e5) / 1e5, tot < 1 ? \"(< 1: PASS)\" : \"(>= 1: FAIL)\"); txt += line;")
rep("// bhp_gm_p3_v2.cpp (paper4_short_intervals_plus, 2026-12-08) -- EXPERIMENTAL branch of bhp_gm_p3_v1.cpp.\n",
    "// bhp_gm_p3_v2_dr.cpp -- GENERATED by make_v2_dr_cpp.py from bhp_gm_p3_v2_dumpf.cpp (sha256 799e21b1...98995e); edit the\n"
    "// generator, not this file.  Directed-rounding build (method of Paper 1, ia_core.h); see the generator's docstring for\n"
    "// what is rounded outwards and what is left to the eps0 error-budget argument.  The remarks 'FLOATING POINT ... not a\n"
    "// certificate' below belong to the headers of the floating-point sources.  Requires ia_core.h in the same directory;\n"
    "// build: g++ -O3 -std=c++17 -fopenmp -ffp-contract=off -frounding-math -fsignaling-nans (never -ffast-math), x86-64 SSE2.\n"
    "// bhp_gm_p3_v2.cpp (paper4_short_intervals_plus, 2026-12-08) -- EXPERIMENTAL branch of bhp_gm_p3_v1.cpp.\n")

for bad in ('1e-13) continue', 'lw - cov(', 'lw1 - cov(', 'lw2 - cov(', 'lw5 - cov(', 'lw6 - cov('):
    if bad in src: sys.exit('undirected measure left in the source: ' + bad)
out = os.path.join(HERE, 'bhp_gm_p3_v2_dr.cpp')
open(out, 'w', encoding='utf8', newline='\n').write(src)
print(f'wrote bhp_gm_p3_v2_dr.cpp, {len(src)} bytes; {N_P1} replacements of Paper 1, {NREP - N_P1} new')
if '--build' in sys.argv:
    cmd = ['g++', '-O3', '-std=c++17', '-fopenmp', '-ffp-contract=off', '-frounding-math', '-fsignaling-nans', 'bhp_gm_p3_v2_dr.cpp', '-o', 'bhp_gm_p3_v2_dr.exe']
    subprocess.check_call(cmd, cwd=HERE)
    print('built bhp_gm_p3_v2_dr.exe:', ' '.join(cmd))
