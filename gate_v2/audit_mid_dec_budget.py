"""audit_mid_dec_budget.py -- inventory of the floating-point comparisons which the directed program of this paper,
bhp_gm_p3_v2_dr.cpp, has in addition to the certificate program of Paper 1, bhp_gm_fast_v5s_ia.cpp, in the functions
which decide admissibility or assemble the loss; and the rounding-error budget of the new tests.  Counterpart, for the
branches Mid and Dec, of audit_ia_budget.py of Paper 1 (same method, same four classes, single thread, < 5 s).

Part 1 (inventory).  Functions: the 37 functions audited in Paper 1 and the functions which are new here (mid_adm,
slot_cells_tv, mid5, gadm, dec_k; set_mid and set_dec only fill matrices).  A source line of one of these functions
which contains a floating-point comparison and does NOT occur (up to white space) in the same function of the program
of Paper 1 is "new"; every new line must match exactly one rule of RULES, and every rule must match a line; otherwise
the script stops with exit code 1.  Lines which also occur in Paper 1 are covered by the inventory made there
(Paper 1, Section 6.5; audit_ia_budget.txt) and are only counted.  Classes:
    M  the comparison carries the margin EM = 4 eps0 (directly, or through a threshold from which EM was subtracted);
    S  safe direction: a tolerance or cut that can only make a test fail more often, or a bound larger;
    X  exact / structural: orderings, clips, empty ranges, conditions without epsilon in the lemma they implement,
       skips taken only when a measure rounded up is <= 0;
    C  choice or pre-filter: selects what is tried or which of two valid bounds is kept, never what is accepted.
The classification was made by reading the code; the script guarantees that it is complete for the file whose
SHA-256 is printed, not that each classification is right.

Part 2 (error budget).  For the two families of tests which occur in the new functions, the bound of Paper 1,
Lemma 6.5: a sum of n products c_i x_i in binary64 has error at most (n + 1) u sum |c_i x_i|, u = 2^-53.

Usage:  python audit_mid_dec_budget.py     -> audit_mid_dec_budget.txt
"""
import hashlib, os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__))
NAME = sys.argv[1] if len(sys.argv) > 1 else "bhp_gm_p3_v2_drl"   # 2026-12-16: the program with levels rounded down (make_v2_drl_cpp.py)
SRC = os.path.join(HERE, "..", NAME + ".cpp")
P1 = next(p for p in (os.path.join(os.environ.get("P1_RELEASE", "-"), "bhp_gm_fast_v5s_ia.cpp"),   # Paper 1: ../deps_p1/README.md
                       os.path.join(HERE, "..", "..", "bhp_audit", "release_bhp_0.5200", "bhp_gm_fast_v5s_ia.cpp"),
                       os.path.join(HERE, "..", "deps_p1", "bhp_gm_fast_v5s_ia.cpp")) if os.path.exists(p))
lines = open(SRC, encoding="utf8").read().split("\n")
lines1 = open(P1, encoding="utf8").read().split("\n")


def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()


OLD = ["hof", "nu_inf", "astar_sup", "nu_sup", "chk18", "psi_gm2", "psi_br", "sum_sec", "propC_groups", "propC_box",
       "cover_lb", "dgcap", "dE", "dslope", "propD_cell", "propD_query", "lemma9_box", "chk18_box", "lemma18_box",
       "cut_gt", "lemma9_iv", "half18", "lemma18_iv", "asym_iv", "dtest", "adm", "rev_adm",
       "net_env_p", "net_env", "uw_over_r", "fstar_fwd", "slot_cells", "six", "four2", "rev2", "cell3", "outer"]
NEW = ["mid_adm", "slot_cells_tv", "mid5", "gadm", "dec_k"] + (["nu_inf_dn", "hof_lv"] if "nu_inf_dn" in open(SRC, encoding="utf8").read() else [])
# (function, regex on the line, class, what it is)
RULES = [
    # ---- Mid: groupings of the five blocks {h, p2, ..., p5} (same tests as rev_adm of Paper 1)
    ("mid_adm", r"mh > 0\.5\) continue", "X", "alpha <= 1/2 (no epsilon in Lemma 2.11)"),
    ("mid_adm", r"ml < 0\.0\) ml = 0", "X", "clip"),
    ("mid_adm", r"ch <= 0\.0\) ok = bh <= .* \+ 1e-12 - EM", "M", "(D0): - EM (+ 1e-12: closed test at a grid node)"),
    ("mid_adm", r"ch <= 0\.25 \* \(1 \+ 3 \* P\.th\) - s - EM", "M", "(D1): three conditions, each - EM"),
    ("mid_adm", r"bh <= 0\.5 \* \(1 - P\.th\) - EM", "M", "(D2): two conditions, each - EM"),
    ("mid_adm", r"v > best", "C", "best level among the admissible groupings"),
    ("slot_cells_tv", r"GQ <= 0 \|\| t <= a_hi", "C", "whether a deduction is attempted"),
    ("slot_cells_tv", r"m <= 0\) return 0", "X", "no certified interval"),
    ("slot_cells_tv", r"CV\.size\(\) < GQ", "X", "buffer"),
    ("slot_cells_tv", r"cvv > 0\)", "X", "cells carrying a deduction"),
    ("mid5", r"vr < 0\) return -1", "X", "no grouping of the five blocks: (c) unavailable"),
    ("mid5", r"vr >= top\) return 0", "X", "empty range of q"),
    ("mid5", r"i == NQM - 1\) \? top", "X", "last cell ends exactly at the top"),
    ("mid5", r"un <= 0\.0\) continue", "X", "skip only if the uncertified measure, rounded up, is <= 0"),
    ("mid5", r"int J = \(hi\[0\] <= lo\[0\]", "C", "number of slices"),
    ("mid5", r"j == J - 1\) \? hi\[0\]", "X", "last slice ends exactly at the top"),
    ("mid5", r"chj < lo\[4\] - 1e-12 \|\| khj < ql - 1e-12", "S", "slice dropped only if it has no configuration (tolerance towards keeping)"),
    ("mid5", r"clj < cl\) clj = cl", "X", "slice range inside the box range"),
    ("mid5", r"klj < kl\) klj = kl", "X", "slice range inside the box range"),
    ("mid5", r"chj < clj\) chj = clj", "X", "never drop a slice by rounding"),
    ("mid5", r"khj < klj\) khj = klj", "X", "never drop a slice by rounding"),
    ("mid5", r"v > best\) best = v", "X", "maximum over slices"),
    ("mid5", r"tot >= cap\) return tot", "C", "early stop at the cap: the caller then keeps the four-fold stop"),
    # ---- Dec: admissible groupings of four and five blocks
    ("gadm", r"mh > 0\.5\) continue", "X", "alpha <= 1/2"),
    ("gadm", r"ml < 0\.0\) ml = 0", "X", "clip"),
    ("gadm", r"ch <= 0\.0\) ok = bh <= .* \+ 1e-12 - EM", "M", "(D0): - EM"),
    ("gadm", r"ok && no_d0_n1 && code % 3 == 1", "S", "(D0) refused when the restricted block lies in N1 (Theorem 5.1): fewer groupings"),
    ("gadm", r"ch <= 0\.25 \* \(1 \+ 3 \* P\.th\) - s - EM", "M", "(D1)"),
    ("gadm", r"bh <= 0\.5 \* \(1 - P\.th\) - EM", "M", "(D2)"),
    ("gadm", r"v > best", "C", "best level"),
    ("dec_k", r"z < 0\) return -1", "X", "(D1) of Theorem 5.1 fails: Dec unavailable"),
    ("dec_k", r"DEC_FIXED_LEVEL && z > ql", "S", "level z = min(level, q^-): a lower level is admissible"),
    ("dec_k", r"z >= top1\) return 0", "X", "empty range of q'"),
    ("dec_k", r"i == ND1 - 1\) \? top1", "X", "last cell ends exactly at the top"),
    ("dec_k", r"un1 <= 0\.0\) continue", "X", "skip only if the uncertified measure, rounded up, is <= 0"),
    ("dec_k", r"z2 < 0\) return -1", "X", "(D2) fails on a q'-cell: Dec unavailable"),
    ("dec_k", r"DEC_FIXED_LEVEL && z2 > q1l", "S", "level z' = min(level, q'^-)"),
    ("dec_k", r"z2 >= top2\) continue", "X", "empty range of q''"),
    ("dec_k", r"j == ND2 - 1\) \? top2", "X", "last cell ends exactly at the top"),
    ("dec_k", r"un2 <= 0\.0\) continue", "X", "skip only if the uncertified measure, rounded up, is <= 0"),
    ("dec_k", r"Rh < q2l - 1e-12\) continue", "S", "cell dropped only if it has no configuration (k'' >= q''; tolerance towards keeping)"),
    ("dec_k", r"Rh < Rl\) Rh = Rl", "X", "never drop a cell by rounding"),
    ("dec_k", r"tot >= cap\) return tot", "C", "early stop at the cap: the caller then keeps the product bound"),
    # ---- levels rounded down (make_v2_drl_cpp.py)
    ("nu_inf_dn", r"hi > 0\.5\) hi = 0\.5", "X", "clip (groupings require alpha <= 1/2)"),
    ("nu_inf_dn", r"lo > hi\) lo = hi", "X", "clip"),
    ("nu_inf_dn", r"hof_lv\(lo\) != H \|\| hi >= 0\.5 - 1e-12\) return W_DN", "S", "h may change on the cell: the lower bound W_DN <= w <= nu"),
    ("hof_lv", r"h < 1 \? 1 : h", "X", "h >= 1"),
    ("adm", r"double v = nu_inf_dn\(ml, mh, P\.th, P\.Gam\); (lv_note\([^;]*\); )?if \(v > best\)", "C", "best level among the admissible groupings (level: nu_inf_dn)"),
    ("rev_adm", r"double v = nu_inf_dn\(ml, mh, P\.th, P\.Gam\); (lv_note\([^;]*\); )?if \(v > best\)", "C", "best level among the admissible groupings (level: nu_inf_dn)"),
] + ([
    # ---- range of |M| enlarged before the level is computed (make_v2_drm_cpp.py, 2026-12-20)
    ("nu_inf_dn", r"lo < 0\.0\) lo = 0\.0", "X", "clip of the enlarged range (sizes are non-negative)"),
    ("nu_inf_dn", r"hi > 0\.5\) return sub_dn\(W_DN, 8\.1e-15\)", "S", "enlarged upper end above 1/2: the level W_DN - 8.1e-15 <= 2 (theta - 1/2 - LV_PAD) <= nu on [1/2 - w, 1/2 + LV_PAD]"),
] if "LV_PAD" in open(SRC, encoding="utf8").read() else []) + [
    # ---- new lines in functions of Paper 1
    ("six", r"if \(v5 < 0\) \{", "X", "no forward grouping on the alpha_5 cell: Mid is tried"),
    ("six", r"if \(mv < 0\) \{", "X", "neither (b) nor (c): the four-fold term is stopped"),
    ("six", r"if \(mv > 0\) \{", "X", "counter"),
    ("six", r"ts >= cap \|\| mv >= capm", "C", "early stop at the cap (mv >= capm may be an early exit of mid5): the caller keeps the four-fold stop"),
    ("six", r"ts >= cap\) \{ if \(MID < 2\) return ts", "C", "early stop at the cap"),
    ("six", r"MID >= 2 && ts > ts0", "C", "(option mid=2, not used)"),
    ("six", r"mv >= 0 && un5 \* mv < fw", "C", "(option mid=2, not used)"),
    ("six", r"\(!QFIX \|\| NBE\(\) >= 6\) && asym_box", "X", "(not executed with qfix=1 and five-block criteria)"),
    ("four2", r"if \(!\(st <= sx\)\) bd\[5\]", "C", "bookkeeping of the breakdown"),
    ("rev2", r"fh > besth\) besth = fh", "X", "maximum of the h-factor over the slices"),
    ("rev2", r"USE_DEC && best > 0 && besth > 0", "C", "whether Dec is tried"),
    ("rev2", r"if \(dk >= 0\) \{", "X", "Dec available"),
    ("rev2", r"dk < capd && besth \* dk < best", "C", "smaller of two valid bounds (dk >= capd may be an early exit of dec_k)"),
    ("rev2", r"dk == 0\.0\)", "X", "counter"),
    ("asym_iv", r"nb <= NBE\(\) && t1 > t0 \* \(1 \+ 1e-12\)", "C", "whether Proposition C is tried (line of Paper 1 with NBE() = 5 in place of 5)"),
    ("asym_iv", r"int ns = NSL < 1", "C", "(module for six and seven blocks, switched off: use_multiblock=0)"),
    ("cell3", r"if \(rv < best\) \{ best = rv", "C", "smaller of forward and reversed (line of Paper 1, with the breakdown)"),
]


def body(L, name):
    pat = re.compile(r"^static (inline )?[\w:<> ]+[ \*&]" + re.escape(name) + r"\(")
    i0 = next((i for i, l in enumerate(L) if pat.match(l)), None)
    if i0 is None: return None
    if L[i0].rstrip().endswith("}") and L[i0].count("{") == L[i0].count("}"): return i0, i0
    depth, i = 0, i0
    while True:
        depth += L[i].count("{") - L[i].count("}")
        if depth == 0 and "{" in "".join(L[i0:i + 1]): return i0, i
        i += 1


def has_fp_cmp(l):
    code = l.split("//")[0]
    code = re.sub(r"for \([^;]*;[^;]*;[^)]*\)", "", code)
    code = re.sub(r"std::(min|max|vector)<[^>]*>", "", code)
    code = code.replace("->", "").replace("<<", "").replace(">>", "")
    return re.search(r"(<=|>=|<|>|==|!=)", code) is not None and re.search(r"(\b(if|while|return)\b|ok =|\?)", code) is not None


def norm(l): return re.sub(r"\s+", " ", l.split("//")[0]).strip()


INTEG = re.compile(r"\b(sp|n|m|k|g|q|d|it|code|cc|nb|nv|jb|p|lev|x1|y1|z1|i|j|r|grp|kind)\b\s*(<|>|<=|>=|==|!=)\s*(\d+\b|\w+\b)(?!\.)")
out, counts, uncovered, used, nold = [], {}, [], set(), 0
for fn in OLD + NEW:
    b = body(lines, fn)
    if b is None: print("function %s not found" % fn); sys.exit(1)
    b1 = body(lines1, fn) if fn in OLD else None
    old = set(norm(l) for l in lines1[b1[0]:b1[1] + 1]) if b1 else set()
    for i in range(b[0], b[1] + 1):
        l = lines[i]
        if not has_fp_cmp(l): continue
        if norm(l) in old: nold += 1; continue
        hits = [k for k, (f, rx, cls, why) in enumerate(RULES) if f == fn and re.search(rx, l)]
        code = l.split("//")[0]
        if not hits:
            if INTEG.search(code) and not re.search(r"\d\.\d|EM|kap|lo\[|hi\[", code):
                counts["X"] = counts.get("X", 0) + 1
                out.append("%4d  %-13s X  integer / structural            | %s" % (i + 1, fn, l.strip()[:120])); continue
            uncovered.append((i + 1, fn, l.strip())); continue
        if len(hits) > 1 and len(set(RULES[k][1] for k in hits)) != len(hits): uncovered.append((i + 1, fn, "AMBIGUOUS " + l.strip()))
        for k in hits:
            used.add(k); f, rx, cls, why = RULES[k]
            counts[cls] = counts.get(cls, 0) + 1
            out.append("%4d  %-13s %s  %-32s | %s" % (i + 1, fn, cls, why[:70], l.strip()[:120]))
unused = [RULES[k][:2] for k in range(len(RULES)) if k not in used]

# ---------------------------------------------------------------- Part 2
u = 2.0 ** -53; EM, EPS0 = 4e-5, 1e-5
BUDGET = [
    ("(II-9), 7 and 8 blocks", "range of an affine form in the variables (alpha_1..alpha_5, q, g) or (alpha_1..alpha_3, q, q', q''): constant + at most 7 "
     "variables, coefficients sums of rows of the block matrix, |c_i| <= 7 (Paper 1, Table 6.1, first row)", 8, 8 * 7.0, 0.0, 1.0),
    ("(D0)-(D2), 4 and 5 blocks", "ranges of the three group sums: constant + at most 6 end points, coefficients in {-1, 0, 1}; alpha* from two quotients, its "
     "supremum sampled at the break points b, b +- 1e-11 (not a rounding error); coefficient of alpha* at most 2; tolerance 1e-12 in (D0) "
     "(Paper 1, Table 6.1, third row, which allows 12 terms)", 12, 12.0, 1e-11 + 1e-12 / 2, 2.0),
    ("(D0)-(D2), rounding only", "the same without the sampling of the supremum of alpha* and the tolerance", 12, 12.0, 0.0, 2.0),
]
rows = [(fam, desc, coef * ((n + 1) * u * mag * 1.0001 + extra)) for fam, desc, n, mag, extra, coef in BUDGET]
worst = max(r[2] for r in rows)
txt = ["audit_mid_dec_budget.py", "  source  %s.cpp      SHA-256 %s" % (NAME, sha(SRC)), "  Paper 1 bhp_gm_fast_v5s_ia.cpp   SHA-256 %s" % sha(P1), "",
       "Part 1: floating-point comparisons in the %d functions of Paper 1's inventory and the %d new functions (%s)" % (len(OLD), len(NEW), ", ".join(NEW)),
       "  lines with a comparison which occur in the same function of Paper 1 (covered by its inventory): %d" % nold,
       "  new lines:"] + out
txt += ["", "class counts of the new comparisons: " + ", ".join("%s %d" % (c, counts.get(c, 0)) for c in "MSXC") + "   total %d" % sum(counts.values()),
        "uncovered new comparison lines: %d" % len(uncovered)] + ["   %d %s: %s" % t for t in uncovered]
txt += ["rules that matched nothing: %d" % len(unused)] + ["   %s: %s" % t for t in unused]
txt += ["", "Part 2: error budget of the new tests   (u = 2^-53, EM = 4 eps0 = %g, margin required by the lemmas 2 eps0 = %g)" % (EM, 2 * EPS0)]
for fam, desc, err in rows:
    txt += ["  %-28s error <= %.2e   EM / error = %.1e   (EM - 2 eps0) / error = %.1e" % (fam, err, EM / err, (EM - 2 * EPS0) / err), "      " + desc]
txt += ["  largest: %.2e (it is the allowance for the supremum of alpha*, as in Paper 1; the rounding errors proper are below %.1e)" % (worst, max(rows[0][2], rows[2][2])),
        "  The tests of the new functions are of the two forms above; (D3) is a look-up in the table of Proposition D with the range widened by 1e-6."]
ok = not uncovered and not unused
txt += ["", "RESULT: " + ("inventory of the new comparisons complete, every rule used" if ok else "INCOMPLETE")]
open(os.path.join(HERE, "audit_mid_dec_budget.txt" if NAME == "bhp_gm_p3_v2_dr" else "audit_mid_dec_budget_%s.txt" % NAME.rsplit("_", 1)[1]), "w", encoding="utf8").write("\n".join(txt) + "\n")
print("\n".join(txt[-(len(rows) * 2 + 9 + len(uncovered) + len(unused)):]))
sys.exit(0 if ok else 1)
