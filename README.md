# Primes in short intervals below the exponent 13/25

> **2026-12-27: file names and texts in ASCII only.** The archive contained Chinese characters in three places;
> they have been removed. (a) The folder with the replies to the referees is now `referee_replies/` and holds the two
> English texts `reply_round4_en.md`, `reply_round5_en.md`; the Chinese originals are no longer in the repository
> (they are in its history, commits a495e41 to ddc068f). (b) In this file the names of three review packages are
> replaced by descriptions. (c) In the six logs of `gate_v2/crosscheck_inner_v2.py`, line 15 prints the path of a
> file on the author's computer; a directory name in it was shortened by six bytes (two Chinese characters removed).
> **Nothing else in these logs was changed, but their SHA-256 values have changed**; old -> new:
> `crosscheck_inner_v2_drl_top13.log` f4d57090...2c128eac -> 066ffb50...e6236f5c;
> `..._drl_top13_v2.log` 094dccfc...d9a71bc5 -> 18291e09...9d7338c7;
> `..._drl_top13_v3.log` 7f10f09c...095ff191 -> ac85f0e9...d6059258;
> `..._drm_top13.log` ac54a40a...80c2bd81 -> d3e45907...f7c0c474;
> `..._drm_top13_pilot_box5.log` bcfa58e0...a6444674 -> c2cfcf44...1f4c5584;
> `..._drx_top13.log` d8425fd5...16e2f3b6 -> f9ef9388...6584f6c3.
> Table 6 of the paper and `SHA256SUMS.txt` give the new values. The text of the paper is otherwise unchanged
> (one sentence before Table 6 and one in Section 7 (iii) say this).

> **Revision of 2026-12-27 after the fifth referee report** (review package of 2026-12-27, part Paper 7; text, one
> checking script, two new test scripts; **no number of the computation has changed, the program was not touched,
> and nothing was recomputed except the checks named below**). 39 pages.
>
> 1. **Step (4) of Section 2.2 quoted a wrong constant.** The previous text took from §B.4 of the 13/25 paper that,
>    when the inequality α ≥ 1/2 − hw fails by η, the bound (3.22) of Baker–Harman–Pintz holds with 2η added. The
>    referee's example (h = 1, b = 1/2 − w, a = b − η, t₁ = w + 15η/8, t₂ = w + 3η/2) satisfies (3.15) and (3.21) and
>    has γ₁ − γ₂ = w + 13η/4. Step (4) now contains a claim with a complete proof, in two cases as in BHP,
>    pp. 542–543: with the integer H and the level bound of the *witness* and |a − b| ≤ η for the size a of the actual
>    integer, γ₁ ≤ α\*(b) + η and −w < γ₁ − γ₂ ≤ w + 4η (4η/s for k ≥ H, 2η for k < H; the constant 4 is attained).
>    The term 4η = O(1/log x) goes into the room ε/8 of the hypothesis |σ₁ − σ₂| ≤ w + ε/8 of Lemma 9 of BHP
>    (Lemma B.1 of the 13/25 paper), for fixed ε and large x. **§B.4 of the 13/25 paper and the reference to it in
>    the proof of its Proposition 2.19 need the same correction (2η → 4η for (3.22)); that paper is not changed
>    here.**
> 2. **Sizes in step (2).** The previous text defined the size of a polynomial over dyadic ranges by the lower ends
>    and attributed this to BHP; BHP normalise by the upper end (2M = x^α) and argue with the integers. The text now
>    uses the size of the integer itself at every point of the product of dyadic ranges, with |a − b| < η on both
>    sides of the witness.
> 3. **Two different numbers for D₃.** The analytical neighbourhood of (I) is η₁ = 5·10⁻⁷; the enlargement in the
>    program stays 10⁻⁶ (half is kept for the floating-point addition, the division by the mesh and the rounding
>    down to a table index). Neighbourhoods consist of non-negative sizes; an empty group is not varied. Step (3)
>    gives the constants (5η < η₁). Step (5) uses the error term with A + r₀ + 1.
> 4. **Wording.** "Certified on the cell" is said of ordinary cells; in the cross-hyperplane rule Ω is one part of
>    the cut cell. The integer h(α) of BHP is written H(α), because h is a cofactor in this paper. The proof of
>    Theorem 1.1 separates the range of ε of the numerical tests, (0, ε₀], from that of the analytical inputs,
>    (0, ε₁].
> 5. **`levels_ledger_check.py trace` accepted too much** (referee's tests with a synthetic trace): a line `R`
>    repeated identically, a changed smallest level in the line `R`, changed end points in the line `BOX`; the line
>    `X` was only displayed. Now: lines `R` and `X` are counted by box and exactly one of each is required; the end
>    points of `BOX` are compared with the ledger and the checkpoint; the smallest level is recomputed and compared
>    with the line `R` and the ledger; the number of the line `X` must equal that of the ledger of the run (0). A
>    replay of a program without the exact test needs the new last argument `nox`. The three traces (rows 5642,
>    7190, 5975) were checked again with this version (`gate_v2/trace_row*.check.log`, all pass);
>    `gate_v2/trace_check_cases.py` runs 13 cases on a short trace (4 accepted, 9 rejected, as expected;
>    `trace_check_cases.log`).
> 6. **Fixed regression for step (4):** `gate_v2/step4_regression.py` (rational arithmetic): the referee's example
>    for η = 10⁻⁸, 10⁻²⁰, 10⁻¹⁰⁰, the extremal configurations, and 271 506 configurations satisfying the hypotheses,
>    none violating the claim (`step4_regression.log`). It checks the algebra and nothing else.
> 7. **Row 5975.** With the author's trace the referee located the first difference of his build: levels 650 215 to
>    650 220 share one end point of the fifth variable, larger by one unit in the last place in his build; groupings,
>    ranges of |M|, levels, stop, dec and number of cells agree. The library function responsible is not identified.
>
> Not done: the corrected estimate of step (4) follows the referee's suggestion, but its write-up, like the rest of
> steps (1)–(5), has been checked by the author only; the referee recommends that a specialist in analytic number
> theory read it before submission. The 13/25 paper has not been corrected yet. The computation was not repeated.

> **Revision of 2026-12-26 after the fourth referee report** (review package of 2026-12-26; text and one checking
> script; **no number of the computation has changed, and nothing was recomputed except the checks named below**).
> 37 pages.
>
> 1. **Statement (I) was formulated too strongly, and the paper wrongly said that the computation verifies the strong
>    form.** The previous text required the conditions of a grouping on the bounding box of the polyhedron in the
>    coordinates of the *block* sizes (every block ranging independently). The program tests them on the ranges of
>    the three *group* sizes, each one affine form in the variables of the cell (the forms of the blocks of a group are
>    added first, so that for M = h·p₃p₄ one gets |M| = 1 − α₁ − α₂ − α₅). The referee's example (the 157 854th
>    level of the trace of row 5642): sup|M| = 0.49131 on the cell, but sup|h| + sup α₃ + sup α₄ = 0.50126 > 1/2.
>    Section 2.2 now states (I) at the points of Ω, with an explicit margin η₁ for D₀–D₃ and none for α ≤ 1/2 and the
>    level, and shows in five steps why this suffices in the proof of Proposition 2.19 of the 13/25 paper (complete
>    dyadic ranges; one witness point of Ω per product of dyadic ranges; sizes defined by the lower ends, so that
>    α ≤ 1/2 and the bound for the level hold exactly with the integer h of the witness and only α ≥ 1/2 − hw can
>    fail, by O(1/log x), the case of §B.4 there; no continuity of ν is used). The example is quoted, with the
>    cross-hyperplane rule as the second case. **This part is an argument about the proof of the 13/25 paper and has
>    not been checked by anyone but the author; the referee recommends that a specialist check it.**
> 2. **Theorem 1.1 for θ close to 1/2.** Appendix B.5 of the 13/25 paper needs α* ≤ θ − ε, which fails for
>    ε = 10⁻⁵ when θ < 1/2 + 2·10⁻⁵. The inputs are now used for ε ≤ ε₁ = min(10⁻⁵, (2θ − 1)/8), and the remaining ε
>    are reached at the end of the proof by a chain of intervals. For θ = 0.518, ε₁ = 10⁻⁵: nothing changes.
> 3. **`levels_ledger_check.py trace` skipped a comparison without notice.** `gate_v2/trace_row5642.replay.out`
>    begins with a byte order mark (PowerShell redirection); read in the default encoding it gave no line `R`, and
>    the comparison of the replay with the trace and with the checkpoint was not made, although the earlier
>    `trace_row5642.check.log` and README said it was. The script now reads files with or without the mark and fails
>    when a record is missing. Repeated check: passes (`gate_v2/trace_row5642.check.log`; the earlier log is kept as
>    `trace_row5642.check_before_fix.log`); seven cases with altered or missing records behave as expected
>    (`trace_row5642.check_cases.log`). The exact tests of the levels were not affected; the other uses of the script
>    (`levels_replay_sample*.py`) write their replay output without a mark.
> 4. **Two more traces**, made with the executable of the computation and checked with the corrected script: row 7190
>    (level 1, index 8781; cross-hyperplane rule; 1 023 618 levels) and row 5975 (level 1, index 6330; the box whose
>    digest the referee's build did not reproduce; 1 009 661 levels). Both reproduce the record of the run, reject no
>    grouping, and pass the exact test of every level. See `gate_v2/trace_row5642_README.txt`.
> 5. Smaller points: the introduction no longer says that everything is rounded outwards operation by operation
>    (factors are; products and inner sums are in rounding to nearest, covered by the factor 1 + 10⁻⁹); additive
>    error terms in the product lemma and in Dec; Lemma 3.1 for a constant level; equal 64-bit digests are called
>    evidence, not proof; t ≈ 0.09551 instead of 0.096 in Section 7; the caption of Figure 3(b); the wording about
>    θ = 0.5175; a note that two lines of the cross-check log describe the 13 added boxes inaccurately (script and
>    logs left as run).
>
> Not done: the 44-hour computation was not repeated (no rule of the program changed); the table of Proposition D
> and the inner integrals of the 26 465 boxes outside the sample remain the output of one program.

> **2026-12-26: the computation has been repeated with the exact test of |M| ≤ 1/2** (third referee report, point 3).
> Program `bhp_gm_p3_v2_drx.cpp`, run `gate_v2/run_v2_L2_0.5180_drx.ps1`, 14 threads, 2026-12-23 19:56 →
> 2026-12-25 15:59 (158 543 s), not interrupted; last line `TOTAL loss <= 0.99168    (< 1: PASS)`.
> **The exact test rejected no grouping** (no line `X` in the ledger for any of the 37 332 boxes; counter of the
> program 0). Hence the records are those of the preceding run (`bhp_gm_p3_v2_drm`): the checkpoint records are the
> same 37 332 lines, the final tables `.dumpf` are byte-identical, the ledger lines are the same
> (`gate_v2/verify_final_0.5180_drx.log`, items (H) and (R)). No number of the paper has changed except the running
> time. Checks after the run, all without failure: `levels_ledger_check.py ledger` (`gate_v2/levels_ledger_check_drx.log`),
> `verify_final_0.5180_drx.py`, `levels_replay_sample_drx.py` (16 boxes, 34 809 185 levels; and, as a fixed regression case added on 2026-12-26, row 6411 of the final table, the box of the failed tiling check, 212 184 levels; no rejection in the
> replays), `crosscheck_inner_v2.py` with `XCHK_RUN=drx`, `XCHK_TOP=13` (`crosscheck_inner_v2_drx_top13.log`; this
> is the first complete run of the cross-check with the one-sided allowance of 9·10⁻¹⁵ described below, and it ends
> with `RESULT: all checks passed`), `audit_mid_dec_budget.py bhp_gm_p3_v2_drx`. The boxed note "Revision in
> progress" of Section 6.3 of the paper has been replaced by the outcome (33 pages; copies before this step:
> `tex/*.before_drx_20261226.*`). Text added the same day: Section 6.3 says why the two levels of the cross-hyperplane rule need no exact test (|M| ≤ 1/2 is there the cross-condition α₁ + α₃ ≶ 1/2 itself), and the list of lower bounds for the free block in Section 2.2 names this rule. Also added: `gate_v2/trace_row5642_L1_5733_drx.txt.gz` (8.8 MB), the complete trace of the 1 036 411 levels of the box which was row 5642 of the earlier final table (level 1, index 5733), written by a replay of the executable of the computation on one thread; the referee of the third round asked for it in order to locate the first point at which a build with another compiler departs from the record. Format, command and digests: `gate_v2/trace_row5642_README.txt`. The notes below are kept as the history of the revision.

> **Revision in progress, 2026-12-22 (third referee report, `Primes-0518-review-v3.zip`).** Text (32 pages; copies
> before this step: `tex/*.before_round3_20261222.tex`): (1) the statement (P) on cross-conditions now requires
> explicitly that the free block has size at least a fixed positive number, with the lower bound given at each place
> where (P) is applied, and (I) is formulated on the bounding box of the polyhedron (the referee's example with a
> cofactor identically 1 is quoted); (2) the first Buchstab step is written with the level min(α₁, ν(α₁)) and with
> fixed levels on short intervals of α₁, the strips in between being discarded at a loss which tends to 0, so that
> Theorem 1.1 holds for every θ in its range (at θ = 0.518 one has ν(a) ≤ a throughout, checked in exact arithmetic);
> (3) the condition |M| ≤ 1/2 of a grouping, which the programs so far tested on a sum formed in rounding to nearest,
> is decided exactly by the new program `bhp_gm_p3_v2_drx.cpp` (`make_v2_drx_cpp.py`; integer arithmetic with the unit
> 2⁻⁷²). **The computation has to be repeated with it** (`gate_v2/run_v2_L2_0.5180_drx.ps1`, about 43 hours; done on 2026-12-23/25, see the note above). Text of 2026-12-23: the description
> of the removal of cross-conditions and Lemma 2.1 (twisted sums) follow the rewritten proof of Proposition 2.19 of the
> 13/25 paper (complete dyadic ranges, no restriction of a variable to a subinterval); terms with cofactor 1 refer to
> its Lemma 2.23. If the new run rejects no grouping, its records are identical to those of the
> run described below; until it has ended, the bound 0.99168 rests on the assumption that no grouping with |M| > 1/2
> was used. Tests made so far: `gate_v2/drx_replay_test.py` (8 final boxes, three of them with α₁⁺ = 1/2: no
> rejection, records reproduced bit for bit; log `gate_v2/drx_replay_test.log`); the box of the failed tiling check
> (row 6411) was added to the fixed cases of `gate_v2/levels_replay_sample.py` and passes the exact test of its levels.
> Not done: the export, asked for by the referee, of the inputs at the first point where his replay of row 5642
> diverges from the record (his replay used another compiler).

> **Revision of 2026-12-22 (second referee report).** The report found that
> the previous run (`bhp_gm_p3_v2_drl`, 2026-12-16/18) could use a sieving level above the admissible one: the level
> function was a lower bound for the interval it was given, but that interval, the range of the size of the group M,
> was formed in rounding to nearest (excess 6.67·10⁻¹⁷ in a cell traced by the referee). The computation was repeated
> (2026-12-20 01:06 → 2026-12-21 19:41) with `bhp_gm_p3_v2_drm`, generated by `make_v2_drm_cpp.py`, in which the
> interval is first enlarged by 4·10⁻¹⁵ and which keeps a ledger of the levels. Result: upward-rounded sum
> 0.991670819442 (previous run 0.991672386359) on the same 29 064 boxes; the bound **0.99168** is unchanged. The files
> of the previous run (`*_drl*`) are kept as a record and are superseded.
>
> Levels: `levels_pad_check.py` tests the level function in exact arithmetic (60 000 cells);
> `gate_v2/L2_0.5180_mid1_dec1_drm.levels` is the ledger of the run (number, digest and minimum of the levels of each of
> the 37 332 box records; 1.134·10¹¹ levels, the smallest w − 8.3·10⁻¹⁵); `gate_v2/levels_replay_sample.py` replayed 16
> final boxes (the four of the report and 12 random ones) with a trace: digests reproduced, all 3.48·10⁷ levels pass
> the exact test (`gate_v2/levels_replay_sample.log`). Usage: `levels=<file>` writes the ledger;
> `lvreplay=<file> lvtrace=<file>` evaluates listed boxes again (lines `level idx a1l a1h a2l a2h W`, the fields of a
> checkpoint record) and writes every level; `python levels_ledger_check.py trace <trace> <levels file> 0.518 <replay
> stdout> <ckpt>` and `python levels_ledger_check.py ledger <levels file> <ckpt> 0.518` check them.
>
> Added on 2026-12-22 (text only, 30 pages): Section 6.2 now lists, function by function, the operations on values
> inside dec(Q) which are performed in rounding to nearest (products of non-negative upper bounds and sums of
> non-negative terms; at most 2261 on the longest path, a relative loss below 2.6·10⁻¹³, covered by the factor
> 1 + 10⁻⁹; the sum over the boxes itself is formed with directed operations).

Paper, computation records and programs for

> R. Chen, *Primes in short intervals below the exponent 13/25: a role reversal after five sieving primes*
> (`tex/paper4_short_intervals_0518.pdf`, source `tex/paper4_short_intervals_0518.tex` with
> `tex/paper4_numerics_0518.tex`).

**Result.** For every θ′ ∈ (0.518, 1) and all sufficiently large x, the interval [x − x^θ′, x] contains
≫ x^θ′ / log x primes; for 0 < ε ≤ 10⁻⁵ and y = x^(0.518+ε) it contains at least 0.008·y/log x primes. The
proportion of primes lost in the sieve decomposition is bounded by a computer-assisted computation:
**L₂(0.518) ≤ 0.99168 < 1** (paper, Theorems 1.1 and 1.2).

**Archived version (Zenodo):** DOI [10.5281/zenodo.25266794](https://doi.org/10.5281/zenodo.25266794)

**Repository:** <https://github.com/Ruqing1963/primes-short-intervals-0518>

To cite: R. Chen, *Primes in short intervals below the exponent 13/25: a role reversal after five sieving primes*
(paper, computation records and programs), Zenodo, 2026, doi:10.5281/zenodo.25266794.

**Depends on.**
- Paper 1: R. Chen, *Primes in short intervals: the exponent 13/25*, version 3, Zenodo,
  [doi:10.5281/zenodo.25584953](https://doi.org/10.5281/zenodo.25584953)
  (the statement numbers quoted in the paper are those of this version; the files in `deps_p1/` and the regression
  test on 145 boxes belong to the first archived version, doi:10.5281/zenodo.25251782),
  <https://github.com/Ruqing1963/primes-in-short-intervals-13-25>. The arithmetic inputs, the stopping operator, the
  decomposition and the directed-rounding method are those of Paper 1; this paper adds two continuations of the
  decomposition (Mid, Theorem 4.1; Dec, Theorem 5.1).
- R. Chen, *Primes represented by incomplete norm forms: the range n ≥ (59/19)k*, Zenodo,
  [doi:10.5281/zenodo.25250621](https://doi.org/10.5281/zenodo.25250621) (model of the five-block role reversal).

**License.** Source code (`*.cpp`, `*.h`, `*.py`, `*.ps1`) is released under the MIT License. The paper, its tables,
and the output, log and data files are released under CC BY 4.0. See `LICENSE` and `LICENSE-CC-BY-4.0`.

**Status.** The paper has not been peer reviewed.

**Use of AI.** The programs, the verification scripts and drafts of the text and proofs were written with the help
of Claude (Anthropic); see the paper, end of Section 1. All arguments, proofs and computational results were
verified by the author.

## What the computation is, and what it is not

The bound 0.99168 is produced by the **directed program** `bhp_gm_p3_v2_drx.cpp` (the directed program
`bhp_gm_p3_v2_dr.cpp` with the sieving levels rounded down for the exact θ = 259/500 and for the enlarged range of |M|, and with the condition |M| ≤ 1/2 of a grouping decided in exact integer arithmetic; paper, Section 6.3). As in Paper 1, it rounds
**outwards at the leaves of the loss** (round-to-nearest plus one-ulp outward steps, `ia_core.h`; FE_UPWARD is not
used) and accumulates the total with upward rounding; the **tests of admissibility** are evaluated in
round-to-nearest and protected by the margin 4ε₀ = 4·10⁻⁵, which exceeds their error budget (≤ 2.1·10⁻¹¹) by a
factor 1.9·10⁶. It is not an evaluation in interval arithmetic throughout.

Checked independently of the program (paper, Section 6.5):
- the partition, the weights W(Q) and the total, **exactly** (`gate_v2/verify_final_0.5180_drx.py`);
- the bound stop(Q) of all 2521 stop-carried boxes, by a second implementation (relative difference within
  [−1.4·10⁻⁸, +7.3·10⁻¹⁰]);
- the decomposition bound dec(Q), including Mid and Dec, **cell by cell on a sample of 37 boxes** (24 drawn at
  random, and the 13 of largest contribution outside them) by a second implementation
  (`gate_v2/crosscheck_inner_v2.py`; on every box the program is not below the reference). **The run on the records of the
  preceding program (`crosscheck_inner_v2_drm_top13.log`; the same records as the present computation) ends with
  `RESULT: FAILURES` because of one check:** in one box the
  first cell of α₃ begins 8.4·10⁻¹⁵ below the level computed by the reference (relative 1.2·10⁻¹³, tolerance 10⁻¹³);
  this is the enlargement of the range of |M|, which the reference does not make. The check was then given a one-sided
  allowance of 9·10⁻¹⁵ and repeated for that box without failure (`..._drm_top13_pilot_box5.log`). With this allowance,
  added after the fact, the run on the present computation (`crosscheck_inner_v2_drx_top13.log`) ends with
  `RESULT: all checks passed`. **On the previous computation this comparison passed only on its third run.** The first two runs
  (`crosscheck_inner_v2_drl_top13.log`, `..._v2.log`, both kept) end with
  `RESULT: FAILURES`: 20 small cells of Mid, all in one box, missed the tolerances fixed beforehand. On all 20 the
  program is above the reference (on 19 the reference is exactly 0 and the program gives about 1.2·10⁻⁹). A
  one-sided rule was then added (a cell of value below 10⁻⁴ on which the program exceeds the reference by at most
  2·10⁻⁹ is accepted and listed), and the third run (`..._v3.log`) reports no failure; the same 20 cells are accepted
  under this rule in the run on the present computation. The cause was found by the
  referee of the second round: on the 19 cells every q-subcell is fully covered, and the program's uncertified measure
  is an upper bound for ln(q_h/q_l) minus a lower bound for the covered part, two partial sums of the series of
  ln(1+t) which end with +t⁹/9 and −t¹⁰/10 (`logr_up`, `logr_dn` in `ia_core.h`), so that t¹⁰/10 ≈ 6.3·10⁻¹² is left
  per subcell; on the 20th cell the certified interval is in addition moved inwards by 10⁻¹² (`cut_gt`), which the
  reference does not do. Both effects are in the safe direction. With the tolerances fixed beforehand the comparison
  fails on these 20 cells; the rule was added after the fact (paper, Section 6.5 (iii));
- the inventory of the floating-point comparisons in the new branches and in the level functions (`gate_v2/audit_mid_dec_budget.py`).

**Not** recomputed independently: dec(Q) for the other 26 465 decomposed boxes (they carry most of the 0.62673
contributed by dec(Q)), and the table of Proposition D (computed by one program; sample-tested only).

## Main run (θ = 0.518)

| | |
|---|---|
| program | `bhp_gm_p3_v2_drx.cpp` (generated by `make_v2_drx_cpp.py` from `bhp_gm_p3_v2_drm.cpp`, which `make_v2_drm_cpp.py` generates from `bhp_gm_p3_v2_drl.cpp`, which `make_v2_drl_cpp.py` generates from `bhp_gm_p3_v2_dr.cpp`, which `make_v2_dr_cpp.py` generates from `bhp_gm_p3_v2_dumpf.cpp`), includes `ia_core.h` |
| run | `gate_v2/run_v2_L2_0.5180_drx.ps1`, 14 threads, 2026-12-23 19:56 → 2026-12-25 15:59 (158 543 s), not interrupted; the exact test rejected no grouping |
| Proposition D table | `gate_v2/D_0.5180_dr.bin` (202³ cells, identical to the floating-point table `D_0.5180.bin`) |
| outputs | `gate_v2/L2_0.5180_mid1_dec1_drx.{out,err}` (summary), `.dumpf` (final partition, 29 064 boxes), `.ckpt` (bit-exact records of all boxes of all levels), `.levels` (ledger of the levels), `.dump`, `.dumpx` |
| result | upward-rounded sum 0.991670819442, × (1 + 10⁻⁹) = 0.991670820434; last line `TOTAL loss <= 0.99168    (< 1: PASS)` |

The earlier run of `bhp_gm_p3_v2_dr.cpp`, whose levels were computed in round-to-nearest from the double nearest to
θ (29 067 boxes, `TOTAL loss <= 0.99167`), is kept as `gate_v2/L2_0.5180_mid1_dec1_dr.*` with its checks
(`verify_final_0.5180_dr.*`, `crosscheck_inner_v2.log`); it is superseded and is not what the theorem rests on.
The floating-point program with the same parameters gives 0.99079 (`gate_v2/L2_0.5180_mid1_dec1_safe_dumpf.*`;
checks in `verify_final_0.5180.py`, `verify_supplement_0.5180.py`).

## Layout and the files of Paper 1

The files of Paper 1 which the scripts use are included, byte for byte, in `deps_p1/` (pinned to Paper 1's commit
`1f8f097`, with SHA-256 values in `deps_p1/README.md`): `make_v5s_ia_cpp.py`, `ia_core.h` (generator; digests
checked), `check_certificate.py`, `stop_independent.py` (verification), `bhp_gm_fast_v5s_ia.cpp` (audit). No clone
of Paper 1 is needed. The scripts look for Paper 1 in the directory named by the environment variable `P1_RELEASE`,
then in `../bhp_audit/release_bhp_0.5200/` (the layout of the author's working directory), then in `deps_p1/`. The pre-run test
`gate_v2/dr_tests/select_p1_boxes.py` also needs Paper 1's checkpoint `ckpt_boxes_0.5200.txt`, which is not part of
the Paper 1 repository; its output (`idx_p1_0.5200.txt`) and the test reports are included.

The comments of some scripts (e.g. `crosscheck_inner_v2.py`) cite Paper 1 in the numbering of its version of
2026-12-09 (Lemmas 2.11/2.12 = 2.12/2.13 of the final version, Proposition 2.17 = 2.19); the scripts are not edited
because their digests are printed in the paper. The paper itself uses the final numbering.

## Build

```
python make_v2_dr_cpp.py        # writes bhp_gm_p3_v2_dr.cpp and compiles it
python make_v2_drl_cpp.py       # writes bhp_gm_p3_v2_drl.cpp (levels rounded down) and compiles it
python make_v2_drm_cpp.py --build   # writes bhp_gm_p3_v2_drm.cpp (range of |M| enlarged, ledger of the levels) and compiles it
python make_v2_drx_cpp.py --build   # writes bhp_gm_p3_v2_drx.cpp (|M| <= 1/2 decided exactly) and compiles it
```

Compile line (written into the generated source): `g++ -O3 -std=c++17 -fopenmp -ffp-contract=off -frounding-math
-fsignaling-nans bhp_gm_p3_v2_drx.cpp -o bhp_gm_p3_v2_drx.exe` (never `-ffast-math`; x86-64, SSE2). `ia_core.h` must be
in the same directory. The executables are not in the repository; the digests of those used are recorded in
`gate_v2/verify_final_0.5180_drx.log` and `gate_v2/verify_0.5180.log`.

## Run (about 44 h on 14 threads)

```
powershell -ExecutionPolicy Bypass -File gate_v2/run_v2_L2_0.5180_drx.ps1
```

Arguments passed to the program:

```
0.51800 mt=6 tol=5e-6 threads=14 prune=0 propc=1 gm=1 propd=1 gmd=1 hd=0.0025 dref=2 eps0=1e-5 ceps=4 p12=1 p12up=0
  maxlev=2 maxref=5000 use_mid=1 use_multiblock=0 loadD=D_0.5180_dr.bin use_dec=1 dec_no_d0_n1=1 dec_fixed_level=1
  dump=... dumpx=... dumpf=... ckpt=... levels=...
```

The script first builds the Proposition D table if it is absent; run it again to resume after an interruption
(boxes in the checkpoint are not recomputed). The result does not depend on the number of threads (x87 control
word 0x037f and MXCSR fixed in every thread and checked after every box). The `.out` file records timings, so
compare a reproduction field by field, not by digest.

## Verification (needs Python 3 with mpmath; the second script also numpy and numba)

```
cd gate_v2
python ..\levels_ledger_check.py ledger L2_0.5180_mid1_dec1_drx.levels L2_0.5180_mid1_dec1_drx.ckpt 0.518   # seconds: every box has its ledger line
python verify_final_0.5180_drx.py 4     # ~5 min: partition, weights, exact total, stop-carried boxes, rejections of the exact test,
                                        #   records against the run drm -> verify_final_0.5180_drx.log
python levels_replay_sample_drx.py 12   # ~3 h, one thread: 16 boxes replayed, every level checked exactly -> levels_replay_sample_drx.log
set "XCHK_RUN=drx"
set "XCHK_TOP=13"
set "XCHK_LOGTAG=_v4"
rem (cmd.exe; one command per line, quoted, so that no value ends with a space.  PowerShell: $env:XCHK_RUN='drx'; $env:XCHK_TOP='13'; $env:XCHK_LOGTAG='_v4')
python crosscheck_inner_v2.py 13        # ~3 h: dec(Q) cell by cell on 37 boxes = 24 drawn with a fixed seed + the 13 of largest contribution (builds a copy of the program with g++)
                                        #   -> crosscheck_inner_v2_drx_top13_v4.log (an existing log is never overwritten)
python audit_mid_dec_budget.py bhp_gm_p3_v2_drx   # < 5 s: comparisons of Mid, Dec and the levels, error budget -> audit_mid_dec_budget_drx.txt
python levels_check.py 24               # the levels of bhp_gm_p3_v2_drl against the exact infimum for GIVEN intervals (paper, Section 6.3);
                                        #   24 random boxes + 2 named ones = the 26 boxes of the paper (the default is 40 + 2)
cd ..
python levels_pad_check.py 0.518        # < 1 min: the levels for the EXACT range of |M| (second referee report) -> levels_pad_check_0.518.log
```

The first four end with `RESULT: all checks passed` (the replay with `SUMMARY: ... all checks passed`), the audit with `RESULT: inventory of the new comparisons complete, every rule used` (exit code 0 in each case). Tests made before the main run (Paper 1 regression bit
for bit on 145 boxes, thread determinism) are in `gate_v2/dr_tests/` (`DR_TESTS_REPORT.txt`, `PPS_REPORT.txt`).

## Figures

```
set "FIG_RUN=drx"
python make_figures_0518.py     # < 1 min, single thread; needs numpy and matplotlib
```

writes `tex/fig1_decision_tree_mid_dec.pdf` (diagram of the treatments, with Mid and Dec),
`tex/fig2_partition_0518.pdf` (the final partition: contribution of each box, and the term which carries it) and
`tex/fig3_mid_share_levels.pdf` (share of Mid in dec(Q); the sum after each refinement level, split by term).
Nothing is recomputed: the figures are drawn from the recorded final partition and the checkpoint of the run, and
the script checks that the level totals reproduce those printed by the program.

## Files and SHA-256 digests

The digests of all release files are in `SHA256SUMS.txt` (written by `make_release_hashes.py`); the principal ones
are printed in the last table of the paper.

| file | role |
|---|---|
| `tex/paper4_short_intervals_0518.{tex,pdf}`, `tex/paper4_numerics_0518.tex`, `tex/fig*.pdf` | the paper and its figures |
| `make_figures_0518.py` | draws the figures from the records of the run |
| `make_v2_dr_cpp.py` | generator of the directed program |
| `make_v2_drx_cpp.py`, `bhp_gm_p3_v2_drx.cpp`, `ia_core.h` | the directed program of the computation (as the next one, with |M| ≤ 1/2 decided exactly) |
| `make_v2_drm_cpp.py`, `bhp_gm_p3_v2_drm.cpp` | the program of the preceding run (levels rounded down for the enlarged range of M; ledger of the levels; input of `make_v2_drx_cpp.py`) |
| `make_v2_drl_cpp.py`, `bhp_gm_p3_v2_drl.cpp` | the program of the run before that (input of `make_v2_drm_cpp.py`) |
| `levels_pad_check.py`, `levels_ledger_check.py`, `gate_v2/levels_replay_sample_drx.py`, `.log` (and `levels_replay_sample.py`, `.log` for the run drm), `gate_v2/drx_replay_test.py`, `.log` | exact checks of the levels and of the exact test |
| `bhp_gm_p3_v2_dr.cpp` | the directed program before the change of the levels (input of `make_v2_drl_cpp.py`) |
| `bhp_gm_p3_v2_dumpf.cpp` | floating-point program with Mid and Dec (input of the generator) |
| `bhp_gm_p3_v2.cpp` | floating-point program of the first 0.518 run (`gate_v2/L2_0.5180_mid1_dec1_safe.*`) |
| `gate_v2/D_0.5180_dr.bin`, `gate_v2/D_0.5180.bin` | Proposition D tables (directed / floating point; identical cell by cell) |
| `gate_v2/L2_0.5180_mid1_dec1_drx.*` | the run on which the theorem rests |
| `gate_v2/L2_0.5180_mid1_dec1_drm.*` | the preceding run (same records; program without the exact test of |M| ≤ 1/2) |
| `gate_v2/L2_0.5180_mid1_dec1_drl.*` | the run before that (superseded; record only) |
| `gate_v2/L2_0.5180_mid1_dec1_dr.*` | the superseded run of `bhp_gm_p3_v2_dr.cpp` |
| `gate_v2/L2_0.5180_mid1_dec1_safe*.*` | the runs of the floating-point programs |
| `gate_v2/verify_*.py`, `.log` | independent checks of the runs |
| `gate_v2/crosscheck_inner_v2.py`, `crosscheck_inner_v2_drx_top13.log`, `crosscheck_inner_v2_drm_top13*.log`, `crosscheck_inner_v2_drl_top13*.log` | second implementation of dec(Q) on 37 boxes: the run on the computation; the run on the records of the preceding program and the run on the box of its one failed check; three runs on the drl computation (see above) |
| `gate_v2/levels_check.py`, `.log` | the levels against the exact infimum |
| `gate_v2/trace_row5642_README.txt`, `trace_row5642_L1_5733_drx.txt.gz`, `trace_row5642.replay.*`, `trace_row5642.check.log` | complete trace of the levels of one box, for comparison with other builds |
| `gate_v2/audit_mid_dec_budget.py`, `audit_mid_dec_budget_drx.txt` | inventory of comparisons and error budget |
| `gate_v2/dr_tests/` | pre-run tests: scripts, box lists, outputs and reports (the Proposition D table at 0.52 built by the test is not included) |
