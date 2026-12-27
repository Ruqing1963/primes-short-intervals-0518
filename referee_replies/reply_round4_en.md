# Reply to the fourth referee report

Ruqing Chen, *Primes in short intervals below the exponent 13/25: a role reversal after five sieving primes*
Date of this reply: 26 December 2026

- Version reviewed: [47dd34d](https://github.com/Ruqing1963/primes-short-intervals-0518/tree/47dd34d872b6941be859529a7d09a7bd3315e4d5)
- Revised version: [97c3c42](https://github.com/Ruqing1963/primes-short-intervals-0518/tree/97c3c42) (main; 37 pages, previously 33)
- M and N denote line numbers of the revised `tex/paper4_short_intervals_0518.tex` and `tex/paper4_numerics_0518.tex`; P1 is version 3 of the 13/25 paper.
- This is a translation of the reply written in Chinese and sent to the referee. The Chinese text is not kept in the repository (it is in its history, commit a495e41).

## Summary

I accept the three substantive points of the report. Each was checked before the text was changed:

1. Statement (I) was formulated more strongly than the condition which the program verifies, and the text said that the program verifies the strong condition. That sentence was wrong.
2. For general θ, the inequality α* ≤ θ − ε needed in P1, Appendix B.5, fails when θ is close to 1/2.
3. `levels_ledger_check.py` found no line R in a replay output beginning with a UTF-8 byte order mark, and then skipped the comparison of the replay with the trace and with the checkpoint without notice.

None of the three changes any decision rule of the program. **The production computation was therefore not repeated**; the records of the 29,064 final boxes and the bound 0.99168 are unchanged. The only things run again in this round are the checks listed in Sections 3 and 4 below.

The part I ask the referee to examine most closely is Section 1: the argument that the pointwise form of (I) suffices is new, and so far only the author has checked it.

## 1. The grouping condition (I)

**Accepted.** I recomputed Example 1 independently from the shipped trace (row 5642, the 157,854th line L, M = h·p₃p₄):

| quantity | value |
|---|---:|
| upper end on the cell of the combined form \|M\| = 1 − α₁ − α₂ − α₅ | 0.49131275880… |
| sup\|h\| + sup α₃ + sup α₄ (blocks ranging independently) | 0.50125715601… |
| level used by the program | 0.053374482398143 |
| 2(θ − upper end) − level | 8.12×10⁻¹⁵ |

On the bounding box of the whole cell in the block sizes, 9 of the 32 choices of M exceed 1/2, and among the other 23 the largest inf ν is 0.0438 (M = p₂p₃p₄), below the level used. This agrees with the report's conclusion for the small box spanned by its two points (8 choices above 1/2, upper limit 0.044264); the numbers differ because I used the whole cell and not that small box.

**Changes.**

- **M267–294, the new statement of (I).** The conditions hold at every point of Ω; the size of a group is the sum of the sizes of its blocks at one and the same point, that is, one combined affine form. D₀–D₃ carry a fixed margin η₁ (η₁ = 10⁻⁶ in the computation); α ≤ 1/2 and the bound for the level carry none. The text states that the conditions are **not** required on the bounding box in the block sizes, and describes what the program does: every inequality is tested at the worst corner of the box of the ranges of the three group sizes, and for D₃ every cell of the table of Proposition D which meets that box, enlarged by 10⁻⁶, must be accepted.
- **M377–440, the argument that this suffices, in five steps.** They correspond to the four points which Appendix E of the report asks for.
  1. *Complete dyadic ranges.* The induction runs over complete dyadic ranges only; a thin layer is majorised by a weight which is an integral of twists. In the case D₀ the factor of N₁ to which Heath-Brown's identity is applied is a prime variable over a complete dyadic range.
  2. *A witness.* In each product P of dyadic ranges which is kept, a point satisfying all conditions is fixed; its vector of sizes ω_P lies in Ω. Sizes of polynomials are defined through the lower ends of the ranges, so that α(ω_P) − η ≤ α_P ≤ α(ω_P), η = r₀ log 2 / log x.
  3. *Conditions with a margin.* With h_P = h(α(ω_P)) fixed, α* is the maximum of two affine functions of slopes ±1/(2h−1), and D₀–D₂ are absorbed by the margin. For D₃ the hypotheses are assumed on a neighbourhood of the witness; no continuity of these hypotheses in the sizes is used, and nothing depends on a neighbouring cell of the table happening to be accepted. The lower bound λ* for the free block becomes λ*/2.
  4. *The two conditions without a margin.* Because α_P ≤ α(ω_P), the following hold **exactly**: α_P ≤ 1/2, α_P ≤ 1/2 − (h_P − 1)w, and ν′ ≤ min(2(θ − α_P)/(2h_P − 1), Γ). The only inequality which can fail is α_P ≥ 1/2 − h_P w, by at most η; this is the case treated explicitly in P1, §B.4 (the upper bound in (3.20) and the bound (3.22) hold with 2η added). The integer used for P is h_P, that of the witness, not h(α_P). The text says that the continuity of ν is not used, and quotes the jump given in the report (for θ = 0.518, ν(0.464) = 242/3375, left limit 0.036).
  5. *Summation.* The error term is uniform in P, and there are O(log^{r₀} x) products.
- **M442–460, correction and two examples.** The earlier formulation and its error are stated; Example 1 is quoted with the numbers above and a reference to the trace file, and the cross-hyperplane rule is given as the second case (the situation of Example 2: |M| ≤ 1/2 at every point of one side, while sup α₁ + sup α₃ > 1/2). I state Example 2 in general terms and do not quote the coordinates of row 7190, because those came from the referee's own replay; the author's trace of that box is now in the archive (Section 4).
- **Consistency.** M1167 (Section 6.1: the tests of admissibility are made on the ranges of the three group sizes), M1378 (Section 6.3: the upper end used in the exact test of |M| ≤ 1/2 is the supremum of the combined affine form, not the sum of the suprema of the blocks), and the parenthesis on the cross-hyperplane rule (the condition is needed at the points of each side only). The wording at M545, 782–783 and 861–870 needs no change under the new definition; I checked these places.

**What I did not do.** Step 4 rests on the statement of P1, §B.4. I did not rederive Lemmas 10–12 of Baker–Harman–Pintz to confirm that a violation by η of the lower inequality defining h changes the conclusions only by 2η. The report recommends that a specialist in analytic number theory check this step. I agree, and I ask the referee to treat this passage as a new argument awaiting verification, not as an established result.

## 2. The error exponent for general parameters

**Accepted.** With θ = 0.500001 and ε = 10⁻⁵ the inequality α* ≤ θ − ε does fail.

- **M196 (equation (2.1)) and M241–251.** The analytic inputs are used only for 0 < ε ≤ ε₁ := min(ε₀, w/8), w = 2θ − 1; then 1/2 + ε + O(1/log x) < θ − ε. This is the quantity η = min(ε, (θ − 1/2)/4) proposed in the report.
- **End of the proof of Theorem 1.1.** The values ε₁ < ε ≤ ε₀ are reached by a chain of intervals from right to left, x_{j+1} = x_j − x_j^{θ+ε₁}, which keeps the coefficient 1 − L₂(θ); the o(1) is uniform in j because every x_j ≥ x/2.
- For θ ≥ 1/2 + 4×10⁻⁵ one has ε₁ = ε₀, so that for θ = 0.518 neither the statement nor the proof of Theorem 1.2 is affected.

I checked only this one place in B.5 where ε and θ interact; the inequality 2 − 2θ − 2ε > θ + ε used in P1, Lemma 2.23, holds throughout the range. I did not go through the whole of P1 again for further such places.

## 3. The omission in the replay check

**Accepted, and it is slightly worse than the report says:** the shipped `trace_row5642.check.log` and the README of the trace both stated that the digest agrees with the replay output and that stop, dec and the number of cells agree with the checkpoint, while these two comparisons had in fact not been made. The exact tests of the individual levels were not affected.

- `levels_ledger_check.py`: every input is read with or without a byte order mark (UTF-16 included). If a replay output is given, every box of the trace must have exactly one line R; if a checkpoint is given, it must have a record there. A missing, conflicting or superfluous line R is a failure. The count of rejections in the line X is printed.
- The check of row 5642 was repeated (same command, same inputs) and passes: digest `17f15895902f7c57`, 1,036,411 levels, equal in the END line of the trace, in the ledger of the run and in the replay output; stop, dec and the number of cells are those of the checkpoint; X is 0.
- Seven control cases (`gate_v2/trace_row5642.check_cases.log`): the file as shipped, the file without the mark, and the file in UTF-16 pass; dec changed to 0 (with and without the mark), the digest changed, and the line R removed fail. All as expected.
- The earlier log is kept as `trace_row5642.check_before_fix.log`, and `trace_row5642_README.txt` has a paragraph of correction. M1418–1435 of the paper record the defect and who found it.
- The replay outputs of `levels_replay_sample*.py` are written by Python without a mark, so their earlier results are not affected by this defect; these two scripts were not run again in this round.

## 4. Two further traces by the author

Both were replayed on one thread with the executable of the production computation (SHA-256 `824376a2…0cfb0d37`, as in the shipped README) and checked with the corrected script.

| row | level, index | levels | digest | reason for the choice |
|---|---|---:|---|---|
| 7190 | 1, 8781 | 1,023,618 | `9549d8fccc645415` | largest weighted cross-hyperplane part; the report asks for it as a regression case. Contains 40 lines each of sites 5 and 6 |
| 5975 | 1, 6330 | 1,009,661 | `5ff504f83f52a178` | the report says that the extended-precision build still does not reproduce its digest, and that without the author's trace the first divergence cannot be located |

In both boxes the replay reproduces the record of the run (stop, dec, number of cells, number of levels, digest), no grouping is rejected by the exact test of |M| ≤ 1/2, and no level exceeds the exact infimum. The line R of row 7190 agrees field by field with the line R of the referee's own replay. The files are `gate_v2/trace_row7190_L1_8781_drx.txt.gz` and `gate_v2/trace_row5975_L1_6330_drx.txt.gz`, each with its `.replay.txt`, `.replay.out` and `.check.log`.

I hope the trace of row 5975 lets the referee locate the first divergence of that build. I did not try to reproduce the referee's build on my machine, and I make no statement about the cause of the divergence.

## 5. Two reminders in the table of earlier items

- **The tiling threshold of row 6411.** The original threshold, the log of the failed run and the one-sided allowance added afterwards are all kept in the paper and in the archive. No change.
- **The 20 small values of Mid.** The text already said that with the tolerances fixed in advance the comparison fails on these 20 cells. I looked for any place which presents them as passing and found none. No change.

## 6. Minor revisions

| item of the report | what was done | place |
|---|---|---|
| 1. The introduction describes the rounding too broadly | Now: the factors of each term are rounded outwards operation by operation; products of non-negative factors and inner sums are in rounding to nearest, covered by the final factor 1 + 10⁻⁹; the sum over the boxes is accumulated upwards | M116–121 |
| 2. Relative and additive errors | The product lemma and Step 5 of Dec now have the additive form (y₁/log x)(I + o(1)) | M787, M1080 |
| 2. Lemma 3.1 for a constant level | The proof first disposes of the case in which all coefficients vanish, and then assumes that λ has a non-zero coefficient | M598 |
| 3. 64-bit digests | Equal digests are called evidence, not proof; the README of the trace is changed accordingly | M1418 |
| 3. The limit of 600 cells in the sampling log | A note in the text: two lines of the log apply the limit to all 37 boxes, which is inaccurate for the 13 added boxes (their records have 1182–1640 cells; the first 24 boxes have at most 566). **The script and the logs are left unchanged**, because the log is the output of that run of that script | N194 |
| 3. t = 0.096 | Changed to t ≈ 0.09551, with the remark that 0.096 would give 6.648×10⁻¹² | N253 |
| 4. Figure 3(b) | The caption now says that the number below a bar is the number of boxes evaluated at that level (4405, 12,952, 19,975), not the number of boxes of that level in the final partition (1137, 7952, 19,975). The figure itself was not redrawn | N134 |
| 4. The trial of 50 boxes at 0.5175 | Now described as an observation on a sample, not a statement about the limit of the method | M174 |
| 5. Literature | No change needed | — |

## 7. What was not done in this round

- The production computation (14 threads, about 44 hours) was not repeated; the program `bhp_gm_p3_v2_drx.cpp` and the scripts which generate it are unchanged, byte for byte.
- The table of Proposition D, and the inner decomposition bounds of the 26,465 boxes outside the sample, remain the output of one program.
- The new argument of Section 2.2 has not been checked by a second person (end of Section 1 above).
- The Zenodo record has not been updated to this revision.

## 8. Where to start a check

```powershell
# The two numbers of Example 1 (from line L number 157854 of the shipped trace): last paragraph of gate_v2/trace_row5642_README.txt
# The corrected check of a trace (about 1-3 minutes per box, pure Python):
cd gate_v2
python ..\levels_ledger_check.py trace <unpacked trace> L2_0.5180_mid1_dec1_drx.levels 0.518 trace_row5642.replay.out L2_0.5180_mid1_dec1_drx.ckpt
```

SHA-256 values of all files: `SHA256SUMS.txt` (174 entries). Summary of the revision: top of `README.md`.
