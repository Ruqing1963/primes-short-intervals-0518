# Reply to the fifth referee report

Ruqing Chen, *Primes in short intervals below the exponent 13/25: a role reversal after five sieving primes*
Date of this reply: 27 December 2026

- Version reviewed: [347fed5](https://github.com/Ruqing1963/primes-short-intervals-0518/tree/347fed5b9c366c39a4e2909bca51d8c33ed145d5)
- Revised version: [7d41a2b](https://github.com/Ruqing1963/primes-short-intervals-0518/tree/7d41a2b) (main; 39 pages, previously 37)
- Source of the report: the review report and the separate note on the proof of the grouping statement, both in the folder `paper7/0518-round5/` of the review package of 2026-12-27. This reply concerns Paper 7 (0.518) only; the comments on Paper 2 and Paper 5 are not treated here.
- M denotes line numbers of the revised `tex/paper4_short_intervals_0518.tex`; P1 is version 3 of the 13/25 paper; BHP is the paper of Baker, Harman and Pintz.
- This is a translation of the reply written in Chinese and sent to the referee. The Chinese text is not kept in the repository (it is in its history, commit 7d41a2b).

## Summary

I accept the main point of the report: the quantitative estimate quoted in step (4) on page 8 is wrong. P1, §B.4, says that when the lower inequality defining h fails by η, the right side of (3.22) increases by 2η. In my previous reply I wrote that I had not rederived this sentence. The referee's counterexample shows that it is false; the correct amount is 4η.

In this round I changed Section 2.2 of the text and one checking script, and added two test scripts. **The program `bhp_gm_p3_v2_drx.cpp` was not changed by a single byte, and the production computation was not repeated**; the records of the 29,064 final boxes and the bound 0.99168 are unchanged. Only the checks listed in Section 4 were run again.

The new estimate of step (4) follows the two-case derivation in Section 3 of the referee's special appendix. I compared it line by line with BHP, pp. 542–543, and added a regression script in rational arithmetic. The written steps (1)–(5) have nevertheless been checked by the author only. I agree with the recommendation of an external check by a specialist; it has not yet taken place.

## 1. Step (4): 4η instead of 2η

**Accepted.** I recomputed the counterexample: θ = 0.518, H = 1, b = 1/2 − w = 0.464, a = b − η, t₁ = w + 15η/8, t₂ = w + 3η/2.

| quantity | value |
|---|---|
| a + t₁/2 | κ − η/16 ≤ κ, so (3.15) holds |
| a + t₁ + t₂/2 | κ + w + 13η/8 > κ, so (3.21) holds |
| γ₁ − γ₂ = 2a + 2t₁ + t₂ − 1 | w + 13η/4, larger than the w + 2η of the previous version |

At the witness ν(b) = Γ(θ) = 242/3375 > w, so a level ν′ ≥ t₁ is admissible. With t₁ = t₂ = w + 2η the difference is exactly w + 4η: the constant 4 is attained.

**Changes (M445–542).**

- **The statements of BHP, Lemmas 10–12, are no longer applied; the two conclusions which their proofs actually use are proved directly.** The text contains a claim with a complete proof: let H = H(b) and s = 2H − 1 be taken at the witness, |a − b| ≤ η, and let t₁ ≥ … ≥ t_k be sizes of primes not exceeding ν′ ≤ ν(b). Under (3.15), γ₁ ≤ α\*(b) + η; with (3.21) in addition, −w < γ₁ − γ₂ ≤ w + 4η. The proof has the two cases k ≥ H and k < H, and for η = 0 it is the computation of BHP, pp. 542–543. For k ≥ H it gives w + 4η/s, for k < H it gives w + 2η.
- **Only the hypotheses at the witness are used.** b ≤ 1/2, 1/2 − Hw ≤ b ≤ 1/2 − (H − 1)w and ν′ ≤ ν(b) hold exactly at the witness, hence α\*(b) ≤ 1/2. At the other points of the product, a may be slightly larger than 1/2 or slightly smaller than 1/2 − Hw, and H(a) may differ from H; the text says that none of this is needed.
- **Where 4η goes (M513–534).** The sums c″ₖ(j) use Lemma 9 of BHP (P1, Lemma B.1), whose hypothesis is |σ₁ − σ₂| ≤ w + ε/8. The sizes σ₁, σ₂ differ from γ₁, γ₂ of the actual integers by O(log log x / log x) (after the conditions of summation are removed and the O(log log x) variables are restricted to dyadic ranges). For fixed ε and large x, 4η plus this term is at most ε/8. The polynomial of c′ₖ(j) has size at most α\*(b) + η ≤ 1/2 + η, which with the factor x^ε of Lemma 8 is below θ − ε by (2.1).
- **Statement of the correction (M494–511).** The text records the 2η of the previous version, its source P1 §B.4, the referee's counterexample, and that P1 §B.4 and the reference to it in the proof of P1, Proposition 2.19, need the same correction.
- **The remark on the jumps of ν is kept (M535–542)**, with the observation that the counterexample is of this kind.

**P1 is not changed in this round.** In P1, §B.4 (p. 57), and in the first paragraph of the proof of Proposition 2.19, "(3.20), (3.22) change by 2η" should read "the upper bound in (3.20) increases by η, (3.22) by 4η". This is a correction to another, published paper and I shall make it separately. The present paper no longer depends on that sentence: the proof of step (4) is complete within it.

## 2. The other suggestions of the report

| item of the report | action | place |
|---|---|---|
| The lower-end convention of M399 should not be attributed to BHP | Accepted. BHP, Lemma 12, has 2M = x^α (upper end), and the proof uses the integers. Step (2) now takes, at every point of the product, the size a of the actual integer and its value b at the witness, with \|a − b\| < η on both sides. No α_P is defined | M410–427 |
| Analytical neighbourhood of D₃ equal to half the enlargement of the program | Accepted. The margin of (I) is η₁ = 5×10⁻⁷; the enlargement of the program remains 10⁻⁶, and the text says that the other half is kept for the floating-point addition, the division by the mesh and the rounding down, and that these are two different numbers | M294–307 |
| Neighbourhoods restricted to non-negative sizes; empty group separately | Accepted. (I) speaks of triples of non-negative sizes; the size 0 of an empty group is not varied | M274–277, M438–440 |
| Fixed constants for the transfer of D₀–D₂ | Step (3): the inequalities are linear in (α\*, β, γ), the coefficient of α\* is at most 2 in absolute value and those of β, γ add up to at most 5/2, so 5η < η₁ suffices | M429–443 |
| Logarithmic saving per term before the summation | Step (5) uses A + r₀ + 1 | M544–546 |
| "The whole cell" for ordinary cells only; the cut branches on their own half-cells | Accepted. A passage in (I): in the cross-hyperplane rule Ω is one part of the cut cell, α ≤ 1/2 is the condition defining the part and does not hold on the whole cell | M294–299 |
| h denotes both a cofactor and the integer of the pieces | Accepted. The integer h(α) of BHP is written H(α); Section 6.3 uses H, H⁺, H₀ accordingly, and where it used H for the supremum of \|h\| it now has U | M259–261, M1409–1431, M1450–1451 |
| M1197–1199: separate the ranges of ε of the numerical tests and of the analytical inputs | Accepted. The proof of Theorem 1.1 says: the numerical tests hold for ε ∈ (0, ε₀], the analytical inputs are established for ε ∈ (0, ε₁] only; for θ = 0.518 the two coincide | M1303–1309 |
| One more sentence for row 7190 | See "the whole cell" above | M294–299 |
| Row 6411 | Unchanged; the failure at the original threshold and the one-sided allowance both remain | — |

The end of Section 4 of the special appendix mentions an additional protection in the program (when the range crosses a point where the integer changes, the level is at most w). I have not put it into the proof: a cell whose range lies within one piece, with a witness exactly at 1/2 − jw, is not covered by it, and the report itself says that it has not been shown that all production calls avoid the counterexample. The argument of the text does not rely on it.

## 3. The checking script `levels_ledger_check.py`

**Accepted.** My previous reply said that every box must have exactly one record R; the program in fact merged identical repeated lines R, so the sentence was stronger than the program. The two other findings with the synthetic trace (a changed smallest level in R and changed coordinates in BOX still passed) are also correct: the line BOX does not enter the digest, and the field of the smallest level was not compared.

The rules after the change:

- Lines R and X are **counted** by box, and exactly one of each is required; identical repetitions fail.
- The four end points of the line BOX of the trace must agree with the ledger line and with the checkpoint record.
- The smallest level is recomputed from the lines L and must agree with the last field of the line R and with the smallest level of the ledger line.
- The line X is an acceptance condition: its number must equal the number of rejections of the box in the ledger of the run (0 if the ledger has no line X; the run of the paper has none, so it must be 0).
- A replay output of a program without the exact test (drm) has no line X and needs the last argument `nox`; the call in `gate_v2/levels_replay_sample.py` has it now. That script and `levels_replay_sample_drx.py` were not run again in this round.

`gate_v2/trace_check_cases.py` runs 13 cases on a short trace (the first 3000 lines L of the trace of row 5642, with consistent END, ledger, R and X lines); results in `gate_v2/trace_check_cases.log`:

| case | outcome |
|---|---|
| consistent files; with a byte order mark; UTF-16 | accepted (3) |
| R repeated identically; smallest level changed in R; BOX end point changed; checkpoint end point changed; smallest level changed in the ledger | rejected (5) |
| X missing; X repeated; X = 1 | rejected (3) |
| X removed with `nox`; X present with `nox` | 1 accepted, 1 rejected |

All as expected. The log of the seven cases of the previous round, `trace_row5642.check_cases.log`, is the output of the earlier script and is kept unchanged.

## 4. Checks run again in this round

The three author traces, with the changed script and the same input files:

| row | level, index | levels | digest | outcome |
|---|---|---:|---|---|
| 5642 | 1, 5733 | 1,036,411 | 17f15895902f7c57 | passes; X = 0 (ledger of the run: 0) |
| 7190 | 1, 8781 | 1,023,618 | 9549d8fccc645415 | passes; X = 0 (ledger of the run: 0); 40 lines each of sites 5 and 6 |
| 5975 | 1, 6330 | 1,009,661 | 5ff504f83f52a178 | passes; X = 0 (ledger of the run: 0) |

Each of the three has exactly one line R and one line X; the end points of BOX agree with the ledger and the checkpoint; the recomputed smallest level agrees with the line R and the ledger; digest and number of levels agree with the ledger and the replay output; stop, dec and the number of cells are those of the checkpoint; no level exceeds the exact infimum (smallest slack 1.97×10⁻¹⁶). The logs gate_v2/trace_row5642.check.log, 	race_row7190.check.log, 	race_row5975.check.log have been replaced by the outputs of the changed script (the logs of the previous round are in the history of the repository).

`gate_v2/step4_regression.py` (rational arithmetic, `step4_regression.log`):

- The counterexample and its variant (a = b − 7η/8, t₁ = w + 13η/8, difference w + 3η) satisfy the hypotheses for η = 10⁻⁸, 10⁻²⁰, 10⁻¹⁰⁰, with differences 13η/4 and 3η.
- In 60 extremal configurations (b = 1/2 − Hw, a = b − η, k = H, every t equal to 2(κ − a)/s; θ = 0.518, 0.52, 0.5005, 0.51; H = 1, …, 5) the difference is exactly w + 4η/s.
- With a deterministic family and random rational parameters with a fixed seed, 271,506 configurations satisfy the hypotheses and none violates the claim; the largest (γ₁ − γ₂ − w)/η found is 4.

This script tests the real inequalities of step (4) only, not the analytic inputs.

## 5. Row 5975

I thank the referee for locating the first divergence with the author's trace: lines 650215–650220 share one end point of the fifth coordinate, which in the referee's build is larger by one unit in the last place; grouping, range of |M|, level, stop, dec and number of cells agree, and only the digest differs. Section 6.3 of the text (M1545–1548) records this, and that the library function responsible is not known. I have not reproduced the referee's build.

## 6. Not done in this round

- The production computation was not repeated; the program and its generating scripts are unchanged.
- P1 was not changed (end of Section 1).
- The argument of Section 2.2 has not been checked by a second person.
- The large value estimates were not reproved, and the range of μ in the proof of P1, Lemma 2.13, was not checked line by line; the wording of step (3) for D₃ follows the previous version.
- The table of Proposition D and the inner decomposition values of the boxes outside the sample remain the output of one program.
- The Zenodo record has not been updated.

## 7. How to check

```powershell
cd gate_v2
python step4_regression.py            # counterexample and claim of step (4), a few minutes
python trace_check_cases.py           # 13 cases of the checking script, about 10 s
# the three traces (2-3 minutes each, unpacked):
python ..\levels_ledger_check.py trace <unpacked trace> L2_0.5180_mid1_dec1_drx.levels 0.518 trace_row5642.replay.out L2_0.5180_mid1_dec1_drx.ckpt
```

SHA-256 of all files: `SHA256SUMS.txt`; summary of the revision: top of `README.md`.
