# deps_p1 — files of Paper 1 used by the scripts of this archive

Byte-for-byte copies of files of the release of Paper 1
(R. Chen, *Primes in short intervals: the exponent 13/25*, Zenodo 10.5281/zenodo.25251782;
repository https://github.com/Ruqing1963/primes-in-short-intervals-13-25, commit
`1f8f097ddac11419783432cf7fe0ba5669ae8a39`, 2026-12-15), included so that the scripts of this archive run without
a separate copy of that repository. Licence: see `LICENSE` (copied from the same commit).

| file | SHA-256 | used by |
|---|---|---|
| `check_certificate.py` | `a13b9e09a6682c4cad1fb3e2f8f9b9eca70628065a1d6a7975c74071eb0d5b13` | `gate_v2/verify_0.5180.py` (exact domain, regions, weights) |
| `stop_independent.py` | `2926f9806b19af080b93320ff37d2f08c8202b71a84226dd262127e1bb5d114c` | `gate_v2/verify_0.5180.py`, `gate_v2/crosscheck_inner_v2.py` |
| `make_v5s_ia_cpp.py` | `71e0268ee57b0997b3b51069a595f1984f934c9de2a18f06e8d28d8a01851b05` | `make_v2_dr_cpp.py` (Paper 1's replacement list) |
| `bhp_gm_fast_v5s_ia.cpp` | `691b11e0df86ed61f6e4cc221437463d446abbd609e81d99165b7dd3497ce2d3` | `audit_mid_dec_budget.py` |
| `ia_core.h` | `c0cb6e2cdf4fe83e3ea818ac4fb8f5888407e632b7f4b53b6722e4f267f9bcb7` | identical to `../ia_core.h` |

The scripts look for Paper 1 in this order: the directory named by the environment variable `P1_RELEASE`;
`../bhp_audit/release_bhp_0.5200` next to this archive; this directory. The SHA-256 values above are checked by
`make_release_hashes.py` (they are listed in `SHA256SUMS.txt`).
