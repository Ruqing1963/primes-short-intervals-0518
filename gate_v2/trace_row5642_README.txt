trace_row5642_L1_5733_drx.txt.gz -- every sieving level of one outer box, with its inputs, as produced by the
executable of the computation (requested in the third referee report, end of Section 4: "export the inputs at the
first point where the replay of row 5642 diverges").

Box.  Row 5642 of the final table of the run drl (L2_0.5180_mid1_dec1_drl.dumpf, rows counted from 1); in the runs drm
and drx it is the record of level 1, index 5733:
    [0x1.1fc6a7ef9db23p-2, 0x1.223d70a3d70a4p-2] x [0x1.257bc7f77af66p-3, 0x1.2956c0d6f544dp-3]
    = [0.28103125, 0.2834375] x [0.14330250000000005, 0.14518500000000004],  W = 0x1.d2b31f6661e75p-14.

How it was made (2026-12-26, one thread, about 30 s; bhp_gm_p3_v2_drx.exe, SHA-256 824376a2...0cfb0d37, built from
bhp_gm_p3_v2_drx.cpp, SHA-256 bff51060...5f0481de, with g++ 13.2.0 (MinGW-w64, x86-64) and the flags
-O3 -std=c++17 -fopenmp -ffp-contract=off -frounding-math -fsignaling-nans), in gate_v2:
    ..\bhp_gm_p3_v2_drx.exe 0.51800 mt=6 tol=5e-6 prune=0 propc=1 gm=1 propd=1 gmd=1 hd=0.0025 dref=2 eps0=1e-5 ceps=4
        p12=1 p12up=0 maxlev=2 maxref=5000 use_mid=1 use_multiblock=0 loadD=D_0.5180_dr.bin use_dec=1 dec_no_d0_n1=1
        dec_fixed_level=1 threads=1 lvreplay=trace_row5642.replay.txt lvtrace=trace_row5642_L1_5733_drx.txt
with trace_row5642.replay.txt = the one line
    1 5733 0x1.1fc6a7ef9db23p-2 0x1.223d70a3d70a4p-2 0x1.257bc7f77af66p-3 0x1.2956c0d6f544dp-3 0x1.d2b31f6661e75p-14
Output of the replay (trace_row5642.replay.out):
    R 1 5733 0x1.f5ab98f6096ebp+1 0x1.2e446b5bcfd8ep-2 284 1036411 17f15895902f7c57 0x1.26e978d4fdf1fp-5
    X 1 5733 0
i.e. stop, dec, number of cells of alpha_3, number of levels, digest of the levels, smallest level; and 0 groupings
rejected by the exact test of |M| <= 1/2.  These are the values of the record of the run (checkpoint and ledger).

Format of the trace (text, hexadecimal doubles; 1 036 413 lines, 293 832 774 bytes unpacked):
    BOX level index a1l a1h a2l a2h
    L site code nblk n  lo_1 hi_1 ... lo_n hi_n | ml mh v        one line per level, in the order of the computation
    END level index <number of levels> <digest>
  site  1 adm (forward grouping), 2 rev_adm (reversed three-fold term), 3 mid_adm (Mid), 4 gadm (Dec),
        5, 6 the two levels of the cross-hyperplane rule;
  code  the assignment of the blocks to (M | N1 | N2) in base 3, digit 0 = the group M;
  nblk  number of blocks;  n  number of variables of the cell;  lo_i, hi_i  the end points of the cell;
  ml, mh  the range of |M| as the program computes it (before the enlargement by 4e-15);  v  the level returned.
The digest is the 64-bit value which the program accumulates over these lines (function lv_note of the source).  Two
traces with the same digest and the same number of lines are in all likelihood identical; equal digests are evidence
of this, not a proof (a comparison of the lines themselves is).  The FIRST line in which another build differs from
this file is the point where the two computations part.  If the lines L agree up to some point and then differ in the end points
lo_i, hi_i, the difference lies in the subdivision of the inner cells (the functions exp, log, pow of the C library,
which place the boundaries of the cells); if the end points agree and ml, mh or v differ, it lies in the level itself.

Checks.  python ..\levels_ledger_check.py trace <unpacked trace> L2_0.5180_mid1_dec1_drx.levels 0.518
             trace_row5642.replay.out L2_0.5180_mid1_dec1_drx.ckpt
gives (trace_row5642.check.log): digest equal to that of the ledger of the run and of the replay; 1 036 411 levels
(site 1: 917 734, site 2: 520, site 3: 86 870, site 4: 31 287), none above the exact infimum of nu over the exact
range; smallest margin 1.97e-16; the computed upper end of |M| differs from the exact one by at most 1.67e-16.
(That the exact upper end of |M| is at most 1/2 for every grouping used is the statement of the line X above, made by
the program's own exact test; this script does not repeat that comparison.)

Correction of 2026-12-26 (fourth referee report).  The file trace_row5642.replay.out was written by a redirection in
PowerShell and begins with a byte order mark (EF BB BF).  The script levels_ledger_check.py, as it was when the first
trace_row5642.check.log was made, read it in the default encoding, found no line R, and skipped the comparison of the
replay output with the trace and with the checkpoint WITHOUT NOTICE: of the three equalities claimed above for the
digest (END line of the trace, ledger of the run, replay output), the first two had been tested and the third had
not, nor had stop, dec and the number of cells been compared with the checkpoint.  The script now reads files with or
without the mark and fails if a box of the trace has no line R in the replay output or no record in the checkpoint.
trace_row5642.check.log is the output of the corrected script (same command, same inputs): all three equalities
hold, stop, dec and the number of cells are those of the checkpoint, and the line X is 0.  The log of the first run is
kept as trace_row5642.check_before_fix.log.  trace_row5642.check_cases.log: the corrected script on seven variants
of the replay output (as shipped; without the mark; in UTF-16; dec changed, with and without the mark; digest
changed; line R removed), with the expected outcome in each case (exit 0, 0, 1, 1, 1, 1, 0).  In both logs the name
replay_case0.out stands for a byte-for-byte copy of trace_row5642.replay.out.  The trace, the replay output and the levels were not changed.

Two further boxes (2026-12-26; same executable, same command with the names changed, one thread; the replay outputs
were written by a script and have no byte order mark; rows counted in the final table of the run drl as above):
  row 7190 = level 1, index 8781, the box with the largest weighted cross-hyperplane part (fourth referee report):
      trace_row7190_L1_8781_drx.txt.gz  (9 161 941 bytes, SHA-256 bb7287f5...b4df81d6; unpacked 291 183 945 bytes,
      1 023 620 lines, SHA-256 969b4bac...8379700a), trace_row7190.replay.txt, .replay.out, .check.log
      R 1 8781 0x1.015c60fbe49afp+2 0x1.f302958fb651cp-2 278 1023618 9549d8fccc645415 0x1.26e978d4fda8fp-5,  X 1 8781 0
      1 023 618 levels (site 1: 491 093, 2: 687, 3: 381 601, 4: 150 157, 5: 40, 6: 40), none above the exact infimum;
      the 80 lines of sites 5 and 6 are the levels of the cross-hyperplane rule (upper end of the range 1/2, level <= w).
  row 5975 = level 1, index 6330, the box whose digest a build of the referee with another compiler did not reproduce:
      trace_row5975_L1_6330_drx.txt.gz  (8 686 374 bytes, SHA-256 90109c0a...86be8b0c; unpacked 286 832 273 bytes,
      1 009 663 lines, SHA-256 277df40b...4aa65d31), trace_row5975.replay.txt, .replay.out, .check.log
      R 1 6330 0x1.fc56f84314be4p+1 0x1.05df1092e6f89p-2 242 1009661 5ff504f83f52a178 0x1.26e978d4fdf1fp-5,  X 1 6330 0
      1 009 661 levels (site 1: 790 785, 2: 531, 3: 163 771, 4: 54 574), none above the exact infimum.
In both, digest and number of levels equal those of the ledger of the run, and stop, dec and the number of cells are
those of the checkpoint (corrected script, which fails if a record is missing).  Full digests: SHA256SUMS.txt.

Second correction of the script, 2026-12-27 (fifth referee report).  Tests of the referee with a synthetic trace of
one record showed that levels_ledger_check.py still accepted: a line R repeated identically (the two were merged,
although "exactly one line R" was claimed above and in the reply to the fourth report); a changed smallest level in
the line R (the field was not compared); changed end points in the line BOX of the trace (the line is not part of the
digest and was not compared with anything).  The line X was displayed and not tested.  The script now
  - counts the lines R and X of each box and requires exactly one of each (identical repetitions fail);
  - compares the four end points of the line BOX with the ledger line and with the checkpoint record;
  - recomputes the smallest level from the lines L and compares it with the last field of the line R and with the
    smallest level of the ledger line;
  - requires that the number of the line X equals the number of rejected groupings of the box in the ledger of the
    run (0 when the ledger has no line X for it, which is the case for every box of the run of the paper).
A replay output of a program without the exact test (drm) has no line X and needs the last argument nox.
trace_check_cases.py / trace_check_cases.log: 13 cases on a short trace (the first 3000 lines L of this trace with
consistent END, ledger, R and X lines): 4 accepted (consistent; with a byte order mark; UTF-16; no X with nox) and 9
rejected (R repeated; smallest level changed in R; BOX changed; checkpoint end point changed; smallest level changed
in the ledger; X missing; X repeated; X = 1; X present with nox), all as expected.
The three checks trace_row5642.check.log, trace_row7190.check.log, trace_row5975.check.log were repeated with this
version of the script on the same inputs (the logs of 2026-12-26 are in the history of the repository); all pass.
(trace_row5642.check.log now names the replay output trace_row5642.replay.out itself, not the copy replay_case0.out.)
trace_row5642.check_cases.log is the output of the version of 2026-12-26 and is kept as it was.

Row 5975, first difference of the referee's build (fifth report): the lines L number 650215 to 650220 of
trace_row5975_L1_6330_drx.txt share one end point of the fifth variable (position 1 of the report), here
0x1.73a4d3f46da2cp-4, in the referee's build larger by one unit in the last place (1.4e-17); grouping, range of |M|,
level, stop, dec and number of cells agree, the digest becomes 8edeb02d87e1c2cd.  Which library function causes the
difference has not been determined.

What this trace shows about the condition (I) of the paper (Section 2.2).  The range ml, mh of |M| in a line L is the
range of ONE affine form, obtained by adding the forms of the blocks of the group M (function mid_adm etc.), not the
sum of the ranges of the blocks.  Line L number 157854 (site 3, code 84: M = h p3 p4, N1 = p2 p5) has
mh = 1 - a1^- - a2^- - a5^- = 0.49131275880..., while sup|h| + sup a3 + sup a4 = 0.50125715601... > 1/2 over the
same cell.  The paper requires the conditions of a grouping at the points of the cell (first number), not on the
bounding box in the block sizes (second number); the referee's example is quoted there.

SHA-256   trace_row5642_L1_5733_drx.txt     17271e91551b3e897d46a16ae628859cacb15c3bee9cb9e34cf0f46c7cf80402  (unpacked)
          trace_row5642_L1_5733_drx.txt.gz  a056e24f1df3e2e9d6393d6e13342d49cdb843d12a9f9c745d96325598d8b6de  (8 828 976 bytes)
