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
The digest is the 64-bit value which the program accumulates over these lines (function lv_note of the source), so
that two traces with the same digest are identical; the FIRST line in which another build differs from this file is
the point where the two computations part.  If the lines L agree up to some point and then differ in the end points
lo_i, hi_i, the difference lies in the subdivision of the inner cells (the functions exp, log, pow of the C library,
which place the boundaries of the cells); if the end points agree and ml, mh or v differ, it lies in the level itself.

Checks.  python ..\levels_ledger_check.py trace <unpacked trace> L2_0.5180_mid1_dec1_drx.levels 0.518
             trace_row5642.replay.out L2_0.5180_mid1_dec1_drx.ckpt
gives (trace_row5642.check.log): digest equal to that of the ledger of the run and of the replay; 1 036 411 levels
(site 1: 917 734, site 2: 520, site 3: 86 870, site 4: 31 287), none above the exact infimum of nu over the exact
range; smallest margin 1.97e-16; the computed upper end of |M| differs from the exact one by at most 1.67e-16.
(That the exact upper end of |M| is at most 1/2 for every grouping used is the statement of the line X above, made by
the program's own exact test; this script does not repeat that comparison.)

SHA-256   trace_row5642_L1_5733_drx.txt     17271e91551b3e897d46a16ae628859cacb15c3bee9cb9e34cf0f46c7cf80402  (unpacked)
          trace_row5642_L1_5733_drx.txt.gz  a056e24f1df3e2e9d6393d6e13342d49cdb843d12a9f9c745d96325598d8b6de  (8 828 976 bytes)
