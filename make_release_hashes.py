"""make_release_hashes.py -- writes SHA256SUMS.txt for the theta = 0.518 package of paper4_short_intervals_plus
(sources, Proposition D tables, run outputs, verification scripts and logs, paper, release metadata); this is the
file list of the public repository / Zenodo record.
Not included: executables (their digests are in the verify_*.log files), working notes, gate_v2/_archive_probe_05175,
older gate experiments, and gate_v2/run_v2.log (still appended to).
Usage:  python make_release_hashes.py
"""
import hashlib, os

HERE = os.path.dirname(os.path.abspath(__file__))
T = "gate_v2/L2_0.5180_mid1_dec1_safe"
DRT = "gate_v2/dr_tests/"
FILES = [
    "README.md", "CITATION.cff", "LICENSE", "LICENSE-CC-BY-4.0",
    "bhp_gm_p3_v2.cpp", "bhp_gm_p3_v2_dumpf.cpp",
    "gate_v2/D_0.5180.bin", "gate_v2/D_0.5180.err",
    T + ".dump", T + ".dumpx", T + ".out", T + ".err",
    T + "_dumpf.dump", T + "_dumpf.dumpx", T + "_dumpf.dumpf", T + "_dumpf.out", T + "_dumpf.err",
    "gate_v2/run_v2_L2_0.5180.ps1", "gate_v2/run_v2_L2_0.5180_dumpf.ps1", "gate_v2/fpenv_test.cpp",
    "gate_v2/verify_0.5180.py", "gate_v2/verify_0.5180.log", "gate_v2/verify_final_0.5180.py", "gate_v2/verify_final_0.5180.log",
    "gate_v2/verify_supplement_0.5180.py", "gate_v2/verify_supplement_0.5180.log",
    # directed-rounding build and run (2026-12-12/14)
    "make_v2_dr_cpp.py", "bhp_gm_p3_v2_dr.cpp", "ia_core.h",
    "gate_v2/D_0.5180_dr.bin", "gate_v2/run_v2_L2_0.5180_dr.ps1",
    "gate_v2/L2_0.5180_mid1_dec1_dr.dump", "gate_v2/L2_0.5180_mid1_dec1_dr.dumpx", "gate_v2/L2_0.5180_mid1_dec1_dr.dumpf",
    "gate_v2/L2_0.5180_mid1_dec1_dr.ckpt", "gate_v2/L2_0.5180_mid1_dec1_dr.out", "gate_v2/L2_0.5180_mid1_dec1_dr.err",
    "gate_v2/verify_final_0.5180_dr.py", "gate_v2/verify_final_0.5180_dr.log",
    "gate_v2/dr_tests/run_dr_tests.ps1", "gate_v2/dr_tests/select_p1_boxes.py", "gate_v2/dr_tests/compare_dr_tests.py", "gate_v2/dr_tests/pps_sample.py",
    "gate_v2/dr_tests/DR_TESTS_REPORT.txt", "gate_v2/dr_tests/PPS_REPORT.txt", "gate_v2/dr_tests/run_dr_tests.log",
    DRT + "idx_p1_0.5200.txt", DRT + "idx_pps_0.5180.txt", DRT + "idx_t2_0.5180.txt",
    DRT + "D_0.5180_dr.out", DRT + "D_0.5180_dr.err", DRT + "D_0.5200_dr.out", DRT + "D_0.5200_dr.err",
    DRT + "pps_dr.out", DRT + "pps_dr.err", DRT + "pps_dr.dumpx",
    DRT + "t1_dr_p1.out", DRT + "t1_dr_p1.err", DRT + "t1_dr_p1.dumpf", DRT + "t1_dr_p1.dumpx",
    DRT + "t1_fl_p1.out", DRT + "t1_fl_p1.err", DRT + "t1_fl_p1.dumpf", DRT + "t1_fl_p1.dumpx",
    DRT + "t2_dr_th1.out", DRT + "t2_dr_th1.err", DRT + "t2_dr_th1.dump", DRT + "t2_dr_th1.dumpf", DRT + "t2_dr_th1.dumpx",
    DRT + "t2_dr_th14.out", DRT + "t2_dr_th14.err", DRT + "t2_dr_th14.dump", DRT + "t2_dr_th14.dumpf", DRT + "t2_dr_th14.dumpx",
    DRT + "t3_fl.out", DRT + "t3_fl.err", DRT + "t3_fl.dump", DRT + "t3_fl.dumpf", DRT + "t3_fl.dumpx",
    # inner cells of dec(Q) against a second implementation; inventory of the comparisons of Mid and Dec (2026-12-14)
    "gate_v2/crosscheck_inner_v2.py", "gate_v2/crosscheck_inner_v2.log", "gate_v2/xcheck_inner_v2_bhp_gm_p3_v2_dr.cpp",
    "gate_v2/audit_mid_dec_budget.py", "gate_v2/audit_mid_dec_budget.txt",
    # levels rounded down: the program and the run on which the theorem rests (2026-12-16/19)
    "make_v2_drl_cpp.py", "bhp_gm_p3_v2_drl.cpp", "gate_v2/run_v2_L2_0.5180_drl.ps1",
    "gate_v2/L2_0.5180_mid1_dec1_drl.dump", "gate_v2/L2_0.5180_mid1_dec1_drl.dumpx", "gate_v2/L2_0.5180_mid1_dec1_drl.dumpf",
    "gate_v2/L2_0.5180_mid1_dec1_drl.ckpt", "gate_v2/L2_0.5180_mid1_dec1_drl.out", "gate_v2/L2_0.5180_mid1_dec1_drl.err",
    "gate_v2/verify_final_0.5180_drl.py", "gate_v2/verify_final_0.5180_drl.log",
    "gate_v2/crosscheck_inner_v2_drl_top13.log", "gate_v2/crosscheck_inner_v2_drl_top13_v2.log", "gate_v2/crosscheck_inner_v2_drl_top13_v2_mid_live.txt",
    "gate_v2/crosscheck_inner_v2_drl_top13_v3.log", "gate_v2/xcheck_inner_v2_bhp_gm_p3_v2_drl.cpp",
    "gate_v2/audit_mid_dec_budget_drl.txt", "gate_v2/levels_check.py", "gate_v2/levels_check.log",
    "tex/paper4_short_intervals_0518.tex", "tex/paper4_short_intervals_0518.pdf",
    "tex/paper4_numerics_0518.tex",
    # the range of |M| enlarged before the level is computed (second referee report, 2026-12-20); the run is pending
    "make_v2_drm_cpp.py", "bhp_gm_p3_v2_drm.cpp", "levels_pad_check.py", "levels_pad_check_0.518.log", "levels_ledger_check.py",
    "gate_v2/run_v2_L2_0.5180_drm.ps1",
    "gate_v2/L2_0.5180_mid1_dec1_drm.dump", "gate_v2/L2_0.5180_mid1_dec1_drm.dumpx", "gate_v2/L2_0.5180_mid1_dec1_drm.dumpf",
    "gate_v2/L2_0.5180_mid1_dec1_drm.ckpt", "gate_v2/L2_0.5180_mid1_dec1_drm.levels", "gate_v2/L2_0.5180_mid1_dec1_drm.out", "gate_v2/L2_0.5180_mid1_dec1_drm.err",
    "gate_v2/verify_final_0.5180_drm.py", "gate_v2/verify_final_0.5180_drm.log",
    "gate_v2/crosscheck_inner_v2_drm_top13.log", "gate_v2/crosscheck_inner_v2_drm_top13_pilot_box5.log", "gate_v2/audit_mid_dec_budget_drm.txt",
    "gate_v2/levels_replay_sample.py", "gate_v2/levels_replay_sample.log",
    # exact test of |M| <= 1/2 (third referee report, 2026-12-22); the run on which the theorem rests (2026-12-23/25)
    "make_v2_drx_cpp.py", "bhp_gm_p3_v2_drx.cpp", "gate_v2/run_v2_L2_0.5180_drx.ps1", "gate_v2/drx_replay_test.py", "gate_v2/drx_replay_test.log",
    "gate_v2/L2_0.5180_mid1_dec1_drx.dump", "gate_v2/L2_0.5180_mid1_dec1_drx.dumpx", "gate_v2/L2_0.5180_mid1_dec1_drx.dumpf",
    "gate_v2/L2_0.5180_mid1_dec1_drx.ckpt", "gate_v2/L2_0.5180_mid1_dec1_drx.levels", "gate_v2/L2_0.5180_mid1_dec1_drx.out", "gate_v2/L2_0.5180_mid1_dec1_drx.err",
    "gate_v2/post_drx.ps1", "gate_v2/levels_ledger_check_drx.log",
    "gate_v2/verify_final_0.5180_drx.py", "gate_v2/verify_final_0.5180_drx.log",
    "gate_v2/crosscheck_inner_v2_drx_top13.log", "gate_v2/xcheck_inner_v2_bhp_gm_p3_v2_drx.cpp", "gate_v2/audit_mid_dec_budget_drx.txt",
    "gate_v2/levels_replay_sample_drx.py", "gate_v2/levels_replay_sample_drx.log",
    # full trace of the levels of one box (row 5642 of the drl table = level 1, index 5733), asked for in the third referee report
    "gate_v2/trace_row5642_README.txt", "gate_v2/trace_row5642_L1_5733_drx.txt.gz", "gate_v2/trace_row5642.replay.txt",
    "gate_v2/trace_row5642.replay.out", "gate_v2/trace_row5642.check.log",
    # fourth referee report (2026-12-26): the check of the trace repeated with the corrected levels_ledger_check.py (the first log
    # is kept), its regression cases, and the traces of two further boxes (row 7190: cross-hyperplane rule; row 5975)
    "gate_v2/trace_row5642.check_before_fix.log", "gate_v2/trace_row5642.check_cases.log",
    "gate_v2/trace_row7190_L1_8781_drx.txt.gz", "gate_v2/trace_row7190.replay.txt", "gate_v2/trace_row7190.replay.out", "gate_v2/trace_row7190.check.log",
    "gate_v2/trace_row5975_L1_6330_drx.txt.gz", "gate_v2/trace_row5975.replay.txt", "gate_v2/trace_row5975.replay.out", "gate_v2/trace_row5975.check.log",
    # fifth referee report (2026-12-27): exact check of the algebra of step (4) of Section 2.2 (the referee's example and the
    # bound w + 4 eta); what levels_ledger_check.py accepts and rejects after its second correction (the three logs
    # trace_row*.check.log above are the outputs of that version)
    "gate_v2/step4_regression.py", "gate_v2/step4_regression.log", "gate_v2/trace_check_cases.py", "gate_v2/trace_check_cases.log",
    # the files of Paper 1 which the scripts use (pinned copies)
    "deps_p1/LICENSE", "deps_p1/README.md", "deps_p1/bhp_gm_fast_v5s_ia.cpp", "deps_p1/check_certificate.py", "deps_p1/ia_core.h", "deps_p1/make_v5s_ia_cpp.py", "deps_p1/stop_independent.py",
    "make_figures_0518.py", "tex/fig1_decision_tree_mid_dec.pdf", "tex/fig2_partition_0518.pdf", "tex/fig3_mid_share_levels.pdf",
    "make_release_hashes.py",
]
missing = [f for f in FILES if not os.path.exists(os.path.join(HERE, f))]
with open(os.path.join(HERE, "SHA256SUMS.txt"), "w", encoding="utf8", newline="\n") as fp:
    for f in FILES:
        if f in missing: continue
        h = hashlib.sha256()
        with open(os.path.join(HERE, f), "rb") as g:
            for blk in iter(lambda: g.read(1 << 20), b""): h.update(blk)
        fp.write("%s  %s\n" % (h.hexdigest(), f))
print("SHA256SUMS.txt: %d files%s" % (len(FILES) - len(missing), "; MISSING: " + ", ".join(missing) if missing else ""))
