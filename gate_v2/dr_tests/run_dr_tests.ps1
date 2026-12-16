# run_dr_tests.ps1 -- the three quick tests of bhp_gm_p3_v2_dr.exe before the full run (see compare_dr_tests.py).
#   (0) Proposition D tables with the DR exe at theta = 0.5180 (-> ..\D_0.5180_dr.bin, the table of the full run) and 0.5200
#   (1) Paper 1 regression: theta = 0.5200, use_mid=0 use_dec=0, level-0 boxes idx_p1_0.5200.txt, threads=14
#   (2) thread determinism: theta = 0.5180, boxes 870..879, Mid + Dec, threads=1 and threads=14
#   (3) the same boxes with the floating-point exe bhp_gm_p3_v2_dumpf.exe
# Working directory = gate_v2 (relative paths only: the executables cannot open non-ASCII absolute paths).
$ErrorActionPreference = 'Stop'
Set-Location (Split-Path -Parent $PSScriptRoot)
$dr = (Resolve-Path '..\bhp_gm_p3_v2_dr.exe').Path
$fl = (Resolve-Path '..\bhp_gm_p3_v2_dumpf.exe').Path
$log = 'dr_tests\run_dr_tests.log'
function Write-Log([string]$m) { Add-Content -Path $log -Value ("{0} {1}" -f (Get-Date -Format s), $m) -Encoding utf8 }
function Start-Exe([string]$exe, [string]$name, [string]$a, [switch]$NoWait) {
  Write-Log "start $name : $(Split-Path -Leaf $exe) $a"
  $p = Start-Process -FilePath $exe -ArgumentList $a -RedirectStandardOutput "dr_tests\$name.out" -RedirectStandardError "dr_tests\$name.err" -NoNewWindow -PassThru
  $h = $p.Handle
  if ($NoWait) { return $p }
  $sw = [Diagnostics.Stopwatch]::StartNew(); $p.WaitForExit()
  Write-Log ("end   {0} ({1:F0}s, exit {2})" -f $name, $sw.Elapsed.TotalSeconds, $p.ExitCode)
  return $p
}
function Common([string]$th, [int]$t) { "$th mt=6 tol=5e-6 threads=$t prune=0 propc=1 gm=1 propd=1 gmd=1 hd=0.0025 dref=2 eps0=1e-5 ceps=4 p12=1 p12up=0" }
$tw = [Diagnostics.Stopwatch]::StartNew()
Set-Content 'dr_tests\idx_t2_0.5180.txt' (870..879)
# (0a) the table of the full run
if (-not (Test-Path 'D_0.5180_dr.bin')) {
  [void](Start-Exe $dr 'D_0.5180_dr' "$(Common '0.51800' 14) maxlev=0 maxref=5000 use_mid=1 use_multiblock=0 onlyD=1 dumpD=D_0.5180_dr.bin.tmp")
  Move-Item 'D_0.5180_dr.bin.tmp' 'D_0.5180_dr.bin'
}
$mid = "maxlev=0 maxref=5000 use_mid=1 use_multiblock=0 loadD=D_0.5180_dr.bin boxidx=dr_tests\idx_t2_0.5180.txt use_dec=1 dec_no_d0_n1=1 dec_fixed_level=1"
# (2) single thread in the background, the 14-thread jobs meanwhile
$p1 = Start-Exe $dr 't2_dr_th1' "$(Common '0.51800' 1) $mid dump=dr_tests\t2_dr_th1.dump dumpx=dr_tests\t2_dr_th1.dumpx dumpf=dr_tests\t2_dr_th1.dumpf" -NoWait
$sw1 = [Diagnostics.Stopwatch]::StartNew()
# (0b) + (1)
if (-not (Test-Path 'dr_tests\D_0.5200_dr.bin')) {
  [void](Start-Exe $dr 'D_0.5200_dr' "$(Common '0.52000' 13) maxlev=0 maxref=5000 onlyD=1 dumpD=dr_tests\D_0.5200_dr.bin")
}
$p1a = "maxlev=0 maxref=5000 use_mid=0 use_multiblock=0 use_dec=0 loadD=dr_tests\D_0.5200_dr.bin boxidx=dr_tests\idx_p1_0.5200.txt"
[void](Start-Exe $dr 't1_dr_p1' "$(Common '0.52000' 13) $p1a dumpx=dr_tests\t1_dr_p1.dumpx dumpf=dr_tests\t1_dr_p1.dumpf")
[void](Start-Exe $fl 't1_fl_p1' "$(Common '0.52000' 13) $p1a dumpx=dr_tests\t1_fl_p1.dumpx dumpf=dr_tests\t1_fl_p1.dumpf")
# (3) floating-point exe on the Mid/Dec boxes
[void](Start-Exe $fl 't3_fl' "$(Common '0.51800' 13) $mid dump=dr_tests\t3_fl.dump dumpx=dr_tests\t3_fl.dumpx dumpf=dr_tests\t3_fl.dumpf")
$p1.WaitForExit(); Write-Log ("end   t2_dr_th1 ({0:F0}s, exit {1})" -f $sw1.Elapsed.TotalSeconds, $p1.ExitCode)
# (2) 14 threads
[void](Start-Exe $dr 't2_dr_th14' "$(Common '0.51800' 14) $mid dump=dr_tests\t2_dr_th14.dump dumpx=dr_tests\t2_dr_th14.dumpx dumpf=dr_tests\t2_dr_th14.dumpf")
Write-Log ("all tests done in {0:F0}s" -f $tw.Elapsed.TotalSeconds)
