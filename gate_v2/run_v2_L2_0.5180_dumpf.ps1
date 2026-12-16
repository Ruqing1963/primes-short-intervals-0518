# run_v2_L2_0.5180.ps1 -- theta = 0.5180: (1) onlyD=1 builds D_0.5180.bin, then (2) the FULL-domain
# maxlev=2 run with exactly the arguments of L2_0.5185_mid1_dec1_safe (run_v2_L2.ps1), theta and loadD changed.
# Floating point, NOT a certificate.
param([int]$Threads = 14, [string]$Th = '0.5180', [string]$Priority = 'Normal')
$ErrorActionPreference = 'Stop'
Set-Location $PSScriptRoot
$exe = Join-Path $PSScriptRoot '..\bhp_gm_p3_v2_dumpf.exe'
$log = Join-Path $PSScriptRoot 'run_v2.log'
$th5 = '{0:F5}' -f [double]$Th
$Tag = "L2_${Th}_mid1_dec1_safe_dumpf"
$D = "D_$Th.bin"
function Write-Log([string]$m) { Add-Content -Path $log -Value ("{0} {1}" -f (Get-Date -Format s), $m) -Encoding utf8 }
function Start-Exe([string]$name, [string]$a) {
  Write-Log "start $name : bhp_gm_p3_v2_dumpf.exe $a  ($Priority priority)"
  $sw = [Diagnostics.Stopwatch]::StartNew()
  $p = Start-Process -FilePath $exe -ArgumentList $a -RedirectStandardOutput "$name.out" -RedirectStandardError "$name.err" -NoNewWindow -PassThru
  $h = $p.Handle   # keep the handle so ExitCode is available
  try { $p.PriorityClass = $Priority } catch {}
  Set-Content -Path "$name.pid" -Value $p.Id
  $p.WaitForExit()
  Write-Log ("end   {0} ({1:F0}s, exit {2})" -f $name, $sw.Elapsed.TotalSeconds, $p.ExitCode)
  return $p.ExitCode
}
$common = "$th5 mt=6 tol=5e-6 threads=$Threads prune=0 propc=1 gm=1 propd=1 gmd=1 hd=0.0025 dref=2 eps0=1e-5 ceps=4 p12=1 p12up=0"
if (Test-Path $D) { Write-Log "D_$Th skipped ($D exists)" }
else {
  $ec = Start-Exe "D_$Th" "$common maxlev=0 maxref=5000 use_mid=1 use_multiblock=0 onlyD=1 dumpD=$D.tmp"
  if ($ec -ne 0 -or -not (Test-Path "$D.tmp") -or (Get-Item "$D.tmp").Length -lt 8000000) { Write-Log "D_$Th FAILED (exit $ec); L2 not started"; exit 1 }
  Move-Item "$D.tmp" $D
}
if ((Test-Path "$Tag.out") -and (Select-String -Path "$Tag.out" -Pattern 'TOTAL loss' -Quiet)) { Write-Log "$Tag already done"; exit }
[void](Start-Exe $Tag "$common maxlev=2 maxref=5000 use_mid=1 use_multiblock=0 loadD=$D use_dec=1 dec_no_d0_n1=1 dec_fixed_level=1 dump=$Tag.dump dumpx=$Tag.dumpx dumpf=$Tag.dumpf")

