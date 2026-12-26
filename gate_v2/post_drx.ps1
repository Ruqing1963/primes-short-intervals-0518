# post_drx.ps1 -- waits for the run L2_0.5180_mid1_dec1_drx to end, then runs the checks (detached; logs in this directory).
#   powershell -ExecutionPolicy Bypass -File post_drx.ps1
# Nothing is started if the run did not end with "TOTAL loss ... PASS".  Progress: post_drx.log.
Set-Location $PSScriptRoot
$env:PYTHONIOENCODING = 'utf8'
$Tag = 'L2_0.5180_mid1_dec1_drx'
function Note($s) { "$(Get-Date -Format s) $s" | Add-Content post_drx.log -Encoding utf8 }
Note "waiting for bhp_gm_p3_v2_drx to end"
while (Get-Process bhp_gm_p3_v2_drx -ErrorAction SilentlyContinue) { Start-Sleep -Seconds 60 }
Start-Sleep -Seconds 20
if (-not ((Test-Path "$Tag.out") -and (Select-String -Path "$Tag.out" -Pattern 'TOTAL loss.*PASS' -Quiet))) { Note "the run ended WITHOUT 'TOTAL loss ... PASS' in $Tag.out: no check started"; exit 1 }
Note ("run ended: " + ((Select-String -Path "$Tag.out" -Pattern 'TOTAL loss' | Select-Object -Last 1).Line.Trim()))
Note ("lines X in the ledger: " + (Select-String -Path "$Tag.levels" -Pattern '^X ' | Measure-Object).Count)
python ..\levels_ledger_check.py ledger "$Tag.levels" "$Tag.ckpt" 0.518 > levels_ledger_check_drx.log 2> levels_ledger_check_drx.stderr
Note "levels_ledger_check ledger exit $LASTEXITCODE"
python verify_final_0.5180_drx.py 12 > verify_final_0.5180_drx.stdout 2> verify_final_0.5180_drx.stderr
Note "verify_final exit $LASTEXITCODE"
# the replay sample runs on one thread beside the cross-check
$rp = Start-Process python -ArgumentList 'levels_replay_sample_drx.py','12' -WorkingDirectory $PSScriptRoot -WindowStyle Hidden -PassThru `
        -RedirectStandardOutput levels_replay_sample_drx.stdout -RedirectStandardError levels_replay_sample_drx.stderr
$h = $rp.Handle
$env:XCHK_RUN = 'drx'; $env:XCHK_TOP = '13'
python crosscheck_inner_v2.py 12 > crosscheck_inner_v2_drx_top13.stdout 2> crosscheck_inner_v2_drx_top13.stderr
Note "crosscheck exit $LASTEXITCODE"
$rp.WaitForExit()
Note "levels_replay_sample_drx exit $($rp.ExitCode)"
$env:FIG_RUN = 'drx'
Push-Location ..
python make_figures_0518.py > gate_v2\make_figures_drx.stdout 2> gate_v2\make_figures_drx.stderr
Note "make_figures exit $LASTEXITCODE"
Pop-Location
Note "post_drx finished"
