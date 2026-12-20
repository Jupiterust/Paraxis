Set-Location $PSScriptRoot
$env:OPENBLAS_NUM_THREADS='1'
$env:MKL_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
while ((Get-ChildItem QS -File -Filter '*.npz').Count -lt 515) {Start-Sleep -Seconds 1}
python -B -X utf8 predict.py > predict.log 2> predict.err
if ($LASTEXITCODE -eq 0) {
 $a=Start-Process -FilePath pwsh -ArgumentList '-NoProfile -File dynamic.ps1 V17' -WindowStyle Hidden -PassThru
 $b=Start-Process -FilePath pwsh -ArgumentList '-NoProfile -File dynamic.ps1 V19' -WindowStyle Hidden -PassThru
 $a.WaitForExit();$b.WaitForExit()
 python -B -X utf8 audit.py > audit.log 2> audit.err
}
