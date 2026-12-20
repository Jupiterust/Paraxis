param([string]$stage,[int]$index)
Set-Location $PSScriptRoot
. E:/Paraxis/M5F60_20261220/smooth/env.ps1
$env:OPENBLAS_NUM_THREADS='1'
$env:MKL_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
python -B -X utf8 run.py $stage $index 2 > "$stage$index.log" 2> "$stage$index.err"
