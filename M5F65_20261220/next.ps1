param([string]$v,[int]$n=4)
Set-Location $PSScriptRoot/joint
. E:/Paraxis/M5F60_20261220/smooth/env.ps1
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
$env:MKL_NUM_THREADS='1'
$env:PYTHONDONTWRITEBYTECODE='1'
$p=foreach($i in 0..($n-1)){
 Start-Process -PassThru -WindowStyle Hidden -FilePath python -ArgumentList "-B -u -X utf8 continue65.py $v $i $n" -WorkingDirectory "$PSScriptRoot/joint" -RedirectStandardOutput "$PSScriptRoot/joint/${v}_$i.log" -RedirectStandardError "$PSScriptRoot/joint/${v}_$i.err"
}
$p|Wait-Process
Get-ChildItem $v -Filter *.npz|Measure-Object
Get-Content "${v}_*.err" -First 8

