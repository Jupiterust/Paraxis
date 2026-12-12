$ErrorActionPreference='Stop'
$targets=@('I_L_064','I_R_064','I_L_080','I_R_080','II_L_064','II_L_080','II_R_064','II_R_080','Wheel_450','Q1_K012')
foreach ($k in $targets) {
    $f='C_判定_'+$k+'.json'
    if (!(Test-Path -LiteralPath $f)) {throw "缺少真实回测 $k"}
}
foreach ($k in $targets) {
    & powershell.exe -NoProfile -ExecutionPolicy Bypass -File C_run.ps1 final $k
    if($LASTEXITCODE -ne 0) {throw "最终配置回切未通过 $k"}
}
& powershell.exe -NoProfile -ExecutionPolicy Bypass -File C_run.ps1 finish Q1_K012
if($LASTEXITCODE -ne 0) {throw 'E0最终保存或文件引用读回失败'}
