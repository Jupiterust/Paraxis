$g='E:/Paraxis/M4LR7_20261217';$f='E:/Paraxis/M4LR6_20261216';$kb='E:/Paraxis/Paraxis_KB';$env:PYTHONPATH="$env:TEMP/Paraxis_L05_restart;$g;$f;"+((@('M4LR5','M4LR4','M4LR3','M4LR2','M4L','M4K2R11','M4K2R10','M4K2R9','M4K2R8','M4K2R7','M4K2R6','M4K2R5','M4K2R4','M4K2R3','M4K2R2')|ForEach-Object {"E:/Paraxis/"+$_+"_20261216"}) -join ';');$env:OPENBLAS_NUM_THREADS=1;
$h="E:/Paraxis/M4LR8_20261217";$env:PYTHONPATH="$h;$env:PYTHONPATH"
$prev="E:/Paraxis/M4LR9_20261217"; $env:PYTHONPATH="$(Split-Path $PSScriptRoot)/L10libs;$(Split-Path $PSScriptRoot)/L09libs;$prev;$env:PYTHONPATH"
$ten="E:/Paraxis/M4LR10_20261217";$env:PYTHONPATH="$ten;$env:PYTHONPATH"
$eleven="E:/Paraxis/M4LR11_20261217";$env:PYTHONPATH="$eleven;$env:PYTHONPATH"
$twelve="E:/Paraxis/M4LR12_20261217";$env:PYTHONPATH="$twelve;$env:PYTHONPATH"
$thirteen="E:/Paraxis/M4LR13_20261217";$env:PYTHONPATH="$thirteen;$env:PYTHONPATH"
$fourteen="E:/Paraxis/M4LR14_20261217";$env:PYTHONPATH="$fourteen;$env:PYTHONPATH"
$fifteen="E:/Paraxis/M4LR15_20261217";$env:PYTHONPATH="$fifteen;$env:PYTHONPATH"
