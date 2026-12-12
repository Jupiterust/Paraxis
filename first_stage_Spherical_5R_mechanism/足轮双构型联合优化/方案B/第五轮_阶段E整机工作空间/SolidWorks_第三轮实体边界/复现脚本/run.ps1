param([string]$Mode)
$ErrorActionPreference='Stop'
[Console]::OutputEncoding=[Text.UTF8Encoding]::new($false)
$sw='E:/Apps/Solidwork/SOLIDWORKS'
$libs=@("$sw/SolidWorks.Interop.sldworks.dll","$sw/SolidWorks.Interop.swconst.dll")
Add-Type -Path $libs
$source=[IO.File]::ReadAllText("$PSScriptRoot/Cad.cs")
Add-Type -TypeDefinition $source -ReferencedAssemblies $libs
[C3]::Run($PSScriptRoot,$Mode) | ConvertTo-Json -Depth 16 | Set-Content "$PSScriptRoot/$Mode.json" -Encoding UTF8
