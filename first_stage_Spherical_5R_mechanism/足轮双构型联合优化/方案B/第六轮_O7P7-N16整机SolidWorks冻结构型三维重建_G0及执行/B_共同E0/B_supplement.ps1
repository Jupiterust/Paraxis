$ErrorActionPreference='Stop'
$wd=(Get-Location).Path
$sw='E:/Apps/Solidwork/SOLIDWORKS'
$lib=@("$sw/SolidWorks.Interop.sldworks.dll","$sw/SolidWorks.Interop.swconst.dll")
Add-Type -Path $lib
Add-Type -AssemblyName System.Web.Extensions
$refs=$lib+@('System.Core.dll','System.Web.Extensions.dll','System.dll')
Add-Type -TypeDefinition ([IO.File]::ReadAllText((Join-Path $wd 'B_supplement.cs'))) -ReferencedAssemblies $refs
[NativeE0]::MainRun($wd)