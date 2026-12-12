param([string]$Action,[string]$Target)
$ErrorActionPreference='Stop'
$wd=(Get-Location).Path
$sw='E:/Apps/Solidwork/SOLIDWORKS'
$lib=@("$sw/SolidWorks.Interop.sldworks.dll","$sw/SolidWorks.Interop.swconst.dll")
Add-Type -Path $lib
Add-Type -AssemblyName System.Web.Extensions
Add-Type -TypeDefinition ([IO.File]::ReadAllText((Join-Path $wd 'D_native.cs'))) -ReferencedAssemblies ($lib+@('System.Core.dll','System.Web.Extensions.dll','System.dll'))
[DNative]::Execute($wd,$Action,$Target)