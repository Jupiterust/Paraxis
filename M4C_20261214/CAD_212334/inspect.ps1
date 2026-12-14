param([switch]$Run)
$ErrorActionPreference='Stop'
$sw='E:/Apps/Solidwork/SOLIDWORKS'
$lib=@("$sw/SolidWorks.Interop.sldworks.dll","$sw/SolidWorks.Interop.swconst.dll")
Add-Type -Path $lib
Add-Type -AssemblyName System.Web.Extensions
$refs=$lib+@('System.Core.dll','System.Web.Extensions.dll','System.dll')
Add-Type -TypeDefinition ([IO.File]::ReadAllText((Join-Path $PSScriptRoot 'inspect.cs'))) -ReferencedAssemblies $refs
if($Run){[M4C]::Go("E:\Paraxis\M4C_20261214\CAD_212334")}
