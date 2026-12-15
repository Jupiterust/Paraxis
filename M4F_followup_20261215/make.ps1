param([switch]$Run)



$ErrorActionPreference='Stop'



$sw='E:/Apps/Solidwork/SOLIDWORKS'



$lib=@("$sw/SolidWorks.Interop.sldworks.dll","$sw/SolidWorks.Interop.swconst.dll")



Add-Type -Path $lib



Add-Type -AssemblyName System.Web.Extensions



$refs=$lib+@('System.Core.dll','System.Web.Extensions.dll','System.dll')



Add-Type -TypeDefinition ([IO.File]::ReadAllText((Join-Path $PSScriptRoot 'make.cs'))) -ReferencedAssemblies $refs



if($Run){[M4F2]::Go("E:\Paraxis\M4F_followup_20261215")}



