param([switch]$Run)
$ErrorActionPreference='Stop'
$sw='E:/Apps/Solidwork/SOLIDWORKS'
$lib=@("$sw/SolidWorks.Interop.sldworks.dll","$sw/SolidWorks.Interop.swconst.dll")
Add-Type -Path $lib
Add-Type -AssemblyName System.Web.Extensions
$refs=$lib+@('System.Core.dll','System.Web.Extensions.dll','System.dll')
Add-Type -TypeDefinition ([IO.File]::ReadAllText((Join-Path $PSScriptRoot 'extract.cs'))) -ReferencedAssemblies $refs
if($Run){
 $meta=Import-Csv (Join-Path $PSScriptRoot 'archived/sources.csv')
 $natives=@($meta | Where-Object path -Match '/Native/.*\.SLD(ASM|PRT)$')
 if ($natives.Count -ne 90){throw 'native count'}
 foreach($f in $natives){if((Get-FileHash -LiteralPath (Join-Path 'E:\Paraxis' $f.path)).Hash -ne $f.sha256){throw $f.path}}
 $native=Split-Path (Join-Path 'E:\Paraxis' ($natives|Where-Object path -like '*11*.SLDASM'|Select-Object -First 1).path)
 $list=Import-Csv (Join-Path $PSScriptRoot 'archived/configurations.csv')
 [ParaxisRead]::Go($native,[string[]]$list.config,[string[]]$list.parent,$PSScriptRoot)
}
