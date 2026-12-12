param([string[]]$Mode=@('E5_H_213','E5_H_254','E5_H_393','E5_H_295','E5_H_377','E5_H_233','E5_H_244','E5_H_253','E5_H_255','E5_H_214'))

$ErrorActionPreference='Stop'
[Console]::OutputEncoding=[Text.UTF8Encoding]::new($false)
$study=Join-Path $env:TEMP 'Paraxis_E5'
$sw='E:/Apps/Solidwork/SOLIDWORKS'
$lib=@("$sw/SolidWorks.Interop.sldworks.dll","$sw/SolidWorks.Interop.swconst.dll")
Add-Type -Path $lib
Add-Type -TypeDefinition ([IO.File]::ReadAllText((Join-Path $study 'Cad.cs'))) -ReferencedAssemblies $lib
try {
    [void][C3]::SharedPose($study,'SHARED_OPEN')
    foreach($tag in $Mode) {
        $file=Join-Path $study ($tag+'.json')
        if([IO.File]::Exists($file)){continue}
        Write-Output "Replaying $tag"
        try {
            $result=[C3]::SharedPose($study,$tag)
            $result | ConvertTo-Json -Depth 18 | Set-Content -LiteralPath $file -Encoding UTF8
        } catch {
            [Console]::Error.WriteLine("Failed "+$tag+" "+$_.ToString())
        }
    }
} finally {
    [void][C3]::SharedPose($study,'SHARED_CLOSE')
}
