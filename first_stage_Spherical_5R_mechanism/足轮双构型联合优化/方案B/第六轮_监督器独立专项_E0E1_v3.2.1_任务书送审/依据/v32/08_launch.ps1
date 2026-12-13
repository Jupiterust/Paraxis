# Only after explicit authorization on the frozen tuple. Never creates credentials.
param([Parameter(Mandatory)][ValidatePattern('^[a-f0-9]{64}$')][string]$RecordPin,
      [Parameter(Mandatory)][ValidatePattern('^[a-f0-9]{64}$')][string]$ProgramPin)
$origin = [Diagnostics.Stopwatch]::GetTimestamp()
if ([Diagnostics.Stopwatch]::Frequency -ne 10000000) { throw 'Clock domain' }
$ErrorActionPreference = 'Stop'
$hostSpec = Get-Content -LiteralPath (Join-Path $PSScriptRoot '08_shell.json') -Encoding UTF8 -Raw | ConvertFrom-Json
$actual = [Diagnostics.Process]::GetCurrentProcess().MainModule.FileName
if ($actual -ne $hostSpec.host -or $PSVersionTable.PSVersion.ToString() -ne $hostSpec.version -or (Get-FileHash -Algorithm SHA256 -LiteralPath $actual).Hash -ne $hostSpec.exe_sha) { throw 'Shell identity' }
$cfg = Get-Content -LiteralPath (Join-Path $PSScriptRoot '08_environment.json') -Encoding UTF8 -Raw | ConvertFrom-Json
$si = [Diagnostics.ProcessStartInfo]::new()
$si.FileName = $cfg.exe
$si.WorkingDirectory = $cfg.code
$si.UseShellExecute = $false
$si.CreateNoWindow = $true
$si.RedirectStandardOutput = $true
$si.RedirectStandardError = $true
$si.EnvironmentVariables.Clear()
$si.EnvironmentVariables['SYSTEMROOT'] = $cfg.env.SystemRoot
$si.EnvironmentVariables['WINDIR'] = $cfg.env.WINDIR
$si.Arguments = '-I -S -B -X utf8 "' + (Join-Path $cfg.code 'runner.py') + '" outer ' + $RecordPin + ' ' + $ProgramPin + ' ' + $origin
$receipt = Join-Path $PSScriptRoot 'JP_AUTH\outer.console'
$fd = [IO.File]::Open($receipt,[IO.FileMode]::CreateNew,[IO.FileAccess]::Write,[IO.FileShare]::Read)
try {
    $proc = [Diagnostics.Process]::Start($si)
    $errTask = $proc.StandardError.ReadToEndAsync()
    $outTask = $proc.StandardOutput.ReadToEndAsync()
    $left = [Math]::Max(0, (240000 - [int](([Diagnostics.Stopwatch]::GetTimestamp()-$origin)/10000)))
    if (-not $proc.WaitForExit([int]$left)) {
        if (-not $proc.HasExited) { $proc.Kill() }
        throw 'Outer process timeout. Stop and preserve failure.'
    }
    if ($proc.ExitCode -ne 0 -or $errTask.Result) { throw ('Failed ' + $proc.ExitCode + ' ' + $errTask.Result) }
    $r = $outTask.Result | ConvertFrom-Json
    $r | Add-Member -NotePropertyName exit -NotePropertyValue $proc.ExitCode
    $r | Add-Member -NotePropertyName shell_ticks -NotePropertyValue ([Diagnostics.Stopwatch]::GetTimestamp()-$origin)
    $buf = [Text.Encoding]::UTF8.GetBytes(($r | ConvertTo-Json -Compress))
    $fd.Write($buf,0,$buf.Length)
    $fd.Flush($true)
    if (([Diagnostics.Stopwatch]::GetTimestamp()-$origin)*100 -ge ($r.deadline-$r.origin) -or $buf.Length -eq 0) {
        throw ('Stop. Exit ' + $proc.ExitCode + ' ' + $errTask.Result)
    }
} finally { $fd.Dispose() }
$seal = @{flushed_ticks=([Diagnostics.Stopwatch]::GetTimestamp()-$origin);digest=(Get-FileHash -LiteralPath $receipt -Algorithm SHA256).Hash}
$fd2 = [IO.File]::Open($receipt+'.seal',[IO.FileMode]::CreateNew,[IO.FileAccess]::Write,[IO.FileShare]::Read)
try {
    $bytes = [Text.Encoding]::UTF8.GetBytes(($seal | ConvertTo-Json -Compress))
    $fd2.Write($bytes,0,$bytes.Length)
    $fd2.Flush($true)
} finally { $fd2.Dispose() }
$observed = [Diagnostics.Stopwatch]::GetTimestamp()-$origin
if ($observed*100 -ge ($r.deadline-$r.origin)) { throw 'Final seal late' }
Write-Output ('E01_SHELL_EXIT_OK ticks=' + $observed)
