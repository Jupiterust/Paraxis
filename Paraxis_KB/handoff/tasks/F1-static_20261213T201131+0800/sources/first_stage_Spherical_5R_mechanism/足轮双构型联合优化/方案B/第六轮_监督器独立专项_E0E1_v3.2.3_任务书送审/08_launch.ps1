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
function Get-E01AbsoluteNs {
    return ([long][Diagnostics.Stopwatch]::GetTimestamp() * [long]100)
}
function Get-E01WaitMs([long]$LimitNs) {
    $remaining = $LimitNs - (Get-E01AbsoluteNs)
    if ($remaining -lt 1000000) { throw 'No time to wait' }
    return [int][Math]::Floor($remaining / 1000000.0)
}
function Confirm-E01Time([long]$LimitNs) {
    $now = Get-E01AbsoluteNs
    if ($now -ge $LimitNs) { throw "Late at $now, limit $LimitNs" }
    return $now
}
$S = [long]$origin * [long]100
$limit = $S + 120000000000L
$absoluteCap = $S + 240000000000L
$receipt = Join-Path $PSScriptRoot 'JP_AUTH\outer.console'
$fd = [IO.File]::Open($receipt,[IO.FileMode]::CreateNew,[IO.FileAccess]::Write,[IO.FileShare]::Read)
$proc = $null
$timeline = @()
try {
    $null = Confirm-E01Time $limit
    $proc = [Diagnostics.Process]::Start($si)
    $errTask = $proc.StandardError.ReadToEndAsync()
    foreach ($label in @('E0','outer0','P01','outer1','P02','outer2','final')) {
        $line = $proc.StandardOutput.ReadLineAsync()
        if (-not $line.Wait((Get-E01WaitMs $limit))) { throw "Missing $label" }
        $arrival = Confirm-E01Time $limit
        if ([string]::IsNullOrEmpty($line.Result)) { throw "EOF $label" }
        $r = $line.Result | ConvertFrom-Json
        if ($label -eq 'final') {
            if ($r.deadline -ne $limit -or $r.qpc.S -ne $S -or $r.qpc.hz -ne 10000000 -or $r.after_flush -gt $arrival) { throw 'Clock mismatch' }
            break
        }
        if ($r.phase -cne $label -or $r.limit -isnot [long] -or $r.at -isnot [long] -or
            $r.at -lt $S -or $r.at -gt $arrival -or $r.limit -gt $absoluteCap -or $arrival -ge $r.limit) { throw "Bad deadline $label" }
        $timeline += [ordered]@{phase=$label;at=$r.at;limit=$r.limit;arrival=$arrival}
        $limit = [long]$r.limit
    }
    $eof = $proc.StandardOutput.ReadToEndAsync()
    if (-not $proc.WaitForExit((Get-E01WaitMs $limit))) { throw 'Controller timeout' }
    if (-not $errTask.Wait((Get-E01WaitMs $limit)) -or -not $eof.Wait((Get-E01WaitMs $limit))) { throw 'Late streams' }
    $exitNs = Confirm-E01Time $limit
    if ($proc.ExitCode -ne 0 -or $errTask.Result -or $eof.Result) { throw ('Failed ' + $proc.ExitCode + ' ' + $errTask.Result) }
    $r | Add-Member -NotePropertyName exit -NotePropertyValue $proc.ExitCode
    $r | Add-Member -NotePropertyName stderr -NotePropertyValue ([string]$errTask.Result)
    $r | Add-Member -NotePropertyName host_ns -NotePropertyValue $exitNs
    $r | Add-Member -NotePropertyName arrivals -NotePropertyValue $timeline
    $buf = [Text.Encoding]::UTF8.GetBytes(($r | ConvertTo-Json -Depth 8 -Compress))
    $fd.Write($buf,0,$buf.Length)
    $fd.Flush($true)
} catch {
    if ($null -ne $proc) {
        if (-not $proc.HasExited) { $proc.Kill() }
        if ($errTask -and $errTask.IsCompletedSuccessfully) { [Console]::Error.WriteLine($errTask.Result) }
    }
    [Console]::Error.WriteLine(($timeline | ConvertTo-Json -Compress))
    throw
} finally { $fd.Dispose() }
$hash = (Get-FileHash -LiteralPath $receipt -Algorithm SHA256).Hash
if ($hash -ne [Convert]::ToHexString([Security.Cryptography.SHA256]::HashData($buf))) { throw 'Console readback' }
$seal = @{readback_ns=(Confirm-E01Time $limit);digest=$hash;deadline=$limit}
$fd2 = [IO.File]::Open($receipt+'.seal',[IO.FileMode]::CreateNew,[IO.FileAccess]::Write,[IO.FileShare]::Read)
try {
    $bytes = [Text.Encoding]::UTF8.GetBytes(($seal | ConvertTo-Json -Compress))
    $fd2.Write($bytes,0,$bytes.Length)
    $fd2.Flush($true)
} finally { $fd2.Dispose() }
$sealHash = (Get-FileHash -LiteralPath ($receipt+'.seal') -Algorithm SHA256).Hash
if ($sealHash -ne [Convert]::ToHexString([Security.Cryptography.SHA256]::HashData($bytes))) { throw 'Seal readback' }
$observed = Confirm-E01Time $limit
Write-Output ("E01_SHELL_EXIT_OK qpc_ns=$observed seal=$sealHash")
