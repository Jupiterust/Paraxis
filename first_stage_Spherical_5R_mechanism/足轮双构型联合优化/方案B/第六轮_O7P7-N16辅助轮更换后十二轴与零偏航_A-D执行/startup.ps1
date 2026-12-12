
param([string]$Root,[string]$Output)
$ErrorActionPreference='Stop'
$clock=[Diagnostics.Stopwatch]::StartNew()
$ledger=Join-Path $Output '执行持久流水.jsonl'
$session=[guid]::NewGuid().ToString()
$utf=[Text.UTF8Encoding]::new($false)
function Add-Event($record) {
  $record['session']=$session
  $record['pack']='A'
  $record['elapsed_ticks']=$clock.ElapsedTicks
  $record['tick_hz']=[Diagnostics.Stopwatch]::Frequency
  $j=($record|ConvertTo-Json -Depth 8 -Compress)+[Environment]::NewLine
  $buf=$utf.GetBytes($j)
  $fs=[IO.FileStream]::new($ledger,[IO.FileMode]::Append,[IO.FileAccess]::Write,[IO.FileShare]::Read)
  try { $fs.Write($buf,0,$buf.Length);$fs.Flush($true) } finally { $fs.Dispose() }
}
Add-Event @{event='pack_start'; purpose='open metering before signed source'; pinned_sha='88606BDB52CD907067C350569902562307C43CEB8BBEAB10D2BE0BF77C22BEA9'}
$status='failure'
try {
  Add-Event @{event='reserve'; operation='empty-data preflight and signed entry discovery'; physical=0}
  $last=Get-Content -LiteralPath $ledger -Tail 1|ConvertFrom-Json
  if($last.event -ne 'reserve' -or $last.session -ne $session){throw 'ledger reservation readback'}
  $targets=Get-ChildItem -LiteralPath (Join-Path $Root '第六轮_任务书待联合审核') -File | Where-Object Name -match '辅助轮更换后十二'
  foreach($f in $targets) { $f|Select Name,Length,FullName|Format-List; (Get-FileHash -LiteralPath $f.FullName).Hash }
  $task=$targets|Where-Object { $_.Length -eq 21652 -and (Get-FileHash -LiteralPath $_.FullName).Hash -eq '88606BDB52CD907067C350569902562307C43CEB8BBEAB10D2BE0BF77C22BEA9'}
  if(@($task).Count -ne 1){throw 'signed task not located'}
  Get-Content -LiteralPath $task.FullName
  $status='success'
} finally {
  Add-Event @{event='operation_end'; operation='empty-data preflight and signed entry discovery'; status=$status}
  Add-Event @{event='pack_end'; status=$status; elapsed_s=$clock.Elapsed.TotalSeconds}
}
