param($old,$next,$cap)
New-Item -ItemType File -Path "$old.close" -ErrorAction Stop|Out-Null
for($i=0;$i -lt 60;$i++){ $last=Get-Content -Encoding utf8 guard.jsonl -Tail 1|ConvertFrom-Json;if($last.pkg -eq $old -and $last.event -eq 'closed'){break};Start-Sleep -Milliseconds 60 }
if($last.event -ne 'closed'){throw 'guard still running'}
$stamp=[Diagnostics.Stopwatch]::GetTimestamp();$hz=[Diagnostics.Stopwatch]::Frequency;[IO.File]::WriteAllText((Join-Path (Get-Location) "$next.origin"),"$stamp $hz",[Text.UTF8Encoding]::new($false))
$p=Start-Process python -ArgumentList @('supervise.py',$next,$cap) -WorkingDirectory (Get-Location) -WindowStyle Hidden -PassThru;Start-Sleep -Milliseconds 200;Get-Content -Encoding utf8 guard.jsonl -Tail 2
