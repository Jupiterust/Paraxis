param($pack,$id,$file,$timeout=25)
$t="$id.tmp";@{script=$file;timeout=[int]$timeout}|ConvertTo-Json -Compress|Set-Content $t -Encoding utf8;Move-Item $t "$id.request"
for($i=0;$i -lt 500 -and !(Test-Path "$id.done");$i++){Start-Sleep -Milliseconds 80};Get-Content "$id.out" -Encoding utf8;Get-Content "$id.done"
