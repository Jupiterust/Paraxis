"""Recreate the exact approved task and appendix fingerprint table."""
from pathlib import Path
import hashlib
import json
import re
import sys

SHA = "875CFC1A48466E805111930465B9AC30D41C57E58F36B1CAFBDD448EB928E1CE"
def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest().upper()

task = Path(sys.argv[1]).resolve()
out = Path(sys.argv[2]).resolve()
actual = digest(task)
assert actual == SHA and task.stat().st_size == 24121
raw = task.read_text(encoding="utf-8-sig")
record = []
for item, relative, expected in re.findall(r"(?m)^\| (\d{2}) \| \[[^\]]+\]\(([^)]+)\) \| `([0-9A-F]{64})` \|$",raw):
    source = (task.parent/relative).resolve(strict=True)
    got = digest(source)
    record.append(dict(id=item,path=str(source),expected=expected,actual=got,match=got==expected,nbytes=source.stat().st_size))
assert [v["id"] for v in record] == [f"{x:02d}" for x in range(1,35)]
(out/"A0_签批附录34项指纹.json").write_text(json.dumps(dict(task=str(task),sha256=actual,appendix=record),
                                                       ensure_ascii=False,indent=2)+"\n",encoding="utf8")
assert all(v["match"] for v in record)
print("34 of 34 matches; no solver calls")
