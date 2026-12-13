"""Read-only verification. python -I -B verify_stop.py /path/to/zip"""
import hashlib, json, sys, zipfile
def sha(data):
    return hashlib.sha256(data).hexdigest()
def need(ok):
    if not ok:
        raise ValueError("stop archive check failed")
with zipfile.ZipFile(sys.argv[1]) as z:
    index=json.loads(z.read("manifest.json"))
    need(len(z.namelist())==len(set(z.namelist())) and set(z.namelist())==set(index)|{"manifest.json"})
    for name,record in index.items():
        data=z.read(name)
        need(len(data)==record["bytes"] and sha(data)==record["sha256"])
    raw=z.read("run01/journal.jsonl").splitlines(True)
    end=json.loads(z.read("run01/stop.json"))
    prev="0"*64
    events=[]
    for i,data in enumerate(raw,1):
        item=json.loads(data)
        need(item["seq"]==i and item["previous"]==prev)
        events.append(item["event"])
        prev=sha(data)
    need(events==["begin","lock_verified","unit","stopped"])
    need(json.loads(raw[1])["sha"]==sha(z.read("lock.json")))
    need(json.loads(raw[2])["dry"] is True)
    a=end["account"]
    need(a["head"]==prev and item["reason"]==end["error"])
    need(a["real"]=={} and a["slots"]==[] and a["tests"]==[] and a["passed"]==[])
    need(a["math"]==[12530,24000] and a["remaining"]==11470)
    need(end["error"].count("[WinError 24]")==2)
    print(len(index),"members verified, events",events,"snapshot elapsed ns",a["ns"]-a["clock_start"])
    print("STOP. No tree-exit proof. No G1.")
