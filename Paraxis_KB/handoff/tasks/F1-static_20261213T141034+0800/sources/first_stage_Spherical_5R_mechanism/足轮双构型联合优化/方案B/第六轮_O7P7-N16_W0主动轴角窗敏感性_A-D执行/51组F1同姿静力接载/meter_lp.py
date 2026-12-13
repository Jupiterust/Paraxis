from contextlib import contextmanager
from pathlib import Path
from time import perf_counter_ns
from uuid import uuid4
import hashlib,json,os
import numpy as np

HERE=Path(__file__).resolve().parent
OLD=HERE.parent
F1=OLD/"D包独立几何"/"D-F1原预留槽"
F0=F1.parent/"D-F0单次替代实案"
LOG=HERE/"51组四槽持久流水.jsonl"
SIGN="053D66897514EF7E6A06BB7A97CDCF057989857F9A67ACC4810B44FA6DA213FF"
AUTH="AF2103B8D3B3354C1F095E2F3DC016183BD6EC48FAE6DCCAA744FD7C8AB518E3"
SLOTS=("C-Z","D-Z","C-P","D-P")

def hashbytes(data):return hashlib.sha256(data).hexdigest().upper()
def sha(path):return hashbytes(path.read_bytes())
def read(path):return json.loads(path.read_bytes())
def rows():return [json.loads(z) for z in LOG.read_bytes().splitlines()]
def jsonable(v):
    def conv(x):
        if isinstance(x,np.ndarray):return x.tolist()
        if isinstance(x,np.generic):return x.item()
        if isinstance(x,Path):return str(x)
        raise TypeError(type(x))
    return json.loads(json.dumps(v,ensure_ascii=False,allow_nan=False,default=conv))

def log(event_name,**extra):
    v=jsonable(dict(event=event_name,pack=os.environ["P"],sub=os.environ["S"],run=os.environ["R"],
                    at_ns=perf_counter_ns(),signed=SIGN,**extra))
    with LOG.open("a",encoding="utf8",newline="\n") as f:
        f.write(json.dumps(v,ensure_ascii=False,allow_nan=False)+"\n")
        f.flush();os.fsync(f.fileno())
    assert rows()[-1]==v

def ready():
    run=os.environ["R"]
    if perf_counter_ns()>=int(os.environ["LIMIT_NS"]) or not any(
            x["event"]=="pack_start" and x["run"]==run and x["signed"]==SIGN for x in rows()):
        raise PermissionError("official outer supervisor and live deadline required")

def write(name,body):
    p=HERE/name
    if p.exists():
        raise FileExistsError(name)
    temp=p.with_suffix(p.suffix+".writing")
    with temp.open("x",encoding="utf8",newline="\n") as f:
        json.dump(jsonable(body),f,ensure_ascii=False,allow_nan=False,indent=2)
        f.write("\n");f.flush();os.fsync(f.fileno())
    temp.replace(p)
    assert read(p)==jsonable(body)
    return sha(p)

def locked(name,digest):
    p=HERE/name
    if sha(p)!=digest:raise ValueError(f"file fingerprint changed: {name}")
    return read(p)

def deny(reason,**extra):
    log("reject",issue=reason,**extra)
    raise PermissionError(reason)

@contextmanager
def reserve(kind,key,**extra):
    ready()
    tok=uuid4().hex
    log("reserve",kind=kind,key=key,id=tok,**extra)
    status="success"
    try:yield tok
    except BaseException as e:
        status=f"{type(e).__name__}: {e}"
        raise
    finally:
        log("return",kind=kind,key=key,id=tok,status=status)

def authorize(key):
    ready()
    if key not in SLOTS or os.environ["S"]!="51" or os.environ["P"]!=key[0] or os.environ.get("SLOT_AUTH")!=AUTH:
        deny("not an armed original 51 slot",key=key)
    history=rows()
    used=[r for r in history if r["event"]=="reserve" and r.get("kind")=="LP" and r.get("authorization_sha256")==AUTH]
    wanted=list(SLOTS[:len(used)])
    if [q["key"] for q in used]!=wanted or len(used)>=len(SLOTS) or SLOTS[len(used)]!=key:
        deny("original slot order or attempt cap",key=key)
    gates=[r for r in history if r["event"]=="F1_static_pass"]
    for w in wanted:
        z,=[r for r in gates if r["key"]==w]
        locked(f"{w}_验收.json",z["evidence"])
    return used
