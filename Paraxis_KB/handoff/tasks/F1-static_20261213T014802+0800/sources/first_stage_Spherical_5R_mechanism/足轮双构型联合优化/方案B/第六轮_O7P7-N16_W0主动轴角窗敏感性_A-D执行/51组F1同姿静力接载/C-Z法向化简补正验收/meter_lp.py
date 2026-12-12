from contextlib import contextmanager
from pathlib import Path
from time import perf_counter_ns
from uuid import uuid4
import hashlib,json,os
import numpy as np

HERE=Path(__file__).resolve().parent
ARCH=HERE.parent
OLD=ARCH.parent
F1=OLD/"D包独立几何"/"D-F1原预留槽"
F0=F1.parent/"D-F0单次替代实案"
LOG=HERE/"C-Z化简补正持久流水.jsonl"
SIGN="053D66897514EF7E6A06BB7A97CDCF057989857F9A67ACC4810B44FA6DA213FF"
AUTH="40C16EC252101DEBA86D15F5E12243EEC94E8B71A7204F58786643EC1DA3F4CC"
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
    if kind in ("LP","root","D_explicit"):
        deny("current JP approval reserves no physical geometry or solve",key=key,kind=kind)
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
    deny("current JP approval closes replacement C-Z and D-Z/C-P/D-P",key=key)
