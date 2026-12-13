from collections import Counter
from contextlib import contextmanager
import hashlib
import json
import os
from pathlib import Path
from time import perf_counter_ns as now
from uuid import uuid4

HERE=Path(__file__).resolve().parent
OLD=HERE.parent
B=OLD/"解析雅可比与底层计量补正_待三方审核"/"B包受监督恢复"
LOG=HERE/"D包独立几何持久流水.jsonl"
SIGN="053D66897514EF7E6A06BB7A97CDCF057989857F9A67ACC4810B44FA6DA213FF"
CAP={"circle_frame":8,"spherical_closure":1,"wheel_material_geometry":1,"lower_proxy":1,
     "crank_closure":2,"frozen_component_proxy":2,"closure_error":1}
ALLOWED=("D-F0","D-F1")


def sha(data):
    return hashlib.sha256(data).hexdigest().upper()


def parse(p):
    return json.loads(p.read_bytes())


def events():
    return [json.loads(r) for r in LOG.read_bytes().splitlines()]


def log(event_name,**data):
    row=dict(event=event_name,pack="D",sub="common",run=os.environ["R"],at_ns=now(),signed=SIGN,**data)
    with LOG.open("a",encoding="utf8",newline="\n") as f:
        f.write(json.dumps(row,ensure_ascii=False,allow_nan=False)+"\n")
        f.flush()
        os.fsync(f.fileno())
    assert events()[-1]==row


def ready():
    if os.environ.get("P")!="D" or os.environ.get("S")!="common" or now()>=int(os.environ["LIMIT_NS"]):
        raise PermissionError("D common and active supervisor required")
    if not any(r["event"]=="pack_start" and r["run"]==os.environ["R"] and r["signed"]==SIGN for r in events()):
        raise PermissionError("D outer reservation missing")


def deny(reason,**data):
    log("reject",issue=reason,**data)
    raise PermissionError(reason)


def plain(data):
    import numpy as np
    def cast(x):
        if isinstance(x,np.ndarray):
            return x.tolist()
        if isinstance(x,np.generic):
            return x.item()
        raise TypeError(type(x))
    return json.loads(json.dumps(data,default=cast,allow_nan=False,ensure_ascii=False))


def write(name,payload):
    p=HERE/name
    temp=p.with_suffix(p.suffix+".writing")
    with temp.open("w",encoding="utf8",newline="\n") as f:
        json.dump(plain(payload),f,ensure_ascii=False,allow_nan=False,indent=2)
        f.write("\n")
        f.flush()
        os.fsync(f.fileno())
    temp.replace(p)
    assert parse(p)==plain(payload)
    return sha(p.read_bytes())


@contextmanager
def op(kind,key,source=None,parent=None,stage=None):
    ready()
    token=uuid4().hex
    log("reserve",id=token,kind=kind,key=key,input_sha=source,parent_id=parent,stage=stage,
        deadline_ns=int(os.environ["LIMIT_NS"]))
    status="success"
    try:
        yield token
    except BaseException as e:
        status=f"{type(e).__name__}: {e}"
        raise
    finally:
        log("return",id=token,kind=kind,key=key,status=status)


class Slot:
    def __init__(self,key,source,empty=False):
        self.key=key
        self.source=source
        self.empty=empty
        self.parent=None
        self.active=[]
        self.counts=Counter()

    @contextmanager
    def open(self):
        ready()
        if not self.empty:
            history=events()
            occupied=[r["key"] for r in history if r["event"]=="reserve" and r.get("kind")=="D_explicit"]
            expected=[k for k in ALLOWED if k not in occupied]
            if self.key not in ALLOWED or not expected or expected[0]!=self.key:
                deny("unavailable or out-of-order D key",key=self.key)
            if self.key=="D-F1" and not any(r["event"]=="D-F0_pass" for r in history):
                deny("D-F0 gate has not passed",key=self.key)
        with op("D_empty" if self.empty else "D_explicit",self.key,self.source,parent=f"A/{self.key[2:]}") as pid:
            self.parent=pid
            try:
                yield self
            finally:
                self.parent=None

    @contextmanager
    def measure(self,kind,stage):
        cap=CAP.get(kind,0)
        if not self.parent or not cap or self.counts[kind]>=cap or self.active:
            deny("D primitive outside parent, nested or exceeds quota",kind=kind,key=self.key,stage=stage)
        if any(r["event"]=="reserve" and r.get("parent_id")==self.parent and
               r.get("kind")==kind and r.get("stage")==stage for r in events()):
            deny("D primitive stage already used",kind=kind,key=self.key,stage=stage)
        self.counts[kind]+=1
        with op(kind,self.key,self.source,self.parent,stage):
            self.active.append(kind)
            try:
                yield
            finally:
                assert self.active.pop()==kind
