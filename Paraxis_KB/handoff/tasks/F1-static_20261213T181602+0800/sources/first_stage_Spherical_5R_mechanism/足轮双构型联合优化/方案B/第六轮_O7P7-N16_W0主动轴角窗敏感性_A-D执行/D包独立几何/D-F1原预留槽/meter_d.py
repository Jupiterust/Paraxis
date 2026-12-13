from collections import Counter
from contextlib import contextmanager
import hashlib
import json
import os
from pathlib import Path
from time import perf_counter_ns as now
from uuid import uuid4

HERE=Path(__file__).resolve().parent
ARCHIVE=HERE.parent
OLD=ARCHIVE.parent
B=OLD/"解析雅可比与底层计量补正_待三方审核"/"B包受监督恢复"
LOG=HERE/"D-F1原预留槽持久流水.jsonl"
SIGN="053D66897514EF7E6A06BB7A97CDCF057989857F9A67ACC4810B44FA6DA213FF"
CAP={"circle_frame":8,"spherical_closure":1,"wheel_material_geometry":1,"lower_proxy":1,
     "crank_closure":2,"frozen_component_proxy":2,"closure_error":1}
AUTH="1E6D87CCEFBF20093271A4B0BC8043D488A6B34E4DE353C99E19D398BD84A356"
SHARED_F0="4FFE4426DF78E44C917AF9B31CC0ED4A259243DBE310CBAB69473547BB44EB12"


def sha(data):
    return hashlib.sha256(data).hexdigest().upper()


def parse(p):
    return json.loads(p.read_bytes())


def events():
    return [json.loads(r) for r in LOG.read_bytes().splitlines()]


def log(event_name,**data):
    if event_name=="D-F0_pass" or (
            event_name in ("D-F1_pass","D_raw_lock") and os.environ.get("D_F1_JP_AUTH")!=AUTH):
        raise PermissionError("physical verdict outside original one-slot F1 authorization")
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
def op(kind,key,source=None,parent=None,stage=None,**detail):
    ready()
    token=uuid4().hex
    log("reserve",id=token,kind=kind,key=key,input_sha=source,parent_id=parent,stage=stage,
        deadline_ns=int(os.environ["LIMIT_NS"]),**detail)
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
        detail={}
        if not self.empty:
            if self.key!="D-F1" or os.environ.get("D_F1_JP_AUTH")!=AUTH:
                deny("only the original D-F1 key in an armed supervised child may open",key=self.key)
            rows=events()
            if any(r["event"]=="reserve" and r.get("kind")=="D_explicit" and r.get("key")=="D-F1" for r in rows):
                deny("original D-F1 slot already consumed",key=self.key)
            old=[r for r in rows if r["event"]=="reserve" and r.get("kind")=="D_explicit"]
            if len(old)!=2 or any(r.get("key")!="D-F0" for r in old):
                deny("expected charged original and replacement F0 records are missing",key=self.key)
            completed=[r for r in rows if r["event"]=="return" and r.get("id")==old[-1]["id"]]
            prev=[r for r in rows if r["event"]=="D-F0_pass" and r.get("parent_id")==old[-1]["id"]]
            if not completed or completed[-1]["status"]!="success" or len(prev)!=1 or prev[0]["evidence"]!=SHARED_F0:
                deny("verified shared D-F0 gate absent",key=self.key)
            ready_rows=[r for r in rows if r["event"]=="D_f1_inputs_pass"]
            if not ready_rows or ready_rows[-1]["evidence"]!=self.source:
                deny("physically bound F1 preflight absent",key=self.key)
            detail=dict(variant="original_reserved_F1",authorization_sha256=AUTH,
                        target_key="frozen original A/F1",shared_F0_verdict_sha256=SHARED_F0)
        with op("D_empty" if self.empty else "D_explicit",self.key,self.source,parent=f"A/{self.key[2:]}",**detail) as pid:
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
