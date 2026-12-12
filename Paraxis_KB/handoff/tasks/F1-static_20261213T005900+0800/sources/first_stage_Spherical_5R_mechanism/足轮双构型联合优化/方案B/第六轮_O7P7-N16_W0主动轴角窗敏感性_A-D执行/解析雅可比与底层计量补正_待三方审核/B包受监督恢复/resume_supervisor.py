"""Run the original B supervisor against a preserved baseline plus new recovery records."""
from time import perf_counter_ns
BEGIN = perf_counter_ns()
from pathlib import Path
from importlib.util import module_from_spec, spec_from_file_location
import hashlib
import os
import sys

HERE = Path(__file__).resolve().parent
OLD = HERE.parents[1]
ORIGINAL_TAPE = "C5B15BEFF12EF734956976E52DBFC292E6DFB76E976164D17E4902594BFBAD87"
ORIGINAL_MANIFEST = "B218F64756B479D3C03303811819551A5A933AA42736FA510C1E2BA20490CA09"

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest().upper()

def main():
    source = OLD/"supervisor.py"
    import json
    if digest(OLD/"交付指纹.json")!=ORIGINAL_MANIFEST:
        raise RuntimeError("original manifest changed")
    expected=json.loads((OLD/"交付指纹.json").read_bytes())["supervisor.py"]["sha256"]
    if digest(source)!=expected or digest(OLD/"执行持久流水.jsonl")!=ORIGINAL_TAPE:
        raise RuntimeError("original supervisor or history SHA-256 mismatch")
    spec=spec_from_file_location("frozen_supervisor",source)
    s=module_from_spec(spec)
    spec.loader.exec_module(s)
    s.BEGIN=BEGIN
    s.BASE=HERE
    s.LOG=HERE/"B包受监督恢复持久流水.jsonl"
    if not s.LOG.exists():
        with s.LOG.open("xb") as f:
            f.write((OLD/"执行持久流水.jsonl").read_bytes())
            f.flush()
            os.fsync(f.fileno())
    args=sys.argv[1:]
    if args not in (["inventory.py"],["rest_readback.py"],["entry.py","empty"],
                    ["entry.py","timeout"],["entry.py","import"]) and not (
            len(args)==3 and args[:2]==["entry.py","physical"] and
            args[2] in ("F0","F1",*(f"49-{i}" for i in range(9)))):
        raise RuntimeError("entry outside approved B operation")
    child=s.child
    def with_slot_deadline(pack,sub,run,name,x,deadline,parent=None,env=None):
        cap=(3.5 if x==["timeout"] else 120.)
        child_deadline=min(deadline,perf_counter_ns()+round(cap*1e9))
        z=child(pack,sub,run,name,x,child_deadline,parent,{**(env or {}),"LIMIT_NS":str(child_deadline)})
        if z["termination"]:
            rs=[e for e in s.ledger() if e["run"]==run]
            returned={e["id"] for e in rs if e["event"]=="return"}
            for e in rs:
                if e["event"]=="reserve" and e["id"] not in returned:
                    s.append("aborted_reserved",pack,sub,run,id=e["id"],kind=e["kind"],
                             key=e.get("key"),reason="original watchdog process tree termination")
        return z
    s.child=with_slot_deadline
    sys.argv=[sys.argv[0],"B","common",*args]
    return s.main()

if __name__=="__main__":
    raise SystemExit(main())
