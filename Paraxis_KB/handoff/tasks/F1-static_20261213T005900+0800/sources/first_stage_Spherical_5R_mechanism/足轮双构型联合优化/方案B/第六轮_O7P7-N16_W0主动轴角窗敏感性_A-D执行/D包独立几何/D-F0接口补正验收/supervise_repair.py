"""Use the original D/common supervisor; this executable exposes no real slot."""
from time import perf_counter_ns
BEGIN=perf_counter_ns()
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path
import hashlib
import json
import os
import sys

HERE=Path(__file__).resolve().parent
D=HERE.parent
OLD=D.parent
ORIGINAL_TAPE="EBEE0C866EF66160B68CED7782FA926428340EB33F523F57C000EBC6B1571935"
ORIGINAL_MANIFEST="B218F64756B479D3C03303811819551A5A933AA42736FA510C1E2BA20490CA09"

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest().upper()


def main():
    mode,=sys.argv[1:]
    if mode not in ("dry","timeout","synthetic","deliver"):
        raise PermissionError("This JP authorization opens no physical slot or LP")
    baseline=D/"D包独立几何持久流水.jsonl"
    manifest=OLD/"交付指纹.json"
    original=OLD/"supervisor.py"
    assert sha(baseline)==ORIGINAL_TAPE and sha(manifest)==ORIGINAL_MANIFEST
    assert sha(original)==json.loads(manifest.read_bytes())["supervisor.py"]["sha256"]
    spec=spec_from_file_location("frozen_supervisor",original)
    s=module_from_spec(spec)
    spec.loader.exec_module(s)
    s.BASE=HERE
    s.LOG=HERE/"D-F0接口补正持久流水.jsonl"
    s.BEGIN=BEGIN
    if not s.LOG.exists():
        with s.LOG.open("xb") as f:
            f.write(baseline.read_bytes())
            f.flush()
            os.fsync(f.fileno())
    run_child=s.child
    def limited(pack,sub,run,name,args,deadline,parent=None,env=None):
        if mode=="timeout":
            deadline=min(deadline,perf_counter_ns()+3_500_000_000)
        result=run_child(pack,sub,run,name,args,deadline,parent,dict(env or {},LIMIT_NS=str(deadline)))
        if result["termination"]:
            rows=[x for x in s.ledger() if x["run"]==run]
            returned={x["id"] for x in rows if x["event"]=="return"}
            for x in rows:
                if x["event"]=="reserve" and x["id"] not in returned:
                    s.append("aborted_reserved",pack,sub,run,id=x["id"],kind=x["kind"],key=x["key"],
                             reason="original supervisor process tree termination (empty data)")
        return result
    s.child=limited
    sys.argv=[sys.argv[0],"D","common",*(["deliver.py"] if mode=="deliver" else ["entry_d_candidate.py",mode])]
    return s.main()

if __name__=="__main__":
    raise SystemExit(main())
