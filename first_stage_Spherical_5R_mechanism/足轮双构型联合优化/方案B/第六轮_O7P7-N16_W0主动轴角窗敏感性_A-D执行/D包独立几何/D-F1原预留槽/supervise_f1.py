"""Run the unchanged outer supervisor with the original D-F1 slot."""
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
PREVIOUS=D/"D-F0单次替代实案"
BASELINE_SHA="4B95B92FC235D92B2D50F2369B2DB782C02B400CFE8D6361C435308BD550A6E3"
ORIGINAL_MANIFEST="B218F64756B479D3C03303811819551A5A933AA42736FA510C1E2BA20490CA09"
AUTH="1E6D87CCEFBF20093271A4B0BC8043D488A6B34E4DE353C99E19D398BD84A356"

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest().upper()


def main():
    mode,=sys.argv[1:]
    if mode not in ("register","dry","timeout","inputs","D-F1","deliver"):
        raise PermissionError("only original D-F1 and supervised acceptance are in scope")
    baseline=PREVIOUS/"D-F0替代槽持久流水.jsonl"
    manifest=OLD/"交付指纹.json"
    original=OLD/"supervisor.py"
    assert sha(baseline)==BASELINE_SHA and sha(manifest)==ORIGINAL_MANIFEST
    assert sha(original)==json.loads(manifest.read_bytes())["supervisor.py"]["sha256"]
    spec=spec_from_file_location("frozen_supervisor",original)
    s=module_from_spec(spec)
    spec.loader.exec_module(s)
    s.BASE=HERE
    s.LOG=HERE/"D-F1原预留槽持久流水.jsonl"
    s.BEGIN=BEGIN
    if not s.LOG.exists():
        with s.LOG.open("xb") as f:
            f.write(baseline.read_bytes())
            f.flush()
            os.fsync(f.fileno())
    assert s.LOG.read_bytes().startswith(baseline.read_bytes())
    run_child=s.child
    def limited(pack,sub,run,name,args,deadline,parent=None,env=None):
        if mode=="timeout":
            deadline=min(deadline,perf_counter_ns()+3_500_000_000)
        if mode=="D-F1":
            deadline=min(deadline,perf_counter_ns()+120_000_000_000)
        auth=AUTH if mode=="D-F1" else ""
        env=dict(env or {},LIMIT_NS=str(deadline),D_F1_JP_AUTH=auth)
        result=run_child(pack,sub,run,name,args,deadline,parent,env)
        if result["termination"]:
            rows=[x for x in s.ledger() if x["run"]==run]
            returned={x["id"] for x in rows if x["event"]=="return"}
            for x in rows:
                if x["event"]=="reserve" and x["id"] not in returned:
                    s.append("aborted_reserved",pack,sub,run,id=x["id"],kind=x["kind"],key=x["key"],
                             reason="original supervisor process tree termination")
        return result
    s.child=limited
    sys.argv=[sys.argv[0],"D","common",*(["deliver.py"] if mode=="deliver" else ["entry_d_f1.py",mode])]
    return s.main()

if __name__=="__main__":
    raise SystemExit(main())
