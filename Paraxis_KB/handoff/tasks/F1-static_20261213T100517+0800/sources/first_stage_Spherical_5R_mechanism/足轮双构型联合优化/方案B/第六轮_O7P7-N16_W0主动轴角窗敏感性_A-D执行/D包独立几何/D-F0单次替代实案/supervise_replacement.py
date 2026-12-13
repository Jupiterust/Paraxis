"""Run the unchanged outer supervisor with one separately authorized D-F0 slot."""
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
REPAIR=D/"D-F0接口补正验收"
BASELINE_SHA="3F48C7534810E872B3CCECF6CF0380392968589442A183E8BC94BC0A3E8D5C29"
ORIGINAL_MANIFEST="B218F64756B479D3C03303811819551A5A933AA42736FA510C1E2BA20490CA09"
AUTH="369066A518814F99F6D67AD6CC4A2346FD498C7416B15C706E0EA2DE90FF4406"

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest().upper()


def main():
    mode,=sys.argv[1:]
    if mode not in ("register","dry","timeout","inputs","D-F0","deliver"):
        raise PermissionError("only the replacement D-F0 and supervised acceptance are in scope")
    baseline=REPAIR/"D-F0接口补正持久流水.jsonl"
    manifest=OLD/"交付指纹.json"
    original=OLD/"supervisor.py"
    assert sha(baseline)==BASELINE_SHA and sha(manifest)==ORIGINAL_MANIFEST
    assert sha(original)==json.loads(manifest.read_bytes())["supervisor.py"]["sha256"]
    spec=spec_from_file_location("frozen_supervisor",original)
    s=module_from_spec(spec)
    spec.loader.exec_module(s)
    s.BASE=HERE
    s.LOG=HERE/"D-F0替代槽持久流水.jsonl"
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
        if mode=="D-F0":
            deadline=min(deadline,perf_counter_ns()+120_000_000_000)
        auth=AUTH if mode=="D-F0" else ""
        env=dict(env or {},LIMIT_NS=str(deadline),D_REPLACEMENT_JP_AUTH=auth)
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
    sys.argv=[sys.argv[0],"D","common",*(["deliver.py"] if mode=="deliver" else ["entry_d_replacement.py",mode])]
    return s.main()

if __name__=="__main__":
    raise SystemExit(main())
