from time import perf_counter_ns
BEGIN=perf_counter_ns()
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path
import hashlib
import json
import os
import sys

HERE=Path(__file__).resolve().parent
OLD=HERE.parent
B=OLD/"解析雅可比与底层计量补正_待三方审核"/"B包受监督恢复"
HIST="F186C54B46667C319CE987F53CBBC5EE4D263EC492E4467DE7F5025B7CAEE77C"
OPTIONS={"dry","timeout","inputs","D-F0","D-F1","deliver"}

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest().upper()


def main():
    mode,=sys.argv[1:]
    if mode not in OPTIONS:
        raise PermissionError("only authorized D common operation")
    old=OLD/"交付指纹.json"
    source=OLD/"supervisor.py"
    assert digest(old)=="B218F64756B479D3C03303811819551A5A933AA42736FA510C1E2BA20490CA09"
    assert digest(source)==json.loads(old.read_bytes())["supervisor.py"]["sha256"]
    past=B/"B包受监督恢复持久流水.jsonl"
    assert digest(past)==HIST
    spec=spec_from_file_location("frozen_supervisor",source)
    s=module_from_spec(spec)
    spec.loader.exec_module(s)
    s.BEGIN=BEGIN
    s.BASE=HERE
    s.LOG=HERE/"D包独立几何持久流水.jsonl"
    if not s.LOG.exists():
        with s.LOG.open("xb") as f:
            f.write(past.read_bytes())
            f.flush()
            os.fsync(f.fileno())
    original=s.child
    def child(pack,sub,run,name,args,deadline,parent=None,env=None):
        cap=(3.5 if mode=="timeout" else 120. if mode.startswith("D-") else 900.)
        stop=min(deadline,perf_counter_ns()+round(cap*1e9))
        result=original(pack,sub,run,name,args,stop,parent,dict(env or {},LIMIT_NS=str(stop)))
        if result["termination"]:
            rs=[r for r in s.ledger() if r["run"]==run]
            closed={r["id"] for r in rs if r["event"]=="return"}
            for r in rs:
                if r["event"]=="reserve" and r["id"] not in closed:
                    s.append("aborted_reserved",pack,sub,run,id=r["id"],key=r.get("key"),kind=r["kind"],
                             reason="frozen supervisor process tree kill")
        return result
    s.child=child
    sys.argv=[sys.argv[0],"D","common",*(["deliver.py"] if mode=="deliver" else ["entry_d.py",mode])]
    return s.main()

if __name__=="__main__":
    raise SystemExit(main())
