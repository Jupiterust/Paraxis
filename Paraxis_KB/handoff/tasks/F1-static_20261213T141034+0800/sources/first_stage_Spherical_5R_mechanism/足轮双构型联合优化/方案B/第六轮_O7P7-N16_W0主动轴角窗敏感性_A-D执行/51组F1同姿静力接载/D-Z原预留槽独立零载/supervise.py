"""Retain the original D/51 timing and terminate the one IPM slot if overdue."""
from time import perf_counter_ns as tick
BEGIN=tick()
from importlib.util import module_from_spec,spec_from_file_location
import json
import os
import sys
from run_dz import (HERE,ROOT,LOG,PRIOR,PRIOR_SHA,AUTH,check,history,read)

AUTH_SHA="C78D70E3429FC4B2047509654B14F3D15FC31F68098FC4520ED76D8091619643"
SUP_MANIFEST="B218F64756B479D3C03303811819551A5A933AA42736FA510C1E2BA20490CA09"

def main():
    mode,=sys.argv[1:]
    if mode not in ("preflight","execute","report"):
        raise PermissionError("original D-Z slot only")
    check(AUTH,AUTH_SHA)
    check(PRIOR,PRIOR_SHA)
    manifest=ROOT/"交付指纹.json"
    check(manifest,SUP_MANIFEST)
    source=ROOT/"supervisor.py"
    check(source,read(manifest)["supervisor.py"]["sha256"])
    spec=spec_from_file_location("supervisor_signed",source)
    sup=module_from_spec(spec)
    spec.loader.exec_module(sup)
    lock=HERE/"supervisor.running"
    lock.touch(exist_ok=False)
    try:
        return dispatch(sup,mode)
    finally:
        lock.unlink()

def dispatch(sup,mode):
    prefix=PRIOR.read_bytes()
    if not LOG.exists():
        with LOG.open("xb") as f:
            f.write(prefix)
            f.flush()
            os.fsync(f.fileno())
    _,sub=sup.clocks(list(map(json.loads,prefix.splitlines())))
    assert sub["D","51"]==2_334_373_800
    rows=history()
    if mode=="execute":
        assert sum(r["event"]=="D_Z_preflight" for r in rows)==1
        if any(r["event"]=="reserve" and r.get("kind")=="LP" for r in rows):
            raise PermissionError("one D-Z authorization has already been reserved")
    sup.BASE,sup.LOG,sup.BEGIN=HERE,LOG,BEGIN
    runner=sup.child
    def child(pack,sub,run,name,args,deadline,parent=None,env=None):
        assert (pack,sub)==("D","51")
        if mode=="execute":
            deadline=min(deadline,tick()+25_000_000_000)
        out=runner(pack,sub,run,name,args,deadline,parent,dict(env or {},
              LIMIT_NS=str(deadline),ARMED_DZ=AUTH_SHA if mode=="execute" else "",
              OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1"))
        if out["termination"]:
            local=[r for r in history() if r["run"]==run]
            returned={r["id"] for r in local if r["event"]=="return"}
            for r in local:
                if r["event"]=="reserve" and r["id"] not in returned:
                    sup.append("aborted_reserved",pack,sub,run,id=r["id"],key=r["key"],kind=r["kind"],
                               reason="original supervisor killed process tree")
        return out
    sup.child=child
    sys.argv=[sys.argv[0],"D","51",*(["deliver.py"] if mode=="report" else ["run_dz.py",mode])]
    return sup.main()

if __name__=="__main__":
    raise SystemExit(main())