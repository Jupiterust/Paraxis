"""Watch the arithmetic work and carry forward the frozen C/51 clock."""
from time import perf_counter_ns as tick
BEGIN = tick()
from importlib.util import module_from_spec,spec_from_file_location
import json
import os
import sys
from fixed_entry import (HERE, ROOT, LOG, PRIOR, PRIOR_SHA, AUTH, TASK_AUTH_SHA,
                         check, events, read)

FROZEN_MANIFEST = "B218F64756B479D3C03303811819551A5A933AA42736FA510C1E2BA20490CA09"

def main():
    mode, = sys.argv[1:]
    if mode not in ("preflight","execute","report"):
        raise PermissionError("only frozen archive work is authorized")
    check(AUTH,TASK_AUTH_SHA)
    check(PRIOR,PRIOR_SHA)
    manifest = ROOT/"交付指纹.json"
    check(manifest,FROZEN_MANIFEST)
    source = ROOT/"supervisor.py"
    check(source,read(manifest)["supervisor.py"]["sha256"])
    spec = spec_from_file_location("original_supervisor",source)
    sup = module_from_spec(spec)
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
    assert LOG.read_bytes().startswith(prefix)
    _,sub = sup.clocks(list(map(json.loads,prefix.splitlines())))
    assert sub["C","51"]==45_843_334_400
    if mode=="execute" and any(r["event"]=="fixed_correction_reserve" for r in events()):
        raise PermissionError("the single correction is already reserved")
    sup.BASE,sup.LOG,sup.BEGIN=HERE,LOG,BEGIN
    runner=sup.child
    def child(pack,sub,run,name,args,deadline,parent=None,env=None):
        assert (pack,sub)==("C","51")
        return runner(pack,sub,run,name,args,deadline,parent,dict(env or {},
              FIXED_MODE=mode,FIXED_AUTH=TASK_AUTH_SHA if mode=="execute" else "",
              OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1"))
    sup.child=child
    sys.argv=[sys.argv[0],"C","51",*(["deliver.py"] if mode=="report" else ["fixed_entry.py",mode])]
    return sup.main()

if __name__=="__main__":
    raise SystemExit(main())