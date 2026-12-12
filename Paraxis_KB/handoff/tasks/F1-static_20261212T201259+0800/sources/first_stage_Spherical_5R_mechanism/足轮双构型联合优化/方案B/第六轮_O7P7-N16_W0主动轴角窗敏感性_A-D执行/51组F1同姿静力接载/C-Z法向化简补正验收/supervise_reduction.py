"""Run official C/51 clocks and synthetic acceptance; no physical modes exist."""
from time import perf_counter_ns
BEGIN=perf_counter_ns()
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path
import hashlib,json,os,sys

HERE=Path(__file__).resolve().parent
ARCH=HERE.parent
OLD=ARCH.parent
PREV="47DCE633F4E3254B9B9800E5F5236DEC4E999957C863B1744634B4DA64FE2643"
MANIFEST="B218F64756B479D3C03303811819551A5A933AA42736FA510C1E2BA20490CA09"
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest().upper()

def main():
    mode,=sys.argv[1:]
    if mode not in ("empty","timeout","archive","synthetic","deliver"):
        raise PermissionError("only archive arithmetic, empty data and synthetic acceptance are authorized")
    prior=ARCH/"51组四槽持久流水.jsonl"
    mf=OLD/"交付指纹.json"; source=OLD/"supervisor.py"
    assert sha(prior)==PREV and sha(mf)==MANIFEST and sha(source)==json.loads(mf.read_bytes())["supervisor.py"]["sha256"]
    spec=spec_from_file_location("frozen_supervisor",source)
    sup=module_from_spec(spec);spec.loader.exec_module(sup)
    sup.BASE=HERE;sup.LOG=HERE/"C-Z化简补正持久流水.jsonl";sup.BEGIN=BEGIN
    if not sup.LOG.exists():
        with sup.LOG.open("xb") as f:
            f.write(prior.read_bytes());f.flush();os.fsync(f.fileno())
    assert sup.LOG.read_bytes().startswith(prior.read_bytes())
    worker=sup.child
    def limit(pack,sub,run,name,args,deadline,parent=None,env=None):
        if mode=="timeout":
            deadline=min(deadline,perf_counter_ns()+3_500_000_000)
        z=worker(pack,sub,run,name,args,deadline,parent,dict(env or {},LIMIT_NS=str(deadline),
                 SLOT_AUTH="",OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1"))
        if z["termination"]:
            rows=[x for x in sup.ledger() if x["run"]==run]
            done={x["id"] for x in rows if x["event"]=="return"}
            for x in rows:
                if x["event"]=="reserve" and x["id"] not in done:
                    sup.append("aborted_reserved",pack,sub,run,id=x["id"],kind=x["kind"],key=x["key"],
                               reason="original supervisor killed empty process tree")
        return z
    sup.child=limit
    sys.argv=[sys.argv[0],*(["D","common","deliver.py"] if mode=="deliver" else ["C","51","reduction_entry.py",mode])]
    return sup.main()
if __name__=="__main__":
    raise SystemExit(main())
