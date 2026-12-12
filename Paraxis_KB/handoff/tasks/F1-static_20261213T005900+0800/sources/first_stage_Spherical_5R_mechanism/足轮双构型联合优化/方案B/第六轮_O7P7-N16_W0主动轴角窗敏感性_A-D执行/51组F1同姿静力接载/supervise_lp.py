from time import perf_counter_ns
BEGIN=perf_counter_ns()
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path
import hashlib,json,os,sys

HERE=Path(__file__).resolve().parent
OLD=HERE.parent
F1=OLD/"D包独立几何"/"D-F1原预留槽"
TAPE_SHA="911D30D9EBBA2B22387660A9E1D07593DA47EA194DE62588A64D60E819CD1B55"
AUTH="AF2103B8D3B3354C1F095E2F3DC016183BD6EC48FAE6DCCAA744FD7C8AB518E3"
ROUTES={"register":("C","51"),"C-dry":("C","51"),"D-dry":("D","51"),
        "timeout":("C","51"),"prepare":("C","51"),
        "C-Z":("C","51"),"D-Z":("D","51"),"C-P":("C","51"),"D-P":("D","51"),"deliver":("D","common")}
SLOTS=("C-Z","D-Z","C-P","D-P")
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest().upper()

def main():
    mode,=sys.argv[1:]
    if mode not in ROUTES:raise PermissionError("four slots, 51 only")
    old=OLD/"交付指纹.json"
    prior=F1/"D-F1原预留槽持久流水.jsonl"
    frozen=OLD/"supervisor.py"
    assert sha(old)=="B218F64756B479D3C03303811819551A5A933AA42736FA510C1E2BA20490CA09"
    assert sha(prior)==TAPE_SHA and sha(frozen)==json.loads(old.read_bytes())["supervisor.py"]["sha256"]
    spec=spec_from_file_location("frozen_supervisor",frozen)
    s=module_from_spec(spec);spec.loader.exec_module(s)
    s.BASE=HERE;s.LOG=HERE/"51组四槽持久流水.jsonl";s.BEGIN=BEGIN
    if not s.LOG.exists():
        with s.LOG.open("xb") as f:
            f.write(prior.read_bytes());f.flush();os.fsync(f.fileno())
    assert s.LOG.read_bytes().startswith(prior.read_bytes())
    runner=s.child
    def child(pack,sub,run,name,args,deadline,parent=None,env=None):
        if mode=="timeout":
            deadline=min(deadline,perf_counter_ns()+3_500_000_000)
        if mode in SLOTS:
            deadline=min(deadline,perf_counter_ns()+25_000_000_000)
        env=dict(env or {},LIMIT_NS=str(deadline),SLOT_AUTH=(AUTH if mode in SLOTS else ""),
                 OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
        ret=runner(pack,sub,run,name,args,deadline,parent,env)
        if ret["termination"]:
            rows=[x for x in s.ledger() if x["run"]==run]
            done={x["id"] for x in rows if x["event"]=="return"}
            for x in rows:
                if x["event"]=="reserve" and x["id"] not in done:
                    s.append("aborted_reserved",pack,sub,run,id=x["id"],kind=x["kind"],
                             key=x.get("key"),reason="original supervisor killed process tree")
        return ret
    s.child=child
    sys.argv=[sys.argv[0],*ROUTES[mode],*(["deliver.py"] if mode=="deliver" else ["entry_lp.py",mode])]
    return s.main()

if __name__=="__main__":
    raise SystemExit(main())
