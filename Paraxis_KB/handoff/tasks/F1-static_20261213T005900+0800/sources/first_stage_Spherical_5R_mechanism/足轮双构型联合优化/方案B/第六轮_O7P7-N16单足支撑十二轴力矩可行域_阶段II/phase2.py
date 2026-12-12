"""O7P7–N16 II. Work from the sealed Stage I model without writing its directory."""
import os
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[key]="1"
from pathlib import Path
import hashlib
import json
import platform
import sys
from collections import Counter
from datetime import datetime, timezone, timedelta

OUT=Path(__file__).resolve().parent
BASE=OUT.parent
STAGE=BASE/"第六轮_O7P7-N16十二轴整机与双侧卸载"
PRE=OUT/"00_签批与输入只读预核验.json"
SEAL="572D69D48C95DEAFACBFD700DF062BAB3C94E708BEAE0FE89766C34A0B77DB31"
BOOK=OUT/"求解调用.jsonl"
RETURN=OUT/"求解返回.jsonl"
LIMITS={"A":32,"B":72,"C":216,"D":64}
TOTAL=147.15
MOM=14.715
SAFE_MAXIT=500
TRACE=set()
def audit(event, args):
    if event!="open" or not isinstance(args[0],(str,bytes)):
        return
    ff=Path(os.fsdecode(args[0]))
    mode=args[1]
    if ff.is_absolute() and str(ff).lower().startswith("e:\\paraxis") and (not isinstance(mode,str) or not any(z in mode for z in "wax+")):
        if ff.is_file() and not ff.is_relative_to(OUT):
            TRACE.add(ff.resolve())
sys.addaudithook(audit)
sys.path.insert(0,str(STAGE))
import numpy as np
import scipy
from scipy import sparse
from scipy.spatial.transform import Rotation
import n16_model as n16
import n16_run as nr

NAMES=n16.NAMES
CAPS=n16.CAPS
MIR=n16.MIRROR
WIT=OUT/"同帧见证"
RUNS=OUT/"求解原量"
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest().upper()
def j(p):
    return json.loads(Path(p).read_text(encoding="utf-8-sig"))
def save(name,data):
    p=OUT/name
    temp=p.with_suffix(p.suffix+".writing")
    temp.write_text(json.dumps(data,ensure_ascii=False,default=n16.val,allow_nan=False,indent=2)+chr(10),encoding="utf8")
    temp.replace(p)
def readl(p):
    return [json.loads(x) for x in p.read_text(encoding="utf8").splitlines()] if p.is_file() else []
def append(p,data):
    with p.open("a",encoding="utf8") as f:
        f.write(json.dumps(data,ensure_ascii=False,default=n16.val,allow_nan=False)+chr(10))
        f.flush()
        os.fsync(f.fileno())
def maxabs(x):
    return float(np.max(np.abs(x),initial=0.))
def now():
    return datetime.now(timezone(timedelta(hours=8))).isoformat()

def precheck():
    pre=j(PRE)
    task=Path(pre["task"]["path"])
    sign=task.with_name(task.name.replace("_正式执行任务书_v1.0_待三方签批","_v1.0_三方签批记录"))
    signature=sign.read_text(encoding="utf-8-sig")
    assert all(s in signature for s in [SEAL,"分析 Agent 2 | 同意","项目负责人 | 同意","分析 Agent 1 | 同意"])
    assert sha(task)==SEAL and task.stat().st_size==19209
    for z in pre["direct_links"]:
        assert Path(z["path"]).is_file()
    assert len(pre["direct_links"])==21
    catalog={Path(z["path"]).resolve():(z["expected_sha256"] or z["actual_sha256"], z["evidence"])
             for z in pre["stage_I_delivery_file_checks"]+pre["stage_I_sealed_upstream_checks"]
             +[pre[k] for k in ("task","proposal","manifest")]}
    catalog[sign.resolve()]=(sha(sign),"2026-12-08 三方签批记录")
    for p,(expected,_) in catalog.items():
        assert sha(p)==expected,p
    old_calls=readl(STAGE/"调用_新增求解.jsonl")
    old_returns=readl(STAGE/"调用返回.jsonl")
    old_count=j(STAGE/"关口_联合审核机读.json")
    assert old_count["total"]==len(old_calls)==len(old_returns)==195
    assert {z["id"] for z in old_calls}=={z["id"] for z in old_returns}==set(range(1,196))
    assert (old_count["cumulative"],old_count["certificate"],old_count["promotion"])==(12018+195,1,0)
    # Search the project for later stage records which report a different numerical total.
    candidates=[]
    for d in BASE.iterdir():
        if not d.is_dir() or d==OUT:continue
        for p in d.glob("*.json"):
            if not any(t in p.name for t in ("总账","停点","验收","决策")):continue
            if p.stat().st_mtime<= (STAGE/"交付_SHA256.json").stat().st_mtime:continue
            data=j(p)
            if isinstance(data,dict):
                for k in ("cumulative","global_after","global_after_calls","累计"):
                    if isinstance(data.get(k),int):candidates.append(dict(path=str(p),key=k,value=data[k]))
    assert all(z["value"]<=12213 for z in candidates),candidates
    ref=j(STAGE/"A0_签批附录34项指纹.json")
    files={int(z["id"]):Path(z["path"]) for z in ref["appendix"]}
    return catalog,files,dict(prior=12213,calls_a=0,stage_I_calls=195,later_ledgers=candidates,task=str(task),signature=str(sign))

def audit_reads(catalog):
    related=TRACE|{Path(mod.__file__).resolve() for mod in list(sys.modules.values())
            if getattr(mod,"__file__",None) and str(mod.__file__).lower().startswith("e:\\paraxis")
            and not Path(mod.__file__).is_relative_to(OUT)}
    rows=[]
    for p in sorted(related):
        if p.suffix==".pyc":
            if p.is_file():raise RuntimeError(f"Unexpected cached module source {p}")
            continue
        if p not in catalog:
            raise RuntimeError(f"No frozen reference for actually read input: {p}")
        expect,src=catalog[p]
        got=sha(p)
        assert expect==got,p
        rows.append(dict(path=str(p),expected=expect,actual=got,evidence=src,kind="source" if p.suffix==".py" else "input"))
    return rows

def sourcekey(side,fi):
    keys={0:"A_C_000",63:f"B_{side}_063",63.5:f"B_{side}_063.50_加密",64:f"B_{side}_064_接续"}
    return keys[fi] if fi in keys else f"C_{side}_{int(fi):03}"
def srcrow(side,fi):
    return j(STAGE/"逐帧"/(sourcekey(side,fi)+".json"))
def problem(ctx,side,fi,pose=None,cap=10.):
    source=srcrow(side,fi)
    anchor=np.array(source["anchor"])
    x=np.array(source["pose"]) if pose is None else np.asarray(pose)
    P,issue,_,_,h=nr.problem(ctx,side,fi,x,normal=source["normal_target"],cap=cap)
    offset=nr.correction(x,anchor)
    if maxabs(offset[:3])>3.+1e-8 or maxabs(offset[3:])>.250+1e-8:
        return None,"超原锚绝对窗",source
    if P is not None:
        st=P["st"]
        if maxabs(st["pressure_lowest_m"]-np.roll([0.,h],int(side=="R")))>1e-7 or min(st["wheel_gaps"].ravel())<=5e-5:
            return None,"足板或车轮间隙",source
        if maxabs(st["stance"][:,:2]-np.array(source["geometry"]["foot_xy_m"]))>1e-7:
            return None,"足印变化",source
        P.update(side=side,fi=fi,pose=x,anchor=anchor,offset=offset,lift=h,source=source["token"],version="理想15 kg N16每足650 g，阶段I冻结")
    return P,issue,source

def grid_vector(p,grid,slack=0.):
    grd=np.asarray(grid)
    assert grd.shape==(1440,3) and (p["cell"]>=0).all()
    return np.r_[grd[p["cell"]].ravel(),slack]

def ledger_count():
    return Counter((r["pack"],r["side"],r["sub"],r["frame"]) for r in readl(BOOK))
def consume(pack,side,sub,fi,key,kind,operation,parent=None,initial=None,maxiter=SAFE_MAXIT):
    assertions=j(OUT/"A0_执行前实际依赖与前置账.json")
    assert assertions["authorized"] and assertions["prior"]==12213
    records=readl(BOOK)
    local=[x for x in records if x["pack"]==pack]
    directional=[x for x in local if x["side"]==side]
    assert len(records)<384 and len(local)<LIMITS[pack]
    if pack=="B":
        assert len(directional)<36
        if sub=="nominal":
            assert sum(r["sub"]==sub and r["frame"]==fi for r in directional)<(3 if fi==63 else 10)
        else:
            assert sum(r["sub"]!= "nominal" for r in directional)<3
    if pack=="C":
        assert len(directional)<108
        assert sum(x["sub"]==sub for x in directional)<(36 if sub=="seed" else 72)
        if sub=="joint":
            assert sum(x["sub"]==sub and x.get("kind")!="接续" and x.get("kind")!="候选复配" for x in directional)<44 or kind in ("接续","候选复配")
    if pack=="D":assert len(directional)<32
    no=len(records)+1
    record=dict(id=no,pack=pack,side=side,sub=sub,frame=fi,key=key,kind=kind,parent=parent,
                initial=initial,iteration_limit=maxiter,time=now())
    append(BOOK,record)
    ans=None
    try:
        print("solve",no,pack,side,fi,key,flush=True)
        ans=operation(no)
        if getattr(ans,"x",None) is not None:
            np.savez_compressed(RUNS/f"{no:03d}.npz",x=ans.x)
        return ans,no
    finally:
        append(RETURN,dict(record,status=None if ans is None else int(ans.status),
                          iterations=None if ans is None else getattr(ans,"nit",None),
                          message=None if ans is None else str(ans.message),
                          vector=f"求解原量/{no:03d}.npz" if getattr(ans,"x",None) is not None else None))

def call_lp(data,labels,kind="配载",method="highs-ipm",parent=None,initial=None):
    pack,side,sub,fi,key=labels
    def run(_):
        return scipy.optimize.linprog(data["c"],A_eq=data["eq"],b_eq=data["b"],A_ub=data["ub"],b_ub=data["u"],
                    bounds=data["bounds"],method=method,
                    options=dict(maxiter=SAFE_MAXIT,time_limit=25.,primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9))
    return consume(pack,side,sub,fi,key,kind,run,parent,initial)
