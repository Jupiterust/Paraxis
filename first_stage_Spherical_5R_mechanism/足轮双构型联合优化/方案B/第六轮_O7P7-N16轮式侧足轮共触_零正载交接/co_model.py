"""Frozen Stage III inputs, trace, physical contact and new call ledger."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
from pathlib import Path
import sys,json,hashlib
from collections import Counter
from datetime import datetime,timezone,timedelta
OUT=Path(__file__).resolve().parent
BASE=OUT.parent
III=BASE/"第六轮_O7P7-N16整机800_450双向足轮切换_阶段III"
TASKS=BASE/"第六轮_任务书待联合审核"
TASK=next(TASKS.glob("*轮式侧足轮共触构型搜索*正式执行任务书*"))
SIGN=next(TASKS.glob("*轮式侧足轮共触构型搜索*三方签批记录*"))
SEAL="FF32D97CED4B5538F5AF2331AC2808BFCAD3BEAB45D15B5F827C9D889F42AB18"
PRE=12357
LEDGER={"B4":48,"B3":32,"C4":24,"C3":24,"D0":8,"D4":12,"D3":12}
sys.path.insert(0,str(III))
import phase3 as z
import phase3_edge as edge
import numpy as np
import scipy
from scipy.spatial.transform import Rotation
from scipy import sparse
M=z.m
NR=z.nr
TOTAL=z.TOTAL
CAP=z.CAP
RNAMES=z.RNAMES
UP=np.eye(3)[2]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest().upper()
def j(p):return json.loads(p.read_text(encoding="utf-8-sig"))
def mx(v):return float(np.max(abs(np.asarray(v)),initial=0))
def save(name,record):
    p=OUT/name
    p.parent.mkdir(exist_ok=True,parents=True)
    temp=p.with_suffix(p.suffix+".tmp")
    temp.write_text(json.dumps(record,ensure_ascii=False,default=M.val,allow_nan=False,indent=2)+chr(10),encoding="utf8")
    temp.replace(p)
def append(name,r):
    with (OUT/name).open("a",encoding="utf8") as f:
        f.write(json.dumps(r,ensure_ascii=False,allow_nan=False,default=M.val)+chr(10))
        f.flush();os.fsync(f.fileno())

def precheck():
    imported=set(z.TRACE)
    assert TASK.stat().st_size==15373 and sha(TASK)==SEAL
    txt=SIGN.read_text(encoding="utf8")
    assert SEAL in txt and all(t in txt for t in ("分析 Agent 1 | 正式同意","分析 Agent 2 | 正式同意","项目负责人 | 同意"))
    signed={p.resolve():dict(path=str(p),actual=sha(p),expected=sha(p),expected_from="本轮有指纹签批") for p in (TASK,SIGN)}
    def add(p,expected,src,n=None):
        p=p.resolve()
        actual=sha(p)
        assert actual==expected.upper() and (n is None or p.stat().st_size==n),(p,expected,actual)
        signed[p]=dict(path=str(p),actual=actual,expected=expected.upper(),bytes=p.stat().st_size,expected_from=str(src))
    archive=next(TASKS.glob("*阶段III*三方正式结项归档记录.md"))
    assert "BD63CB1CC4413B45D878AA07A0359CED2AE2D90637E48697759F534135D8D9E6" in archive.read_text(encoding="utf8")
    idx=III/"交付_SHA256.json"
    add(idx,"BD63CB1CC4413B45D878AA07A0359CED2AE2D90637E48697759F534135D8D9E6",archive)
    for k,v in j(idx).items():add(III/k,v["sha256"],idx,v["bytes"])
    base=III/"A0_输入指纹与前置调用账.json"
    hist=j(base)
    for x in hist["prior_inventory"]:add(Path(x["path"]),x["actual"],base,x.get("bytes"))
    proposal=next(TASKS.glob("*轮式侧足轮共触构型搜索*研究提案*"))
    add(proposal,"B938E1E80D9E3586255B5E7832289AA4115B21C77CF95863B1661C51C3B4E802",TASK,11335)
    add(archive,sha(archive),"三方正式归档记录，字节指纹执行时登记")
    links=[]
    for part in TASK.read_text(encoding="utf8").split("](")[1:]:
        p=(TASK.parent/part.split(")",1)[0].strip("<>")).resolve()
        assert p in signed,p
        links.append(str(p))
    calls=z.readl(III/"求解调用.jsonl")
    returns=z.readl(III/"求解返回.jsonl")
    report=j(III/"阶段III联合审核机读.json")
    assert len(calls)==len(returns)==report["total"]==40 and report["cumulative"]==PRE
    assert {r["id"] for r in calls}=={r["id"] for r in returns}==set(range(1,41))
    # Re-read later summary ledgers, keeping their actual versions in the audit inventory.
    later=[]
    for d in BASE.iterdir():
        if not d.is_dir() or d in (OUT,III):continue
        for file in d.glob("*机读.json"):
            if file.stat().st_mtime<=idx.stat().st_mtime:continue
            data=j(file)
            if isinstance(data,dict) and type(data.get("cumulative")) is int:
                later.append([str(file),data["cumulative"]])
                add(file,sha(file),"较新总账现场读取")
    assert all(n<=PRE for _,n in later),later
    z.TRACE.clear();z.TRACE.update(imported)
    for p in (TASK,SIGN,proposal,archive,idx,base,III/"求解调用.jsonl",III/"求解返回.jsonl",III/"阶段III联合审核机读.json"):
        p.read_bytes()
    return signed,dict(task_sha=SEAL,task_bytes=15373,signature=str(SIGN),direct=links,prior=PRE,stageIII_calls=40,
                       stageIII_closed_budget=728,source_inventory=len(signed),later=later,os=sys.platform,
                       python=sys.version,numpy=np.__version__,scipy=scipy.__version__,work_unit="m/rad/N/N·m")

def frozen():
    ctx=z.context()
    tr=edge.make_track(ctx)
    last=j(III/"D_停止边界与额外探针.json")
    ss=last["C1_rolling"]["last"]
    w0=tr["end"]
    w1,info,issue=edge.flat_four(ctx,tr,ss)
    assert issue is None
    rec0=j(III/"同帧"/"D_450原键独立.json")["witness"]
    rec1=j(III/"同帧"/(last["C1_rolling"]["independent"]["key"]+".json"))["witness"]
    arcs={r["wheel"]:r for r in last["C1_rolling"]["arc"]}
    assert len(arcs)==4
    cards=j(III/"A_四轮物理卡.json")
    t=z.source1("A_C_450")
    wheel450=j(III/"A_450端点原键重建.json")
    j(III/"A_450横桥空间证据.json")
    (III/"逆向四轮片段轮相位与滑移.csv").read_bytes()
    anchors=[]
    for k,(st,rec) in enumerate(((w0,rec0),(w1,rec1))):
        rw=z.all_wheels(st,ctx[1][0])
        fc=M.foot_geometry(st,ctx[-1],False)
        mass=M.mass_book(st,ctx,fc)[1]
        assert mx(st["pressure_lowest_m"]-np.array(rec["metrics"]["foot_gaps_m"]))<1e-9
        for x,y in zip(rw,rec["all_wheels"]):
            assert mx(x["center"]-y["center"])<1e-9 and mx(x["axis"]-y["axis"])<1e-10
        assert mx(np.array(rec["metrics"]["torque"])-(-M.prepare(st,ctx,fc,("WA","WA"))["gravity1"]))>1e-5
        # Prior wheel LP and exact body pose are stored together. The old direct
        # O/F frame is kept as a separate port readback, and not used as an external force again.
        anchors.append(dict(key="A_C_450" if k==0 else last["C1_rolling"]["independent"]["key"],s=0. if k==0 else ss,
                    pose=z.body_pose(st),wheel=rw,force=rec["all_wheels"],phase_rad={q:0. if k==0 else arcs[q]["delta_theta_rad"] for q in RNAMES},
                    foot_gap_m=st["pressure_lowest_m"],source_torque_Nm=rec["metrics"]["torque"],mass=mass,
                    source_rolling=arcs if k else {},source_pose_error=mx(z.body_pose(st)-rec["body"])))
    assert mx(np.asarray(wheel450["wheels"][1]["force_world_N"])-anchors[0]["force"][1]["resultant_N"])<1e-7
    assert abs(anchors[0]["foot_gap_m"][0]-.0217790309748206)<1e-10
    assert len(cards)==4 and t["pose"] is None
    return ctx,tr,(w0,w1),anchors

def ledger():
    return z.readl(OUT/"调用.jsonl")
def call(bucket,key,f,kind="LP",parents=None,iteration=500,initial=None):
    gate=j(OUT/"A0_指纹与前置账.json")
    assert gate["task_sha"]==SEAL and gate["prior"]==PRE
    pool=ledger()
    assert len(pool)<160 and sum(v["bucket"]==bucket for v in pool)<LEDGER[bucket]
    ii=len(pool)+1
    record=dict(id=ii,bucket=bucket,key=key,kind=kind,parent=parents,iteration_limit=iteration,initial=initial,
                stamp=datetime.now(timezone(timedelta(hours=8))).isoformat())
    append("调用.jsonl",record)
    ans=None
    try:
        print("call",ii,bucket,key,flush=True)
        ans=f()
        if getattr(ans,"x",None) is not None:
            d=OUT/"原始解";d.mkdir(exist_ok=True);np.savez_compressed(d/f"{ii:03}.npz",x=ans.x)
        return ans,ii
    finally:
        append("返回.jsonl",dict(record,status=None if ans is None else int(ans.status),iterations=None if ans is None else getattr(ans,"nit",None),
            message=None if ans is None else str(ans.message),vector=None if getattr(ans,"x",None) is None else f"原始解/{ii:03}.npz"))
def lp(bucket,key,model,method="highs-ipm",initial=None):
    return call(bucket,key,lambda:scipy.optimize.linprog(model["c"],A_ub=model["U"],b_ub=model["u"],A_eq=model["A"],
           b_eq=model["b"],bounds=model["box"],method=method,options=dict(maxiter=500,time_limit=15,
           primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9)),kind=method,initial=initial)
