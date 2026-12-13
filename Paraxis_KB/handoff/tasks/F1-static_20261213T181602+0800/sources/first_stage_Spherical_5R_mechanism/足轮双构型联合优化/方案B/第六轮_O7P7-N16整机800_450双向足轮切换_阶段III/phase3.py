"""Phase III frozen models, data controls, and read-only stage A."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
from pathlib import Path
import sys, hashlib, platform, json, csv
from collections import Counter
from datetime import datetime, timedelta, timezone
from urllib.parse import unquote
OUT=Path(__file__).resolve().parent
BASE=OUT.parent
S1=BASE/"第六轮_O7P7-N16十二轴整机与双侧卸载"
S2=BASE/"第六轮_O7P7-N16单足支撑十二轴力矩可行域_阶段II"
TASKS=BASE/"第六轮_任务书待联合审核"
TASK=next(TASKS.glob("*阶段III正式执行任务书*"))
SIGN=next(TASKS.glob("*阶段III_v1.0_三方签批记录*"))
WORK=BASE/"第六轮_O7P7-AA2工程裕量与实体交接"
UG=BASE/"第六轮_CPE指定安装区高置同轴双驱动联合优化"
ADR=WORK/"SolidWorks_AA2实体边界"/"AA2_研究外形定义.json"
NATIVE=UG/"A_原生坐标核对.csv"
SHA="AA44DC68661313EF7E47E4702A8D510A938923573828D29FEDC30D7418D05799"
PROPOSAL_SHA="EE2090A586DA98B8195E9FC9332E12C0E78F2A35AAE9761377868291409780BB"
TRACE=set()
def access(event,args):
    if event!="open" or not isinstance(args[0],(str,bytes)):return
    p=Path(os.fsdecode(args[0]))
    if p.is_absolute() and str(p).lower().startswith("e:\\paraxis") and not p.is_relative_to(OUT):
        if p.is_file() and (not isinstance(args[1],str) or not any(c in args[1] for c in "wax+")):TRACE.add(p.resolve())
sys.addaudithook(access)
sys.path[:0]=[str(S2),str(S1)]
import numpy as np
import scipy
from scipy import sparse
from scipy.spatial.transform import Rotation
import n16_model as m
import n16_run as nr
import phase2_a as a2
CAP=m.CAPS
TOTAL=147.15
NAMES=m.NAMES
EPS_G=1e-7
RNAMES=("WM-L","WA-L","WM-R","WA-R")
def j(p):
    return m.read(Path(p))
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest().upper()
def maxabs(v):
    return float(np.max(abs(np.asarray(v)),initial=0.))
def save(name,data):
    p=OUT/name
    p.parent.mkdir(exist_ok=True,parents=True)
    q=p.with_suffix(p.suffix+".writing")
    q.write_text(json.dumps(data,ensure_ascii=False,default=m.val,allow_nan=False,indent=2)+chr(10),encoding="utf8")
    q.replace(p)
def readl(p):
    return [json.loads(l) for l in p.read_text(encoding="utf8").splitlines()] if p.is_file() else []
def append(name, data):
    with (OUT/name).open("a",encoding="utf8") as f:
        f.write(json.dumps(data,ensure_ascii=False,default=m.val,allow_nan=False)+chr(10))
        f.flush()
        os.fsync(f.fileno())
def validate_inputs():
    imports=set(TRACE)
    sig=SIGN.read_text(encoding="utf8")
    assert SHA in sig and all(v in sig for v in ("项目负责人 | 同意","分析 Agent 1 | 正式同意","分析 Agent 2 | 正式同意"))
    assert sha(TASK)==SHA and TASK.stat().st_size==20801
    sealed={}
    def add(p,v,source,size=None):
        p=p.resolve()
        assert p.is_file(),p
        actual=sha(p)
        assert (v is None or v.upper()==actual) and (size is None or size==p.stat().st_size),(str(p),v,actual)
        sealed[p]=dict(path=str(p),expected=v,actual=actual,expected_from=str(source),bytes=p.stat().st_size)
    add(TASK,SHA,SIGN,20801);add(SIGN,None,"项目对话给定签批单")
    import re
    links=[]
    for link in re.findall(r"\]\((<[^>]+>|[^)]+)\)",TASK.read_text(encoding="utf8")):
        p=(TASK.parent/unquote(link.strip("<>"))).resolve()
        assert p.exists(),p
        links.append(p)
    assert len(set(links))==14,len(set(links))
    for stage in (S1,S2):
        idx=stage/"交付_SHA256.json"
        add(idx,None,"阶段归档交付清单")
        for p,f in j(idx).items():add(stage/p,f["sha256"],idx,f["bytes"])
    for file in (S1/"原件执行后SHA256回验.json",):
        for z in j(file):add(Path(z["path"]),z["expected"],file)
    for p in links:
        if p in sealed:continue
        if "研究提案" in p.name:add(p,PROPOSAL_SHA,TASK,13504)
        else:add(p,None,"阶段III签批原稿直接引用")
    upper_idx=UG/"专项交付_SHA256.json"
    add(upper_idx,None,"N16上游交付清单")
    vv=j(upper_idx)[NATIVE.name];add(NATIVE,vv["sha256"],upper_idx,vv["bytes"])
    old1=j(S1/"关口_联合审核机读.json")
    old2=j(S2/"阶段II_联合审核机读.json")
    assert old1["cumulative"]==old2["prior"]==12213 and old2["cumulative"]==12317
    for ss,k1,k2,count in ((S1,"调用_新增求解.jsonl","调用返回.jsonl",195),(S2,"求解调用.jsonl","求解返回.jsonl",104)):
        x,y=readl(ss/k1),readl(ss/k2)
        assert len(x)==len(y)==count and set(v["id"] for v in x)==set(v["id"] for v in y)==set(range(1,count+1))
    late=[]
    for d in BASE.iterdir():
        if not d.is_dir() or d==OUT or d==S2:continue
        for p in d.glob("*.json"):
            if not any(t in p.name for t in ("总账","停点","验收","决策","审核机读")):continue
            if p.stat().st_mtime <= (S2/"交付_SHA256.json").stat().st_mtime:continue
            v=j(p)
            if isinstance(v,dict):
                for k in ("cumulative","global_after","global_after_calls"):
                    if isinstance(v.get(k),int):
                        add(p,None,"前置新项目调用账查阅")
                        late.append([str(p),k,v[k]])
    assert all(s[2]<=12317 for s in late),late
    TRACE.clear();TRACE.update(imports)
    return sealed,dict(prior=12317,other_later=late,links=[str(p) for p in links],run_date="2026-12-08",
            stage1_calls=195,stage2_calls=104,task_hash=SHA,task=str(TASK),signature=str(SIGN),
            sign_sha=sha(SIGN),environment=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,
            platform=platform.platform(),interpreter=sys.executable))
def check_actual(sealed):
    refs=TRACE|{Path(v.__file__).resolve() for v in list(sys.modules.values())
          if getattr(v,"__file__",None) and str(v.__file__).lower().startswith("e:\\paraxis") and
          not Path(v.__file__).is_relative_to(OUT)}
    replay=[]
    for p in sorted(refs):
        if p not in sealed and p.suffix==".pyc":raise RuntimeError("Live bytecode read: "+str(p))
        if p not in sealed:raise RuntimeError("Project dependency not sealed: "+str(p))
        assert sha(p)==sealed[p]["actual"],p
        replay.append(sealed[p])
    return replay
def context():
    files={int(z["id"]):Path(z["path"]) for z in j(S1/"A0_签批附录34项指纹.json")["appendix"]}
    return m.configuration(files)
def two_endpoint(ctx):
    w,_=m.hp.wheel_state(ctx[0],ctx[1],ctx[4])
    e,_,_=m.state(ctx,"L",0)
    return e,w
def phase2_key(side,num):
    return j(S2/"同帧见证"/f"C_{side}_接续_{num}.json")
def source1(k):
    return j(S1/"逐帧"/(k+".json"))
def body_pose(st):
    P=np.asarray(st["st"]["hip"]).mean(axis=0)
    R=np.asarray(st["st"]["gg"]["world_R"])[0]
    return np.r_[P[:2],Rotation.from_matrix(R).as_euler("xyz")*[1,-1,1],P[2]]
def group_map(P):
    counts=Counter()
    ix=[]
    for leg,role,b,_,_ in P["system"]["points"]:
        ix.append(leg*720+counts[leg] if role==0 else -1)
        if role==0:counts[leg]+=1
    return np.array(ix)
def all_wheels(st,des):
    # Wheel axis is a cylinder's geometric axis. Signed positive is tied to
    # the E0 wheel-hub native positive direction, common policy for auxiliaries.
    v=st["st"]; res=[]
    shaft=v["gg"]["norm"][0]
    for i,s in enumerate("LR"):
        axis=np.asarray(shaft[i])
        n=np.array([0.,0.,1.])
        proj=n-axis*axis[2]
        un=proj/np.linalg.norm(proj)
        td=np.cross(axis,n);td/=np.linalg.norm(td)
        for k,(tag,rr) in enumerate((("WM",des.radius),("WA",des.aux_radius))):
            center=v["xyz"][i,4+k]
            widths=([-.014*np.sign(axis[2])] if abs(axis[2])>1e-10 else [0.]) if k==0 else [-.012,-.020,.012,.020]
            xyz=center-rr*un+np.asarray(widths)[:,None]*axis
            res.append(dict(wheel=f"{tag}-{s}",side=s,role=k+1,center=center,axis=axis,axis_points=[center-.01*axis,center+.01*axis],
                            radius=rr,contact_xyz_m=xyz,contact_gap_m=min(xyz[:,2]),
                            longitudinal=td,lateral=np.cross(n,td),sole_world_m=st["stance"][i]))
    return res
