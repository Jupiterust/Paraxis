"""Read-only audit of the signed inputs. No historical executable imports."""
import csv, hashlib, io, json, re
from pathlib import Path
import numpy as np

OUT=Path(__file__).resolve().parent
BASE=OUT.parent
TASKS=BASE/"第六轮_任务书待联合审核"
PRE=BASE/"第六轮_O7P7-N16三轮支撑局部延拓与方向效率"
NAME="Paraxis_O7P7-N16三轮支撑X终点多窗口灵敏度与平面局部能力"
FINGERPRINT="0CC8D0472F47DB8589EF29C6281E4BCE0E3164AB3F5D1F06697EFFA8F24B7425"
WHEELS=("WM-L","WA-L","WM-R","WA-R")
ACTIVE_WHEELS=(0,2,3)
AXES=[f"{s}_M{i}" for s in "LR" for i in range(1,5)]+[f"{s}_N16_{i}" for s in "LR" for i in (1,2)]

def digest(b):return hashlib.sha256(b).hexdigest().upper()
def arr(v):return np.asarray(v,float)
def maxabs(v):return float(np.max(np.abs(v),initial=0.))
def val(i):
    if isinstance(i,(np.ndarray,np.generic)):return i.tolist()
    if isinstance(i,Path):return str(i)
    raise TypeError(type(i))
def dump(n,a):
    (OUT/n).write_text(json.dumps(a,ensure_ascii=False,default=val,indent=2,allow_nan=False)+"\n",encoding="utf8")
def table(n,r):
    keys=list(dict.fromkeys(k for a in r for k in a))
    with (OUT/n).open("w",newline="",encoding="utf-8-sig") as file:
        w=csv.DictWriter(file,fieldnames=keys);w.writeheader()
        for a in r:
            w.writerow({k:json.dumps(v,ensure_ascii=False,default=val) if isinstance(v,(list,tuple,dict,np.ndarray)) else v for k,v in a.items()})

class Readback:
    def __init__(self):
        self.actual={};self.expect={}
    def pin(self,path,hash_,size,source):
        p=Path(path).resolve()
        if p in self.expect:assert self.expect[p][0]==hash_.upper(),p
        self.expect[p]=(hash_.upper(),size,str(source))
    def b(self,path,use):
        p=Path(path).resolve()
        raw=p.read_bytes();ha=digest(raw)
        hh,nn,ss=self.expect.get(p,(None,None,"现场只读登记"))
        assert (hh is None or ha==hh) and (nn is None or nn==len(raw)),p
        if p in self.actual:assert self.actual[p]["actual"]==ha
        self.actual[p]=dict(path=str(p),actual=ha,expected=hh,bytes=len(raw),source=ss,
            status="已和归档对照" if hh else "原件现场登记",
            usage=sorted(set(self.actual.get(p,{}).get("usage",[])+[use])))
        return raw
    def j(self,p,u):return json.loads(self.b(p,u).decode("utf-8-sig"))
    def verify(self):
        for p,x in self.actual.items():assert digest(p.read_bytes())==x["actual"],p

def preflight():
    r=Readback()
    t=TASKS/(NAME+"_正式执行任务书_v1.0_待三方签批.md")
    s=TASKS/(NAME+"_v1.0_两位分析Agent签批记录.md")
    prop=TASKS/(NAME+"研究提案_v1.0_待三方联合审核.md")
    r.pin(t,FINGERPRINT,9576,s)
    r.pin(prop,"29CD75A66CB35341B5EFF8324650B8CFB591FCE4BA8F5BC5A89B2F1B2D59BF33",5112,t)
    task=r.b(t,"正式任务书").decode("utf8")
    auth=r.b(s,"两位分析 Agent 签批").decode("utf8")
    assert FINGERPRINT in auth and "分析 Agent 1 | 已回读" in auth and "分析 Agent 2 | 已于" in auth
    man=PRE/"交付_SHA256.json"
    m=r.j(man,"上轮交付清单，按正式任务书指定路径")
    assert len(m)==47
    for name,x in m.items():r.pin(PRE/name,x["sha256"],x["bytes"],man)
    for name in m:r.b(PRE/name,"上轮成果清单复核")
    book=r.j(PRE/"执行账与原件终检.json","上轮封账与传递依赖")
    for e in book["read_fingerprints"]:
        r.pin(e["path"],e["sha256"],e["bytes"],PRE/"执行账与原件终检.json")
    for e in book["read_fingerprints"]:
        r.b(e["path"],"上轮封账的实际传递依赖复核")
    def refs(txt,path,use):
        names=[(path.parent/x.strip("<>")).resolve() for x in re.findall(r"\]\((<[^>]+>|[^)]+)\)",txt)]
        for p in names:r.b(p,use)
        return names
    links=refs(task,t,"正式任务书引用")
    p_links=refs(r.b(prop,"提案原文").decode("utf8"),prop,"提案引用")
    assert (len(links),len(p_links))==(7,5)
    assert book["cumulative"]==12375 and book["prior"]==12367 and book["used"]=={"A":0,"B":0,"C":4,"D":4}
    q=r.j(PRE/"A_签批回归与路线冻结.json","Q 点冻结方向")
    Q=r.j(PRE/"Q_输入与载荷键.json","Q 原同点轮与足参考")
    X=r.j(PRE/"X_End_B几何.json","唯一研究点原坐标")
    R=r.j(PRE/"R_End_B几何.json","终点平移恒等式回归")
    assert X["key"]=="X_End" and R["key"]=="R_End" and q["s"]==17/1024 and bool(X["pass_"])
    assert q["selected"]==["R","X"]
    for tag in ("X_End","R_End"):
        f=r.j(PRE/(tag+"_关口.json"),"同帧 B/C/D 资格")
        assert f["passed_all"] and f["key"]==tag
    audit=r.j(PRE/"原始向量和关口独立验收.json","既有静力证据等级")
    static=[]
    with np.load(io.BytesIO(r.b(PRE/"X_End_同点矩阵.npz","X_End 同点既有静力矩阵"))) as M:
        for pkg,nm in (("C","主配载"),("D","独立复核")):
            w=r.j(PRE/f"X_End_{pkg}{nm}.json","X_End 同点已存静力见证")
            raw=r.b(PRE/w["solver"]["vector"],"X_End 已存解向量")
            x=np.load(io.BytesIO(raw))["x"]
            assert any(e["node"]=="X_End" and e["package"]==pkg and e["call"]==w["solver"]["number"] for e in audit["ledger"])
            assert w["pass_"] and maxabs(arr(w["whole_witness"]["body"])-X["body"])<1e-12
            assert maxabs(M["A"]@x-M["b"])<1e-5 and float(np.max(M["U"]@x-M["u"]))<1e-7
            assert maxabs(-(M["axis_map"]@x[:-1]+M["gravity"])-w["signed_torque_Nm"])<1e-6
            assert min(w["retained_normal_lower_N"])>0 and w["each_WA_L_band_zero"] and w["full_sole_grid"]["zero"]
            static.append(dict(key="X_End",package=pkg,call=w["solver"]["number"],method=w["solver"]["backend"],
              raw_fingerprint=digest(raw),wheel_lower_N=w["retained_normal_lower_N"],tau_Nm=w["signed_torque_Nm"],
              min_leg_Nm=w["min_leg_Nm"],min_crank_Nm=w["min_crank_Nm"],force_residual=maxabs(M["A"]@x-M["b"])))
    dirs=BASE/"第六轮_O7P7-N16三轮支撑左足与足位联合改善方向"
    k=r.j(dirs/"A_状态与指纹.json","原几何、足踝零位和轮位置比例")["frozen_geometry"]
    I=BASE/"第六轮_O7P7-N16十二轴整机与双侧卸载"
    appendix={int(x["id"]):Path(x["path"]) for x in r.j(I/"A0_签批附录34项指纹.json","N16 渠道来源")["appendix"]}
    spec={w["side"]:w for w in csv.DictReader(r.b(appendix[25],"两轴有向零位、曲柄站位与杆长").decode("utf-8-sig").splitlines()) if w["seed"]=="N16"}
    profile={f["properties"]["physical_leg"]:f for f in r.j(appendix[33],"实际有效板材多边形轮廓")["features"] if f["properties"].get("profile")=="HPT_slot32"}
    return r,links,p_links,q,Q,X,R,k,spec,profile,static

