"""Signed Q continuation. Closed-form geometry, node-specific static witnesses."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import csv, io, json, hashlib, math, re, sys, time
from datetime import datetime, timezone, timedelta
from pathlib import Path
import numpy as np
from scipy.spatial.transform import Rotation
import mpmath
from mpmath import iv
iv.dps=50

OUT=Path(__file__).resolve().parent
BASE=OUT.parent
PRE=BASE/"第六轮_O7P7-N16第6行原窗内单步联合改善"
TASKS=BASE/"第六轮_任务书待联合审核"
III=BASE/"第六轮_O7P7-N16整机800_450双向足轮切换_阶段III"
I=BASE/"第六轮_O7P7-N16十二轴整机与双侧卸载"
PFX="Paraxis_O7P7-N16三轮支撑原窗内局部延拓与运动方向效率"
SEAL="92E694A039DFFFBA7F9B0B10A087BEEEF94565A2BFF7016E7CD2201D86F9A92F"
PSEAL="0F46CC7A15864BA43A76E096BCC2F85E9C6F226D047BE7DAFD2525D3A6173537"
WHEELS=("WM-L","WA-L","WM-R","WA-R")
KEEP=(0,2,3)
AXES=[f"{s}_M{i}" for s in "LR" for i in range(1,5)]+[f"{s}_N16_{i}" for s in "LR" for i in (1,2)]
CAP=np.r_[[11.16]*8,[10.]*4]
G0=.170083375
UNIT=np.array([0.,1.,0.])
UP=np.array([0.,0.,1.])
AERR=1e-7
PERR=1e-7

def sha(b):return hashlib.sha256(b).hexdigest().upper()
def val(x):
    if isinstance(x,(np.ndarray,np.generic)):return x.tolist()
    if isinstance(x,Path):return str(x)
    raise TypeError(type(x))
def out(n,d):
    p=OUT/n
    temp=p.with_suffix(p.suffix+".writing")
    temp.write_text(json.dumps(d,ensure_ascii=False,indent=2,default=val,allow_nan=False)+"\n",encoding="utf8")
    temp.replace(p)
def get(p):return json.loads(p.read_text(encoding="utf-8-sig"))
def mx(v):return float(np.max(np.abs(v),initial=0.))
def arr(a):return np.asarray(a,dtype=float)
def lines(p):return [json.loads(s) for s in p.read_text(encoding="utf8").splitlines()] if p.exists() else []
def append(n,d):
    with (OUT/n).open("a",encoding="utf8") as f:
        f.write(json.dumps(d,ensure_ascii=False,default=val)+"\n");f.flush();os.fsync(f.fileno())
def mat(v):return Rotation.from_euler("xyz",v[2:5]*[1,-1,1])
def xz(v):return arr(v)[[0,2]]
def aug(x,y):return arr([x[0],y,x[1]])

class Inventory:
    def __init__(self):
        self.expected={};self.actual={};self.trace=set();self.guard=set()
    def pin(self,p,fp,src,size=None):
        p=Path(p).resolve()
        if p in self.expected:assert self.expected[p][0]==fp.upper(),p
        self.expected[p]=(fp.upper(),str(src),size)
    def b(self,p):
        p=Path(p).resolve()
        self.guard.add(p)
        try:raw=p.read_bytes()
        finally:self.guard.remove(p)
        f=sha(raw)
        exp,src,size=self.expected.get(p,(None,"现场登记",None))
        assert exp is None or exp==f,p
        assert size is None or size==len(raw),p
        self.actual[p]=dict(path=str(p),sha256=f,expected=exp,bytes=len(raw),basis=src)
        return raw
    def j(self,p):return json.loads(self.b(p).decode("utf-8-sig"))
    def csv(self,p):return list(csv.DictReader(self.b(p).decode("utf-8-sig").splitlines()))
    def hook(self):
        project=BASE.parent.parent.resolve()
        def audit(ev,args):
            if ev!="open" or not isinstance(args[0],(str,bytes)):return
            p=Path(os.fsdecode(args[0]))
            if not p.is_absolute() or not p.is_relative_to(project) or p.is_relative_to(OUT):return
            if isinstance(args[1],str) and any(c in args[1] for c in "wax+"):
                raise RuntimeError(f"historical write denied {p}")
            if p.is_file() and p not in self.guard:
                assert p in self.expected or p in self.actual,f"unregistered read {p}"
                self.trace.add(p)
                if p not in self.actual:self.b(p)
        sys.addaudithook(audit)
    def finish(self):
        for p,a in list(self.actual.items()):
            assert sha(p.read_bytes())==a["sha256"],p

def load_inputs():
    v=Inventory()
    t=TASKS/(PFX+"_正式执行任务书_v1.0_待三方签批.md")
    sign=TASKS/(PFX+"_v1.0_三方签批记录.md")
    arc=TASKS/"Paraxis_O7P7-N16第6行原窗内单步联合改善_v1.0_三方正式结项归档记录.md"
    prop=TASKS/(PFX+"研究提案_v1.0_待三方联合审核.md")
    v.pin(t,SEAL,sign,14811)
    assert SEAL in v.b(sign).decode("utf8")
    assert PSEAL in v.b(arc).decode("utf8")
    v.pin(prop,"523F930C96E0905FC16EBB306D3608E5666905CFA02298CB6162C6059046DCCF",t,8076)
    v.pin(PRE/"交付_SHA256.json",PSEAL,arc)
    for n,item in v.j(PRE/"交付_SHA256.json").items():v.pin(PRE/n,item["sha256"],PRE/"交付_SHA256.json",item["bytes"]);v.b(PRE/n)
    book=v.j(PRE/"执行账及输入终检.json")
    for rec in book["inputs"]:v.pin(rec["path"],rec["actual"],PRE/"执行账及输入终检.json",rec["bytes"])
    for rec in book["inputs"]:v.b(rec["path"])
    text=v.b(t).decode("utf8")
    refs=[(TASKS/p.strip("<>")).resolve() for p in re.findall(r"\]\((<[^>]+>|[^)]+)\)",text)]
    assert len(refs)==7
    for p in refs:v.b(p)
    assert book["cumulative"]==12367 and book["A_calls"]==book["B_calls"]==0 and book["C_calls"]==2
    q=v.j(PRE/"B_唯一新端点几何与误差.json")
    u=v.j(PRE/"A_签批指纹与唯一目标.json")
    loads=v.j(PRE/"C_端点载荷与复核.json")
    w=v.j(PRE/"B_保守端点窗口与接触界.json")
    assert q["pass_"] and loads["pass_"] and q["key"]==loads["key"]=="ROW6_C1_17-1024_半机身X线性步"
    assert q["s"]==u["s"]==17/1024 and len(loads["results"])==2
    with np.load(io.BytesIO(v.b(PRE/"C_同点力学矩阵.npz"))) as prob:
        for i,x in enumerate(loads["results"],1):
            raw=np.load(io.BytesIO(v.b(PRE/f"C_{i:02d}_原始解.npz")))["x"]
            assert mx(prob["A"]@raw-prob["b"])<1e-5 and float(np.max(prob["U"]@raw-prob["u"]))<1e-7
            assert mx(-(prob["axis_map"]@raw[:-1]+prob["gravity"])-x["signed_tau_Nm"])<1e-6
            assert min(x["lower_N"])>0 and x["force_free_WA_L_each_band_zero"] and x["force_grid_encoding"]["all"]==0
    assert abs(q["raw_improvement"]["g1_mm"]-11.315158772288711)<1e-12
    assert abs(q["raw_improvement"]["d1_mm"]-36.824387849388465)<1e-12
    assert abs(q["roundtrip"]["endpoint_absolute_window_values"]["body_margin_world_mm"][0]-4.615945196233767)<1e-12
    assert mx(arr(loads["results"][0]["signed_tau_Nm"])-loads["results"][1]["signed_tau_Nm"])<1e-12
    v.hook()
    sys.path[:0]=[str(PRE),str(III)]
    import step_c as legacy
    import phase3 as z
    import phase3_edge as edge
    # Previously frozen direct/indirect data read from the signed legacy packages.
    qd=BASE/"第六轮_O7P7-N16三轮支撑左足与足位联合改善方向"
    k=v.j(qd/"A_状态与指纹.json")["frozen_geometry"]
    k["aux"]=arr(k["aux"]);k["chart_neutral_pitch_rad"]=arr(k["chart_neutral_pitch_rad"])
    ap={int(a["id"]):Path(a["path"]) for a in v.j(I/"A0_签批附录34项指纹.json")["appendix"]}
    m=z.m
    cfg=next(r for r in v.j(m.hp.u.PRIOR/"执行登记与输入指纹.json")["geometries"] if r["id"]=="O7P7")
    des,sc,feet=m.hp.u.c.build(cfg)
    spec=m.hp.jm.e.spec()
    models=legacy.port_shape(v,ap,k)
    assert mx(des.lengths-arr([k["OC"],k["OD"],k["CE"],k["DP"]]))<1e-12 and mx(des.caster_offset-k["aux"])<1e-12
    ctx=(cfg,(des,sc,feet,None,None),spec,None,None,models)
    return v,refs,q,u,loads,w,k,legacy,z,edge,ctx

def base_geometry(q):
    Q=q["stations"][1]
    ep={}
    for i,p in enumerate(Q):
        vec=xz(p["P"])-xz(p["O"]);dd=xz(p["D"])-xz(p["O"])
        w=q["actual"]["wheel_geom"][2*i]
        ep[i]=dict(ce=xz(p["E"])-xz(p["C"]),D_signed=np.sign(np.linalg.det(np.stack((vec,dd)))),
                   Y=p["O"][1],rmain=w["radius"],raux=q["actual"]["wheel_geom"][2*i+1]["radius"])
    return ep

def transform_points(k,q):
    c=q["C"];e=q["E"];u=(e-c)/k["CE"]
    return np.column_stack((u,UNIT,np.cross(u,UNIT)))

def scalar_box(b):return [np.nextafter(float(b.a),-np.inf),np.nextafter(float(b.b),np.inf)]
def first_controls(st,k,dp,rates,crank,feet,wheels,legacy,cal_error):
    v=st["st"]
    leg_deg=st["motor_deg"]
    beta=rates["beta"]
    names=[];mm=[];dr=[];units=[]
    def bound(name,x,dx,lim,unit):
        for direction in (1,-1):
            names.append(name+("+" if direction==1 else "-"))
            mm.append(lim-direction*x)
            dr.append(direction*dx)
            units.append(unit)
    for i,name in enumerate(("X","Y","Z")):
        bound("身"+name,dp["pose"][i]*1000,rates["body"][i]*1000,20.,"mm")
    for i,name in enumerate(("Rx","Ry","Rz")):
        bound("身"+name,dp["rot"][i],0.,3.,"deg")
    for i,s in enumerate("LR"):
        for j,name in enumerate(("X","Y","Z")):bound(s+"足"+name,dp["feet"][i,j]*1000,feet[i,j]*1000,20.,"mm")
    for i,name in enumerate(AXES[:8]):
        bound(name,leg_deg[i],rates["legs"][i],49.,"deg")
    for i,s in enumerate("LR"):
        for j in range(2):bound(s+" θ"+str(j+1),st["theta_deg"][i,j]-90.,0.,10.,"deg")
        for j,key in enumerate(("Roll","Pitch","Yaw")):
            bound(s+"踝"+key,np.rad2deg(st["angles"][i,j]),np.rad2deg(beta[i]) if j==1 else 0.,[30,110,.05][j],"deg")
        for j in range(3):
            names.append(s+"杆件地面 "+str(j));mm.append((v["xyz"][i,j,2]-.00695)*1000)
            dr.append(-1000*rates["landmarks"][i][("C","D","P")[j]][2]);units.append("mm")
        names.append(s+"足下表面");mm.append(1000*st["pressure_lowest_m"][i]);dr.append(-1000*feet[i,2]);units.append("mm")
        O=st["st"]["hip"][i]
        C,D,P=st["st"]["xyz"][i,:3]
        A0=C-P;B0=D-P
        T=rates["landmarks"][i]
        denom=np.linalg.norm(A0)*np.linalg.norm(B0)
        cross0=np.cross(A0,B0)
        sine=np.linalg.norm(cross0)/denom
        sine_dot=(cross0@ (np.cross(T["C"]-T["P"],B0)+np.cross(A0,T["D"]-T["P"])))/(np.linalg.norm(cross0)*denom)
        names.append(s+"下部传动正弦");mm.append(sine-.012);dr.append(-sine_dot);units.append("1")
        # C root negative and OD/DP circles on their signed interior.
        vc=T["C"]-rates["body"]; vp=T["P"]-rates["body"]
        names.append(s+" C 负根距离");mm.append(-(C-O)[0]);dr.append(vc[0]);units.append("m")
        n=np.linalg.norm(P-O); nd=(P-O)@vp/n
        names.extend([s+" OD/DP 近相切",s+" OD/DP 远相切"])
        mm.extend([n-(k["DP"]-k["OD"]),k["DP"]+k["OD"]-n]);dr.extend([-nd,nd]);units.extend(["m","m"])
        # Use exact N16 rod-length derivative for B and the singular margin
        # of A. A smallest singular value's decrease is bounded by ||A'||2.
        f=crank[i]; g=f["g"]; ff=f["k"];q=f["q"]
        pp,DD=legacy_df.points(q,g,g["side"])
        tprime=ff["J"][:,0]*beta[i]
        pp_dot=DD[:,:,0]*beta[i]
        rp=ff["c_m"]-g["o"]
        Up=np.cross(g["a"],rp)
        ndot=(pp_dot-Up*tprime[:,None])/g["L"][:,None]
        B_dot=np.einsum("ij,ij->i",ndot,Up)+np.einsum("ij,ij->i",ff["n"],np.cross(g["a"],Up)*tprime[:,None])
        dmatrix=np.empty_like(DD)
        for j in range(2):dmatrix[:,:,j]=np.cross(-UNIT,DD[:,:,j])*beta[i]
        Aprime=np.einsum("ij,ijk->ik",ndot,DD)+np.einsum("ij,ijk->ik",ff["n"],dmatrix)
        for j in range(2):
            names.append(s+" N16 曲柄"+str(j+1)+"非退化");mm.append(abs(ff["B_m_rad"][j])-1e-11)
            dr.append(-np.sign(ff["B_m_rad"][j])*B_dot[j]);units.append("m/rad")
        names.append(s+" N16 双杆映射非退化");mm.append(ff["A_singular_m_rad"][-1]-1e-11);dr.append(np.linalg.norm(Aprime,2));units.append("m/rad")
        for j in range(2):
            angle=np.rad2deg(ff["theta_rad"][j])
            bound(s+" N16 曲柄"+str(j+1)+"数值展开图",angle,np.rad2deg(tprime[j]),180.,"deg")
    names.append("WA-L 各带正隙");mm.append(1000*wheels[1]["contact_gap_m"]);dr.append(-1000*rates["landmarks"][0]["A"][2]);units.append("mm")
    names.append("d 保持正支");mm.append(dp["d"]);dr.append(rates["b"]);units.append("mm")
    assert min(mm)>0
    return [dict(key=name,unit=u,margin=m,rate=r,lower=m-PERR,upper=r+AERR,
                 linear_guard_method="逐约束原量纲；退化 A 用谱范数作最坏导数；N16±180 是数值展开图")
            for name,u,m,r in zip(names,units,mm,dr)]

