"""Signed v1.1, bounded deterministic archive-based checks. No CAD."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
from pathlib import Path
import csv,hashlib,json,math,re,sys
from unittest.mock import patch
import numpy as np
import scipy.optimize as opt
from scipy.spatial.transform import Rotation as R

O=Path(__file__).resolve().parent
B=O.parent
T=B/"第六轮_任务书待联合审核"
jm=B/"第六轮_O7P7-AA2工程裕量与实体交接"
task=next(T.glob("*TUlip*正式*v1.1*"))
prop=next(T.glob("*TUlip*研究提案*"))
geo=B/"第六轮_O7P7水平足板_第一阶段SolidWorks"/"HP_材料边界与镜像扫掠投影.geojson"
hist=B/"第六轮_O7P7_足踝三路线工程决策"/"A_原064与归档右母替代对_解析复算.csv"
gate=B/"第六轮_O7P7水平A板_真实足踝与执行器适配_第一关"
frozen=B/"第六轮_O7P7水平A板_起步与触地零载典型区间连续配载验证"
sig=np.array([1.,-1.])
bounds=np.array([.040,.060,.040,*np.deg2rad([20,10,5])])
names=("平行式","上窄下宽","上宽下窄")
book=O/"专项调用.jsonl"

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def j(p):
    return json.loads(p.read_text(encoding="utf-8-sig"))
def clean(x):
    if isinstance(x,np.ndarray):return x.tolist()
    if isinstance(x,np.generic):return x.item()
    raise TypeError(type(x).__name__)
def dump(name,x):
    (O/name).write_text(json.dumps(x,ensure_ascii=False,indent=2,default=clean)+"\n",encoding="utf8")
def write(name,rows):
    with (O/name).open("w",encoding="utf-8-sig",newline="") as t:
        cols=list(dict.fromkeys(k for r in rows for k in r))
        w=csv.DictWriter(t,fieldnames=cols);w.writeheader();w.writerows(rows)
def add(p,x):
    with p.open("a",encoding="utf8") as f:f.write(json.dumps(x,ensure_ascii=False,default=clean)+"\n")
def block(*a,**k):
    raise RuntimeError("Unregistered solver call")

def pin():
    assert task.stat().st_size==14421 and sha(task)=="1b58ce66a47dce975b30eae976cff34dd4ebf511a83810838b85bf8a8249888b"
    assert prop.stat().st_size==8597 and sha(prop)=="7ec94eaf693268f7ad95bc849fea52fdd5e39a7afc493af404a37b76f9ebc9ab"
    refs=[(T/a).resolve() for a in re.findall(r"\[[^\]]+\]\(([^)]+)\)",task.read_text(encoding="utf-8-sig"))]
    assert all(p.is_file() for p in refs)
    assert sha(hist)==j(hist.parent/"专项交付_SHA256.json")[hist.name]
    pins=j(gate/"签批与归档指纹.json")["inputs"]
    for p in [jm/"D_C-L-balanced-2_路径与节点.json",jm/"D_C-R-balanced-2_路径与节点.json",
              jm/"实体_路径变换同帧扳手和轮式定姿.json"]:
        if str(p) in pins:assert sha(p)==pins[str(p)]
        refs.append(p)
    return {str(p):sha(p) for p in sorted(set(refs+[task,prop,geo]))}

def spring(q,p):
    xu,xl,u,l,zu,zl,k,f0,L0=p
    A=np.array([[xu,u,zu],[xu,-u,zu]])
    B=np.array([[xl,l,zl],[xl,-l,zl]])
    A=R.from_rotvec([q,0,0]).apply(A)
    x=np.array([1,0,0])
    D=A-B; L=np.linalg.norm(D,axis=1)
    v=np.cross(x,A); acc=np.cross(x,v)
    dl=np.sum(D*v,axis=1)/L
    d2=(np.sum(v*v+D*acc,axis=1)-dl**2)/L
    ext=L-L0
    T=np.where(ext>0.,f0+k*ext,0.)
    f=T[:,None]*D/L[:,None]
    m=np.cross(B,f).sum(axis=0)
    Q=-T@dl/1000.
    assert abs(Q+m[0]/1000)<1e-12
    force=f.sum(axis=0); MI=np.cross(A,-f).sum(axis=0)
    assert np.max(abs(m+MI))<1e-10
    Kmat=np.sum(np.where(ext>0.,k,0.)*dl**2)/1000.
    Kgeo=T@d2/1000.
    return dict(length_mm=L,extension_mm=ext,tension_N=T,derivative_mm_rad=dl,Q_Nm=Q,material_K=Kmat,
                geometric_K=Kgeo,U_J=(f0*np.maximum(ext,0)+.5*k*np.maximum(ext,0)**2).sum()/1000,
                S_force_N=force,S_moment_Nm=m/1000,I_force_N=-force,I_moment_Nm=MI/1000)

def covers():
    # All projected lower points lie at x=0 on verified A material.
    profile=next(f for f in j(geo)["features"] if f["properties"].get("profile")=="HPT_slot32" and f["properties"]["physical_leg"]=="L")
    assert profile["geometry"]["type"]=="Polygon"
    # x=0 is between the -130 mm slot shoulder and the +30 mm toe.
    reps=[]
    out=[]
    # Direct conditional witness of each signed-width class; no fitted geometry.
    for name,(a,l) in zip(names,((26.,26.),(19.,33.),(34.,20.))):
        p=[0.,0.,a,l,-12.,-56.,4.,4.,math.hypot(a-l,44.)-4.]
        reps.append((name,p))
        qset=np.linspace(-math.pi/6,math.pi/6,121)
        for q in qset:
            v=spring(q,p); vm=spring(-q,p)
            assert abs(v["Q_Nm"]+vm["Q_Nm"])<1e-12
            assert abs(v["Q_Nm"])>0 or q==0
            assert min(v["length_mm"])>20 and max(v["length_mm"])<110
            assert max(v["extension_mm"])<25 and max(v["tension_N"])<120
            out.append(dict(type=name,q_rad=q,**v))
    write("G1_双簧逐角力学.csv",out)
    dump("G1_挂点与参数.json",dict(representatives=reps,units="mm, N, rad",board_material=profile["properties"],
            S="x=0、y=±a_l，板上面；z=-56 mm。孔、有限眼座与安装强度未证",
            I="x=0、y=±a_u、z=-12 mm。逻辑宿主明确，原F1没有此处可确认的承力面；条件性占位",
            CPE="两端反力仅经 S/I 闭合；净内部合力和合矩为0，整机外力不重计",
            analytical_positive_increment_bound_Nm_rad=12.,
            coefficient_evaluations=2*len(out),q_coverage_rad=[-math.pi/6,math.pi/6]))
    return reps

def prepare(old,hp,study,body,side):
    st=old.u.state(study.cfg,study.bd,side,body,0.)
    if st is None:return dict(stop="原闭环失败")
    reason=old.u.geom(st,side,0.)
    if max(abs(st["theta_deg"]-90).ravel())>10+1e-7:reason="球面倾转"
    if reason:return dict(stop=reason)
    assert np.max(abs(st["orientation"][:,:,2]-[0,0,1]))<1e-8
    _,hw=hp.augmented(st,study.spec)
    xyz=np.asarray(hw["CoM_world_m"]); floor=xyz.copy();floor[2]=0
    support=int(side=="R")
    q=st["angles"][:,0]*sig
    F=np.zeros((2,3));F[support,2]=147.15
    req=sig*np.einsum("li,li->l",st["axes"][:,0],np.cross(floor-st["base"][:,0],F))
    m=np.cross(floor-st["E"],F)
    sc=hp.rm.s
    gravity=hp.rm.n.gravity_axis(st,.18)+hw["extra_ankle_gravity_projection_Nm"]
    pres=-(gravity+np.einsum("lji,lji->lj",st["axes"],np.cross(floor-st["base"],F[:,None,:])))
    _,gg,gf,*_=sc.load_setup(st)
    leg=sc.map_components(st,F,m,gg,gf)[0].ravel()-hw["extra_power_Jacobian_Nm"]
    xy=(floor-st["stance"][support])@st["orientation"][support]
    edge=1000*min(xy[0]+.15,.03-xy[0],xy[1]+.05,.05-xy[1])
    # One-foot pressure cap bounds the possible first moment of the
    # 147.15 N distribution on the exact 80 kPa material grid.
    loc,ar=study.board
    col=loc[:,:2]
    directions=np.array([[1,0],[-1,0],[0,1],[0,-1]])
    limits=[]
    for d in directions:
        a=col@d
        idx=np.argsort(-a)
        cap=ar[idx]*80000
        takes=np.minimum(cap,np.maximum(147.15-(np.cumsum(cap)-cap),0))
        limits.append(takes@a[idx]/147.15-xy[:2]@d)
    cur=q[support];weak=q[1-support]
    # If mirror-angle mapping demands an increase at larger |q|, only
    # smooth upward change can help: both tension-law jumps go downward.
    same_increase=cur*req[support]>0 and abs(cur)>=abs(weak)
    gap=(max(0.,abs(req[support])-12.*(abs(cur)-abs(weak))) if same_increase else 0.)
    return dict(stop=None,q_rad=q,Q_required_Nm=req,pitch_Nm=pres[:,1],active_margin_deg=49-max(abs(st["motor_deg"]).ravel()),
                theta_margin_deg=10-max(abs(st["theta_deg"]-90).ravel()),
                leg_Nm=leg,cop_edge_mm=edge,pressure_extent_margin_mm=min(limits)*1000,
                sole_gap_mm=1000*st["pressure_lowest_m"],wheel_min_gap_mm=1000*np.min(st["wheel_gaps"]),
                leg_margin_Nm=11.16-max(abs(leg)),pitch_margin_Nm=16-max(abs(pres[:,1])),
                roll_one_sided_lower_gap_Nm=gap,CoM_world_m=xyz)

def margins(r):
    return min(r["cop_edge_mm"]-5,r["pressure_extent_margin_mm"],r["leg_margin_Nm"],r["pitch_margin_Nm"],
               r["active_margin_deg"],r["theta_margin_deg"])

def pose(seed,change):
    x=np.asarray(seed).copy()
    x[[0,1,5]]+=change[:3]
    r=R.from_euler("xyz",x[[2,3,4]]*[1,-1,1])
    r=R.from_rotvec(change[3:])*r
    x[[2,3,4]]=r.as_euler("xyz")*[1,-1,1]
    return x

def key(body,side):
    r=R.from_euler("xyz",body[[2,3,4]]*[1,-1,1]).as_quat()
    if r[-1]<0:r=-r
    return side,tuple(np.round(body[[0,1,5]]*1000,6)),tuple(np.round(r,10))

def screening(old,hp,study,reps):
    all_seen=set(); logs=[]; counts={}
    for source in "LR":
        raw=j(jm/f"D_C-{source}-balanced-2_路径与节点.json")
        seed=np.array(raw["proof"]["rows"][64]["pose"])
        local={}
        counts[source]=dict(calls=0,new_poses=0,formula_pose_calls=0,main_iterations=0)
        for i,(name,p) in enumerate(reps):
            # One bounded deterministic batch per class. Shared points between
            # classes reuse physical geometry, with full precision retained.
            add(book,dict(stage="initial",group=source,type=name,kind="预设位置批次",budget_delta=1))
            counts[source]["calls"]+=1
            probes=[np.zeros(6)]
            if i==0:
                probes.extend(v*scale for v in np.r_[np.eye(6),-np.eye(6)] for scale in (.125,.35))
            else:
                idx=np.arange(1,18)+18*(i-1)
                primes=np.array([2,3,5,7,11,13])
                def hal(n,b):
                    v=0.; f=1./b
                    while n:
                        n,r=divmod(int(n),int(b));v+=r*f;f/=b
                    return v
                probes.extend((np.array([hal(n,p) for p in primes])*2.-1.)*.30 for n in idx)
            for unit in probes:
                body=pose(seed,unit*bounds)
                for side,x in ((source,body),("R" if source=="L" else "L",body*old.m.BODY)):
                    k=key(x,side)
                    new=k not in local
                    previous_global=k in all_seen
                    if new:
                        if len(local)>=128:break
                        local[k]=prepare(old,hp,study,x,side)
                        all_seen.add(k)
                    r=local[k]
                    rec=dict(group=source,type=name,physical_support=side,body=x,delta_world_rotvec_and_xyz=unit*bounds,
                        repeated_local=not new,repeated_global=previous_global,**r)
                    if r["stop"] is None:
                        rec["known_margins_pass"]=margins(r)>=-1e-7
                        q=np.asarray(r["q_rad"])
                        sr=[spring(v,p) for v in q]
                        rec["Q_reference_springs_Nm"]=[v["Q_Nm"] for v in sr]
                        rec["Q_reference_max_gap_Nm"]=max(abs(np.asarray(rec["Q_reference_springs_Nm"])-r["Q_required_Nm"]))
                    logs.append(rec)
            add(O/"专项返回.jsonl",dict(stage="initial",group=source,type=name,status="完成限定批次",
                                         unique_physical_so_far=len(local),solver_inner_iterations=0))
        counts[source]["new_poses"]=len(local)
        counts[source]["formula_pose_calls"]=len(local)
    with (O/"G2_初筛姿态.jsonl").open("w",encoding="utf8") as file:
        for r in logs:file.write(json.dumps(r,ensure_ascii=False,default=clean)+"\n")
    dump("G2_初筛计数.json",dict(groups=counts,global_unique=len(all_seen),record_rows=len(logs)))
    for source in "LR":
        vals=[r for r in logs if r["group"]==source and r.get("known_margins_pass")]
        print(source,len(vals),"passes preliminary limits", min((r["roll_one_sided_lower_gap_Nm"] for r in vals),default=None),flush=True)
    return logs

def main():
    assert not book.exists()
    pins=pin()
    reps=covers()
    dump("G1_输入指纹与准入.json",dict(input=pins,new_solve_calls=0,comparison_level_entry=True))
    for method in ("linprog","minimize","least_squares","root","root_scalar","differential_evolution","milp","fsolve","brentq","bisect"):
        setattr(opt,method,block)
    sys.dont_write_bytecode=True;sys.path.insert(0,str(frozen))
    import frozen as F
    old=F.old; hp=old.hp
    remote=old.u.c.d
    el=remote.m.foot.Elastic(0.,0.,0.,0.)
    with patch.object(remote,"setup",return_value=((el,el),np.zeros(2))):
        st=F.source.C.study_from_source()
    with old.n.free_roll_model():
        screening(old,hp,st,reps)
if __name__=="__main__":main()

