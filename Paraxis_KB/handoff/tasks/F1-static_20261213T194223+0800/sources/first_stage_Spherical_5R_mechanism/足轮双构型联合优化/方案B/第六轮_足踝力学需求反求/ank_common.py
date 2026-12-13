"""Common interfaces and verified inverse contact/ankle polytope."""
from collections import Counter
from datetime import datetime
from hashlib import sha256
import csv
import json
from pathlib import Path
import sys
from contextlib import contextmanager

import numpy as np
from scipy import sparse
from scipy.optimize import linprog, least_squares, root_scalar
from scipy.spatial.transform import Rotation

HERE=Path(__file__).resolve().parent
BASE=HERE.parent
OLD=BASE/"第六轮_R6-2A单足卸载"
R62=BASE/"第六轮_R6-2有界分级筛选"
E=BASE/"第五轮_阶段E整机工作空间"
B=BASE/"第五轮_阶段B数学与实体准备"
CAD=E/"SolidWorks_第三轮实体边界"
TASK=BASE/"第六轮_任务书待联合审核"/"Paraxis_足踝力学需求反求专题_正式任务书_v1.0_待三方审核.md"
sys.path.insert(0,str(OLD))
import r62a_common as a
from r62a_common import m,d,TOPO,free_roll_model,pose_state,strict_geometry
import paraxis_stage_d_common as historical394

LIMITS=dict(E0=180,unload=900,air=300,wheel=720,intersection=330,mass=300,verify=270)
CASES=("C021_250_250","C022_300_300","H4008_400_400","N0372_400_400")
LABELS=("L_Roll","L_Pitch","L_Yaw","R_Roll","R_Pitch","R_Yaw")
PRIMARY="C021_250_250"
T0=15.*9.81
G=9.81
CAP=11.16
EDGE=.005
ROLL_BAND=.020
QCONT=(0,1,3,4)
BODY_CG=np.array([0.,0.,.075])
FOOT_CG=np.array([-.025,0.,-.025])
WF=np.array([0.,0.,-.18*9.81])


def read_json(p):
    return json.loads(p.read_text(encoding="utf-8-sig"))

def read_csv(p):
    with p.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))

def jsval(x):
    if isinstance(x,(np.ndarray,np.generic)): return x.tolist()
    if isinstance(x,Path): return x.as_posix()
    raise TypeError(type(x).__name__)

def dump(file,obj):
    with (HERE/file).open("x",encoding="utf-8") as f:
        json.dump(obj,f,ensure_ascii=False,indent=2,default=jsval,allow_nan=False)
        f.write("\n")

def tab(file,rows):
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with (HERE/file).open("x",encoding="utf-8-sig",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=keys)
        writer.writeheader()
        for r in rows:
            writer.writerow({k:json.dumps(x,ensure_ascii=False,default=jsval,allow_nan=False)
                             if isinstance(x,(tuple,list,dict,np.ndarray)) else x for k,x in r.items()})

def stream(file,obj):
    with (HERE/file).open("a",encoding="utf-8") as f:
        f.write(json.dumps(obj,ensure_ascii=False,default=jsval,allow_nan=False)+"\n")

def readl(p):
    return [json.loads(s) for s in p.read_text(encoding="utf-8-sig").splitlines() if s.strip()] if p.exists() else []

def digest(p):
    return sha256(p.read_bytes()).hexdigest()

def time_stamp():
    return datetime.now().astimezone().isoformat(timespec="seconds")

def budgets():
    return [(x,readl(x)) for x in sorted(HERE.glob("调用_*.jsonl"))]


class Ledger:
    def __init__(self,package,run):
        self.file=HERE/f"调用_{package}_{run}.jsonl"
        if self.file.exists():
            raise FileExistsError(self.file)
        parts=Counter(x["package"] for _,rs in budgets() for x in rs)
        self.previous=parts
        self.count=0
        self.limit=min(LIMITS[package]-parts[package],3000-sum(parts.values()),24000-4503-sum(parts.values()))
        self.package=package

    def run(self,category,identifier,fn,*args,**kwargs):
        if self.count>=self.limit:
            raise RuntimeError(f"Budget for {self.package} exhausted")
        self.count+=1
        status="exception"
        try:
            result=fn(*args,**kwargs)
            status=getattr(result,"status",0 if getattr(result,"converged",True) else 1)
            return result
        finally:
            stream(self.file,dict(call=self.count,package=self.package,method=category,case=identifier,status=status))

    def lp(self,id,sys,c=None,*,seconds=9):
        if c is None: c=sys["obj"]
        args=dict(A_ub=sys["ub"],b_ub=sys["u"],A_eq=sys["eq"],b_eq=sys["b"],
                  bounds=sys["bounds"],method="highs-ipm",
                  options=dict(time_limit=seconds,primal_feasibility_tolerance=1e-8,dual_feasibility_tolerance=1e-8))
        result=self.run("HiGHS_IPM",id,linprog,c,**args)
        if result.status==4:
            args["method"]="highs-ds"
            result=self.run("HiGHS_DS",id,linprog,c,**args)
        return result


def book():
    return {k:v for k,v in a.sources().items() if k in CASES}


def chart_of(st,body_pitch=None):
    st0=st["st"]
    xyz=st0["xyz"]
    normal=st0["gg"]["norm"][0]
    vx=xyz[:,3]-xyz[:,0]
    vx/=np.linalg.norm(vx,axis=1)[:,None]
    vy=-normal
    R=np.stack((vx,vy,np.cross(vx,vy)),axis=-1)
    return dict(xyz=xyz,hip=st0["hip"],j=st0["J"],rot=R,
                angle=st0["angle"],angular=st0["AA"],pitch=st["body"][3] if body_pitch is None else body_pitch)


def frame_data(st):
    return dict(d.sample_metrics(st),ankle_origins_m=st["base"],ankle_axes_world=st["axes"],
                angles_deg=np.rad2deg(st["angles"]))


def archived_fixed_axes(design,sc,q,origin,R,pitch,orient,top,laws,neutral):
    # FK for the archived leg branch or the analytical wheel end; ankles
    # are closed from the actual axis offset of their own topology below.
    v=m.world_state(design,sc,q,np.asarray(origin),R)
    if v is None:
        return None
    chart0=chart_of(dict(st=v,body=[*origin[:2],0.,pitch,0.,origin[2]]),pitch)
    frame=chart0["rot"]
    angles=d.joint_angles(frame,orient)
    ank=m.ankle.OPTIONS[1 if top==TOPO[0] else 4]
    axes0,bases0,delta=m.ankle.axes_and_offset(angles,ank)
    sole=v["xyz"][:,3]-np.einsum("lij,lj->li",orient,delta)
    axes=np.einsum("lij,lkj->lki",orient,axes0)
    base=sole[:,None]+np.einsum("lij,lkj->lki",orient,bases0)
    # world_state lumped each foot at E, rather than at a nominal offset.
    arms=sole+np.einsum("lij,j->li",orient,FOOT_CG)-v["xyz"][:,3]
    v["cg"]+=(.18/15.)*arms.sum(axis=0)
    tyre,aux=m.wheel_contacts(v,design)
    gaps=np.array([[min(tyre[j][:,2]),min(aux[j][:,2])] for j in range(2)])
    samples=np.array([(d.CORNERS@orient[j].T+sole[j])[:,2].min() for j in range(2)])
    st=dict(st=v,angles=angles,base=base,axes=axes,stance=sole,orientation=orient,
            E=v["xyz"][:,3],motor_deg=np.rad2deg(v["phase"]),theta_deg=np.rad2deg(q[:,:,1]),
            wheel_gaps=gaps,pressure_lowest_m=samples,closure_m=0.,
            body=np.r_[origin[:2],0.,pitch,0.,origin[2]],
            theta_phi=np.rad2deg(q[:,:,::-1]).tolist(),stand_W_DP_mm=None,projected_other_mm=None)
    chart=chart_of(st)
    refs,_=m.foot.reference(chart,laws)
    spring=np.array([[-cfg, -law.stiffness*(angles[j,1]+m.ankle.STAND_PITCH[j]-law.rest-(refs[j]-neutral[j]))]
                     for j,(law,cfg) in enumerate(zip(laws,np.zeros(2)))])
    axis_g=gravity_axis(st,.18)
    st["goal"]=spring-axis_g[:,:2]
    return st


def gravity_axis(st,foot_mass):
    cg=st["stance"]+np.einsum("lij,j->li",st["orientation"],FOOT_CG)
    arms=cg[:,None,:]-st["base"]
    moments=np.cross(arms,[0.,0.,-foot_mass*G])
    return np.einsum("lij,lij->li",st["axes"],moments)


def mass_config(st,method,total):
    v=st["st"]
    f=total/15. if method=="uniform" else 1.
    remaining=15.-6.24-2.*(.52*np.linalg.norm(v["xyz"][0,0]-v["hip"][0])+
        .52*np.linalg.norm(v["xyz"][0,1]-v["hip"][0])+
        .40*np.linalg.norm(v["xyz"][0,3]-v["xyz"][0,0])+
        .48*np.linalg.norm(v["xyz"][0,2]-v["xyz"][0,1])+1.41)
    worldCG=v["hip"].mean(axis=0)+v["gg"]["world_R"][0]@BODY_CG
    cm=v["cg"] if method=="uniform" else (15.*v["cg"]-(15.-total)*worldCG)/total
    return f,cm,remaining,worldCG


def build(st,design,mode,laws,*,targets=(),reference="C2_remote",mass=15.,method="uniform",cap=CAP):
    ratio,cm,chassis,cbody=mass_config(st,method,mass)
    v=dict(st["st"],cg=cm,gravity=st["st"]["gravity"]*ratio)
    # Fixed-leg generalized derivative: contact mapping already carries the
    # direct local moment delivered at E, so it appears once in B*T.
    fcm=st["stance"]+np.einsum("lij,j->li",st["orientation"],FOOT_CG)
    F=np.array([0.,0.,-.18*ratio*G])
    added=np.concatenate([v["dec"][j]@(v["AA"][j].T@np.cross(fcm[j]-st["E"][j],F)) for j in range(2)])
    qg=gravity_axis(st,.18*ratio).ravel()
    system=m.contact_system(v,design,mode,st["stance"],st["orientation"],
                            full=True,cap=cap,targets=targets,motor_extra=added)
    if system is None: return None
    L=len(system["obj"])
    mapping=np.zeros((6,L))
    for i,(leg,role,_,point,_) in enumerate(system["points"]):
        if role!=0: continue
        for ax in range(3):
            mapping[leg*3+ax,3*i:3*i+3]=st["axes"][leg,ax]@m.cross_matrix(point-st["base"][leg,ax])
    m0=system["motor"].copy()
    grav0=system["gravity"].copy()
    A=np.zeros((8,6))
    _,jac=m.foot.reference(chart_of(st),laws)
    for j in range(2):
        if reference=="C2_remote":
            A[j*4:j*4+4,3*j+1]=-v["dec"][j]@jac[j]
        elif reference!="local_CPE":
            raise ValueError(reference)
    m0+=A@mapping
    grav0+=A@qg
    n=8*system["point_count"]
    one=system["obj"]
    T=sparse.csr_matrix(np.vstack((m0-one,-m0-one)))
    neweq=system["b"].copy(); neweq[2]=mass*G
    system.update(ub=sparse.vstack((system["ub"][:n],T,system["ub"][n+16:]),format="csr"),
                  u=np.r_[system["u"][:n],-grav0,grav0,system["u"][n+16:]],b=neweq,
                  motor=m0,gravity=grav0,q=qg,qF=mapping,reaction=A,cm=cm,mass=mass,
                  chassis_nominal_kg=chassis,chassis_cg_world=cbody,reference=reference)
    return system


def epigraph(sys,quantity,rhs,tol=0.):
    mat=sparse.csr_matrix(np.asarray(quantity))
    if tol==0.:
        return dict(sys,eq=np.vstack((sys["eq"],mat.toarray())),b=np.r_[sys["b"],rhs])
    return dict(sys,ub=sparse.vstack((sys["ub"],mat,-mat),format="csr"),
                u=np.r_[sys["u"],np.asarray(rhs)+tol,-np.asarray(rhs)+tol])


def demanded_law(st,laws):
    historic=np.asarray(st["goal"])+gravity_axis(st,.18)[:,:2]
    return historic.ravel()


def fit_legacy(sys,st,laws):
    return epigraph(sys,sys["qF"][list(QCONT)],demanded_law(st,laws)-sys["q"][list(QCONT)],ROLL_BAND)


def metrics(sys,result):
    if not result.success:
        return dict(status=int(result.status),message=str(result.message))
    v=result.x
    phase=m.result_metrics(sys,v)
    q=sys["q"]+sys["qF"]@v
    phase.update(status=0,required_transfer_Nm=q.reshape(2,3),shoe_gravity_axis_Nm=sys["q"].reshape(2,3),
                 contact_axis_Nm=(sys["qF"]@v).reshape(2,3),physical_torque_on_foot_Nm=-q.reshape(2,3),
                 reaction_motor_Nm=sys["reaction"]@q,cg_m=sys["cm"])
    # Carry a compact sparse pressure certificate with actual point IDs.
    cloud=np.array(v[:-1]).reshape(-1,3)
    residual=np.max(np.abs(sys["eq"]@v-sys["b"]))
    phase["total_equality_max_abs"]=float(residual)
    phase["constraint_max_violation"]=float(max(0.,np.max(sys["ub"]@v-sys["u"])))
    phase["loaded_cell_count"]=int(np.sum(cloud[:,2]>1e-7))
    return phase


def support(sys,ledger,key,dirs,*,sparse_witness=False):
    values=[]
    for label,vec0 in dirs:
        vec=np.asarray(vec0)
        fit=ledger.lp(f"{key}/{label}",sys,-vec@sys["qF"])
        if fit.success:
            info=metrics(sys,fit)
            info["projection_Nm"]=float(vec @ info["required_transfer_Nm"].ravel())
            if sparse_witness:
                columns=fit.x[:-1].reshape(-1,3)
                nz=np.where(np.linalg.norm(columns,axis=1)>1e-8)[0]
                info["sparse_pressure_certificate"]=[
                    [int(i),int(sys["points"][i][0]),int(sys["points"][i][1]),
                     np.asarray(sys["points"][i][3]),columns[i]] for i in nz]
                info["torque_epigraph_Nm"]=float(fit.x[-1])
        else:
            info=dict(status=int(fit.status),message=str(fit.message))
        values.append(dict(direction=label,coordinate=np.asarray(vec),**info))
    return values


def axis_dirs(axes=range(6)):
    E=np.eye(6)
    return [(f"{LABELS[i]}{name}",s*E[i]) for i in axes for name,s in (("_max",1.),("_min",-1.))]


def known_pose(row,case,top,laws,neutral):
    des,sc,feet=a.from_case(case)
    body=json.loads(row["body_pose"]) if isinstance(row["body_pose"],str) else row["body_pose"]
    st=pose_state(des,sc,feet,body,top,laws,neutral)
    return des,sc,feet,st


def select_archive():
    summary=readl(OLD/"R62A_路径搜索实时摘要.jsonl")
    trace=readl(OLD/"R62A_路径逐节点原始.jsonl")
    chosen={}
    for case in CASES:
        for top in TOPO:
            r=min((s for s in summary if (s["case_id"],s["topology"])==(case,top) and s.get("terminal_left_N") is not None),
                key=lambda s:s["terminal_left_N"])
            rows=sorted([x for x in trace if (x["case_id"],x["topology"],x["path_id"])==(case,top,r["path_id"])],
                        key=lambda x:x["step"])
            assert len(rows)==17 and all(x["joined"] for x in rows)
            chosen[case,top]=(r,rows)
    return chosen