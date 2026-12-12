"""Geometry, signed wrench transfer and per-package solver accounting."""
from collections import Counter
from dataclasses import dataclass
from datetime import datetime
from hashlib import sha256
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
BASE=HERE.parent
PRIOR=BASE/"第六轮_足踝力学需求反求"
QUEUE=BASE/"第六轮_任务书待联合审核"
TASK=QUEUE/"Paraxis_足踝机械拓扑有限筛选_正式任务书_v1.0_待三方审核.md"
APPROVAL=QUEUE/"Paraxis_足踝机械拓扑有限筛选_v1.0_三方签批记录.md"
sys.path.insert(0,str(PRIOR))
import ank_common as n
from ank_common import np,sparse,m,d,Rotation,linprog,free_roll_model
from ank_events import forward_state
from paraxis_round5_final import signed_wheel_distance

LIMITS = dict(fixed=650, path=900, wheel=750, mass=300, verify=200)
CASES=("C021_250_250","C022_300_300")
TOTAL=15.*9.81
CAP=11.16
TOL=5.e-5
SAMPLE_FRAMES=(0,4,8,12,16)
FIT_FRAME_NAMES=("level","unload_4","unload_8","unload_12","unload_16")
TIME=np.linspace(0.,2.,17)

@dataclass(frozen=True)
class Version:
    name:str
    basis:str
    topology:str
    pivot_fraction:float=0.
    shoe_x:float=0.
    shoe_z:float=0.
    adaptive_roll:bool=False
    engagement:float|None=None
    stop_deg:float|None=None
    part_masses_kg:tuple=(.11,.07,.06)
    # A link from a point fixed in the OC/OD radial output direction to
    # a bracket on the sole with terminal ball joints and a prismatic guide.
    @property
    def offset(self):
        return np.array([self.shoe_x,0.,self.shoe_z])


VERSIONS=(
    Version("A_CPE","CPE","offset14_C2",adaptive_roll=True,part_masses_kg=(.10,.045,.045)),
    Version("B1_OC","OC","offset14_C2",.80,-.034,.025,False,part_masses_kg=(.11,.075,.065)),
    Version("B2_OC","OC","offset14_C2",.68,-.061,.013,True,part_masses_kg=(.13,.090,.065)),
    Version("C1_OC","OC","offset14_C2",.80,.029,.025,False,-.022,-60.,(.12,.083,.116)),
    Version("C2_OC","OC","offset14_C2",.68,.044,.018,True,-.020,-65.,(.14,.096,.128)),
    Version("C3_OD","OD","offset14_C2",.78,.037,.022,True,-.025,-60.,(.13,.096,.123)),
)
BYNAME={v.name:v for v in VERSIONS}
P=("roll_bias_Nm","roll_k_Nm_rad","pitch_bias_Nm_or_preload_N","pitch_k_Nm_rad_or_N_m")
REG=1.e-6


def dump(file,obj):
    with (HERE/file).open("x",encoding="utf-8") as f:
        import json
        json.dump(obj,f,ensure_ascii=False,indent=2,default=n.jsval,allow_nan=False)
        f.write("\n")


def table(file,rows):
    import csv,json
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with (HERE/file).open("x",encoding="utf-8-sig",newline="") as f:
        wr=csv.DictWriter(f,fieldnames=keys)
        wr.writeheader()
        for r in rows:wr.writerow({k:json.dumps(v,ensure_ascii=False,default=n.jsval) if isinstance(v,(tuple,list,np.ndarray,dict))
                                   else v for k,v in r.items()})

def append(file,row):
    import json
    with (HERE/file).open("a",encoding="utf-8") as f:
        f.write(json.dumps(row,ensure_ascii=False,default=n.jsval,allow_nan=False)+"\n")


class Ledger:
    def __init__(self,package,run):
        self.package=package
        self.file=HERE/f"账_{package}_{run}.jsonl"
        if self.file.exists():raise FileExistsError(self.file)
        self.count=0
        subtotal=Counter(x["package"] for f in HERE.glob("账_*.jsonl") for x in n.readl(f))
        self.cap=min(LIMITS[package]-subtotal[package],2800-sum(subtotal.values()),24000-6458-sum(subtotal.values()))
        self.by_case=Counter()
    def run(self,category,label,fn,*args,**kw):
        if self.count>=self.cap or self.by_case[label.split("/")[0]]>=CASE_CAPS[self.package]:
            raise RuntimeError(f"{self.package} or {label.split('/')[0]} allowance")
        self.count+=1
        self.by_case[label.split("/")[0]]+=1
        st="exception"
        try:
            r=fn(*args,**kw)
            st=int(getattr(r,"status",0))
            return r
        finally:
            append(self.file.name,dict(call=self.count,package=self.package,label=label,method=category,status=st))
    def lp(self,label,mat,objective=None,seconds=8.):
        kw=dict(A_ub=mat["ub"],b_ub=mat["u"],A_eq=mat["eq"],b_eq=mat["b"],bounds=mat["bounds"],
                options=dict(time_limit=seconds,primal_feasibility_tolerance=1.e-8,dual_feasibility_tolerance=1.e-8))
        c=mat["obj"] if objective is None else objective
        r=self.run("HiGHS-IPM",label,linprog,c,method="highs-ipm",**kw)
        if r.status==4:r=self.run("HiGHS-DS",label,linprog,c,method="highs-ds",**kw)
        return r

CASE_CAPS=dict(fixed=100,path=380,wheel=235,mass=110,verify=100)

def registration():
    prior=n.read_json(PRIOR/"专题验收与追溯.json")
    assert prior["budget"]["total_R6"]==6458
    assert len(n.readl(PRIOR/"总调用合并.jsonl"))==1955
    assert n.digest(TASK)=="ae10981e8372852f7ed4086aff38eecb8580ca1f2443c173c7119e5eda67f331"
    inputs=[TASK,APPROVAL,PRIOR/"专题验收与追溯.json",PRIOR/"同角可行集交集.jsonl",
            PRIOR/"水平与俯仰站立联合可行集.jsonl",PRIOR/"卸载逐帧联合可行集.jsonl",
            PRIOR/"切换候选逐事件.jsonl",PRIOR/"抬脚摆动再落脚代表姿态.jsonl",
            PRIOR/"切换精确配载与收纳反力.jsonl",PRIOR/"C021收纳板轮净距代理.csv",
            PRIOR/"质量敏感性对照.csv",n.OLD/"R62A_路径逐节点原始.jsonl",
            n.OLD/"R62A_路径搜索实时摘要.jsonl",n.R62/"R6-2_详细候选输入.json",
            n.CAD/"E5_逐对净距最近点与交体.csv",n.CAD/"E5_原生本体扫掠.csv",
            PRIOR/"ank_common.py",n.R62/"r62_detailed.py",n.R62/"r62_model.py"]
    dump("执行登记与输入指纹.json",dict(
         recorded_at=datetime.now().astimezone().isoformat(timespec="seconds"),prior_bill=6458,limits=LIMITS,
         per_label_limits=CASE_CAPS,models=[v.__dict__ for v in VERSIONS],
         parameters=dict(order=P,roll_bounds=[[-4.,4.],[0.,24.]],local_pitch_bounds=[[-10.,12.],[0.,42.]],
                         axial_preload_N=[-230.,230.],axial_stiffness_N_per_m=[0.,5800.],
                         one_way_engagement_stiffness_N_per_m=[0.,5800.],
                         pinned_geometry=["OC","OD","CP","DP","PE","W","A","G1/G2 assembly and phase"]),
         inputs={str(p):n.digest(p) for p in inputs},deterministic=True,
         seed_order=["bounded convex combinations of archived wrench samples", "stored unload path with horizontal start",
                     "geometrically mapped longitudinal corrections near E1", "archived wheel snapshots with changing parked ankle angle"],
         mass="concept allowance only. Source 15 kg chassis budget at O+[0,0,75] mm; preserve motors 6.24 kg",
         init_script_fingerprints={p.name:n.digest(p) for p in HERE.glob("top_*.py")}))


def cam_case(case):
    cfg=n.book()[case]
    design,sc,feet=n.a.from_case(cfg)
    return design,sc,feet


def home_for(case,v,laws,neutral):
    design,sc,feet=cam_case(case)
    st=n.pose_state(design,sc,feet,[0,0,0,0,0,.8],v.topology,laws,neutral)
    return st


def anchor_geom(st,v,j):
    body=st["st"]
    origin=body["hip"][j]
    k=0 if v.basis=="OC" else 1
    A=origin+v.pivot_fraction*(body["xyz"][j,k]-origin)
    F=st["stance"][j]+st["orientation"][j]@v.offset
    offset=F-st["E"][j]
    delta=A-F
    length=np.linalg.norm(delta)
    u=delta/max(length,1e-12)
    JF=body["J"][j,3]+np.cross(body["AA"][j].T,offset).T
    JA=v.pivot_fraction*body["J"][j,k]
    relative=JA-JF
    D=st["axes"][j]@np.cross(F-st["base"][j],u).T
    lever=np.diag(D)
    return dict(A=A,F=F,length=float(length),unit=u,lever=lever,
                relative_jac=relative,ref_motor=body["dec"][j]@((-relative).T@u),
                reference_rate_per_q=u@relative)


def anchors_at_home(case,v,laws,neutral):
    st=home_for(case,v,laws,neutral)
    return np.array([anchor_geom(st,v,j)["length"] for j in range(2)]) if v.basis!="CPE" else np.zeros(2)


def parameter_bounds(v):
    roll=[(-4.,4.),(0.,24.)] if v.adaptive_roll else [(0.,0.),(0.,0.)]
    if v.basis=="CPE":return roll+[(-10.,12.),(0.,42.)]
    if v.engagement is None:return roll+[(-230.,230.),(0.,5800.)]
    return roll+[(0.,0.),(0.,5800.)]


def spring_map(st,v,lhome):
    coeff=np.zeros((6,8)); reaction=np.zeros((8,8)); spring=[]
    for j in range(2):
        a=st["angles"][j]
        start=4*j
        ix=3*j
        coeff[ix,start:start+2]=[1.,a[0]]
        if v.basis=="CPE":
            coeff[ix+1,start+2:start+4]=[1.,a[1]]
            spring.append(dict(state="local_two_axis",length_m=None))
            continue
        arm=anchor_geom(st,v,j)
        x=arm["length"]-lhome[j]
        if v.engagement is not None:
            signed=x-v.engagement
            gradient=np.array([0.,max(0.,signed)])
            active=signed>1e-7
        else:
            signed=x
            gradient=np.array([1.,signed])
            active=True
        coeff[ix:ix+3,start+2:start+4]=arm["lever"][:,None]*gradient
        reaction[start:start+4,start+2:start+4]=arm["ref_motor"][:,None]*gradient
        spring.append(dict(arm,active=bool(active),change=float(x),trigger_margin=float(signed),
                           state="in_contact" if active else "open",force_weights=gradient))
    return coeff,reaction,spring


def element_metrics(st,v,param,lhome):
    T,R,S=spring_map(st,v,lhome)
    axes=np.array(T@param).reshape(2,3)
    for j,x in enumerate(S):
        angles=st["angles"][j]
        coeff=param[j*4:j*4+4]
        energy=coeff[0]*angles[0]+.5*coeff[1]*angles[0]**2
        if "force_weights" in x:
            force=float(x["force_weights"]@coeff[2:])
            x["force_N"]=force
            x["foot_force_N"]=x["unit"]*force
            x["anchor_force_N"]=-x["foot_force_N"]
            x["minimum_pitch_lever_mm"]=1000.*abs(x["lever"][1])
            x["energy_J_relative"]=float(energy+coeff[2]*x["change"]+.5*coeff[3]*
                                        (x["trigger_margin"] if v.engagement is not None and
                                         x["trigger_margin"]>0. else x["change"] if v.engagement is None else 0.)**2)
            x["speed_constraint_row_rank"]=int(np.linalg.norm(x["reference_rate_per_q"])>1.e-8)
        else:
            x["energy_J_relative"]=float(energy+coeff[2]*angles[1]+.5*coeff[3]*angles[1]**2)
    return axes,R@param,S


def mass_model(st,v,total,method):
    masses=np.array(v.part_masses_kg)*2.
    # Components A: proximal/reference hardware, terminal bracket, guide or stop.
    # Nonzero mass is paid out of the chassis reserve at unchanged total weight.
    body=st["st"]; E=st["E"]
    center=body["hip"].mean(axis=0)+body["gg"]["world_R"][0]@n.BODY_CG
    stx=dict(st)
    raw=dict(body)
    raw["cg"]=body["cg"].copy()
    jac_add=np.zeros((2,3,4))
    velocities=[];install=[]
    split=masses/2.
    for j in range(2):
        if v.basis=="CPE":
            p0=E[j]-.04*n.chart_of(st)["rot"][j,:,0]
            j0=body["J"][j,3]+np.cross(body["AA"][j].T,p0-E[j]).T
            p1=st["stance"][j]+st["orientation"][j]@np.array([-.026,0.,.018])
            j1=body["J"][j,3]+np.cross(body["AA"][j].T,p1-E[j]).T
        else:
            arm=anchor_geom(st,v,j)
            p0=arm["A"]; p1=arm["F"]
            k=0 if v.basis=="OC" else 1
            j0=v.pivot_fraction*body["J"][j,k]
            j1=body["J"][j,3]+np.cross(body["AA"][j].T,p1-E[j]).T
        p2=(p0+p1)*.5 if v.engagement is None and v.basis!="CPE" else E[j]
        j2=(j0+j1)*.5 if v.engagement is None and v.basis!="CPE" else body["J"][j,3]
        pts=np.array([p0,p1,p2])
        raw["cg"]+=split@(pts-center)/15.
        jac_add[j]=split[0]*j0+split[1]*j1+split[2]*j2
        install.append(pts)
    raw["gravity"]=body["gravity"]-9.81*np.einsum("lij,lj->li",body["dec"],jac_add[:,2])
    stx["st"]=raw
    f=total/15. if method=="uniform" else 1.
    inertia=sum((np.dot(p-center,p-center)*np.eye(3)-np.outer(p-center,p-center))*w*f
                for pts in install for p,w in zip(pts,split))
    return stx,dict(component_mass_kg=split.tolist(),two_legs_extra_kg=float(masses.sum()),
                    component_cg_m=install,chassis_reference_m=center,
                    source="unweighed allowance for support/terminal/guide-stop; point-mass inertia about remaining body CG",
                    added_point_inertia_about_chassis_kgm2=inertia,
                    fixed_motor_kg=6.24 if method!="uniform" else 6.24*f,
                    deducted_original_chassis_kg=float(masses.sum()+(15.-total if method=="body_only" else 0.)))


def bracket_point(st,v):
    p=v.offset if v.basis!="CPE" else np.array([-.026,0.,.018])
    return st["stance"]+np.einsum("lij,j->li",st["orientation"],p)


def pressure_system(st,design,v,laws,mode,targets=(),total=15.,method="body_only",cap=CAP):
    staged,allowance=mass_model(st,v,total,method)
    sys=n.build(staged,design,mode,laws,reference="local_CPE",mass=total,method=method,cap=cap,targets=targets)
    if sys is None:return None,staged,allowance
    f=v.part_masses_kg[1]*(-9.81)*(total/15. if method=="uniform" else 1.)
    moment=np.cross(bracket_point(st,v)[:,None,:]-st["base"],[0.,0.,f])
    sys["q"]+=np.einsum("lij,lij->li",st["axes"],moment).ravel()
    return sys,staged,allowance


def bind_ankle(system,st,v,param,lhome,*,allow_ideal_stop=False):
    q,R,parts=element_metrics(st,v,param,lhome)
    it=(0,1,3,4)
    rows=system["qF"][list(it)]
    goals=-q.ravel()[list(it)]-system["q"][list(it)]
    off=8*system["point_count"]
    motor=system["gravity"]+R
    u=system["u"].copy()
    u[off:off+8]-=R
    u[off+8:off+16]+=R
    fixed=dict(system,u=u,gravity=motor)
    active=[False,False]
    for j in range(2):
        a=st["angles"][j,1]
        pl=2*j+1
        if allow_ideal_stop and v.stop_deg is not None:
            low=np.deg2rad(v.stop_deg)
            if a<low-1.e-6:
                return None,q,R,parts,active
            if abs(a-low)<=1.e-6:
                # Foot coordinate rotation is negative intrinsic angle here.
                # At a lower a bound the resisting physical pitch is negative.
                active[j]=True
                B=sparse.csr_matrix(rows[pl][None,:])
                fixed=dict(fixed,ub=sparse.vstack((fixed["ub"],-B),format="csr"),
                           u=np.r_[fixed["u"],-goals[pl]+.020])
    inds=[i for i in range(4) if not (i%2==1 and active[i//2])]
    fixed=n.epigraph(fixed,rows[inds],goals[inds],.020)
    return fixed,q,R,parts,active


def analyze(st,design,v,param,lhome,ledger,key,laws,*,mode=("E","E"),targets=(),objective=None,
            total=15.,method="body_only",cap=CAP,ideal_stop=False,force_target=None):
    sys,staged,mass_desc=pressure_system(st,design,v,laws,mode,targets,total,method,cap)
    if sys is None:return dict(status="pressure_geometry",mass=mass_desc),None
    if force_target is not None:
        side,role,value=force_target
        sys=n.epigraph(sys,sys["force"][side,role,2][None],[value])
    mat,Q,up,parts,active=bind_ankle(sys,staged,v,param,lhome,allow_ideal_stop=ideal_stop)
    if mat is None:return dict(status="outside_stop",mass=mass_desc,stop_active=active),None
    val=ledger.lp(key,mat,objective if objective is not None else mat["obj"])
    grounded=n.metrics(mat,val)
    note=dict(mass=mass_desc,mechanism_on_shoe_Nm=Q,motor_remote_reference_Nm=up,parts=parts,
              stop_active=active,mode=mode,angles_deg=np.rad2deg(staged["angles"]),
              origins_m=staged["base"],axes_world=staged["axes"])
    if val.success:
        transfer=np.array(grounded["required_transfer_Nm"])
        total_reaction=-transfer
        residual=total_reaction-Q
        note.update(roll_pitch_residual_Nm=residual[:,:2],
                    yaw_lock_Nm=residual[:,2],stop_torque_on_shoe_Nm=[residual[j,1] if act else None
                                                                        for j,act in enumerate(active)],
                    continuous_margin_Nm=CAP-grounded["peak_Nm"],
                    bearing_reaction_force_N=shoe_bearings(grounded,parts,total,method,v))
    return dict(note,**grounded),(mat,val)


def shoe_bearings(grounded,parts,total,method,v):
    contact=np.asarray(grounded["forces_N"])[:,0]
    fj=np.tile([0.,0.,-(.18+v.part_masses_kg[1])*9.81*(total/15. if method=="uniform" else 1.)],(2,1))
    for j,p in enumerate(parts):
        if "foot_force_N" in p:fj[j]+=p["foot_force_N"]
    return -(contact+fj)