"""Joint leg and ankle bounded workspace study. SI internally; local CPE reaction."""
import sys
from pathlib import Path

HERE=Path(__file__).resolve().parent
BASE=HERE.parent
PRE=BASE/"第六轮_单足承载理论可行域"
sys.path.insert(0,str(PRE))
import single_core as s
import single_pressure as p
from single_replay import fd_balance
from single_verify import mass_items
from collections import Counter
from datetime import datetime
from scipy.optimize import linprog, minimize, lsq_linear
import csv
import json
import numpy as np
from scipy import sparse

n,m,d=s.n,s.m,s.d
TASKS=BASE/"第六轮_任务书待联合审核"
TASK=TASKS/"Paraxis_腿部与足踝联合力矩可行域专项_正式任务书_v1.0_待三方审核.md"
SIGN=TASKS/"Paraxis_腿部与足踝联合力矩可行域专项_v1.0_三方签批记录.md"
PREVIOUS=7494
CAPS=(11.16,12.,13.,14.)
ROLLS=(0.,2.,5.,None)
PITCH=(0.,8.,12.,16.,21.,None)
BOUNDS=dict(replay=120,scan=650,mass=260,concept=270,path=300,verify=200)
TRACK=s.IDS[0]
TOL=s.TOL
STUDY_SKIPS="Operating bounds are mathematical; no hardware certification."
MOTOR_NAMES=s.AXES
SIGNS=np.array([[1.,1.],[-1.,1.]])
STANCE_ROLL_PITCH=np.array([0.,np.deg2rad(-4.171440177717108)])
COM_P0=np.array([0.,0.,.075])


def dump(filename,obj):
    with (HERE/filename).open("x",encoding="utf-8") as f:
        json.dump(obj,f,ensure_ascii=False,indent=2,default=n.jsval,allow_nan=False)
        f.write("\n")


def append(filename,obj):
    with (HERE/filename).open("a",encoding="utf-8") as f:
        f.write(json.dumps(obj,ensure_ascii=False,default=n.jsval,allow_nan=False)+"\n")


def write_csv(filename,items):
    keys=list(dict.fromkeys(k for x in items for k in x))
    with (HERE/filename).open("x",encoding="utf-8-sig",newline="") as file:
        wr=csv.DictWriter(file,fieldnames=keys)
        wr.writeheader()
        for x in items:
            wr.writerow({k:json.dumps(y,ensure_ascii=False,default=n.jsval,allow_nan=False)
                         if isinstance(y,(dict,list,tuple,np.ndarray)) else y for k,y in x.items()})


def read(name):
    return n.read_json(HERE/name)


def logs():
    return [dict(source=z.name,**r) for z in sorted(HERE.glob("调用_*.jsonl"),key=lambda x:(x.stat().st_ctime_ns,x.name))
            for r in n.readl(z)]


class Ledger:
    def __init__(self,package,label):
        self.package=package
        self.log=f"调用_{package}_{label}.jsonl"
        if (HERE/self.log).exists():raise FileExistsError(self.log)
        self.count=0
        arc=logs()
        self.limit=min(BOUNDS[package]-sum(row["package"]==package for row in arc),
                       1800-len(arc),24000-PREVIOUS-len(arc))
    def run(self,category,key,fun,*args,**kwargs):
        if self.count>=self.limit:
            raise RuntimeError("Authorized solver package exhausted: "+self.package)
        self.count+=1
        code="exception"
        nit=None
        try:
            val=fun(*args,**kwargs)
            code=int(val.status)
            nit=getattr(val,"nit",None)
            return val
        finally:
            append(self.log,dict(call=self.count,package=self.package,key=key,solver=category,status=code,iterations=nit,
                                 timestamp=datetime.now().astimezone().isoformat(timespec="seconds")))
    def lp(self,key,mat,obj=None,method="highs-ipm"):
        return self.run(method,key,linprog,mat["obj"] if obj is None else obj,
                       A_ub=mat["ub"],b_ub=mat["u"],A_eq=mat["eq"],b_eq=mat["b"],
                       bounds=mat["bounds"],method=method,options={
                           "time_limit":8.,"primal_feasibility_tolerance":1e-9,"dual_feasibility_tolerance":1e-9})


def archive():
    start=n.read_json(PRE/"输入回归与E0验收.json")["standing"][0]
    endpoints=n.read_json(PRE/"关口I与独立复核_审计后.json")["results"]
    return {"E0":start, **{r["witness"]:r for r in endpoints if r["case_id"]==TRACK}}


# Per-side budget assumptions: actuator housing/drive output, transmission,
# elastic element, bracket, hardware. Position is the world-mapped attachment.
CONCEPTS=(
    dict(id="P1",kind="passive",active=(False,False),cap=(None,None),variant=1,parts=(0.,0.,.08,.09,.03)),
    dict(id="P2",kind="passive",active=(False,False),cap=(None,None),variant=2,parts=(0.,0.,.11,.11,.04)),
    dict(id="AP1",kind="active_pitch",active=(False,True),cap=(None,16.),variant=1,parts=(.24,.11,.04,.12,.04)),
    dict(id="AP2",kind="active_pitch",active=(False,True),cap=(None,21.),variant=2,parts=(.31,.14,.05,.13,.04)),
    dict(id="AR1",kind="active_roll",active=(True,False),cap=(2.,None),variant=1,parts=(.16,.06,.08,.11,.04)),
    dict(id="AR2",kind="active_roll",active=(True,False),cap=(5.,None),variant=2,parts=(.22,.08,.10,.12,.04)),
    dict(id="AA1",kind="dual_active",active=(True,True),cap=(2.,16.),variant=1,parts=(.38,.14,0.,.15,.05)),
    dict(id="AA2",kind="dual_active",active=(True,True),cap=(5.,21.),variant=2,parts=(.48,.17,0.,.17,.05)),
)


def register():
    previous=n.read_json(PRE/"验收与追溯.json")
    assert previous["calls"]["cumulative"]==PREVIOUS
    assert len(n.readl(PRE/"合并调用账.jsonl"))==241
    assert n.digest(TASK)=="4112c177f500351146f35eae25951644f68ea70a4e399ece3569f4dc4cf40f11"
    assert "三方签批齐备" in SIGN.read_text(encoding="utf-8-sig")
    a=archive(); b2,c2,_,_=s.archived()
    proposed=[
        ("R0","touchdown_ideal",a["ground"]["pose"],0.,(None,21.),(None,16.)),
        ("R1","unload_11p16",a["partial"]["pose"],0.,(2.,21.),(2.,16.)),
        ("R2","raised_ideal",a["air"]["pose"],.005,(None,21.),(None,16.)),
        ("R3","B2_reaction_archive",b2,0.,(None,None),(2.,21.)),
        ("R4","C2_reaction_archive_with_back_shift",np.asarray(c2)+[-.06,.033,.02,.035,-.02,.04],0.,(0.,21.),(5.,16.)),
        ("R5","touchdown_perturbation_lower_forward_yaw",np.asarray(a["ground"]["pose"])+[.023,-.012,.06,-.015,.056,-.030],0.,(None,12.),(2.,16.)),
        ("R6","touchdown_perturbation_other_roll",np.asarray(a["ground"]["pose"])+[-.015,.025,-.08,.08,.06,-.015],0.,(5.,21.),(5.,12.)),
        ("R7","raised_perturbation_lateral",np.asarray(a["air"]["pose"])+[.04,-.018,.02,-.04,.055,-.02],.005,(0.,21.),(2.,16.))]
    files=[TASK,SIGN,PRE/"验收与追溯.json",PRE/"合并调用账.jsonl",
           PRE/"关口I与独立复核_审计后.json",PRE/"关口I与独立复核.json",
           PRE/"初值迭代审计.json",PRE/"输入回归与E0验收.json",
           PRE/"single_core.py",PRE/"single_pressure.py",PRE/"single_replay.py",PRE/"single_verify.py",
           BASE/"第六轮_足踝力学需求反求"/"踝轴与坐标字典.json",
           BASE/"第六轮_R6-1基线回归"/"R6-1_统一验收配置.json",
           BASE/"第六轮_足踝机械拓扑有限筛选"/"六概念固定筛选.json",
           n.R62/"R6-2_详细候选输入.json"]
    reg=dict(timestamp=datetime.now().astimezone().isoformat(timespec="seconds"),baseline_R6=PREVIOUS,
             digests={z.as_posix():n.digest(z) for z in files},bounds=BOUNDS,
             fixed_mass_kg=15.,fixed_foot_track_mm=250.,active_deg=50.,theta_half_deg=10.,
             primary_hold_Nm=11.16,model="local CPE, exclusive E contacts; E1 may use positive left gap",
             variables=s.BOUNDS,branch="same lower and spherical assembly; nearest archived locked-yaw root",
             singular_limits=[s.TRANSMISSION_SINE,s.UPPER_SVD],
             limit_per_seed=120,max_seeds=8,
             fixed_order=["reference E0 and audits","ideal leg caps","Pitch-only","Roll-only","paired caps","bounded posture corrections","mass runs","concepts","independent verification"],
             scan=dict(leg=CAPS,roll=ROLLS,pitch=PITCH,postures=["E0","ground","air","partial"],
                       lower_mass="five fixed capacity pairs across four leg caps and two posture refinements per mass"),
             search=[dict(seed=id,source=src,start=np.clip(x,s.BOUNDS[:,0],s.BOUNDS[:,1]),left_raise_m=l,
                          ankle_pairs=[a1,a2],phase_max_iterations=[56,64]) for id,src,x,l,a1,a2 in proposed],
             concept_models=CONCEPTS,concept_interface="local CPE and sole; static continuous capacity hypotheses, no specified source",
             concept_mirror_axis_sign=SIGNS, path_only_if="same 15kg model with E0 plus independently verified E1 at all eight axes <= 11.16")
    dump("执行登记与输入指纹.json",reg)


def plan_state():
    des,scene,feet=s.case(TRACK)
    law,zero=d.setup()
    return des,scene,feet,law,zero


def shape_world(st):
    v=st["st"]
    return v["xyz"],v["gg"]["world_R"][0]


def add_hardware(st,des,spec,total):
    if spec is None:
        return st,None
    names=("actuator","transmission","elastic_element","support","fasteners")
    mass=np.asarray(spec["parts"])
    xyz,rot=shape_world(st)
    v=st["st"]
    cg_s=st["stance"]
    ori=st["orientation"]
    arm=np.asarray([[-.033,0.,.010],[-.018,0.,.012],[-.007,0.,.014],
                    [-.035,0.,.018],[-.022,0.,.014]])
    # Housings and both bracket reactions stay on the CPE side.
    local=np.einsum("lij,kj->lki",ori,arm)
    pts=cg_s[:,None]+local
    shoe_frac=np.array([0.,.50,.45,.15,.25])
    foot_wt=float(mass@shoe_frac)
    foot_pts=(mass*shoe_frac)@pts
    op=foot_pts/max(foot_wt,1.e-16)
    center=v["hip"].mean(axis=0)+rot@COM_P0
    new=dict(st)
    vv=dict(v)
    vv["cg"]=v["cg"]+np.einsum("k,lkj->j",mass,pts-center)/15.
    new["st"]=vv
    wj=v["J"][:,3,None].transpose(0,1,2,3)+np.cross(v["AA"].transpose(0,2,1)[:,None,:],(pts-st["E"][:,None])[:,:,None,:]).transpose(0,1,3,2)
    qg=-s.G*np.einsum("k,lki->li",mass,wj[:,:,2,:])
    vv["gravity"]=v["gravity"]+np.einsum("lij,lj->li",v["dec"],qg)
    fg=np.array([0.,0.,-foot_wt*s.G])
    extra_axis=np.einsum("lki,lki->lk",st["axes"],np.cross(op[:,None]-st["base"],fg))
    chassis=mass_items(st,des,total,"body_only")["chassis_remainder_kg"]-2*mass.sum()
    assert chassis>0.
    return new,dict(shaft_local="CPE to sole across offset axis; housing on CPE",
                    added_sole_gravity_N=fg,added_gravity_axis_Nm=extra_axis,sole_extra_cg_m=op,
                    each_side_kg=mass.sum(),combined_kg=2*mass.sum(),remaining_body_kg=chassis,
                    component_mass_kg=dict(zip(names,spec["parts"])),cg_components_m=pts,
                    compensated_chassis_cg_world_m=center,
                    I_about_chassis_proxy_kg_m2=sum(w*((u@u)*np.eye(3)-np.outer(u,u))
                        for pt in pts for w,u in zip(mass,pt-center)),
                    mass_evidence="unmeasured engineering allowance, compensated from residual nominal chassis budget")


def contact(st,des,law,cap,total,zero,mode="body_only",concept=None,min_initial=False):
    target,hw=add_hardware(st,des,concept,total)
    sys=n.build(target,des,("","E") if zero else ("E","E"),law,reference="local_CPE",mass=total,method=mode,cap=cap)
    if min_initial:
        assert not zero
        sys=n.epigraph(sys,sys["force"][:,0,2],[5.,5.],142.15)
        sys["u"][-2:]=[-5.,-5.]
    off=-sys["q"]
    if hw is not None:off=off-hw["added_gravity_axis_Nm"].ravel()
    return sys,-sys["qF"],off,target,hw


def constrain(sys,mat,shift,abs_limits=(None,None),passive=None):
    y=[];b=[]
    for idx in range(4):
        i=(0,1,3,4)[idx]; k=idx%2
        side=idx//2
        act=abs_limits[k]
        if passive is not None and passive["torque"][side][k] is not None:
            c=passive["torque"][side][k]
            y.extend([mat[i],-mat[i]]); b.extend([c+.02-shift[i],-c+.02+shift[i]])
        elif act is not None:
            y.extend([mat[i],-mat[i]]); b.extend([act-shift[i],act+shift[i]])
    if not y:return sys
    return dict(sys,ub=sparse.vstack([sys["ub"],sparse.csr_matrix(y)],format="csr"),u=np.r_[sys["u"],b])


def fit_pressure(ledger,label,st,des,law,*,cap=11.16,total=15.,zero=False,mode="body_only",abs_limits=(None,None),
                 objective="peak",concept=None,passive=None,min_initial=False,basis="highs-ipm",certificate=False):
    err=s.strict(st,airborne_left=bool(st is not None and st["pressure_lowest_m"][0]>TOL))
    if err:return dict(status=err,accepted=False)
    original,ax,shift,state,hw=contact(st,des,law,cap,total,zero,mode,concept,min_initial)
    sys=constrain(original,ax,shift,abs_limits,passive)
    cost=None
    if isinstance(objective,str) and objective=="left":
        cost=sys["force"][0,0,2].copy();cost[-1]=1e-6
    elif not isinstance(objective,str):
        cost=np.asarray(objective)@ax
    fit=ledger.lp(label,sys,cost,method=basis)
    if not fit.success:
        return dict(status=int(fit.status),accepted=False,solver_message=fit.message,
                    geometry=n.frame_data(st),hardware=hw)
    val=s.detailed(state,sys,fit.x,total,mode,certificate)
    if hw:
        foot_add=hw["added_sole_gravity_N"]
        foot_old=np.asarray(val["foot_on_CPE_force_at_E_N"])
        add_m=np.cross(hw["sole_extra_cg_m"]-st["E"],foot_add)
        val["foot_on_CPE_force_at_E_N"]=foot_old+foot_add
        val["CPE_on_foot_force_N"]=-val["foot_on_CPE_force_at_E_N"]
        val["foot_on_CPE_moment_at_E_Nm"]+=add_m
        val["foot_gravity_axis_moment_Nm"]+=hw["added_gravity_axis_Nm"]
    torque=(ax@fit.x+shift).reshape(2,3)
    val["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"]=torque
    val["reaction_on_CPE_at_axes_Nm"]=-torque
    val["foot_axis_balance_error_Nm"]=float(abs(torque+val["foot_ground_axis_moment_Nm"]+val["foot_gravity_axis_moment_Nm"]).max())
    geom=n.frame_data(st)
    margin=s.margins(val,dict(state=st),cap)
    err0=np.max(abs(np.asarray(val["foot_load_N"][0]))) if zero else 0.
    active=float(abs(torque[:,:2]).max())
    passive_error=np.array([[0. if passive is None or passive["torque"][i][j] is None
             else torque[i,j]-passive["torque"][i][j] for j in (0,1)] for i in (0,1)])
    good=s.is_valid(val,zero,cap) and err0<=1.e-5
    return dict(val,geometry=geom,margins=margin,hardware=hw,accepted=bool(good),
                roll_abs_required_Nm=float(abs(torque[:,0]).max()),pitch_abs_required_Nm=float(abs(torque[:,1]).max()),
                maximum_holding_axis_Nm=active,official_over_Nm=max(0.,val["peak_Nm"]-11.16),
                passive_residual_Nm=passive_error)


def prepared(archive_row,des,scene,feet,law,neutral):
    foot=feet.copy();foot[0,2]+=archive_row.get("lift_m",0.)
    return s.pose(des,scene,foot,archive_row["pose"],law,neutral)

