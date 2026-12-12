"""Fixed-scope C021 geometry, centered mass model, and protected solver ledger."""
from pathlib import Path
from datetime import datetime
from contextlib import contextmanager
from functools import lru_cache
import sys
import json
import csv
from collections import Counter

HERE=Path(__file__).resolve().parent
BASE=HERE.parent
PR=BASE/"第六轮_腿部与足踝联合力矩可行域"
TASKS=BASE/"第六轮_任务书待联合审核"
TASK=TASKS/"Paraxis_中心化质量布局下的C021下部五杆有限几何对照_正式任务书_v1.0_待三方审核.md"
SIGN=TASKS/"Paraxis_中心化质量布局下的C021下部五杆有限几何对照_v1.0_三方签批记录.md"
CAD=BASE/"第五轮_实体与载荷联合"/"SolidWorks"/"P0_02_关节安装面与质量.json"
MOTOR=BASE.parents[2]/"关节电机手册.md"
sys.path.insert(0,str(PR))
import joint_core as j
from joint_fixed import compact_metrics
from joint_verify import compare_power
import numpy as np

s,n,m,d=j.s,j.n,j.m,j.d
KEYS=("OC","OD","DP","CP","PE")
BUDGET=dict(replay=100,geometry=600,centroid=180,compat=200,verify=120)
OLD=8297
CAP=11.16
TOTAL=147.15
MASS=15.
BODY_CG=np.array([0.,0.,.075])
FIXED_VARIANT_LIMITS=dict(geometry=46,centroid=60)
ZERO=tuple([0.]*6)
MIRROR=np.diag([1.,-1.,1.])
BODY_MIRROR=np.array([1.,-1.,-1.,1.,-1.,1.])
LABELS=("L","R")
MOTOR_PERM=np.array([5,4,7,6,1,0,3,2])
SOURCE_GEO=n.R62/"R6-2_详细候选输入.json"


def read(name):
    return n.read_json(HERE/name)


def dump(name,obj):
    with (HERE/name).open("x",encoding="utf8") as f:
        json.dump(obj,f,ensure_ascii=False,default=n.jsval,allow_nan=False,indent=2)
        f.write("\n")


def emit(name,obj):
    with (HERE/name).open("a",encoding="utf8") as f:
        f.write(json.dumps(obj,ensure_ascii=False,default=n.jsval,allow_nan=False)+"\n")


def tab(name,arr):
    fields=list(dict.fromkeys(k for x in arr for k in x))
    with (HERE/name).open("x",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields)
        w.writeheader()
        for r in arr:
            w.writerow({k:json.dumps(v,ensure_ascii=False,allow_nan=False,default=n.jsval)
               if isinstance(v,(dict,tuple,list,np.ndarray)) else v for k,v in r.items()})


def calls():
    return [dict(source=p.name,**x) for p in sorted(HERE.glob("调用_*.jsonl"),key=lambda q:(q.stat().st_ctime_ns,q.name))
               for x in n.readl(p)]


class Ledger:
    def __init__(self,block,run):
        self.block=block
        self.name=f"调用_{block}_{run}.jsonl"
        if (HERE/self.name).exists():raise FileExistsError(self.name)
        prev=calls()
        self.limit=min(BUDGET[block]-sum(x["package"]==block for x in prev),1200-len(prev),24000-OLD-len(prev))
        self.variant=Counter(x["variant"] for x in prev if x["package"]==block)
        self.selected=None
        self.count=0

    @contextmanager
    def in_variant(self,key):
        before=self.selected;self.selected=key
        try:yield
        finally:self.selected=before

    def run(self,category,key,fun,*args,**kwargs):
        if self.count>=self.limit or (self.block in FIXED_VARIANT_LIMITS and self.variant[self.selected]>=FIXED_VARIANT_LIMITS[self.block]):
            raise RuntimeError(f"Approved calls exhausted {self.block}/{self.selected}")
        self.count+=1
        self.variant[self.selected]+=1
        status="exception";nit=None
        try:
            y=fun(*args,**kwargs)
            status=int(y.status);nit=getattr(y,"nit",None)
            return y
        finally:
            emit(self.name,dict(call=self.count,package=self.block,variant=self.selected,method=category,
                status=status,iterations=nit,key=key,timestamp=datetime.now().astimezone().isoformat(timespec="seconds")))

    def lp(self,key,sys,obj=None,method="highs-ipm"):
        return self.run(method,key,j.linprog,sys["obj"] if obj is None else obj,
                  A_ub=sys["ub"],b_ub=sys["u"],A_eq=sys["eq"],b_eq=sys["b"],bounds=sys["bounds"],method=method,
                  options=dict(primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9,time_limit=8.))


def get_original():
    return next(x for x in n.read_json(SOURCE_GEO)["new"] if x["id"]=="C021")


def geometry_cfg(key,mods):
    q=get_original()
    oc,od,ce,dp,portion,r,w,a,ar,az=q["params"]
    dims=np.array([oc,od,dp,ce*portion,ce*(1.-portion)])
    for k,v in mods.items():
        dims[KEYS.index(k)]*=1.+v
    oc,od,dp,cp,pe=dims
    new=dict(q,params=[oc,od,cp+pe,dp,cp/(cp+pe),r,w,a,ar,az])
    return dict(id=key,modifications=mods,independent_mm=dict(zip(KEYS,dims)),source_record=new)


def build(config):
    rr=config["source_record"]
    sc=m.scenario(rr,.25,active=50.,theta=10.,height=.8)
    return m.make_design(rr),sc,m.lat.anchors(sc)


def map_motors():
    source=n.read_json(CAD)
    rt=np.asarray(source["math_to_cad"])
    origin=np.asarray(source["coordinate_frame"]["O_mm"])
    assert np.max(abs(rt.T@rt-np.eye(3)))<1e-12 and np.linalg.det(rt)>0.
    parts=source["mass_properties"]["parts"]
    result=[]
    for k in range(1,5):
        id=f"M{k}"; row=parts[id]
        tr=np.asarray(row["transform_CAD_standing"])
        R=tr[:9].reshape(3,3).T
        assert np.max(abs(R.T@R-np.eye(3)))<1e-10 and abs(tr[12]-1.)<1e-12
        center=R@np.asarray(row["center_mm"])+1000.*tr[9:12]
        local=(center-origin)@rt
        f=next(x for x in source["joints"] if x["leg"]=="L" and x["point_role"]==id)
        face=np.asarray(f["point_mm"])
        along=R[:,0]
        dist=(center-face)@along
        assert abs(abs(dist)-20.)<1e-5 and np.linalg.norm(center-face-dist*along)<1e-6
        for side in (0,1):
            O=np.array([0.,-125.+250.*side,0.])
            rel=local if side==0 else MIRROR@local
            result.append(dict(instance=f"{LABELS[side]}.{id}",module=id,body_assignment="chassis fixed motor housing",
                source_component=row["component_file"],source_geometry_SHA256=next((u["sha256"] for u in source["sources_and_hashes"]
                      if Path(u["path"]).name==Path(row["component_file"]).name),None),part_center_mm=row["center_mm"],
                solidworks_to_assembly_rotation=R,solidworks_to_assembly_translation_mm=tr[9:12]*1000.,
                cad_world_center_mm=center,cad_face_center_mm=face,signed_face_center_to_geometry_center_mm=dist,
                output_axis_cad=along,cad_to_math_rotation=rt.T,relative_to_O_mm=rel,math_body_center_mm=O+rel,
                O_math_body_mm=O,mounted_by_mirroring=bool(side),mass_kg=.780,cad_occupancy_mass_kg=row["mass_kg"]))
    result.sort(key=lambda x:x["instance"])
    xyz=np.asarray([r["math_body_center_mm"] for r in result])
    assert np.linalg.norm(xyz[:4]@MIRROR-xyz[4:],axis=1).max()<1e-8
    assert np.linalg.norm(xyz.mean(axis=0))<1e-8
    return result


def case_setup(cfg):
    des,sc,feet=build(cfg)
    law,q0=d.setup()
    return des,sc,feet,law,q0


@lru_cache(maxsize=1)
def motor_table():
    return read("CAD电机中心映射.json")["motors"]


def mass_config(st,des,placement=ZERO,layout="center",motor_db=None):
    v=st["st"]; rot=v["gg"]["world_R"][0]; hip=v["hip"]; o=hip.mean(axis=0)
    local=np.asarray(placement,float)/1000.
    if motor_db is None:motor_db=motor_table()
    centers,weights=m.m.link_mass_points(des,v["xyz"],hip)
    centers[:,4]=st["stance"]+np.einsum("lij,j->li",st["orientation"],n.FOOT_CG)
    left=15.-6.24-float(weights.sum())
    body_centers=np.array([BODY_CG+local[:3],BODY_CG+local[3:]])
    mass=np.array([.650,left-.650]) if layout=="center" else np.array([0.,left])
    mat=body_centers@rot.T+o
    motor_xyz=np.array([r["math_body_center_mm"] for r in motor_db],float)/1000. if layout=="center" else np.repeat(
                         [[0.,-.125,0.],[0.,.125,0.]],4,axis=0)
    motor_world=motor_xyz@rot.T+o
    assert left>.650 and abs(motor_xyz[:,1].mean())<1e-10 and np.max(abs(body_centers[:,1]))<1e-10
    total_vec=np.einsum("ik,ikj->j",weights,centers)+.780*motor_world.sum(axis=0)+mass@mat
    cg=total_vec/15.
    rows=[]
    for i,side in enumerate(LABELS):
        for k,name in enumerate(("OC","OD","CPE","DP","足板","主轮","辅助轮")):
            rows.append(dict(part=side+"_"+name,mass_kg=weights[i,k],CoM_world_m=centers[i,k],
                            basis="rod equivalent, wheel center or archived actual sole-local CG"))
    for mm,xyz in zip(motor_db,motor_world):
        rows.append(dict(part=mm["instance"],mass_kg=.780,CoM_world_m=xyz,basis="CAD center" if layout=="center" else "hip lump"))
    rows.extend([dict(part=tag,mass_kg=float(kg),CoM_world_m=xyz,basis="chassis budget; fixed body coordinates")
                for tag,kg,xyz in zip(("battery","remaining_chassis"),mass,mat)])
    lb=sum(x["mass_kg"] for x in rows)
    assert abs(lb-15.)<1e-10
    body_only=np.r_[motor_xyz[:,1],body_centers[:,1]]
    return dict(layout=layout,cg_m=cg,first_moment_kgm=total_vec,total_kg=lb,remaining_chassis_kg=mass[1],
                battery_kg=mass[0],nonbattery_original_chassis_kg=left-.650,
                chassis_redistribution_kg=4.508684694215912-left,
                parts=rows,rod_weights_both_kg=weights[:,:4].sum(axis=0),
                placement_relative_mm=placement,fixed_body_com_y_m=float(np.r_[np.full(8,.780),mass]@body_only/(6.24+sum(mass))),
                label="battery estimated 6S1P 5300 mAh; 650 g fixed at 0/0/75 mm; fixed masses add no leg-joint gravity"
                )


def centered_state(st,des,placement=ZERO,layout="center"):
    if st is None:return None
    md=mass_config(st,des,placement,layout)
    st=dict(st,st=dict(st["st"],cg=md["cg_m"]))
    st["mass_definition"]=md
    return st


def pose_at(cfg,des,sc,feet,law,neutral,x,side="R",lift=.0,placement=ZERO,layout="center"):
    mask=feet.copy()
    mask[0 if side=="R" else 1,2]+=lift
    st=s.pose(des,sc,mask,x,law,neutral)
    return centered_state(st,des,placement,layout)


def assess(ledger,key,st,des,law,side="R",lift=0.,zero=False,cap=CAP,min_initial=False,objective="peak",
           basis="highs-ipm",certificate=False,use_legacy=False):
    if st is None:return dict(status="closure",accepted=False)
    check=s.strict(st if side=="R" else dict(st,pressure_lowest_m=st["pressure_lowest_m"][::-1]),airborne_left=lift>0.)
    mark=n.frame_data(st)
    if check:return dict(status=check,accepted=False,geometry=mark)
    unloading=0 if side=="R" else 1
    mode=("","E") if side=="R" and zero else ("E","") if zero else ("E","E")
    sys=n.build(st,des,mode,law,reference="local_CPE",mass=15.,method="body_only",cap=cap)
    if sys is None:return dict(status="empty_pressure_grid",accepted=False,geometry=mark)
    if min_initial:
        f=sys["force"][:,0,2]
        sys=dict(sys,ub=j.sparse.vstack([sys["ub"],-j.sparse.csr_matrix(f)],format="csr"),u=np.r_[sys["u"],-5.,-5.])
    c=None
    if objective=="left":
        c=sys["force"][unloading,0,2].copy()
        c[-1]=1e-6
    trial=ledger.lp(key,sys,c,method=basis)
    if not trial.success:return dict(status=int(trial.status),accepted=False,geometry=mark,solver_message=trial.message)
    out=s.detailed(st,sys,trial.x,certificate=certificate)
    zero_N=max(abs(out["foot_load_N"][unloading]))
    acceptance=(s.is_valid(out,False,cap) and (not zero or zero_N<=1e-5))
    return dict(out,accepted=bool(acceptance),support=side,unload_normal_N=float(out["foot_load_N"][unloading,2]),
           margins=s.margins(out,dict(state=st),cap),geometry=mark,mass_model=st.get("mass_definition"),
           use_legacy=use_legacy)


def register():
    cur=n.read_json(PR/"验收与追溯.json")
    assert cur["total_R6"]==OLD and len(n.readl(PR/"合并调用账.jsonl"))==803
    assert n.digest(TASK)=="e3810cd9a4a3d5048f9845e2a6df341a69e3e08ca6bd8a0dab7eeb08eb49f4f5"
    assert "三方批准" in SIGN.read_text(encoding="utf-8-sig")
    src=map_motors()
    dump("CAD电机中心映射.json",dict(source=CAD,model="four CAD geometric centers replicated by geometric reflection",motors=src))
    tab("CAD八关节重心坐标.csv",src)
    cfg=[geometry_cfg("C021",{})]+[geometry_cfg(k+sg,{k:val}) for k in KEYS
                                            for sg,val in (("-",-.03),("+",.03))]
    files=[TASK,SIGN,CAD,MOTOR,SOURCE_GEO,PR/"验收与追溯.json",PR/"合并调用账.jsonl",
         PR/"独立复核与关口.json",PR/"joint_core.py",
         s.HERE/"输入回归与E0验收.json",s.HERE/"关口I与独立复核_审计后.json",s.HERE/"single_core.py",
         s.HERE/"single_pressure.py",s.HERE/"single_replay.py",Path(m.__file__),Path(m.geo.__file__),
         Path(m.m.__file__),Path(d.__file__),Path(n.__file__),Path(m.ankle.__file__)]
    prior=j.archive()
    r={k:dict(pose=prior[k]["pose"],lift=prior[k].get("lift_m",0.),source="审计后关口记录") for k in prior}
    r["air_refined"]=dict(pose=next(t["selection"]["pose"] for t in n.read_json(PR/"独立复核与关口.json")["checks"]
                    if t.get("selection",{}).get("id")=="R2_0"),lift=.005,source="联合力矩专项 R2_0")
    dump("执行登记与输入指纹.json",dict(
       timestamp=datetime.now().astimezone().isoformat(timespec="seconds"),input_hashes={z.as_posix():n.digest(z) for z in files},
       previous_calls=OLD,limits=BUDGET,per_variant=FIXED_VARIANT_LIMITS,configurations=cfg,
       seeds=r,mirrored_left_body_signs=BODY_MIRROR,phase=True,omega_bounds=s.BOUNDS,
       first_round_order=["E0","ground_fixed","partial_fixed","air_fixed","ground_local","partial_local","air_local"],
       geometry_count_preapproved=11,combination_cap=2,outer_iters=dict(ground=48,partial=52,air=48,centroid=32),
       solver_limits=dict(geometry_per_side=22,closure_m=5e-5,force_N=1e-5,moment_Nm=1e-6),
       geometric_normal="original signed CAD-calibrated lower 5R branch",
       selection="Stage A must pass; after full matched single-factor trials, preregister up to two combinations before calls.",
       wheel_rotation="fixed CPE ratios, signed calibrated leg normal, rigid split A, W center",
       assumptions=["0.780 kg each complete upper motor per approved scope; hardware flange accounting remains as previous",
         "manual quotes older 1.3–1.6 kg module context separately; weighted masses as requested",
         "centered battery 0.650 kg; remaining mass unchanged in position; fixed masses ride the chassis"]))

