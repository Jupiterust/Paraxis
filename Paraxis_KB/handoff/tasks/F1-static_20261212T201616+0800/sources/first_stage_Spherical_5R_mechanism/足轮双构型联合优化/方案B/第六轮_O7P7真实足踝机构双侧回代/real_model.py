"""Definitions for the approved mirrored ankle concepts and the gravity model."""
import sys
from pathlib import Path
import os
import re
from zipfile import ZipFile
from collections import Counter
from itertools import product

os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
os.environ.setdefault("OMP_NUM_THREADS","1")
import numpy as np
from scipy.spatial.transform import Rotation
from scipy import sparse
from scipy.optimize import linprog

HERE=Path(__file__).resolve().parent
BASE=HERE.parent
PRE=BASE/"第六轮_O7P7双侧单足连续卸载"
HIST=BASE/"第六轮_腿部与足踝联合力矩可行域"
TAIL=BASE/"第六轮_OC_PE收尾扩展与足踝最低力矩"
TASKS=BASE/"第六轮_任务书待联合审核"
TASK=TASKS/"Paraxis_O7P7真实足踝机构双侧路径回代筛选专项_正式任务书_v1.0_待三方签批.md"
SIGN=TASKS/"Paraxis_O7P7真实足踝机构双侧路径回代筛选专项_v1.0_三方签批记录.md"
sys.path.insert(0,str(PRE))
import unload_model as u
from unload_diagnostics import final_paths,effective
from unload_path import branch_ok, fixed_anchors
from unload_verify import exact_interpolation, check_given
n,c,s,D=u.n,u.c,u.s,u.D
CAP,PITCH,TOTAL,CELLS,NGRID=u.CAP,u.PITCH,u.TOTAL,u.CELLS,u.NGRID
SIDES=u.SIDES
CG=np.array([0.,0.,.075])
VOLUME=80.
ROLL_BAND=.020
SIGN_AX=np.array([[1.,1.],[-1.,1.]])
SIGN3=np.array([[1.,1.,1.],[-1.,1.,-1.]])
MIRROR_WORLD=np.array([1.,-1.,1.])
OLD=10181
BUDGET=dict(replay=100,fixed=300,path=400,review=200)
PART_HOSTS=("sole","carrier","CPE")
RESET=["existing sole 0.180 kg retained","existing ankle bearing hardware has no separate mass item",
       "all new entries counted as additive; remove identical net mass from remaining chassis at (0,0,75) mm"]
FAM={"P1":"A","P2":"A","AP1":"B","AP2-CAM":"B","AA1":"C","AA2":"C"}


def read(p):
    return n.read_json(p if isinstance(p,Path) else HERE/p)


def dump(name,obj):
    n.dump(HERE/name,obj)


def emit(name,obj):
    n.stream(HERE/name,obj)


def log_rows():
    for file in sorted(HERE.glob("调用_*.jsonl")):
        for row in n.readl(file):
            yield dict(file=file.name,**row)


class Ledger:
    def __init__(self,package,label):
        self.file=HERE/f"调用_{package}_{label}.jsonl"
        self.ret=HERE/f"返回_{package}_{label}.jsonl"
        if self.file.exists():
            raise FileExistsError(self.file)
        sofar=list(log_rows())
        self.count=0
        self.package=package
        self.limit=min(BUDGET[package]-sum(q["package"]==package for q in sofar),1000-len(sofar),24000-OLD-len(sofar))

    def run(self,solver,label,fn,*args,**kwargs):
        if self.count>=self.limit:
            raise RuntimeError(f"budget stop {self.package}: {self.count}/{self.limit}")
        self.count+=1
        start=dict(package=self.package,call=self.count,method=solver,case=label,at=n.time_stamp())
        n.stream(self.file,start)
        result=None
        try:
            result=fn(*args,**kwargs)
            return result
        finally:
            n.stream(self.ret,dict(start,status=int(result.status) if result is not None else "exception",
                                   iterations=getattr(result,"nit",None)))

    def lp(self,label,mat,method="highs-ipm",seconds=18.):
        return self.run(method,label,linprog,mat["obj"],A_ub=mat["ub"],b_ub=mat["u"],A_eq=mat["eq"],b_eq=mat["b"],
                        bounds=mat["bounds"],method=method,options=dict(time_limit=seconds,
                        primal_feasibility_tolerance=1.e-9,dual_feasibility_tolerance=1.e-9))


def entries():
    """Per-leg mass allowances. Locations and bounding sizes are concept inputs."""
    def part(nm,mass,host,mm,radius,assembly):
        return dict(part=nm,kg=mass,host=host,offset_mm=mm,sphere_proxy_mm=radius,membership=assembly,
                    mass_evidence="concept estimate",cg_evidence="concept mounting center",packaging_evidence="proxy sphere assumption")
    txt=[
        ("P1",(),.08,.09,.03),
        ("P2",(),.11,.11,.04),
        ("AP1",(("Pitch",.24,.11),),.04,.12,.04),
        ("AP2-CAM",(("Pitch",.31,.14),),.05,.13,.04),
        ("AA1",(("Roll",.14,.052),("Pitch",.24,.088)),0.,.15,.05),
        ("AA2",(("Roll",.17,.055),("Pitch",.31,.115)),0.,.17,.05)]
    matrix={}
    for id,act,e,b,h in txt:
        ps=[]
        for ax,drive,red in act:
            # At each axis the housing is on its upstream side.
            host="carrier" if ax=="Roll" else "CPE"
            radius=25. if ax=="Roll" and drive<.16 else 30. if ax=="Roll" else 34. if drive<.28 else 39.
            ps.append(part(ax+"_motor_stator_rotor",drive,host,[0.,0.,8.],radius,"drive housing/reaction bracket"))
            ps.append(part(ax+"_reduction_housing",red*.70,host,[0.,0.,1.],radius*.80,"reducer stator"))
            ps.append(part(ax+"_driven_flange",red*.30,"sole" if ax=="Roll" else "carrier",
                           [0.,0.,-2.],radius*.55,"reducer output flange"))
        if e:
            p=e if act else .56*e
            ps.append(part("Roll_spring_or_cam",p*.5,"carrier",[0.,0.,8.],22.,"CPE/sole local Roll transmission link"))
            ps.append(part("Roll_follower_or_anchor",p*.5,"sole",[0.,0.,8.],17.,"Roll local attachment"))
            if not act:
                r=e-p
                ps.append(part("Pitch_torsion_spring",r*.65,"CPE",[0.,0.,10.],22.,"Pitch local end on CPE"))
                ps.append(part("Pitch_spring_anchor",r*.35,"carrier",[0.,0.,5.],18.,"Pitch local end on carrier"))
        ps.extend([part("CPE_seat_and_axis_bearings",b*.50,"CPE",[0.,0.,8.],26.,"axis bearing seats"),
                   part("Roll_Pitch_carrier_bearings",b*.30,"carrier",[0.,0.,5.],23.,"intermediate cradle"),
                   part("sole_side_seat",b*.20,"sole",[0.,0.,7.],25.,"foot/axis carrier"),
                   part("Yaw_key_and_stops",h*.45,"CPE",[0.,0.,2.],16.,"locked intrinsic Yaw and mechanical stops"),
                   part("encoders_wires_fasteners",h*.55,"carrier",[0.,0.,8.],15.,"instrumentation/fastener allowance")])
        matrix[id]=ps
    return matrix


def actuator(axes,id):
    assumed=dict(AP1=(0.,16.),**{"AP2-CAM":(0.,21.)},AA1=(2.,16.),AA2=(5.,21.))
    possible=assumed.get(id,(0.,0.))
    cfg=[]
    for i,act in enumerate(axes):
        if not act:
            cfg.append(None)
            continue
        q=possible[i]
        ratio=(15. if q<=2. else 20.) if i==0 else (25. if q<=16. else 30.)
        cfg.append(dict(cap_Nm=[-q,q],axis=["Roll","Pitch"][i],reduction=ratio,
                        static_assumed_efficiency=.80,static_efficiency_sensitivity=[.70,.85],
                        driving_efficiency_assumption=.80,backdriving_efficiency_assumption=.70,
                        positive_continuous_motor_Nm_required=q/(ratio*.8),
                        negative_continuous_motor_Nm_required=-q/(ratio*.8),
                        power_and_thermal="unknown; require stationary holding and simultaneous channels at final mount; only s path",
                        source="historical output capacity hypothesis; ratio and efficiencies are concept assumptions",
                        peak_or_stall_Nm=None,continuous_speed_rpm=None,actual_output_Nm=None,
                        current_limit_A=None,thermal_limit=None,physical_evidence="unknown"))
    return cfg


def masses(st, spec, *, position_shift_mm=None, scale=1.):
    center=st["mass_definition"]
    points=np.asarray(st["base"])
    orient=st["orientation"]
    roll=Rotation.from_euler("x",np.asarray(st["angles"])[:,0]).as_matrix()
    R=np.stack([orient,orient@roll,n.chart_of(st)["rot"]],axis=0)
    X=np.stack([st["stance"],points[:,1],st["E"]],axis=0)
    components=[]
    f_all=np.zeros((2,3))
    M_E=np.zeros((2,3))
    local_g=np.zeros((2,3))
    local_mass=np.zeros((2,3))
    mx=np.zeros(3)
    correction=np.zeros((2,4))
    body_rot=st["st"]["gg"]["world_R"][0]
    body_origin=st["st"]["hip"].mean(axis=0)
    chassis=body_origin+body_rot@CG
    extra=0.
    for part in spec["parts"]:
        host=PART_HOSTS.index(part["host"])
        pos=np.asarray(part["offset_mm"],float)
        if position_shift_mm is not None:
            pos=pos+np.asarray(position_shift_mm)
        if abs(pos[1])>0.:
            local=np.vstack([pos,pos*MIRROR_WORLD])
        else:
            local=np.tile(pos,(2,1))
        xyz=X[host]+np.einsum("lij,lj->li",R[host],local)/1000.
        kg=part["kg"]*scale
        f=np.tile([0.,0.,-9.81*kg],(2,1))
        m=np.cross(xyz-st["E"],f)
        local_g[:,host:]=local_g[:,host:]+np.einsum("lij,lij->li",st["axes"][:,host:],
                np.cross(xyz[:,None,:]-points,f[:,None,:])[:,host:]) if host<2 else local_g[:,host:]
        if host<2:
            local_mass[:,host:]+=kg
        f_all+=f
        M_E+=m
        mx+=kg*xyz.sum(axis=0)
        extra+=2.*kg
        components.append(dict(**part, world_CG_m=xyz, used_kg_per_side=kg, mass_host_index=host))
    v=st["st"]
    correction[:]=np.einsum("lij,lj->li",v["dec"],np.einsum("lki,lk->li",v["J"][:,3],f_all)
                            +np.einsum("lki,lk->li",v["AA"],M_E))
    first=15.*np.asarray(center["cg_m"])+mx-extra*chassis
    rest=center["remaining_chassis_kg"]-extra
    if rest<0.:
        first+=(-rest)*chassis
    total=15.+max(0.,-rest)
    return dict(parts=components,additional_per_side_kg=extra/2.,net_both_kg=extra,
                total_kg=total,nominal_remaining_before_kg=center["remaining_chassis_kg"],
                remaining_after_kg=rest,reduced_fixed_body_world_com_m=chassis,
                first_moment_kgm=first,CoM_world_m=first/total,
                extra_at_E_force_N=f_all,extra_at_E_couple_Nm=M_E,
                extra_power_Jacobian_Nm=correction.ravel(),extra_ankle_gravity_projection_Nm=local_g,
                local_axis_distal_added_mass_kg=local_mass,achieved_15kg=rest>=-1.e-9)


def local_state(st,spec,update=None):
    hw=masses(st,spec,**(update or {}))
    return dict(st,st=dict(st["st"], cg=hw["CoM_world_m"])),hw


def unique_wrench(st,hw,k):
    cm=np.asarray(hw["CoM_world_m"])
    p=np.r_[cm[:2],0.]
    F=np.zeros((2,3))
    F[k,2]=9.81*hw["total_kg"]
    mom=np.cross(p-st["E"],F)
    cg,g,gf,*_=s.load_setup(st)
    torque,*_=s.map_components(st,F,mom,g,gf)
    direct=-(n.gravity_axis(st,.18)+hw["extra_ankle_gravity_projection_Nm"]
         +np.einsum("lij,lij->li",st["axes"],np.cross(p-st["base"],F[:,None,:])))
    return torque.ravel()-hw["extra_power_Jacobian_Nm"],direct,F


def register(routes):
    sha=n.digest(TASK)
    assert sha=="02ace8e928c35cbfda7eec5cb8169499b4e46e83dfb5c0b23c4445dcb9f0a7b2"
    sign=SIGN.read_text(encoding="utf-8-sig")
    assert sha.upper() in sign and "三方签批齐备" in sign
    m=read(PRE/"结项文件_SHA256.json")
    prior_hash=n.digest(PRE/"结项文件_SHA256.json")
    stated=re.findall(r"[0-9a-f]{60,70}", (PRE/"专项联合结项归档记录.md").read_text(encoding="utf-8-sig"))[0]
    with ZipFile(PRE.with_suffix(".zip")) as archive:
        zipped=archive.read("结项文件_SHA256.json")
        assert zipped==(PRE/"结项文件_SHA256.json").read_bytes()
        assert all(archive.read(name)==(PRE/name).read_bytes() for name in m)
    archive_hashes=dict(stated_in_note=stated,actual_manifest=prior_hash,
                        package_identical_to_live=True,matching_underlying_files=len(m),statement_differs=stated!=prior_hash)
    assert all(n.digest(PRE/f)==v for f,v in m.items())
    a=read(PRE/"路径验收与约束审计.json")
    assert a["cumulative"]==OLD and len(n.readl(PRE/"求解总账含中断及复跑.jsonl"))==142
    hist=read(HIST/"镜像被动轴参数.json")
    params=[hist["classic_paired_projection"],[x["x"] for x in hist["calibrated_details"]]]
    p=entries()
    specs=[]
    for i,key in enumerate(FAM):
        axes=(FAM[key]=="C",FAM[key] in "BC")
        coefficients=np.asarray(params[i%2])
        obj=dict(id=key,family=FAM[key],parts=p[key],actives=axes,drive=actuator(axes,key),
            passive_coeff_B_K=coefficients.tolist(),ankle_kinematics="14 mm XYZ intrinsic Roll first, Pitch second, Yaw locked",
            reference_angle_rad=hist["reference_intrinsic_rad"],signed_transform=SIGN3,
            pivots=dict(Roll="sole+R_s*[0,0,14]mm",Pitch="sole+R_s*(z-Rx*z)",Yaw="same origin as Pitch",
                       relative_geometry="Roll leaf pair sole→intermediate, Pitch pair intermediate→CPE, keyed Yaw at CPE interface"),
            capacity_surface="32 sided conservative polygon inside ellipsoid for both active axes per ankle; four channels require simultaneous supply and heat removal",
            range_deg=[30.,110.],passive_capacity_Nm=[2.5,18.],
            scope="conditional mechanical hypothesis; no supplier or bench rating or CAD authority",
            structural_interface="axial/radial bearing, shaft and stops provisional, internal wrench computed, allowable hardware strength unknown",
            stop_state="foot mode pinned continuous engagement. No verified wheel release, re-index or latch",
            mass_replacements=RESET,
            historical_seed="AP2" if key=="AP2-CAM" else key)
        if key=="AP2-CAM":
            # Dimension the mechanism from the previously archived single-foot
            # equilibrium with its own component masses. No path solve is used.
            cfg,bundle=u.setup()
            z=routes["R"]["C"][-1]
            a=u.state(cfg,bundle,"R",z["pose"])
            st,hardware=local_state(a,obj)
            _,req,_=unique_wrench(st,hardware,1)
            q=SIGN_AX[1,0]*a["angles"][1,0]
            tgt=SIGN_AX[1,0]*req[1,0]
            d0=.020
            width=.170
            x=np.clip((q-d0)/width,0.,1.)
            k=.05
            obj["cam"]=dict(d0_rad=d0,width_rad=width,return_k_Nm_rad=k,
                           amplitude_Nm=float((tgt-k*q)/(3.*x*x-2.*x*x*x)),
                           peak_reference_config="R1 C33 32 archived, updated CG and part gravity, algebraic equilibrium",
                           aperture_component="preloaded compression spring, roller/cam on intermediate-yoke/sole path",
                           spring_k_N_m=2500.,preload_N=110.,equivalent_precompression_m=.044,
                           spring_travel_interval_m=[.035,.053],design_abs_effective_lever_mm=20.,
                           proof="shape derived from potential; follower contact and negative tangent stiffness under supported loads need physical validation")
        specs.append(obj)
    sources=[TASK,SIGN,PRE.with_suffix(".zip"),PRE/"结项文件_SHA256.json",PRE/"专项联合结项归档记录.md",
        PRE/"路径验收与约束审计.json",PRE/"路径阶段和复现索引.json", PRE/"镜像轴序独立复核及最近角配对.json",
        PRE/"双侧逐帧足踝与载荷.csv",HIST/"镜像被动轴参数.json",HIST/"四类足踝概念矩阵.csv",
        TAIL/"800与450兼容及O4P3收纳对照.csv",TAIL/"450毫米端点及收纳.jsonl",
        *[Path(t.__file__) for t in (u,c,n,s,D,D.ankle)]]
    dump("项目签批_冻结候选与运行登记.json",dict(task=TASK,auth=SIGN,approved_sha=sha,prior=OLD,budgets=BUDGET,
        previous_manifest_entries=len(m),archive_hash_crosscheck=archive_hashes,sources={f.as_posix():n.digest(f) for f in sources},
        candidates=specs,initial_opportunity=dict(replay=20,fixed_each=44,fixed_shared=20,
          path_first_each_side_max=25,path_nominal_limit=300,one_candidate_local_max=90,review_primary=100,
          review_secondary=80,wheel_critical_reserve=20),
        nodes=dict(preflight="E0, B4, B8, B12, actuator-near B15, B16 contact zero, lift 0 edge, lift 1 and 8 by side",
                   leg_axes_reference="limits and sign from O7P7 archived passes",matching_cop="fixed relative foot contact"),
        local_reselection=dict(eligible_count=1,source="same nearby archived and preceding passing pose; mirror as seed only",
           method="bounded staged continuation, two matched starts per side, at most 45 iterations per start",
           trust_position_m=[.015,.020,.025],trust_euler_rad=[.05,.045,.035]),
        first_layer="exact fixed contact and geometry with ideal axes at archived poses",
        compare_gates={"passive_residual_Nm":ROLL_BAND,"mu":.45,"max_pressure_kPa":80.},
        rank_rule="actual-model dual E0 and 17 nodes first; weaker-side path margin and 5 mm, evidence then mass/stow; B then one differentiated foil",
        run_timestamp=n.time_stamp()))
    return specs


def specs():
    return read("项目签批_冻结候选与运行登记.json")["candidates"]


def law(st,spec):
    q=(st["angles"][:,:2]-np.asarray(spec["reference_angle_rad"]))*SIGN_AX
    b,k=np.asarray(spec["passive_coeff_B_K"]).T
    values=b+k*q
    energy=b*q+.5*k*q*q
    metadata={}
    if "cam" in spec:
        p=spec["cam"]
        q0=q[:,0]
        x=(q0-p["d0_rad"])/p["width_rad"]
        v=np.clip(x,0.,1.)
        blend=3.*v*v-2.*v*v*v
        partial=v**3-.5*v**4+np.maximum(0.,x-1.)
        k0=p["return_k_Nm_rad"]
        z=p["amplitude_Nm"]
        values[:,0]=k0*q0+z*blend
        energy[:,0]=.5*k0*q0*q0+z*p["width_rad"]*partial
        spring_x=np.sqrt(np.maximum(0.,p["equivalent_precompression_m"]**2+2.*energy[:,0]/p["spring_k_N_m"]))
        spring_f=p["spring_k_N_m"]*spring_x
        arm=values[:,0]/spring_f
        bounds=np.asarray(p["spring_travel_interval_m"])
        k_eff=k0+z*6.*v*(1.-v)/p["width_rad"]
        metadata.update(preload_spring_compression_m=spring_x,compression_spring_force_N=spring_f,
                        effective_signed_cam_lever_mm=1.e3*arm,normalized_spring_tangent_Nm_rad=k_eff,
                        cam_margin=min(np.min(spring_x-bounds[0]),np.min(bounds[1]-spring_x),
                                       np.min(p["design_abs_effective_lever_mm"]/1000.-abs(arm))))
    flags=np.asarray(spec["actives"])
    return dict(provided_passive_Nm=np.where(flags,0.,values*SIGN_AX),actives=flags,
                potential_J=np.where(flags,0.,energy),normalized_q_rad=q,
                foot_mode_travel_deg=np.asarray(spec["range_deg"])-abs(np.rad2deg(st["angles"][:,:2])),
                **metadata)

