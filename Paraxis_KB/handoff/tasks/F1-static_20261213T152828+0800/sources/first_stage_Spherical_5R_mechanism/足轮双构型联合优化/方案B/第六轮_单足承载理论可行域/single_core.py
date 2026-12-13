"""Approved R6 single-support geometry, pressure, load transmission and budget."""
from collections import Counter
from datetime import datetime
from functools import lru_cache
from pathlib import Path
from hashlib import sha256
import csv
import json
import sys

import numpy as np
from scipy import sparse
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
PREVIOUS = BASE / "第六轮_足踝机械拓扑有限筛选"
TASKS = BASE / "第六轮_任务书待联合审核"
TASK = TASKS / "Paraxis_单足承载理论可行域专项_正式任务书_v1.0_待三方审核.md"
APPROVAL = TASKS / "Paraxis_单足承载理论可行域专项_v1.0_签批记录.md"
sys.path.insert(0, str(PREVIOUS))
import top_model as top
n, m, d = top.n, top.m, top.d

IDS = ("C021_250_250", "C022_300_300")
TOP = "offset14_C2"
LIMITS = dict(replay=160, endpoint=700, path=620, mass=320, track=200, verify=200)
PREVIOUS_CALLS = 7253
CAP = 11.16
G = 9.81
E0 = np.array([0., 0., 0., 0., 0., .8])
BOUNDS = np.array(d.POSE_BOUNDS)
COORD_SCALE = np.array([.15, .20, .35, .22, .12, .15])
FOOT_LIMITS = np.array([[-.145, -.045], [.025, .045]])
AXES = [f"{j}_M{i}" for j in ("L","R") for i in range(1,5)]
TOL = 5.e-5
RATE = 220.
TRANSMISSION_SINE = .012
UPPER_SVD = 1.e-3
BODY_ORIGIN = E0.copy()


def write(name, payload):
    with (HERE/name).open("x", encoding="utf8") as f:
        json.dump(payload, f, ensure_ascii=False, default=n.jsval, indent=2, allow_nan=False)
        f.write("\n")


def emit(name, payload):
    with (HERE/name).open("a", encoding="utf8") as f:
        f.write(json.dumps(payload, ensure_ascii=False, default=n.jsval, allow_nan=False)+"\n")


def rows(name, values):
    keys = list(dict.fromkeys(k for row in values for k in row))
    with (HERE/name).open("x", encoding="utf-8-sig", newline="") as f:
        out = csv.DictWriter(f, fieldnames=keys)
        out.writeheader()
        for row in values:
            out.writerow({k:json.dumps(v,ensure_ascii=False,default=n.jsval,allow_nan=False)
                          if isinstance(v,(dict,list,tuple,np.ndarray)) else v for k,v in row.items()})


def logs():
    return [dict(log=file.name,**row) for file in sorted(HERE.glob("调用_*.jsonl"),key=lambda x:(x.stat().st_ctime_ns,x.name))
            for row in n.readl(file)]


class Ledger:
    def __init__(self, package, label):
        self.package = package
        self.file = HERE / f"调用_{package}_{label}.jsonl"
        if self.file.exists():
            raise FileExistsError(self.file)
        existing = logs()
        self.limit = min(LIMITS[package]-sum(x["package"]==package for x in existing),
                         2200-len(existing), 24000-PREVIOUS_CALLS-len(existing))
        self.count = 0

    def run(self, name, label, solver, *args, **kwargs):
        if self.count >= self.limit:
            raise RuntimeError(f"Authorized {self.package} budget exhausted")
        self.count += 1
        status = "exception"
        try:
            res = solver(*args, **kwargs)
            status = int(res.status)
            return res
        finally:
            emit(self.file.name, dict(call=self.count, package=self.package, method=name,
                 label=label, status=status, utc_offset_time=datetime.now().astimezone().isoformat(timespec="seconds")))

    def lp(self, label, model, objective=None, method="highs-ipm", seconds=9.):
        return self.run(method, label, linprog, model["obj"] if objective is None else objective,
                        A_ub=model["ub"], b_ub=model["u"], A_eq=model["eq"], b_eq=model["b"],
                        bounds=model["bounds"], method=method,
                        options={"time_limit":seconds,"primal_feasibility_tolerance":1e-9,"dual_feasibility_tolerance":1e-9})


def case(name):
    return n.a.from_case(n.book()[name])


def phase_margin(st):
    s = st["st"]
    p = s["xyz"]
    u = p[:,0]-p[:,2]
    v = p[:,1]-p[:,2]
    sine = np.linalg.norm(np.cross(u,v),axis=1)/(np.linalg.norm(u,axis=1)*np.linalg.norm(v,axis=1))
    _, upper = m.m.spherical(s["q"], st["design"])
    singular = np.linalg.svd(upper,compute_uv=False)
    return sine, singular[...,1], singular[...,0]/singular[...,1]


def pose(des, sc, feet, x, law, neutral):
    s=n.pose_state(des,sc,feet,x,TOP,law,neutral)
    if s is not None:
        s["design"]=des
    return s


def geometry_margin(st):
    sine, smin, _ = phase_margin(st)
    return dict(closure_mm=(TOL-st["closure_m"])*1000,
                yaw_deg=.05-np.rad2deg(abs(st["angles"][:,2])).max(),
                roll_deg=30.-np.rad2deg(abs(st["angles"][:,0])).max(),
                active_deg=50.-abs(st["motor_deg"]).max(),
                theta_deg=10.-abs(st["theta_deg"]-90.).max(),
                wheel_off_mm=(st["wheel_gaps"].min()-TOL)*1000,
                links_above_proxy_mm=(st["st"]["xyz"][:,:3,2].min()-(.007-TOL))*1000,
                lower_sine=sine.min()-TRANSMISSION_SINE,upper_singular_value=smin.min()-UPPER_SVD)


def strict(st, airborne_left=False):
    if st is None or not np.isfinite(st["st"]["cg"]).all():
        return "lower_or_upper_closure"
    margins=geometry_margin(st)
    for key,val in margins.items():
        if val < -1e-7 or not np.isfinite(val):
            return key
    gap=st["pressure_lowest_m"]
    if abs(gap[1])>TOL or (gap[0]<-TOL if airborne_left else abs(gap[0])>TOL):
        return "sole_contact_gap"
    return None


def geometry_values(st):
    if st is None:
        return np.full(9,-40.)
    q = geometry_margin(st)
    size = np.array([.05,.05,3.,3.,1.5,25.,25.,.04,.10])
    return np.asarray(list(q.values()))/size


def load_setup(st,total=15.,method="body_only"):
    f,cg,chassis_nominal,body_cg=n.mass_config(st,method,total)
    foot_cg=st["stance"]+np.einsum("lij,j->li",st["orientation"],n.FOOT_CG)
    foot_weight=np.array([0.,0.,-.18*G*f])
    moment=np.cross(foot_cg-st["E"],foot_weight)
    v=st["st"]
    mass_correction=np.einsum("lij,lj->li",v["dec"],np.einsum("lki,lk->li",v["AA"],moment))
    return cg, v["gravity"]*f, mass_correction, foot_cg, foot_weight


def map_components(st,forces,moment_E,base_gravity,foot_moment_gravity):
    v=st["st"]
    trans=np.einsum("lki,lk->li",v["J"][:,3],forces)
    angular=np.einsum("lki,lk->li",v["AA"],moment_E)
    tj=np.einsum("lij,lj->li",v["dec"],trans)
    mj=np.einsum("lij,lj->li",v["dec"],angular)
    return -(base_gravity+foot_moment_gravity+tj+mj),tj,mj


def analytic_single(st,total=15.,method="body_only"):
    cg,basegrav,ge,_,_=load_setup(st,total,method)
    cop=np.r_[cg[:2],0.]
    f=np.array([[0.,0.,0.],[0.,0.,total*G]])
    moment=np.cross(cop-st["E"],f)
    mot,_,_=map_components(st,f,moment,basegrav,ge)
    cp=(cop-st["stance"][1])@st["orientation"][1]
    return mot.ravel(), np.r_[cp[:2]-FOOT_LIMITS[0],FOOT_LIMITS[1]-cp[:2]]


def margins(frame, geom, cap):
    st=geom["state"]; met=frame
    copp=[]
    for j,p in enumerate(met["CoP_world_m"]):
        if p is not None:
            xy=((np.array(p)-st["stance"][j])@st["orientation"][j])[:2]
            copp.extend(np.r_[xy-FOOT_LIMITS[0],FOOT_LIMITS[1]-xy])
    return dict(**geometry_margin(st),CoP_mm=(min(copp)*1000 if copp else None),
                friction=1.-met["max_friction_utilization"],
                pressure_kPa=100.-max(met["peak_pressure_kPa"]),
                continuous_motor_Nm=CAP-met["peak_Nm"],active_optimization_cap_Nm=cap-met["peak_Nm"])


def pressure(st,des,law,total=15.,method="body_only",cap=CAP,zero=False,normal_bounds=()):
    sys=n.build(st,des,("","E") if zero else ("E","E"),law,reference="local_CPE",
                mass=total,method=method,cap=cap)
    if sys is None:
        return None
    if normal_bounds:
        # Each bound refers to the total normal load of its fixed foot.
        r=np.asarray([sys["force"][j,0,2] for j,_,_ in normal_bounds])
        lim=np.asarray([[lo,hi] for _,lo,hi in normal_bounds])
        sys=dict(sys, ub=sparse.vstack((sys["ub"],sparse.csr_matrix(r),sparse.csr_matrix(-r)),format="csr"),
                 u=np.r_[sys["u"],lim[:,1],-lim[:,0]])
    return sys


def detailed(st,sys,x,total=15.,method="body_only",certificate=False):
    met=m.result_metrics(sys,x)
    points=np.array([p[3] for p in sys["points"]])
    nodal=x[:-1].reshape((-1,3))
    sides=np.array([p[0] for p in sys["points"]])
    fg_all=np.array([nodal[sides==j].sum(axis=0) for j in (0,1)])
    moment=np.array([np.cross(points[sides==j]-st["E"][j],nodal[sides==j]).sum(axis=0) for j in (0,1)])
    cg,basegrav,ge,foot_cg,foot_weight=load_setup(st,total,method)
    mot,tj,mj=map_components(st,fg_all,moment,basegrav,ge)
    # Foot-on-CPE wrench at E. Use the true offset-axis pivot for each ideal
    # torque, transporting the same resultant force from E to that pivot.
    foot_force=fg_all+foot_weight
    foot_moment=moment+np.cross(foot_cg-st["E"],foot_weight)
    by_pivot=foot_moment[:,None,:]+np.cross(st["E"][:,None,:]-st["base"],foot_force[:,None,:])
    contact_pivot=moment[:,None,:]+np.cross(st["E"][:,None,:]-st["base"],fg_all[:,None,:])
    gravity_pivot=np.cross(foot_cg[:,None,:]-st["base"],foot_weight)
    ideal=-np.einsum("lij,lij->li",st["axes"],by_pivot)
    equality=max(abs(sys["eq"]@x-sys["b"]))
    inequality=max(0.,float(np.max(sys["ub"]@x-sys["u"])))
    bound_error=max(max(lo-z if lo is not None else 0., z-hi if hi is not None else 0.,0.)
                    for z,(lo,hi) in zip(x,sys["bounds"]))
    met.update(status=0, cg_m=cg, motor_axis_names=AXES,
               critical_axis=AXES[int(np.argmax(abs(mot.ravel())))],
               foot_load_N=fg_all, ground_moment_about_E_Nm=moment,
               foot_CG_world_m=foot_cg, foot_gravity_N=foot_weight,
               ideal_on_foot_axis_Roll_Pitch_Yaw_Nm=ideal,
               reaction_on_CPE_at_axes_Nm=-ideal,
               foot_ground_axis_moment_Nm=np.einsum("lij,lij->li",st["axes"],contact_pivot),
               foot_gravity_axis_moment_Nm=np.einsum("lij,lij->li",st["axes"],gravity_pivot),
               CPE_on_foot_force_N=-foot_force, foot_on_CPE_force_at_E_N=foot_force,
               foot_on_CPE_moment_at_E_Nm=foot_moment,
               motor_gravity_at_nominal_E_Nm=-basegrav.ravel(),
               motor_foot_gravity_transfer_Nm=-ge.ravel(),
               motor_ground_force_at_E_Nm=-tj.ravel(),
               motor_ground_couple_about_E_Nm=-mj.ravel(),
               motor_sum_check_Nm=float(np.max(abs(mot.ravel()-met["torques_Nm"]))),
               foot_axis_balance_error_Nm=float(np.max(abs(ideal+np.einsum("lij,lij->li",st["axes"],contact_pivot+gravity_pivot)))),
               equality_residual=float(equality),inequality_residual=inequality,variable_bound_residual=bound_error)
    if certificate:
        met["pressure_and_traction_certificate"]=[dict(cell=int(i),side=int(sides[i]),point_m=points[i],force_N=nodal[i],normal_cap_N=sys["points"][i][4])
                          for i in np.flatnonzero(abs(nodal).max(axis=1)>1e-9)]
    return met


def is_valid(met,zero,cap):
    return (met["force_error_N"]<=1e-5 and met["moment_error_Nm"]<=1e-6
            and met["motor_sum_check_Nm"]<=1e-6 and met["foot_axis_balance_error_Nm"]<=1e-6
            and met["inequality_residual"]<=1e-7 and met["variable_bound_residual"]<=1e-7
            and met["max_friction_utilization"]<=1.+1e-7 and max(met["peak_pressure_kPa"])<=100.+1e-6
            and met["peak_Nm"]<=cap+1e-7 and (not zero or (max(abs(met["foot_load_N"][0]))<=1.e-5 and
                max(abs(met["foot_load_N"][1]-[0.,0.,met["foot_load_N"][:,2].sum()]))<=1.e-5)))


def frame(ledger,key,des,sc,feet,x,law,neutral,*,total=15.,method="body_only",
          cap=CAP,zero=False,objective="torque",basis="highs-ipm",airborne_left=False,normal_bounds=(),certificate=False):
    st=pose(des,sc,feet,x,law,neutral)
    err=strict(st,airborne_left=airborne_left)
    datum=dict(pose=x,solver_mode=basis,target_zero=zero,total_kg=total,method=method,cap_Nm=cap)
    if st is not None:
        sine,smin,cond=phase_margin(st)
        datum.update(geometry=n.frame_data(st),transmission_sine=sine,upper_sigma_min=smin,
                     upper_condition=cond,geometry_margins=geometry_margin(st))
    if err:
        return dict(datum,status=err,accepted=False)
    sys=pressure(st,des,law,total,method,cap,zero,normal_bounds)
    if sys is None:
        return dict(datum,status="empty_legal_pressure_grid",accepted=False)
    c=None if objective=="torque" else sys["force"][0,0,2].copy()
    res=ledger.lp(key,sys,c,basis)
    if not res.success:
        return dict(datum,status=int(res.status),message=res.message,accepted=False)
    met=detailed(st,sys,res.x,total,method,certificate)
    return dict(datum,margins=margins(met,dict(state=st),cap),accepted=is_valid(met,zero,cap),**met)


def archived():
    q=n.read_json(PREVIOUS/"三十三节点连续配载复验.json")
    b=np.asarray(next(r for r in q if r["hardware"]=="B2_OC")["frames"][-1]["pose"])
    c=np.asarray(next(r for r in q if r["hardware"]=="C2_OC")["frames"][-1]["pose"])
    a=n.select_archive()
    primary=np.asarray([q["body_pose"] for q in a[IDS[0],TOP][1]])
    control=np.asarray([q["body_pose"] for q in a[IDS[1],TOP][1]])
    return b,c,primary,control


def register():
    prior=n.read_json(PREVIOUS/"验收结论与追溯.json")
    assert prior["call_budget"]["total"]==PREVIOUS_CALLS
    assert len(n.readl(PREVIOUS/"合并调用账.jsonl"))==795
    assert n.digest(TASK)=="43f6ded718eb1b76ffa8dfb5bf972f01114c8b2c48f451e89987c12850f79180"
    assert "三方签批齐备" in APPROVAL.read_text(encoding="utf-8-sig")
    b,c,primary,control=archived()
    offsets=[
        ("B2末帧",b),("R6-2A末帧",primary[-1]),("C2末帧",c),
        ("B2降低并侧移",b+[0,.028,.07,0,0,-.045]),
        ("B2横滚扰动",b+[.020,.005,-.12,.045,.03,-.06]),
        ("R6-2A后移扰动",primary[-1]+[-.08,.02,.04,-.07,0,-.04]),
        ("水平深蹲侧移",np.array([-.065,.125,-.015,.06,0.,.68])),
        ("高位横移与欠载足微抬",b+[-.025,.02,.07,-.04,-.03,-.015])]
    jobs=[dict(key=f"S{i}",source=name,pose=np.clip(x,BOUNDS[:,0],BOUNDS[:,1]),left_sole_clearance_m=.005 if i==7 else 0.)
          for i,(name,x) in enumerate(offsets)]
    pinned=[TASK,APPROVAL,PREVIOUS/"验收结论与追溯.json",PREVIOUS/"合并调用账.jsonl",
            PREVIOUS/"三十三节点连续配载复验.json",PREVIOUS/"卸载末帧同姿态约束归因.json",
            PREVIOUS/"六概念固定筛选.json",n.OLD/"R62A_路径搜索实时摘要.jsonl",
            n.OLD/"R62A_路径逐节点原始.jsonl",n.R62/"R6-2_详细候选输入.json",
            BASE/"第六轮_R6-1基线回归"/"R6-1_统一验收配置.json", n.HERE/"踝轴与坐标字典.json",
            *[Path(x.__file__) for x in (n,n.a,m,d,m.geo,m.lat,m.ankle,m.m,top)]]
    write("执行登记与输入指纹.json",dict(
        recorded_at=datetime.now().astimezone().isoformat(timespec="seconds"),
        previous_calls=PREVIOUS_CALLS, limits=LIMITS, sources={p.as_posix():n.digest(p) for p in pinned},
        baseline=IDS, pose_bounds_m_rad=BOUNDS, active_deg=50.,theta_half_deg=10.,
        fixed_ankle_assembly="14 mm, Roll-first XYZ, locked yaw with inherited 0.05 degree geometric tolerance",
        branch="original CAD-calibrated planar assembly and selected spherical branches; use nearest neutral analytical yaw root",
        singular_limits=dict(lower_transmission_sine=TRANSMISSION_SINE,upper_min_singular_value=UPPER_SVD),
        starts=jobs, track_starts=[control[-1],b,c],
        endpoint_limit=dict(starts=8,nonlinear_iterations=160,max_solver_calls_per_start=32),
        path_starts=["linear E0→E1","cosine E0→E1","anchored archived seed deformation","least-squares posture refinement"],
        path_limit=dict(primary_nodes=17,verification_nodes=33,max_calls_each_start=38,force_rate_N_s=RATE,
                        attribution_horizon_s=2.),
        finite_pressure_model=dict(mu=.45,footplate_mm=[180,100],pitch_grid_mm=5.,max_kPa=100.,cop_inset_mm=5.),
        reasons=["exact pressure-model witness", "iteration or call cap", "bounded initial region offering no finite witness"]))

