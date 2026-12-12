"""Signed O7P7 endpoint screening, preserving the archived AA2 implementation."""
from pathlib import Path
import sys
import re
import json
from collections import Counter
from functools import lru_cache
from itertools import product
import numpy as np
from scipy import sparse
from scipy.optimize import linprog, minimize

HERE=Path(__file__).resolve().parent
BASE=HERE.parent
PRE=BASE/"第六轮_O7P7真实足踝机构双侧回代"
TASKS=BASE/"第六轮_任务书待联合审核"
STEM="Paraxis_O7P7带足踝质量的单足端点重选与驱动布置归因"
TASK=TASKS/(STEM+"_正式执行任务书_v1.0_待三方签批.md")
SIGN=TASKS/(STEM+"_v1.0_三方签批及执行细则.md")
sys.path.insert(0,str(PRE))
import real_contact as rc
import real_model as rm
from real_replay import route_frames
u,n,c,s=rm.u,rm.n,rm.c,rm.s
CAP, TOTAL=rm.CAP, rm.TOTAL
OLD=10632
LIMIT={"A":60,"B":240,"C":120,"D":240,"I":140}
EVENTS=("ground","air")
SIDES=("R","L")
MIRROR=rm.u.MIRROR
Scale=s.COORD_SCALE
ORIGIN=s.E0
NORMALS=u.t.search.dirs
HULL=.8*u.t.j.p.support_value(TOTAL/.8)/TOTAL
MOTORS=s.AXES
EDGES=s.FOOT_LIMITS
ITERS=55
FACETS=32
DIRECTIONS=2.*np.pi*(np.arange(FACETS)+.5)/FACETS
POLY=np.c_[np.cos(DIRECTIONS),np.sin(DIRECTIONS)]/[5.,21.]
FACET_BOUND=np.cos(np.pi/FACETS)
ARCHIVE=PRE/"项目签批_冻结候选与运行登记.json"


def read(path):
    return n.read_json(path if isinstance(path,Path) else HERE/path)


def dump(name,value):
    n.dump(HERE/name,value)


def emit(name,value):
    n.stream(HERE/name,value)


def book():
    for p in sorted(HERE.glob("调用_*.jsonl")):
        for z in n.readl(p):
            yield dict(file=p.name,**z)


class Ledger:
    def __init__(self,part,tag):
        rows=list(book())
        self.part=part
        self.path=f"调用_{part}_{tag}.jsonl"
        self.ret=f"返回_{part}_{tag}.jsonl"
        if (HERE/self.path).is_file():
            raise FileExistsError(self.path)
        self.left=min(LIMIT[part]-sum(q["part"]==part for q in rows),800-len(rows),24000-OLD-len(rows))
        self.count=0

    def run(self,kind,label,fun,*args,**kwargs):
        if self.count>=self.left:
            raise RuntimeError(f"Authorized call quota exhausted: {self.part}")
        self.count+=1
        call=dict(number=self.count,part=self.part,kind=kind,label=label,timestamp=n.time_stamp())
        emit(self.path,call)
        r=None
        try:
            r=fun(*args,**kwargs)
            return r
        finally:
            emit(self.ret,dict(call,status=getattr(r,"status","exception"),iterations=getattr(r,"nit",None)))

    def lp(self,label,p,method="highs-ipm",seconds=18.):
        return self.run(method,label,linprog,p["obj"],A_ub=p["ub"],b_ub=p["u"],A_eq=p["eq"],b_eq=p["b"],
                        bounds=p["bounds"],method=method,
                        options=dict(time_limit=seconds,primal_feasibility_tolerance=1.e-9,dual_feasibility_tolerance=1.e-9))


def pinned():
    assert "三方签批齐备" in SIGN.read_text(encoding="utf-8-sig")
    sha=n.digest(TASK)
    assert sha=="6a95973f1763590a6eef4810d42dc6cef48cfcf3a1b966be139b68f0a9f317c8"
    assert sha.upper() in SIGN.read_text(encoding="utf-8-sig")
    manifest=PRE/"结项文件_SHA256.json"
    check=read(manifest)
    assert len(check)==63 and all(n.digest(PRE/k)==v for k,v in check.items())
    assert read(PRE/"专项验收、晋选及边界.json")["cumulative"]==OLD
    assert len(n.readl(PRE/"专项统一调用账.jsonl"))==451
    return check


def spec(id="AA2"):
    return next(x for x in read(ARCHIVE)["candidates"] if x["id"]==id)


def source():
    return rm.final_paths()


def event_frame(routes,side,event):
    a=routes[side]
    return a["B"][16] if event=="ground" else a["L"][-1]


def groups():
    routes=source()
    old=u.archived()
    d={}
    for side,e in product(SIDES,EVENTS):
        f=event_frame(routes,side,e)
        z0=routes[side]["B"][15] if e=="ground" else routes[side]["L"][-2]
        other="L" if side=="R" else "R"
        mirror=np.asarray(event_frame(routes,other,e)["pose"])*MIRROR
        bf=np.asarray(f["pose"]); prior=np.asarray(z0["pose"])
        h=np.asarray(old[side,e]["pose"])
        sign=np.array([1,1,1,1,1,1]) if side=="R" else MIRROR
        ex=np.asarray([-.015,-.015,.020,.010,.020,-.018])*sign
        d[side,e]=[("fixed_archive",bf),("nearby_previous",prior),("mirrored_endpoint",mirror),
                   ("archived_ideal_endpoint",h),("from_centered_average",(bf+prior)*.5),
                   ("nearby_inside_domain",np.clip(bf+ex,*s.BOUNDS.T)),
                   ("complementary_inside_domain",np.clip(bf-ex,*s.BOUNDS.T))]
    return d


def register():
    m=pinned()
    files=[TASK,SIGN,ARCHIVE,PRE/"结项文件_SHA256.json",PRE/"专项联合结项归档记录.md",
        PRE/"专项验收、晋选及边界.json",PRE/"专项统一调用账.jsonl",PRE/"II_同姿态三层逐案.jsonl",
        PRE/"II_三层同姿态配对及诊断.csv",PRE/"候选质量与持续容量.csv",PRE/"双侧逐件质量与局部质心.csv",
        PRE/"轴点接口与传力定义.csv",*list(PRE.glob("AA2_*归档路径逐帧.json")),
        rm.PRE/"结项文件_SHA256.json",*list(rm.PRE.glob("*B17试案.json")),
        *list(rm.PRE.glob("*5mm离地局部重选.json")),Path(rc.__file__),Path(rm.__file__),Path(u.__file__),Path(s.__file__)]
    wt=spec()
    seeds={f"{side}/{e}":[dict(name=k,pose=v) for k,v in z] for (side,e),z in groups().items()}
    assert abs(2.*sum(x["kg"] for x in wt["parts"])-1.74)<1.e-12
    dump("执行登记与锁定输入.json",dict(timestamp=n.time_stamp(),task=TASK,signatures=SIGN,account_start=OLD,
        limits=LIMIT,sha={p.as_posix():n.digest(p) for p in files},archived_file_count=len(m),hardware=wt,seeds=seeds,
        declared_domain=s.BOUNDS,max_iterations_per_outer=ITERS,primary_outer_cap_per_event=7,
        inner_per_event_check_cap=10,reference_reuse="identical position and allocation may be reused; both sides assembled and solved independently",
        independent_plan="fresh HiGHS DS with fixed separate pressure build; physical witness includes virtual work",
        failure="keep failed optimizer and force model results. If contact fails, independently test additional qualifying seeds. On any failed ground endpoint, run two-leg remaining-load optimization",
        margin_objective="minimize max absolute eight-axis torque subject to unchanged full contact and hardware",
        separate_branch="observed light or ideal cases are diagnostic only",
        C_rule="if B incomplete, fixed pose paired relocation of only both Pitch housings and stator/rotor, 0–240 mm using original CPE frame",
        D_rule="start only after verified proxy benefit and a layout with two-compatible measured/modelled coordinates and same CPE support",
        evidence="mathematical end events only; historical estimated hardware capacities remain assumptions"))


def prepare(cfg,bundle,side,pose,lift,hardware):
    st=u.state(cfg,bundle,side,pose,lift)
    if st is None:
        return None
    st,hw=rm.local_state(st,hardware)
    tau,ank,force=rm.unique_wrench(st,hw,u.support(side))
    cop=u.t.search.coP_fixed(st,u.support(side),st["st"]["cg"])
    geom=s.geometry_values(st).copy()
    geom[3]-=1./3.
    assembly=np.asarray(hardware["range_deg"])-abs(np.rad2deg(st["angles"][:,:2]))
    h=POLY@ank[:,:2].T
    chk=np.r_[geom, (cop-EDGES[0])/.030, (EDGES[1]-cop)/.030,
              (HULL-NORMALS@cop-1.e-9)/.03, (16.-abs(ank[:,1]))/4.,
              (FACET_BOUND-h).ravel(), assembly.ravel()/20.]
    return st,hw,dict(tau=tau,ankle=ank,contact_force_N=force,cop=cop,theta=np.asarray(st["theta_phi"]),
        active=np.asarray(st["motor_deg"]),margins_scaled=chk,max_torque=max(abs(tau)),
        torque_excess=max(abs(tau))-CAP,index=int(np.argmax(abs(tau))),
        critical_axis=MOTORS[int(np.argmax(abs(tau)))],minimum_other_margin=float(min(chk)),
        active_margin=49.-abs(st["motor_deg"]).max(),pitch_margin=16.-abs(ank[:,1]).max(),
        roll_pitch_combo_norm=np.linalg.norm(ank[:,:2]/[5.,21.],axis=1),
        roll_pitch_combo_polygon_fraction=h.max(axis=0)/FACET_BOUND,sole_load_N=force[:,2],
        COM_world_m=st["st"]["cg"],pose=pose)


def reduced(log,cfg,bundle,side,lift,hardware,start,key):
    @lru_cache(maxsize=120)
    def calc(q):
        return prepare(cfg,bundle,side,np.asarray(q)*Scale+ORIGIN,lift,hardware)
    dim=9+4+len(HULL)+2+64+4
    def cons(p):
        a=calc(tuple(p[:6]))
        if a is None:
            return np.full(dim+16,-25.)
        v=a[2]
        return np.r_[v["margins_scaled"],p[6]-v["tau"]/12.,p[6]+v["tau"]/12.]
    start0=np.clip(np.asarray(start),*s.BOUNDS.T)
    z=(start0-ORIGIN)/Scale
    a=calc(tuple(z))
    sz=1.2 if a is None else a[2]["max_torque"]/12.+.02
    b=np.vstack(((s.BOUNDS-ORIGIN[:,None])/Scale[:,None],[0.,5.]))
    history=[]
    def trace(p):
        current=calc(tuple(p[:6]))
        history.append(dict(pose=p[:6]*Scale+ORIGIN,epigraph_Nm=p[6]*12,margin=float(cons(p).min()),
                            tau=None if current is None else current[2]["tau"]))
    r=log.run("SLSQP_minimize_peak_with_signed_capacity",key,minimize,
        lambda p:p[6],np.r_[z,sz],method="SLSQP",bounds=b,constraints={"type":"ineq","fun":cons},
        callback=trace,options=dict(maxiter=ITERS,ftol=3.e-10,eps=1.e-8))
    rr=calc(tuple(r.x[:6]))
    return dict(start_pose=start0,pose=r.x[:6]*Scale+ORIGIN,status=int(r.status),iterations=r.nit,evaluations=r.nfev,
        message=r.message,history=history,minimum_scaled=float(cons(r.x).min()),analytic=None if rr is None else rr[2])


def replay():
    if not (HERE/"执行登记与锁定输入.json").is_file():
        register()
    cfg,bundle=u.setup()
    routes=source()
    arr=n.readl(PRE/"II_同姿态三层逐案.jsonl")
    lp=Ledger("A","原姿态与质量层")
    z=[]
    wt=spec()
    for side in SIDES:
        for step,lab in ((0,"E0"),(15,"B15"),(16,"E1")):
            frame=routes[side]["B"][step]
            old=next(q for q in arr if q["candidate"]=="AA2" and q["side"]==side and q["event"]==lab)
            out={}
            for layer in ("ideal","mass","actual"):
                oldlayer="mass_model" if layer=="mass" else layer
                row=rc.evaluate(lp,cfg,bundle,frame,None if layer=="ideal" else wt,layer,
                                 label=f"AA2/{side}/{lab}/{layer}",method="highs-ipm")
                earlier=old[oldlayer]
                assert row["accepted"]==earlier["accepted"],(side,lab,layer,row["issue"])
                if row["accepted"]:
                    assert abs(row["peak_Nm"]-earlier["peak_Nm"])<1.e-6,(side,lab,layer)
                out[layer]=row
            path=read(PRE/f"AA2_{side}_归档路径逐帧.json")["main"][step]
            exact=None
            if path["accepted"]:
                exact=rc.evaluate(lp,cfg,bundle,frame,wt,"actual",label="archived returned exact force vector",
                                  validate_given=path["ground_grid_N"])
                assert exact["accepted"] and abs(exact["peak_Nm"]-path["peak_Nm"])<1.e-7
            a=prepare(cfg,bundle,side,frame["pose"],0.,wt)[2] if lab=="E1" else None
            if a is not None:
                aa=out["mass"]["analytic_single_support"]
                assert abs(a["max_torque"]-11.5450263785)<1.e-6 and abs(a["max_torque"]-max(abs(np.asarray(aa["motors_Nm"]))))<1.e-7
            z.append(dict(side=side,event=lab,pose=frame["pose"],three=out,previous_path_evidence=exact,analytic=a))
    cam=[]
    p=spec("AP2-CAM")
    for side in SIDES:
        frame=routes[side]["B"][16]
        row=rc.evaluate(lp,cfg,bundle,frame,p,"mass",label=f"AP2-CAM/{side}/E1/mass")
        v=row["analytic_single_support"]["leg_gap_Nm"]
        failed=read(PRE/f"AP2-CAM_{side}_归档路径逐帧.json")["main"][-1]
        st=u.state(cfg,bundle,side,failed["pose"],0.)
        a=rm.law(st,p)
        need=max(abs(a["effective_signed_cam_lever_mm"]))
        old=max(abs(np.asarray(failed["stiffness_and_travel"]["effective_signed_cam_lever_mm"])))
        assert abs(v-.29901176)<1.e-6 and abs(need-old)<1.e-8
        cam.append(dict(side=side,old_20mm_limit=p["cam"]["design_abs_effective_lever_mm"],
                        archived_first_node=failed["node"],cam_required_mm=need,mass_replayed=row))
    dump("A_原姿态回归与三层复配.json",dict(passed=True,AA2=z,AP2_CAM=cam))
    print("A PASS",lp.count,flush=True)



if __name__=="__main__":
    with n.free_roll_model():
        replay()
