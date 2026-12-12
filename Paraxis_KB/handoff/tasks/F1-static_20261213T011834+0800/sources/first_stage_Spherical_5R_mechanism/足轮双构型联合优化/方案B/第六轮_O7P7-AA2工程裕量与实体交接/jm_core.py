"""O7P7-AA2 engineering margin stages A and B."""
from pathlib import Path
import sys
import json
import numpy as np
from collections import Counter
from itertools import product
from scipy.optimize import linprog, minimize
from functools import lru_cache

HERE=Path(__file__).resolve().parent
BASE=HERE.parent
PRE=BASE/"第六轮_O7P7原布置AA2双侧连续接续"
TASKS=BASE/"第六轮_任务书待联合审核"
STEM="Paraxis_O7P7-AA2路径工程裕量与足踝实体可实现性联合研究专项"
TASK=TASKS/(STEM+"_正式执行任务书_v1.0_待三方签批.md")
SIGN=TASKS/(STEM+"_v1.0_三方签批记录.md")
sys.path.insert(0,str(PRE))
import aa2_review as p
n,e,rc,rm,u,s=p.n,p.e,p.rc,p.rm,p.u,p.s
SIDES=p.SIDES
PRIOR=10819
TOTAL=p.TOTAL
NGRID=p.NGRID
CELLS=p.CELLS
POLY,FACET=p.POLY,p.FACET
LIMIT={"A":80,"B":160,"C":360,"D":300,"E":100}
TARGET=np.array([10.66,48.,15.5,.95,75.])
HARD=np.array([11.16,49.,16.,1.,80.])
DELTA=HARD-TARGET
LABEL=("leg_Nm","active_deg","pitch_Nm","facet_fraction","cell_kPa")
WATCH=("E0","ground","air2.5","air5","active")
POS=np.array([.020,.020,.050,.065,.045,.018])
SEEDS=("baseline","nearest","mirrored_seed")
MAXITER=42
GRID=rm.D.mask_grid("original")[0].reshape(36,20,3)
MAXPLAN=3


def read(fn):
    return n.read_json(fn if isinstance(fn,Path) else HERE/fn)


def write(fn,obj):
    n.dump(HERE/fn,obj)


def append(fn,obj):
    n.stream(HERE/fn,obj)


def logs():
    return [dict(file=f.name,**q) for f in sorted(HERE.glob("调用_*.jsonl")) for q in n.readl(f)]


class Budget:
    def __init__(self,phase,label):
        old=logs();self.phase=phase
        self.file=f"调用_{phase}_{label}.jsonl"
        self.ret=f"返回_{phase}_{label}.jsonl"
        assert not (HERE/self.file).is_file()
        self.cap=min(LIMIT[phase]-sum(x["phase"]==phase for x in old),1000-len(old),24000-PRIOR-len(old))
        self.count=0

    def run(self,kind,label,fun,*args,**kw):
        if self.count>=self.cap:
            raise RuntimeError(f"authorized budget {self.phase}")
        self.count+=1
        q=dict(phase=self.phase,call=self.count,method=kind,label=label,timestamp=n.time_stamp())
        append(self.file,q); r=None
        try:
            r=fun(*args,**kw)
            return r
        finally:
            append(self.ret,dict(q,status=getattr(r,"status","exception"),iterations=getattr(r,"nit",None)))

    def lp(self,label,p0,method="highs-ipm",seconds=12.):
        return self.run(method,label,linprog,p0["obj"],A_eq=p0["eq"],b_eq=p0["b"],A_ub=p0["ub"],b_ub=p0["u"],
                        bounds=p0["bounds"],method=method,options=dict(time_limit=seconds,
                        primal_feasibility_tolerance=1.e-9,dual_feasibility_tolerance=1.e-9))


def prev():
    B=read(PRE/"B_双侧选定路径及17点验收.json")
    C=read(PRE/"C_双侧加密与短段验收.json")
    return {side:p.chron(p.dense_source(side,B,C)) for side in SIDES}


def register():
    sha=n.digest(TASK)
    assert sha=="9bf0f2eaf29d598fea514abd6d8e022c1f033150964fc97a15c717653ef0bba0"
    assert sha.upper() in SIGN.read_text(encoding="utf-8-sig")
    old=read(PRE/"专项总账与验收.json")
    assert old["cumulative"]==PRIOR and old["dual_quasi_static_cert"] and old["robot_promoted"]==0
    assert len(n.readl(PRE/"逐次求解合并账.jsonl"))==71
    mf=PRE/"结项文件_SHA256.json"
    ma=read(mf)
    assert len(ma)==39 and all(n.digest(PRE/k)==v for k,v in ma.items())
    oldreg=read(PRE/"执行登记与输入指纹.json")
    assert json.dumps(oldreg["hardware"],sort_keys=True)==json.dumps(e.spec(),sort_keys=True)
    pins=[TASK,SIGN,mf,PRE/"专项结项审核记录.md",PRE/"专项总账与验收.json",PRE/"执行登记与输入指纹.json",
          *[Path(x.__file__) for x in (p,e,rc,rm,u,s)],*list(PRE.glob("*_33及65点独立重建.json")),
          *list(PRE.glob("*_离地短段逐案.json"))]
    write("执行登记与冻结模型.json",dict(prior=PRIOR,approved=LIMIT,targets=TARGET,formal_limits=HARD,
        signs=SIGN,task=TASK,pinned={f.as_posix():n.digest(f) for f in pins},frozen=e.spec(),source_manifest_count=len(ma),
        B_method="full 162-sample fixed pose replay using contiguous pressure rectangles; preserve resultant and CoP, reallocate force only if needed",
        C_local_bound_xyz_rpy=POS,pose_domain=s.BOUNDS,C_seeds=SEEDS,
        C_profile_count_max=MAXPLAN,C_iteration_cap_per_solve=MAXITER,
        C_priority=["ground","air2.5","air5","active constrained interval"],
        assumption="within sole movement chart of previous witness; fixed original installation, mass and actuation",
        posture_interpolant="same path PCHIP and by sections scaled incremental displacement; exact same E0 and seam",
        D="17+33+65, from zero to 5 mm with no more than .3125 mm spacing, matched side order",
        E="fresh finite-grid LP plus independent virtual work at actual critical frames",
        interface="user forwards pack to existing SolidWorks conversation; no work dispatched here",
        count_rule="actual exterior solves only, log start and return separately",time=n.time_stamp()))


def vals(x):
    a=np.array(x["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])
    facet=(POLY@a[:,:2].T).max()/FACET
    return np.array([x["peak_Nm"],np.max(abs(np.asarray(x["state"]["motor_angles_deg"]))),
                     abs(a[:,1]).max(),facet,max(x["peak_pressure_kPa"])])


def frame(x,pose=None,path=None):
    return p.fframe(x["side"],x["pose"] if pose is None else pose,x["stage"],x["node"],
                    x["lift_m"],x["zero"],x["s"],path or x["path_id"])


def tag(x):
    return [x["side"],x["stage"],x["node"],x["s"],1000*x["lift_m"]]


def finite(lo,d,n,center,nominal):
    # A convex blend of adjacent uniform contiguous strips, same first
    # moment as the requested center. Fixed strip width used across path.
    desired=center-(lo+d*(nominal-1)*.5)
    lower=int(np.floor(desired/d+1.e-10))
    w=desired/d-lower
    if lower<0 or lower+nominal>n or (w>1.e-8 and lower+nominal==n):
        return None
    w=float(np.clip(w,0.,1.))
    out=np.zeros(n)
    out[lower:lower+nominal]+=(1.-w)/nominal
    if w>1.e-10:
        out[lower+1:lower+1+nominal]+=w/nominal
    return out


def smooth_cells(st,old,force=None):
    # World soles remain flat and anchored. This is a zero-horizontal-force
    # cop-preserving repack. It is always rechecked by the full contact model.
    gr=np.asarray(old["ground_grid_N"]).reshape(2,CELLS,3)
    N=gr[:,:,2].sum(axis=1) if force is None else np.asarray(force)
    f0=st["stance"][:,:2]
    xyz=GRID[:,:,:2].reshape(CELLS,2)
    local=np.empty((2,2))
    for j in (0,1):
        oldn=gr[j,:,2].sum()
        local[j]=gr[j,:,2]@xyz/oldn if oldn>1.e-8 else [-.0475,0.]
    cm=st["st"]["cg"][:2]
    # Exact static resultant at the specified normal share.
    local+=cm - (N@(f0+local))/TOTAL
    result=np.zeros((2,36,20,3))
    for j in (0,1):
        if N[j]<=1.e-9:
            continue
        X=finite(GRID[0,0,0],.005,36,local[j,0],9)
        Y=finite(GRID[0,0,1],.005,20,local[j,1],12)
        if X is None or Y is None:
            return None
        result[j,:,:,2]=N[j]*np.outer(X,Y)
    return result.reshape(NGRID,3)


def A():
    if not (HERE/"执行登记与冻结模型.json").is_file():
        register()
    a0=prev()
    cfg,bd=u.setup();wt=e.spec();lp=Budget("A","原路径和容量回归")
    out={}
    for side,track in a0.items():
        sel=[track[0],track[64],track[72],track[-1],max(track,key=lambda r:vals(r)[1])]
        rows=[]
        for name,z in zip(WATCH,sel):
            f=frame(z)
            rebuild=p.check(lp,cfg,bd,wt,f,f"{side}/{name}/frozen",values=z["ground_grid_N"])
            reflow=p.check(lp,cfg,bd,wt,f,f"{side}/{name}/independent",ref=np.asarray(z["ground_grid_N"]),
                           method="highs-ipm")
            assert rebuild["accepted"] and reflow["accepted"]
            delta=float(max(abs(vals(rebuild)-vals(z))))
            assert delta<1.e-6,(name,delta)
            rows.append(dict(name=name,tag=tag(z),frozen=rebuild,independent=reflow,original_output_delta=delta,
                             before=vals(z)))
        v=np.array([vals(r) for r in track])
        assert abs(v[:,0].max()-10.8815764)<1.e-6 and abs(v[:,1].max()-48.998)<1.e-6
        assert abs(v[:,2].max()-15.9952)<.0001 and abs(v[:,3].max()-.999799)<.000002
        assert abs(v[:,4].max()-80.)<1.e-8
        out[side]=dict(checks=rows,worst=v.max(axis=0),count=len(track))
        print("A",side,v.max(axis=0),flush=True)
    write("A_原路径和分面回归.json",out)


def score(x):
    return float(np.max((vals(x)-TARGET)/DELTA))


def actual_press(lp,cfg,bd,wt,f,old,target_pressure=None):
    st=u.state(cfg,bd,f["side"],f["pose"],f["lift_m"])
    if st is None:
        return dict(f,accepted=False,issue="closure")
    st1,_=rm.local_state(st,wt)
    g=smooth_cells(st1,old)
    trial=None
    if g is not None:
        trial=p.check(lp,cfg,bd,wt,f,"smooth pressure exact certificate",values=g)
        if trial["accepted"] and (target_pressure is None or max(trial["peak_pressure_kPa"])<=target_pressure+1.e-7):
            return dict(trial,pressure_protocol="continuous fixed-width separable rectangles")
    r=p.check(lp,cfg,bd,wt,f,"finite pressure redistribution with bounded peak",
              ref=np.asarray(old["ground_grid_N"]) if g is None else g,pressure_cap=target_pressure)
    if r["accepted"]:
        return dict(r,pressure_protocol="statically reallocated finite pressure")
    if trial is not None and trial["accepted"]:
        return dict(trial,pressure_protocol="exact grid with formal pressure cap")
    return r


def B():
    assert (HERE/"A_原路径和分面回归.json").is_file()
    a0=prev()
    cfg,bd=u.setup();wt=e.spec();lp=Budget("B","固定姿态双侧配载")
    result={}
    new_E0=actual_press(lp,cfg,bd,wt,frame(a0["R"][0]),a0["R"][0],75.)
    assert new_E0["accepted"]
    for side,track in a0.items():
        z=[dict(new_E0,side=side,path_id=f"Bfixed_{side}")]
        for x in track[1:]:
            y=actual_press(lp,cfg,bd,wt,frame(x,path=f"Bfixed_{side}"),x,75.)
            if not y["accepted"]:
                y=p.check(lp,cfg,bd,wt,frame(x,path=f"Bfixed_{side}"),"preserved original force witness",values=x["ground_grid_N"])
                y["pressure_protocol"]="archive preserved"
            assert y["accepted"]
            y["baseline_values"]=vals(x)
            z.append(y)
        well=np.array([vals(f) for f in z]).max(axis=0)
        out=dict(worst=well,count=len(z),peak_delta=well-np.array([vals(x) for x in track]).max(axis=0),
                 accepted=True,goals=(well<=TARGET+1.e-7),press_protocols=dict(Counter(f["pressure_protocol"] for f in z)))
        result[side]=out
        write(f"B_{side}_全程定姿重配.json",z)
        print("B",side,out,flush=True)
    write("B_双侧配载与五目标.json",result)


if __name__=="__main__":
    with n.free_roll_model():
        A()
        B()

