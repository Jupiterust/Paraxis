"""Frozen AA2 path inputs, accounting and kinematics."""
from pathlib import Path
import sys
import json
import numpy as np
from itertools import product
from collections import Counter
from scipy.optimize import linprog, minimize
from scipy.interpolate import PchipInterpolator

HERE=Path(__file__).resolve().parent
BASE=HERE.parent
OLD=BASE/"第六轮_O7P7带足踝质量单足端点与驱动布置"
CONTACT=BASE/"第六轮_O7P7真实足踝机构双侧回代"
IDEAL=BASE/"第六轮_O7P7双侧单足连续卸载"
Q=BASE/"第六轮_任务书待联合审核"
STEM="Paraxis_O7P7原布置AA2双侧连续卸载与5毫米离地接续专项"
TASK=Q/(STEM+"_正式执行任务书_v1.0_待三方签批.md")
SIGN=Q/(STEM+"_v1.0_三方签批记录.md")
sys.path.insert(0,str(OLD))
import endpoint_model as e
import endpoint_guard as guard
from endpoint_audit import arow,check_law
rc,rm,n,u,s=e.rc,e.rm,e.n,e.u,e.s
CAP,TOTAL=e.CAP,e.TOTAL
PHASES={"A":80,"B":480,"C":300,"D":140}
PRIOR=10748
SIDES=e.SIDES
EVENTS=e.EVENTS
NGRID,CELLS=rm.NGRID,rm.CELLS
POLY,FACET=e.POLY,e.FACET_BOUND
PLANS=("archive_warp","linear","smooth","late_retarget","mid_retarget")
LIFT_STYLES=("linear","guarded_piecewise","raised_interior")
FROZEN="AA2"


def read(fn):
    return n.read_json(fn if isinstance(fn,Path) else HERE/fn)


def write(fn,obj):
    n.dump(HERE/fn,obj)


def stream(fn,obj):
    n.stream(HERE/fn,obj)


def logs():
    return [dict(file=p.name,**v) for p in sorted(HERE.glob("调用_*.jsonl")) for v in n.readl(p)]


class Budget:
    def __init__(self,key,name):
        self.key=key
        self.file=f"调用_{key}_{name}.jsonl"
        self.done=f"返回_{key}_{name}.jsonl"
        assert not (HERE/self.file).is_file()
        before=logs()
        self.limit=min(PHASES[key]-sum(x["package"]==key for x in before),
                       1000-len(before),24000-PRIOR-len(before))
        self.count=0

    def run(self,kind,label,solver,*data,**kw):
        if self.count>=self.limit:
            raise RuntimeError(f"budget limit reached {self.key}")
        self.count+=1
        rec=dict(package=self.key,call=self.count,kind=kind,label=label,time=n.time_stamp())
        stream(self.file,rec)
        v=None
        try:
            v=solver(*data,**kw)
            return v
        finally:
            stream(self.done,dict(rec,status=getattr(v,"status","exception"),iterations=getattr(v,"nit",None)))

    def lp(self,label,p,method="highs-ipm",seconds=16.):
        return self.run(method,label,linprog,p["obj"],A_ub=p["ub"],b_ub=p["u"],
                        A_eq=p["eq"],b_eq=p["b"],bounds=p["bounds"],method=method,
                        options=dict(time_limit=seconds,primal_feasibility_tolerance=1.e-9,dual_feasibility_tolerance=1.e-9))


def start():
    prior=read(OLD/"专项关口总账.json")
    assert prior["cumulative"]==PRIOR and prior["recommended"]==[FROZEN]
    assert len(n.readl(OLD/"合并调用账.jsonl"))==116
    note=n.digest(TASK)
    assert note=="953ea568af00b3e659fdcd7ba60150fe1cda34bff63b6c9b504fd6822384b752"
    assert note.upper() in SIGN.read_text(encoding="utf-8-sig")
    pin={}
    for folder,file,count in ((OLD,"结项输出_SHA256.json",34),(CONTACT,"结项文件_SHA256.json",63),
                              (IDEAL,"结项文件_SHA256.json",51)):
        p=folder/file
        a=read(p)
        assert len(a)==count and all(n.digest(folder/k)==v for k,v in a.items())
        pin[p.as_posix()]=n.digest(p)
    locked=read(OLD/"执行登记与锁定输入.json")
    wt=e.spec()
    assert json.dumps(wt,sort_keys=True)==json.dumps(locked["hardware"],sort_keys=True)
    assert abs(2.*sum(x["kg"] for x in wt["parts"])-1.74)<1.e-12
    pin.update({p.as_posix():n.digest(p) for p in [TASK,SIGN,OLD/"临界内缩复配及理想层必要扳手.json",
          OLD/"独立验收与三层复算.json",OLD/"执行登记与锁定输入.json",OLD/"专项关口总账.json",OLD/"合并调用账.jsonl",
          CONTACT/"项目签批_冻结候选与运行登记.json",IDEAL/"路径验收与约束审计.json",
          *[Path(q.__file__) for q in (e,guard,rc,rm,u,s)]]})
    write("执行登记与输入指纹.json",dict(timestamp=n.time_stamp(),task=TASK,approval=SIGN,source_fingerprints=pin,
        geometry="O7P7",hardware=wt,source_archives=148,total_start=PRIOR,limits=PHASES,
        position_rad_bounds=s.BOUNDS,seeds=PLANS,Lift_styles=LIFT_STYLES,
        first_B_pass_per_side=dict(knot_counts=17,max_options=5,max_fixed_LP_calls=90,hard_side_cap=240),
        B_local_repair=dict(starts_per_node=2,max_iterations_each=36,only_if_direct_attempts_fail=True),
        C_plan="33 frozen even knots; sample additional upper-bound and contact checks at all 32 midpoints if allowed",
        C_lift=dict(knots_mm=[0,1.25,2.5,3.75,5.],midpoints_mm=[.625,1.875,3.125,4.375],
            minimal_rule="same start allocation and geometry, flat raising free foot, guarded pose as alternate",
            max_local_outer_iterations=32),
        split_workflow="B and C use both equal opportunities, bounded try other shape only where strict check failed",
        time_axis="dimensionless progress, no rate constraint",passes="fixed AA2 with full capacity and finite pressure",
        interpolation_base="PCHIP in a single angular chart for the archived knots; linear or smooth alternatives",
        interpolation_load="node grid guided by previous load and fixed-grid handoff interpolant plus contact wrench corrections",
        count_rule="actual exterior numerical optimize/LP logged before invocation. Kinematics analytical and direct algebra not charged"))


def fframe(side,pose,stage,node,z=0.,zero=False,sample=0.,path=None):
    return dict(side=side,pose=np.asarray(pose),stage=stage,node=node,lift_m=z,zero=zero,s=sample,
                path_id=path or ("AA2-"+side))


def check(log,cfg,bundle,wt,f,tag,*,ref=None,method="highs-ipm",values=None,pressure_cap=None):
    if pressure_cap is None:
        return rc.evaluate(log,cfg,bundle,f,wt,"actual",reference=ref,method=method,label=tag,
                           validate_given=values)
    if values is not None:
        raise ValueError("Cannot change pressure bound in fixed-vector checks")
    side=f["side"]
    st=u.state(cfg,bundle,side,f["pose"],f["lift_m"])
    issue=u.geom(st,side,f["lift_m"])
    info=dict(f,candidate=wt["id"],accepted=False,issue=issue,source=tag,layer="actual")
    if issue:
        if st is not None:
            info["geometry_margins"]=s.geometry_margin(st)
        return info
    mat,ids,hw,h,st1=rc.build(st,bundle,side,f["zero"],f["lift_m"],wt,"actual")
    bd=list(mat["bounds"])
    for k in range(2,len(bd)-1,3):
        bd[k]=(0.,min(bd[k][1],pressure_cap/40.))
    mat["bounds"]=bd
    job=mat if ref is None else u.proximity(mat,ids,ref)
    r=log.lp(tag,job,method=method)
    if not r.success:
        return dict(info,issue=f"LP_pressure{pressure_cap}_{r.status}",message=r.message)
    info.update(rc.metrics(st1,mat,ids,r.x[:len(mat["obj"])],hw,h,wt,side,f["zero"]))
    return info


def audit_against(row,old):
    assert row["accepted"],row["issue"]
    for k in ("foot_load_N","net_legs_Nm","ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"):
        assert max(abs(np.asarray(row[k])-old[k]).ravel())<1.e-6,k
    assert abs(row["state"]["ankle_closure_mm"]-old["state"]["ankle_closure_mm"])<1.e-7
    assert abs(row["hw"]["remaining_after_kg"]-2.169)<.001
    assert np.max((POLY@np.asarray(row["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[:,:2].T)/FACET)<=1+1.e-7


def regression():
    if not (HERE/"执行登记与输入指纹.json").exists():
        start()
    cfg,bd=u.setup()
    wt=e.spec()
    old=read(OLD/"独立验收与三层复算.json")
    guard_points=read(OLD/"临界内缩复配及理想层必要扳手.json")
    branch=e.source()
    log=Budget("A","唯一E0与双侧端点")
    st=next(r for r in old["checks"] if r["event"]=="E0")["complete"]["actual"]
    f=fframe("R",st["pose"],"B17",0)
    initial=check(log,cfg,bd,wt,f,"E0 locked archived allocation",values=st["ground_grid_N"])
    audit_against(initial,st)
    assert abs(initial["peak_Nm"]-4.745383)<1.e-6 and np.max(abs(np.asarray(initial["foot_load_N"])[:,2]-73.575))<1.e-6
    alt=check(log,cfg,bd,wt,f,"E0 independent",method="highs-ds")
    assert alt["accepted"]
    q={}
    for side,event in product(SIDES,EVENTS):
        z=0. if event=="ground" else .005
        prior=next(r for r in old["checks"] if (r["side"],r["event"])==(side,event))
        saved=next(r for r in guard_points if (r["side"],r["event"])==(side,event))
        item={}
        for tag,ar in (("peak",prior["complete"]["actual"]),("interior",saved["supplemental_pose"]["fresh"])):
            f=fframe(side,ar["pose"],"B17" if not z else "lift",16 if not z else 8,z,True,1.)
            restored=check(log,cfg,bd,wt,f,f"{side}/{event}/{tag}/frozen",values=ar["ground_grid_N"])
            audit_against(restored,ar)
            fresh=check(
                log,cfg,bd,wt,f,f"{side}/{event}/{tag}/independent",
                ref=np.asarray(ar["ground_grid_N"]),method="highs-ipm")
            audit_against(fresh,ar)
            item[tag]=dict(original=restored,independent=fresh,archived_path=branch[side]["id"])
        q[side+"/"+event]=item
        print("A",side,event,item["interior"]["original"]["peak_Nm"],item["interior"]["original"]["margins"]["active49_deg"],flush=True)
    write("A_唯一E0及双侧端点复现.json",dict(passed=True,E0=initial,E0_independent=alt,endpoints=q))
    print("A",log.count,"pass",flush=True)


if __name__=="__main__":
    with n.free_roll_model():
        regression()

