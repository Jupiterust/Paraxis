"""Final four-point geometry, fixed-pose capacity LP and direct posture epigraph."""
import sys
from pathlib import Path
from functools import lru_cache
from datetime import datetime
from itertools import product
from collections import Counter
import numpy as np
from scipy import sparse

HERE=Path(__file__).resolve().parent
BASE=HERE.parent
OLD_DIR=BASE/"第六轮_OC_PE有限扩展网格与足踝联合裕量"
sys.path.insert(0,str(OLD_DIR))
import x_core as x
import x_diag as xd
from x_screen import setup_pose
c,cv,cr,cw,s,j,n,search=x.c,x.cv,x.cr,x.cw,x.s,x.j,x.n,x.search
CAP=11.16
TOTAL=147.15
OLD=9794
LIMIT=dict(replay=24,search=176,tier=80,compat=48,verify=72)
PER=dict(search=44,tier=20)
EV=("ground","air")
SIDES=("R","L")
IDS=("O6P6","O7P6","O6P7","O7P7")
TASK=BASE/"第六轮_任务书待联合审核"/"Paraxis_OC与PE收尾扩展及足踝最低力矩需求专项_正式任务书_v1.0_待三方签批.md"
SIGN=TASK.with_name("Paraxis_OC与PE收尾扩展及足踝最低力矩需求专项_v1.0_三方签批记录.md")
x.HERE=HERE;x.LIMIT=LIMIT;x.OLD=OLD
read,lines,dump,emit,tab,calls=x.read,x.lines,x.dump,x.emit,x.tab,x.calls


class Ledger(x.Ledger):
    def __init__(self,pkg,name,basis="highs-ds"):
        had=calls()
        super().__init__(pkg,name)
        self.cap=min(self.cap,400-len(had))
        self.basis=basis
    def run(self,solver,key,fn,*a,**kw):
        if self.pkg in PER and (self.point is None or self.by_point[self.point]>=PER[self.pkg]):
            raise RuntimeError(f"authorized point quota: {self.pkg}/{self.point}")
        return super().run(solver,key,fn,*a,**kw)
    def lp(self,key,mat,obj=None,method=None):
        return super().lp(key,mat,obj,self.basis if method is None else method)


def configs():
    return {r["id"]:r for r in read("执行登记与输入指纹.json")["geometries"]}


def reg():
    assert n.digest(TASK)=="d0ceed7e8e5bfada0a8e08df064f7e0624e53fa8c22ce38de86ea0a34d5c8a1e"
    assert "三方签批齐备" in SIGN.read_text(encoding="utf-8-sig")
    book=n.read_json(OLD_DIR/"验收与追溯.json")
    assert book["total_R6"]==OLD and len(n.readl(OLD_DIR/"合并调用账.jsonl"))==453
    known=n.read_json(OLD_DIR/"结项文件_SHA256.json")
    assert all(n.digest(OLD_DIR/k)==v for k,v in known.items())
    cross=n.read_json(OLD_DIR/"代表点临界档独立压力及虚功复核.json")
    f=n.read_json(OLD_DIR/"九点正式独立验收.json")["points"]["O6P6"]
    low=n.read_json(OLD_DIR/"最佳代表16档限幅余载重选.json")
    seeds=[]
    for e,side in product(EV,SIDES):
        prior={tier:next(z for z in cross if (z["id"],z["event"],z["side"],z["tier"])==("O6P6",e,side,tier))
               for tier in (21,16)}
        seeds.append(dict(event=e,side=side,cap21=prior[21],cap16=prior[16],
                          formal=f[e]["proof_"+side]["pose"]))
    e0=n.read_json(OLD_DIR/"执行登记与输入指纹.json")["stand_seed"]
    geo=[c.geometry_cfg(id,{"OC":-int(id[1])/100.,"PE":-int(id[3])/100.}) for id in IDS]
    refs=[TASK,SIGN,OLD_DIR/"结项文件_SHA256.json",OLD_DIR/"专项联合结项归档记录.md",
          OLD_DIR/"验收与追溯.json",OLD_DIR/"合并调用账.jsonl",OLD_DIR/"代表点临界档独立压力及虚功复核.json",
          OLD_DIR/"最佳代表16档限幅余载重选.json",OLD_DIR/"九点正式独立验收.json",
          OLD_DIR/"450四轮及双脚收纳见证.jsonl",c.SOURCE_GEO,c.HERE/"CAD电机中心映射.json",
          *[Path(z.__file__) for z in (x,xd,c,cv,cw,s,n,search)]]
    dump("执行登记与输入指纹.json",dict(task=TASK,approval=SIGN,timestamp=datetime.now().astimezone().isoformat(timespec="seconds"),
          prior_calls=OLD,budgets=LIMIT,per_geometry=PER,old_hash_entries=len(known),geometries=geo,poses=seeds,old_partial=low,
          E0=e0,hashes={p.as_posix():n.digest(p) for p in refs},domain=s.BOUNDS,
          phases=["same pose continuous t at archived 21","same pose continuous t at archived 16","same pose formal seed",
                  "three direct posture refinements, starting in this same order","bounded mirror check","independent E1 and explicit 16"],
          optimize_limit_per_seed=45,max_iterations_per_event_side=135,
          full_precision=dict(continuous_leg=CAP,pressure_kPa=80,absolute_active_deg=49,theta_range_deg=[80,100]),
          contact="right or left fixed sole; actual grid and ideal local CPE transfer; 147.15 N; unilaterality",
          wheel_angles_deg=list(range(-100,101,2))))


def support_side(side):return 1 if side=="R" else 0


def ready(cfg,st,side,event):
    if st is None:return "closure"
    z=st if side=="R" else dict(st,pressure_lowest_m=st["pressure_lowest_m"][::-1])
    geometry=s.strict(z,airborne_left=x.lift(event)>0.)
    if geometry:return geometry
    if abs(st["motor_deg"]).max()>49.+1e-7:return "active49"
    return None


def pressure(log,cfg,setup,event,side,pose,tag,capacity=None):
    des,sc,feet,law,nt=setup
    st=setup_pose(cfg,setup,pose,side,event)
    issue=ready(cfg,st,side,event)
    base=dict(accepted=False,issue=issue,pose=pose,side=side,event=event,capacity_constraint_Nm=capacity)
    if st is not None:base.update(geometry=n.frame_data(st))
    if issue:return base
    k=support_side(side)
    mode=(("E","") if k==0 else ("","E"))
    a=n.build(st,des,mode,law,reference="local_CPE",mass=15.,method="body_only",cap=CAP)
    if a is None:return dict(base,issue="pressure_grid")
    bd=list(a["bounds"])
    bd[2:-1:3]=[(0.,hi*.8) for _,hi in bd[2:-1:3]]
    a=dict(a,bounds=bd)
    lever=-a["qF"][[1,4]]
    p0=-a["q"][[1,4]]
    nc=len(bd)
    U=sparse.hstack([a["ub"],sparse.csr_matrix((len(a["u"]),1))],format="csr")
    V=sparse.csr_matrix(np.column_stack([np.r_[lever,-lever],-np.ones(4)]))
    actual=dict(a,eq=np.column_stack((a["eq"],np.zeros(len(a["b"])))),
                ub=sparse.vstack((U,V),format="csr"),u=np.r_[a["u"],-p0,p0],
                bounds=bd+[(0.,40. if capacity is None else capacity)],obj=np.r_[np.zeros(nc),1.])
    r=log.lp(tag,actual)
    if not r.success:return dict(base,issue="LP_"+str(r.status),solver_message=r.message)
    q=s.detailed(st,a,r.x[:-1],certificate=True)
    for p in q["pressure_and_traction_certificate"]:
        p["pressure_kPa"]=100.*p["force_N"][2]/p["normal_cap_N"]
        p["diagnostic_normal_cap_N"]=p["normal_cap_N"]*.8
    t=float(max(abs(np.asarray(q["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[:,1])))
    marg=s.margins(q,dict(state=st),CAP);marg.update(pressure_kPa=80.-max(q["peak_pressure_kPa"]),
                active49_deg=49.-abs(st["motor_deg"]).max(),capacity16_Nm=16.-t)
    valid=s.is_valid(q,False,CAP) and max(abs(q["foot_load_N"][1-k]))<=1e-5 and (
           abs(q["foot_load_N"][k][2]-TOTAL)<=1e-5 and max(q["peak_pressure_kPa"])<=80.+1e-6 and
           abs(t-r.x[-1])<=1e-6 and (capacity is None or t<=capacity+1e-7))
    return dict(q,accepted=bool(valid),issue=None if valid else "LP_residual",pose=pose,side=side,event=event,
                pitch_capacity_Nm=t,epigraph_Nm=r.x[-1],capacity_constraint_Nm=capacity,geometry=base["geometry"],
                margins=marg,mass_model=st["mass_definition"])


def replay():
    a=read("执行登记与输入指纹.json");cfg=configs()["O6P6"];rows=[]
    xd.modes();log=Ledger("replay","归档21_16和余载")
    with n.free_roll_model(),log.at("O6P6"):
        setup=c.case_setup(cfg)
        for item in a["poses"]:
            e,side=item["event"],item["side"]
            for k in (21,16):
                old=item[f"cap{k}"]
                q=x.gd.check(log,f"{e}/{side}/{k}",setup,cfg,f"coupled{k}",e,side,old["pose"],x.lift(e))
                dy=q.get("peak_Nm",1e5)-old["fit"]["peak_Nm"]
                dp=abs(np.asarray(q["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[:,1]).max()-abs(np.asarray(old["fit"]["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[:,1]).max() if q["accepted"] else 1e5
                rows.append(dict(event=e,side=side,label=k,delta_leg_Nm=dy,delta_pitch_Nm=dp,old=old["fit"]["peak_Nm"],
                    new=q,passed=q["accepted"] and abs(dy)<.0005 and abs(dp)<.0005))
        for item in a["old_partial"]:
            e="remaining";side=item["side"]
            q=x.gd.check(log,f"{side}/residual",setup,cfg,"coupled16",e,side,item["pose"],0.)
            delta=q.get("unload_normal_N",1e5)-item["fit"]["unload_normal_N"]
            rows.append(dict(event=e,side=side,label=16,delta_residual_N=delta,new=q,
                             passed=q["accepted"] and abs(delta)<.0005))
    good=all(r["passed"] for r in rows)
    dump("前序回归及开工关口.json",dict(passed=good,checks=rows))
    print("replay",good,len(rows),[(r["event"],r["side"],r["label"],r.get("delta_leg_Nm",r.get("delta_residual_N"))) for r in rows],flush=True)
    if not good:raise SystemExit("Previous evidence differs, stop at regression")


def optimize(log,cfg,setup,e,side,x0,tag,maxiter=45,leg_limit=CAP):
    k=support_side(side)
    scale=search.BODY
    # Fixed flat sole and one support: the net ground wrench is uniquely
    # determined by gravity and COM, so joint outputs and axial pitch for
    # that pose are independent of the detailed pressure allocation.
    hull=.8*j.p.support_value(TOTAL/.8)/TOTAL
    @lru_cache(maxsize=100)
    def data(coord):
        st=setup_pose(cfg,setup,coord,side,e)
        if st is None:return np.full(8,100.),np.full(2,60.),np.full(9,-40.),np.full(4,-1.),np.full(len(hull),-1.)
        cg,g,foot,*_=s.load_setup(st)
        xy=search.coP_fixed(st,k,cg)
        point=np.r_[cg[:2],0.]
        force=np.zeros((2,3));force[k,2]=TOTAL
        tau,*_=s.map_components(st,force,np.cross(point-st["E"],force),g,foot)
        p=n.gravity_axis(st,.18)
        p[k]+=np.einsum("ij,ij->i",st["axes"][k],np.cross(point-st["base"][k],force[k]))
        margins=s.geometry_values(st).copy()
        margins[3]-=(1.+1.e-5)/3.
        return tau.ravel(),-p[:,1],margins,np.r_[xy-s.FOOT_LIMITS[0],s.FOOT_LIMITS[1]-xy],hull-search.dirs@xy
    def ine(v):
        t,p,g,cop,h=data(tuple(v[:6]*scale+s.E0))
        return np.r_[g,cop/.025,(h-2.e-8)/.025,(leg_limit-1.e-5-t)/3.,(leg_limit-1.e-5+t)/3.,
                     v[-1]-p/20.,v[-1]+p/20.]
    b=np.vstack(((s.BOUNDS-s.E0[:,None])/scale[:,None],[0.,3.]))
    start=np.r_[(np.asarray(x0)-s.E0)/scale,max(abs(data(tuple(x0))[1]))/20.+.025]
    start=np.clip(start,b[:,0],b[:,1])
    path=[]
    def step(v):path.append(dict(pose=v[:6]*scale+s.E0,pitch_var_Nm=v[-1]*20.,scaled_margin=float(ine(v).min())))
    r=log.run("SLSQP_pitch_epigraph",tag,j.minimize,lambda v:v[-1],start,
          method="SLSQP",bounds=b,constraints={"type":"ineq","fun":ine},callback=step,
          options=dict(maxiter=maxiter,ftol=3.e-10,eps=1.e-8))
    return r.x[:6]*scale+s.E0,dict(status=int(r.status),message=r.message,nit=r.nit,nfev=r.nfev,
                    requested=maxiter,objective_pitch=r.x[-1]*20.,lower_constraint=float(ine(r.x).min()),trace=path)


if __name__=="__main__":
    reg();replay()

