"""Approved −4/−5/−6 percent OC/PE study, using the locked reference model."""
import sys, json, csv
from pathlib import Path
from datetime import datetime
from collections import Counter
from contextlib import contextmanager
from itertools import product
import numpy as np

HERE=Path(__file__).resolve().parent
BASE=HERE.parent
PRE=BASE/"第六轮_组合1附近OC_PE定向局部网格"
Q=BASE/"第六轮_任务书待联合审核"
TASK=Q/"Paraxis_OC与PE有限扩展网格及足踝联合裕量专项_正式任务书_v1.0_待三方签批.md"
SIGN=Q/"Paraxis_OC与PE有限扩展网格及足踝联合裕量专项_v1.0_三方签批记录.md"
sys.path.insert(0,str(PRE))
import grid_core as g
import grid_diag as gd
import grid_screen as gs
c,cv,cr,cw,s,j,n,search=g.c,g.cv,g.cr,g.cw,g.s,g.j,g.n,g.search
CAP=11.16
OLD=9341
LIMIT=dict(replay=40,screen=200,diag=320,compat=100,verify=140)
BASE_ID="O4P4"
REF_ID="O4P3"
ARM=(4,5,6)
EV=("ground","air")
SIDES=("R","L")
RANGE=(-100,101,2)
LEVEL_CAPS=(21,16,12,8)


def read(name):
    return n.read_json(HERE/name)


def lines(name):
    return n.readl(HERE/name)


def dump(name,obj):
    with (HERE/name).open("x",encoding="utf8") as f:
        json.dump(obj,f,default=n.jsval,ensure_ascii=False,allow_nan=False,indent=2)
        f.write("\n")


def emit(name,obj):
    with (HERE/name).open("a",encoding="utf8") as f:
        f.write(json.dumps(obj,default=n.jsval,ensure_ascii=False,allow_nan=False)+"\n")


def tab(name,rows):
    cols=list(dict.fromkeys(k for r in rows for k in r))
    with (HERE/name).open("x",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fieldnames=cols);w.writeheader()
        for r in rows:
            w.writerow({k:json.dumps(v,default=n.jsval,ensure_ascii=False,allow_nan=False)
                         if isinstance(v,(list,dict,tuple,np.ndarray)) else v for k,v in r.items()})


def calls():
    return [dict(file=p.name,**r) for p in sorted(HERE.glob("调用_*.jsonl")) for r in n.readl(p)]


class Ledger:
    def __init__(self,pkg,name):
        self.pkg=pkg;self.name=f"调用_{pkg}_{name}.jsonl"
        if (HERE/self.name).exists():raise FileExistsError(self.name)
        prior=calls()
        self.cap=min(LIMIT[pkg]-sum(a["package"]==pkg for a in prior),800-len(prior),24000-OLD-len(prior))
        self.by_point=Counter(x["point"] for x in prior if x["package"]==pkg)
        self.count=0;self.point=None
    @contextmanager
    def at(self,key):
        last=self.point;self.point=key
        try:yield
        finally:self.point=last
    def run(self,solver,key,fn,*a,**kw):
        if self.count>=self.cap or (self.pkg=="screen" and self.by_point[self.point]>=22):
            raise RuntimeError(f"authorized quota: {self.pkg}/{self.point}/{key}")
        self.count+=1;self.by_point[self.point]+=1
        status="exception";nit=None
        try:
            r=fn(*a,**kw);status=int(r.status);nit=getattr(r,"nit",None)
            return r
        finally:
            emit(self.name,dict(call=self.count,package=self.pkg,point=self.point,solver=solver,key=key,
                    status=status,iterations=nit,time=datetime.now().astimezone().isoformat(timespec="seconds")))
    def lp(self,key,mat,obj=None,method="highs-ipm"):
        return self.run(method,key,j.linprog,mat["obj"] if obj is None else obj,
          A_eq=mat["eq"],b_eq=mat["b"],A_ub=mat["ub"],b_ub=mat["u"],bounds=mat["bounds"],
          method=method,options={"time_limit":8.,"primal_feasibility_tolerance":1e-9,"dual_feasibility_tolerance":1e-9})


def configs():
    return {a["id"]:a for a in read("执行登记与输入指纹.json")["configurations"]}


def foil():
    return c.geometry_cfg(REF_ID,{"OC":-.04,"PE":-.03})


def lift(e):return .005 if e=="air" else 0.
def flip(x,side):return np.asarray(x)*(c.BODY_MIRROR if side=="L" else 1.)
def opposite(side):return "L" if side=="R" else "R"
def peak(x):return x.get("peak_Nm",1e4)


def register():
    assert n.digest(TASK)=="3f169129278be6b0a9e4f37f1d68045df457246638417c53b2a3fb5b51ecc8ca"
    assert "三方签批齐备" in SIGN.read_text(encoding="utf-8-sig")
    assert n.read_json(PRE/"验收与追溯.json")["cumulative"]==OLD and len(n.readl(PRE/"合并调用账.jsonl"))==437
    prior_index=n.read_json(PRE/"结项文件_SHA256.json")
    assert all(n.digest(PRE/k)==v for k,v in prior_index.items())
    pp=n.read_json(PRE/"独立双侧验收与汇总.json")["results"]
    b=pp[BASE_ID]
    da=n.readl(PRE/"代表点诊断逐案.jsonl")
    diag={event:next(r for r in da if r.get("condition")=="joint21" and r["stage"]=="reselected"
                      and (r["id"],r["event"],r["side"])==(BASE_ID,event,"R") and r["result"]["accepted"])["pose"]
              for event in EV}
    older=c.BASE/"第六轮_腿部与足踝联合力矩可行域"
    src=older/"典型踝轴上限联合前沿独立复核.json"
    low_pitch={q["seed"]:q["pose"] for q in n.read_json(src) if q["seed"]=="R5" or
               (q["seed"]=="R7" and q["ankle_caps"]==[2.0,16.0])}
    assert set(low_pitch)=={"R5","R7"}
    adopted=[c.geometry_cfg(f"O{oc}P{pe}",{"OC":-oc/100.,"PE":-pe/100.}) for oc,pe in product(ARM,ARM)]
    reg0=n.read_json(PRE/"执行登记与输入指纹.json")
    paths=[TASK,SIGN,PRE/"结项文件_SHA256.json",PRE/"验收与追溯.json",PRE/"合并调用账.jsonl",
       PRE/"独立双侧验收与汇总.json",PRE/"代表点诊断逐案.jsonl",PRE/"450轮式收纳与四轮见证.jsonl",
       PRE/"轮式Pitch等步距扫描.jsonl",src,c.HERE/"CAD电机中心映射.json",Path(c.__file__),Path(search.__file__),
       Path(cr.__file__),Path(cw.__file__),Path(gd.__file__),Path(cv.__file__),Path(s.__file__),Path(n.__file__)]
    dump("执行登记与输入指纹.json",dict(approval=SIGN,task=TASK,prior_total=OLD,limits=LIMIT,point_screen_limit=22,
        date=datetime.now().astimezone().isoformat(timespec="seconds"),
        input_sha={p.as_posix():n.digest(p) for p in paths},archive_files=len(prior_index),
        configurations=adopted,foil=foil(),stand_seed=reg0["seeds"]["E0"],ground_and_lift_anchors="250 mm separation; same sole pose and fixed Yaw branch",
        screen_seeds={e:b[e]["proof_R"]["pose"] for e in EV},remaining_seed=b["remaining"]["proof_R"]["pose"],
        joint21_seeds=diag,joint16_alternate_seed={"ground":low_pitch["R5"],"air":low_pitch["R7"]},
        schedule=["replay O4P4 and O4P3","E0 and fair nine-point screen","independent formal pressure","all eligible fixed 16",
                  "all remaining eligible 16 bounded reselect","conditional gated 12 then 8","wheel and closure"],
        per_call_outer_max=dict(screen_zero=48,screen_partial=44,diag_zero=42,diag_partial=42),
        accumulated_limits=dict(screen_side=140,diagnostic_pose_event_side=210),pressure_note="physical kPa from original effective area",
        numeric=dict(force_N=1.e-5,moment_Nm=1.e-6,closure_m=5.e-5),
        model="15 kg, centered mass, CPE transfer once, no CAD adjustment, 9 geometric samples",
        wheel_grid=list(range(*RANGE)),data_policy="quarter-turn angles in degree exchange; source hashes preserved"))
    print("registered signed nine-point study",flush=True)


def wheel_shapes(cfg,ledger):
    """Return clearly scoped 450 geometry and force witnesses, reusing logged wheel contact model."""
    ds,sc,_,law,nt=c.case_setup(cfg)
    roots=cw.flat_geometry_roots(ds,sc,law,nt)
    records=[];scans=[]
    for root in roots:
        st=root["s"]
        base_angle=np.rad2deg(st["angles"][:,1])
        key=f"{cfg['id']}/{root['root']}"
        def examine(angle,grade,scan=None):
            test=cw.reconstruct_state(st,ds,angle)
            hull=cw.geometric_proxy(test,ds)
            fit=cw.case_load(ledger,key+f"/{grade}/{angle}",test,ds,law,basis="highs-ds")
            return dict(id=cfg["id"],root=root["root"],tested_deg=angle,grade=grade,fit=fit,
                    base_pitch_deg=base_angle,delta_from_level_deg=None if angle is None else angle-base_angle,
                    proxy=hull,status=fit["status"],ideal_hold=True,source_pick=scan)
        records.append(examine(None,0))
        grid=[]
        for a in range(*RANGE):
            cur=cw.reconstruct_state(st,ds,float(a))
            clearance=[cw.clearances(cur,ds,k) for k in (0,1)]
            grid.append(dict(pitch=a,margins_foot_mm=1000.*cur["pressure_lowest_m"],
                    min_bound_mm=min(float(np.ravel(f["guaranteed_proxy_lower_mm"]).min()) for f in clearance)))
        scans.append(dict(id=cfg["id"],root=root["root"],grid=grid))
        for grade in (20,39):
            good=[x for x in grid if min(x["margins_foot_mm"])>=grade and x["min_bound_mm"]>=0.]
            if not good:
                best=max((r for r in grid if r["min_bound_mm"]>=0.),key=lambda q:min(q["margins_foot_mm"]),default=None)
                records.append(dict(id=cfg["id"],root=root["root"],grade=grade,fit=None,status="no_sample",best=best,
                           missing_mm=None if not best else grade-min(best["margins_foot_mm"])))
                continue
            for candidate in sorted(good,key=lambda z:(abs(z["pitch"]),-z["min_bound_mm"]))[:3]:
                rec=examine(float(candidate["pitch"]),grade,candidate)
                records.append(rec)
                if rec["fit"]["accepted"]:break
    if not roots:records.append(dict(id=cfg["id"],grade=0,fit=None,status="no_horizontal_root"))
    return records,scans


def replay():
    ledger=Ledger("replay","O4P4两事件及O4P3收纳")
    reg=read("执行登记与输入指纹.json")
    cfg=configs()[BASE_ID];results=[];trial=[]
    checks=n.read_json(PRE/"独立双侧验收与汇总.json")["results"][BASE_ID]
    old_joint=n.readl(PRE/"代表点诊断逐案.jsonl")
    with n.free_roll_model():
        setup=c.case_setup(cfg)
        for event,side in product(EV,SIDES):
            old=checks[event]["proof_"+side]
            rec=cv.recheck(ledger,cfg,setup,event,side,old["pose"],lift(event),"archive_rebuild",BASE_ID)
            q=rec["fit"]
            delta=q.get("peak_Nm",1e4)-old["fit"]["peak_Nm"]
            results.append(dict(kind="formal",event=event,side=side,delta_Nm=delta,
                                proof=rec,pass_replay=rec["independent_accept"] and abs(delta)<.0005))
            k=next(z for z in old_joint if (z["id"],z["side"],z["event"],z.get("condition"),z["stage"])==
                   (BASE_ID,side,event,"joint21","reselected"))
            new=gd.check(ledger,f"{side}/{event}/joint21",setup,cfg,"joint21",event,side,k["pose"],lift(event))
            change=new.get("peak_Nm",1e4)-k["result"]["peak_Nm"]
            results.append(dict(kind="joint21",event=event,side=side,delta_Nm=change,proof=new,
                               pass_replay=new["accepted"] and abs(change)<.0005))
        wheel,scan=wheel_shapes(reg["foil"],ledger)
        old=n.readl(PRE/"450轮式收纳与四轮见证.jsonl")
        for z in wheel:
            target=next(r for r in old if r["id"]==REF_ID and r.get("grade",0)==z["grade"] and r["static"]["accepted"])
            diff=z["proxy"]["min_sole_proxy_mm"]-target["proxy"]["min_sole_proxy_mm"]
            pitch=target.get("pitch_deg")
            ok=abs(diff)<.0005 and z["fit"]["accepted"] and z["tested_deg"]==pitch
            trial.append(dict(data=z,proxy_diff_mm=diff,pitch_original_deg=pitch,pass_replay=ok))
    good=all(x["pass_replay"] for x in [*results,*trial]) and len(trial)==3
    dump("回归及阶段关口.json",dict(pass_all=good,O4P4=results,O4P3=trial))
    for kind in ("formal","joint21"):
        print("replay",kind,[(z["event"],z["side"],z["delta_Nm"]) for z in results if z["kind"]==kind],flush=True)
    print("wheel replay",[(z["data"]["grade"],z["pitch_original_deg"],z["proxy_diff_mm"]) for z in trial],good,flush=True)
    if not good:raise SystemExit("Baseline changed; subsequent work remains stopped")

