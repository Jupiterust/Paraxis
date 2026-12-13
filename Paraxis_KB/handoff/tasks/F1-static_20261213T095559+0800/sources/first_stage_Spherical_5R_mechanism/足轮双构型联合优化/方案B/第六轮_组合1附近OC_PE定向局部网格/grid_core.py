"""Run the signed 3×3 OC/PE study using immutable predecessor models."""
import sys
from pathlib import Path
from datetime import datetime
from contextlib import contextmanager
from collections import Counter
import json
import csv
import numpy as np

HERE=Path(__file__).resolve().parent
BASE=HERE.parent
PRE=BASE/"第六轮_C021中心化质量与五杆有限几何"
Q=BASE/"第六轮_任务书待联合审核"
TASK=Q/"Paraxis_组合1附近OC与PE定向局部网格专项_正式任务书_v1.0_待三方签批.md"
SIGN=Q/"Paraxis_组合1附近OC与PE定向局部网格专项_v1.0_三方签批记录.md"
sys.path.insert(0,str(PRE))
import center_core as c
import center_search as search
import center_replay as cr
import center_verify as cv
import center_select as cs
import center_wheel as cw
n,m,s,j=c.n,c.m,c.s,c.j
OLD=8904
CAP=11.16
LIMITS=dict(replay=40,screen=360,diag=160,compat=112,verify=128)
EVENTS=("remaining","ground","air")
LEVELS=(2,3,4)
MID="O3P3"


def read(name):return n.read_json(HERE/name)
def lines(name):return n.readl(HERE/name)
def store(name,obj):
    with (HERE/name).open("x",encoding="utf-8") as f:
        json.dump(obj,f,ensure_ascii=False,indent=2,allow_nan=False,default=n.jsval)
        f.write("\n")
def append(name,obj):
    with (HERE/name).open("a",encoding="utf-8") as f:
        f.write(json.dumps(obj,ensure_ascii=False,allow_nan=False,default=n.jsval)+"\n")
def tab(name,rs):
    names=list(dict.fromkeys(k for x in rs for k in x))
    with (HERE/name).open("x",encoding="utf-8-sig",newline="") as f:
        wr=csv.DictWriter(f,fieldnames=names);wr.writeheader()
        for r in rs:
            wr.writerow({k:json.dumps(v,ensure_ascii=False,allow_nan=False,default=n.jsval)
                     if isinstance(v,(list,tuple,dict,np.ndarray)) else v for k,v in r.items()})


def history():
    return [dict(file=p.name,**x) for p in sorted(HERE.glob("调用_*.jsonl"))
            for x in n.readl(p)]


class Ledger:
    def __init__(self,pkg,name):
        self.pkg=pkg;self.path=f"调用_{pkg}_{name}.jsonl"
        if (HERE/self.path).exists():raise FileExistsError(self.path)
        old=history()
        self.limit=min(LIMITS[pkg]-sum(q["package"]==pkg for q in old),800-len(old),24000-OLD-len(old))
        self.each=Counter(q["point"] for q in old if q["package"]==pkg)
        self.count=0;self.point=None
    @contextmanager
    def at(self,key):
        prev=self.point;self.point=key
        try:yield
        finally:self.point=prev
    def run(self,category,key,fn,*args,**kw):
        if self.count>=self.limit or (self.pkg=="screen" and (self.point is None or self.each[self.point]>=40)):
            raise RuntimeError("Signed package or point quota reached at "+key)
        self.count+=1;self.each[self.point]+=1
        result="exception";steps=None
        try:
            fit=fn(*args,**kw);result=int(fit.status);steps=getattr(fit,"nit",None)
            return fit
        finally:
            append(self.path,dict(call=self.count,package=self.pkg,point=self.point,key=key,solver=category,
                   status=result,iterations=steps,time=datetime.now().astimezone().isoformat(timespec="seconds")))
    def lp(self,key,mat,obj=None,method="highs-ipm"):
        return self.run(method,key,j.linprog,mat["obj"] if obj is None else obj,
                 A_ub=mat["ub"],b_ub=mat["u"],A_eq=mat["eq"],b_eq=mat["b"],bounds=mat["bounds"],
                 method=method,options={"time_limit":8.,"primal_feasibility_tolerance":1.e-9,
                                         "dual_feasibility_tolerance":1.e-9})


def register():
    assert n.digest(TASK)=="2d5edc98b3f2198f4ba746fda63bf5676fa4e44accb86fc9738aea260bbfa007"
    assert "三方签批齐备" in SIGN.read_text(encoding="utf-8-sig")
    assert n.read_json(PRE/"验收与追溯.json")["R6_cumulative"]==OLD and len(n.readl(PRE/"合并调用账.jsonl"))==607
    archive=n.read_json(PRE/"结项文件_SHA256.json")
    assert all(n.digest(PRE/k)==v for k,v in archive.items())
    cfgs=[c.geometry_cfg(f"O{x}P{y}",{"OC":-x/100.,"PE":-y/100.}) for x in LEVELS for y in LEVELS]
    base=c.geometry_cfg("C021",{})
    prev=n.read_json(PRE/"双侧独立复核汇总.json")["comparison"]
    old={q["id"]:q for q in prev if q["id"] in ("C021","组合1")}
    archive_seeds=n.read_json(PRE/"执行登记与输入指纹.json")["seeds"]
    center_seeds={e:dict(pose=old["组合1"][e]["proof_R"]["pose"],
                         lift=old["组合1"][e]["proof_R"]["raise_m"],source="组合1独立右支撑见证") for e in EVENTS}
    center_seeds["E0"]=archive_seeds["E0"]
    # center_search.side_tests uses these explicit names.
    shared=dict(E0=archive_seeds["E0"],partial=center_seeds["remaining"],ground=center_seeds["ground"],
                air=archive_seeds["air"],air_refined=center_seeds["air"])
    files=[TASK,SIGN,PRE/"结项文件_SHA256.json",PRE/"专项联合结项归档记录.md",PRE/"验收与追溯.json",
         PRE/"双侧独立复核汇总.json",PRE/"D分级收纳最低采样角与配载.json",PRE/"D轮式兼容逐案.jsonl",
         PRE/"执行登记与输入指纹.json",PRE/"CAD电机中心映射.json",c.SOURCE_GEO,Path(search.__file__),Path(cv.__file__),
         Path(c.__file__),Path(cw.__file__),Path(s.__file__),Path(n.__file__)]
    store("执行登记与输入指纹.json",dict(study=TASK,approval=SIGN,sha={p.as_posix():n.digest(p) for p in files},
           locked_history_size=len(archive),previous=OLD,limits=LIMITS,screen_per_point=40,
           configurations=cfgs,legacy=base,seeds=shared,representative_seeds=center_seeds,
           planned_oscillation="none; all % refer to original C021",
           per_event_iterations=dict(remaining=52,ground=48,air=48),
           initial_order=["ground archived","historical +5mm","center +5mm","center remainder","ground local","air local","remainder local"],
           priority=["replay A", "E0 and matched screen", "independent dual side", "register up to two reps","diagnostic","wheel"],
           diagnostic_fixed=["80kPa","49deg","pitch21","pitch16","pitch12","pitch8","joint80_49_pitch21"],
           diagnostic_optimized_maxiter=38,diagnostic_budget_plan="126 fixed calls before topology/angle pruning; 34 held for bounded follow-ups",
           active_limits_deg=[-50,50],theta_limits_deg=[80,100],wheel_scan_deg=[-100,100,2],
           geometry_constraints="premapped 14 mm Roll-first; fixed C/D/P/E branch and directed n; y=0 body mass"))
    print("registered",len(cfgs),"approved grid points",flush=True)


def config_map():return {q["id"]:q for q in read("执行登记与输入指纹.json")["configurations"]}


def replay():
    reg=read("执行登记与输入指纹.json")
    cfgs=config_map()
    old={q["id"]:q for q in n.read_json(PRE/"双侧独立复核汇总.json")["comparison"]}
    lab=Ledger("replay","原C021及组合1")
    report=[]
    with n.free_roll_model():
        for cfg,old_key in ((reg["legacy"],"C021"),(cfgs[MID],"组合1")):
            setup=c.case_setup(cfg)
            des,sc,feet,law,neutral=setup
            e0=search.stand_checks(lab,cfg,setup,reg["seeds"])
            arr=[]
            for e in EVENTS:
                for side in ("R","L"):
                    prev=old[old_key][e]["proof_"+side]
                    proof=cv.recheck(lab,cfg,setup,e,side,prev["pose"],prev["raise_m"],"history_same_pose",old_key)
                    prevfit=prev["fit"];new=proof["fit"]
                    if proof["independent_accept"]:
                        xyz=np.asarray(new["geometry"]["centers_C_D_P_E_W_A_m"])
                        delta=dict(value=cv.value(new,e)-cv.value(prevfit,e),
                             W_A_mm=1000.*float(abs(xyz[:,4:]-np.asarray(prevfit["geometry"]["centers_C_D_P_E_W_A_m"])[:,4:]).max()),
                             cg_mm=1000.*float(abs(np.asarray(new["cg_m"])-prevfit["cg_m"]).max()))
                    else:delta=None
                    arr.append(dict(proof=proof,archived=cv.value(prevfit,e),delta=delta))
            passed=e0["accepted"] and all(k["delta"] is not None and abs(k["delta"]["value"])<.0005
                        and k["delta"]["W_A_mm"]<.05 and k["delta"]["cg_mm"]<.05 for k in arr)
            report.append(dict(id=cfg["id"],old_id=old_key,same_pose=arr,e0=e0,passed=passed))
            print(old_key,passed,[(e,max(cv.value(k["proof"]["fit"],e) for k in arr if k["proof"]["event"]==e)) for e in EVENTS],flush=True)
    store("回归及闭环关口.json",dict(ok=all(r["passed"] for r in report),tests=report))
    if not all(r["passed"] for r in report):
        raise SystemExit("Stage A changed acceptance; further phase not authorized")

