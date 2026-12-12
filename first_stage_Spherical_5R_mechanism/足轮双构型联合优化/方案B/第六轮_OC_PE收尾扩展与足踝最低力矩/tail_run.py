"""Matched search, explicitly constrained 16-Nm tests, and independent endpoint checks."""
import argparse
from tail_core import *


def gp(value):
    return value["fit"].get("pitch_capacity_Nm",100.)


def best(rows,id,e,side):
    family=[a for a in rows if (a["id"],a["event"],a["side"])==(id,e,side) and a["fit"]["accepted"]]
    return sorted(family,key=gp)


def collect():
    return lines("最低Pitch逐案.jsonl")


def execute_search():
    assert read("前序回归及开工关口.json")["passed"]
    seeds=read("执行登记与输入指纹.json")["poses"]
    existing=collect()
    done={(q["id"],q["event"],q["side"],q["source"],q["stage"]) for q in existing}
    if existing and not (HERE/"重启求解扣减.json").exists():
        dump("重启求解扣减.json",dict(reason="symbol for opposite side was missing after the saved base trials",
             reused=len(existing),prior_actual=len([q for q in calls() if q["package"]=="search"])))
    attempt=1+len(list(HERE.glob("调用_search_*.jsonl")))
    log=Ledger("search",f"四点等额度_{attempt}")
    with n.free_roll_model():
        for id,cfg in configs().items():
            setup=c.case_setup(cfg)
            with log.at(id):
                for item in seeds:
                    event=item["event"];side=item["side"]
                    inputs=(("old21",item["cap21"]["pose"]),("old16",item["cap16"]["pose"]),("formal",item["formal"]))
                    planned=[]
                    def record(src,pose,stage,outer=None):
                        z=pressure(log,cfg,setup,event,side,pose,f"{id}/{event}/{side}/{stage}/{src}")
                        r=dict(id=id,event=event,side=side,source=src,stage=stage,fit=z,outer=outer)
                        emit("最低Pitch逐案.jsonl",r);planned.append(r)
                    for label,p in inputs:
                        if (id,event,side,label,"fixed") not in done:record(label,p,"fixed")
                    for label,p in inputs:
                        if (id,event,side,label,"joint") in done:continue
                        x,h=optimize(log,cfg,setup,event,side,p,f"{id}/{event}/{side}/{label}/reselect")
                        record(label,x,"joint",h)
                    print(id,event,side,[(p["source"],p["stage"],p["fit"]["issue"],p["fit"].get("pitch_capacity_Nm")) for p in planned],
                          flush=True)
                history=collect()
                for e,side in product(EV,SIDES):
                    cc=best(history,id,e,opposite(side))
                    if cc:
                        pose=xmirror(cc[0]["fit"]["pose"])
                        r=pressure(log,cfg,setup,e,side,pose,f"{id}/{e}/{side}/mirror")
                        emit("最低Pitch逐案.jsonl",dict(id=id,event=e,side=side,source="opposite independent search",
                              stage="mirror_fresh_pressure",fit=r,outer=None))
                print(id,"spent",log.by_point[id],flush=True)


def opposite(side):return "L" if side=="R" else "R"

def xmirror(p):return x.flip(p,"L")


def explicit16():
    raw=collect()
    b=read("执行登记与输入指纹.json")
    pair={(v["event"],v["side"]):v for v in b["poses"]}
    log=Ledger("tier","16档显式配载与归因")
    xd.modes()
    with n.free_roll_model():
        for id,cfg in configs().items():
            setup=c.case_setup(cfg)
            with log.at(id):
                for e,side in product(EV,SIDES):
                    row=best(raw,id,e,side)
                    seed=pair[e,side]
                    start=row[0]["fit"]["pose"] if row else seed["cap21"]["pose"]
                    actual=pressure(log,cfg,setup,e,side,start,f"{id}/{e}/{side}/explicit16",16.)
                    emit("16档逐案及失败归因.jsonl",dict(id=id,event=e,side=side,stage="explicit16",fit=actual,pose=start))
                    if actual["accepted"]:continue
                    inp=seed["cap16"]["pose"]
                    alt=pressure(log,cfg,setup,e,side,inp,f"{id}/{e}/{side}/fixed_alternate16",16.)
                    emit("16档逐案及失败归因.jsonl",dict(id=id,event=e,side=side,stage="explicit16_alternate",fit=alt,pose=inp))
                    if alt["accepted"]:continue
                    x0=inp
                    pos,h=x.gd.optimize_endpoint(log,f"{id}/{e}/{side}/force_zero_at16",setup,cfg,
                                        "opt16",side,x0,x.lift(e),calls_max=38)
                    f=x.gd.check(log,f"{id}/{e}/{side}/16_forced_zero",setup,cfg,"coupled16",e,side,pos,x.lift(e))
                    emit("16档逐案及失败归因.jsonl",dict(id=id,event=e,side=side,stage="minimum_leg_at_16",
                          fit=f,pose=pos,outer=h))
                    if f.get("formal_zero_pass"):
                        v=pressure(log,cfg,setup,e,side,pos,f"{id}/{e}/{side}/explicit_at_forced",16.)
                        emit("16档逐案及失败归因.jsonl",dict(id=id,event=e,side=side,stage="explicit16_from_forced",fit=v,pose=pos))
                    if e=="ground" and not f.get("formal_zero_pass"):
                        pos=pos if f.get("accepted") else inp
                        f=x.gd.check(log,f"{id}/{side}/16_residual",setup,cfg,"coupled16","remaining",side,pos,0.)
                        emit("16档逐案及失败归因.jsonl",dict(id=id,event=e,side=side,stage="leg_cap_with_residual",
                             fit=f,pose=pos))
    print("16 work",log.count,flush=True)


def verify():
    log=Ledger("verify","独立内点压力及虚功",basis="highs-ipm")
    raw=collect();extras=lines("16档逐案及失败归因.jsonl")
    for r in extras:
        if r["stage"].startswith("explicit") and r["fit"].get("accepted"):
            raw.append(dict(r,source=r["stage"]))
    audits=[]
    with n.free_roll_model():
        for id,cfg in configs().items():
            setup=c.case_setup(cfg)
            with log.at(id):
                for e,side in product(EV,SIDES):
                    pool=best(raw,id,e,side)
                    if not pool:
                        audits.append(dict(id=id,event=e,side=side,kind="main",passed=False,issue="no accepted candidate"))
                        continue
                    for cand in pool[:2]:
                        p=cand["fit"]["pose"]
                        v=pressure(log,cfg,setup,e,side,p,f"{id}/{e}/{side}/min",None)
                        if not v["accepted"]:continue
                        st=setup_pose(cfg,setup,p,side,e)
                        work=c.compare_power(st,v)
                        valid=work["combined_peak_error_Nm"]<1e-6 and abs(v["pitch_capacity_Nm"]-gp(cand))<1e-6
                        if valid:
                            mate=opposite(side)
                            mirrored=setup_pose(cfg,setup,xmirror(p),mate,e)
                            audit_mirror=cr.mirror(st,mirrored)
                            audits.append(dict(id=id,event=e,side=side,kind="main",passed=valid,source=cand["source"],
                                    pose=p,fit=v,work=work,mirror_geometry=audit_mirror))
                            break
                    else:
                        audits.append(dict(id=id,event=e,side=side,kind="main",passed=False,issue="independent check rejected"))
                        continue
                    flag=pressure(log,cfg,setup,e,side,p,f"{id}/{e}/{side}/16",16.)
                    if flag["accepted"]:
                        fd=c.compare_power(st,flag)
                        allowed=fd["combined_peak_error_Nm"]<1e-6
                    else:fd=None;allowed=False
                    audits.append(dict(id=id,event=e,side=side,kind="16",passed=allowed,fit=flag,pose=p,work=fd))
                print(id,sum(z["passed"] for z in audits if z["id"]==id and z["kind"]=="16"),"explicit independent",flush=True)
    dump("左右四工况独立压力虚功复核.json",audits)
    print("independent",log.count,flush=True)


def compatibility():
    log=Ledger("compat","四点站立与轮式定姿")
    e0=read("执行登记与输入指纹.json")["E0"]
    with n.free_roll_model():
        for id,cfg in configs().items():
            with log.at(id):
                q=search.stand_checks(log,cfg,c.case_setup(cfg),{"E0":e0})
                emit("800毫米中立与质量.jsonl",dict(id=id,config=cfg,result=q))
                rows,scans=x.wheel_shapes(cfg,log)
                for r in rows:emit("450毫米端点及收纳.jsonl",r)
                for r in scans:emit("450毫米收纳全角度.jsonl",r)
                print(id,"compat",q["status"],[(t["grade"],t.get("tested_deg"),t["status"]) for t in rows],flush=True)
    archive=n.readl(OLD_DIR/"450四轮及双脚收纳见证.jsonl")
    dump("O4P3历史轮式对照.json",[q for q in archive if q["id"]=="O4P3"])


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("phase",choices=["search","tier","verify","compat"])
    f={"search":execute_search,"tier":explicit16,"verify":verify,"compat":compatibility}
    f[p.parse_args().phase]()

