"""Nine matched points and independent finite-pressure witness rebuilding."""
import argparse
from x_core import *


def setup_pose(cfg,setup,x,side,event):
    return c.pose_at(cfg,*setup,x,side,lift(event))


def main_screen():
    assert read("回归及阶段关口.json")["pass_all"]
    reg=read("执行登记与输入指纹.json");log=Ledger("screen","九点同额度")
    compat=Ledger("compat","800毫米平齐站立")
    with n.free_roll_model():
        for key,cfg in configs().items():
            setup=c.case_setup(cfg)
            with compat.at(key):
                e0=search.stand_checks(compat,cfg,setup,{"E0":reg["stand_seed"]})
            emit("九点800毫米验收.jsonl",dict(id=key,config=cfg,fit=e0))
            print(key,"E0",e0["status"],flush=True)
        for key,cfg in configs().items():
            setup=c.case_setup(cfg)
            des,sc,feet,law,nt=setup
            with log.at(key):
                for side in SIDES:
                    rows=[]
                    def check(event,stage,pose,outer=None):
                        st=setup_pose(cfg,setup,pose,side,event)
                        p=c.assess(log,f"{key}/{side}/{event}/{stage}",st,des,law,side,lift(event),
                           zero=event!="remaining",cap=CAP if event=="remaining" else 100.,
                           objective="left" if event=="remaining" else "peak",certificate=True)
                        row=dict(id=key,side=side,event=event,stage=stage,pose=pose,lift_m=lift(event),fit=p,outer=outer)
                        rows.append(row);emit("九点正式筛选逐案.jsonl",row);return p
                    for event in EV:
                        check(event,"archive_formal",flip(reg["screen_seeds"][event],side))
                        check(event,"archive_joint21",flip(reg["joint21_seeds"][event],side))
                    a=check("remaining","archive_residual",flip(reg["remaining_seed"],side))
                    for event in EV:
                        ok=[r for r in rows if r["event"]==event and r["fit"]["accepted"]]
                        start=min(ok,key=lambda q:peak(q["fit"]))["pose"] if ok else flip(reg["screen_seeds"][event],side)
                        x,trace=search.optimize_zero(log,cfg,setup,side,np.asarray(start),lift(event),
                                      f"{key}/{side}/{event}/minimax",48,c.ZERO)
                        b=check(event,"bounded_reselect",x,trace)
                    got=[q for q in rows if q["event"]=="ground" and q["fit"]["accepted"] and peak(q["fit"])<=CAP+1e-7]
                    if not got:
                        x,tr=search.optimize_partial(log,cfg,setup,side,flip(reg["remaining_seed"],side),
                                                 f"{key}/{side}/residual_reselect",44,c.ZERO,a)
                        check("remaining","bounded_residual_reselect",x,tr)
                    print(key,side,[(evt,min((q["fit"]["peak_Nm"] if evt!="remaining" else q["fit"]["unload_normal_N"] for q in rows
                                        if q["event"]==evt and q["fit"]["accepted"]),default=None))
                                       for evt in ("remaining",*EV)],"calls",log.count,flush=True)


def raw_value(r):return cv.value(r["fit"],r["event"])


def verify_main():
    log=Ledger("verify","单足重建及镜像")
    raw=lines("九点正式筛选逐案.jsonl");all_proofs=[];mirs=[];checks=[]
    e0={r["id"]:r["fit"]["accepted"] for r in lines("九点800毫米验收.jsonl")}
    with n.free_roll_model():
        for key,cfg in configs().items():
            setup=c.case_setup(cfg)
            ds,sc,feet,law,nt=setup
            with log.at(key):
                for event in EV:
                    found=[r for r in raw if r["id"]==key and r["event"]==event and r["fit"]["accepted"]]
                    if event=="ground":
                        for r in raw:
                            if r["id"]==key and r["event"]=="remaining" and r["fit"]["accepted"] and raw_value(r)<=1e-5:
                                found.append(dict(r,event="ground",stage=r["stage"]+"_zero_force_support_candidate"))
                    sides=[]
                    for side in SIDES:
                        avail=[r for r in found if r["side"]==side]
                        q=min(avail,key=lambda a:peak(a["fit"]),default=None)
                        if not q:continue
                        r=cv.recheck(log,cfg,setup,event,side,q["pose"],lift(event),"own",q["stage"])
                        emit("正式独立配载与反作用.jsonl",r);all_proofs.append(r)
                        if r["independent_accept"]:sides.append(r)
                    if not sides:continue
                    best=min(sides,key=lambda r:peak(r["fit"]));opp=opposite(best["support"])
                    x=flip(best["pose"],"L")
                    mir=cv.recheck(log,cfg,setup,event,opp,x,lift(event),"mirror_at_same_posture",best["support"])
                    emit("正式独立配载与反作用.jsonl",mir);all_proofs.append(mir)
                    if mir["independent_accept"]:
                        force1=best["fit"]["foot_load_N"];force2=mir["fit"]["foot_load_N"]
                        geom=cr.mirror(*(setup_pose(cfg,setup,q["pose"],q["support"],event) for q in (best,mir)))
                        mirs.append(dict(id=key,event=event,seeds=[best["support"],opp],**geom,
                         motor_delta_Nm=np.asarray(best["fit"]["torques_Nm"])[c.MOTOR_PERM]-mir["fit"]["torques_Nm"],
                         force_delta_N=np.asarray(force1)[::-1]@c.MIRROR-force2))
                        sides.append(mir)
                    for side in SIDES:
                        z=min((q for q in sides if q["support"]==side),key=lambda r:peak(r["fit"]),default=None)
                        if z is None or z["fit"]["peak_Nm"]>CAP+1e-7:continue
                        st=setup_pose(cfg,setup,z["pose"],side,event)
                        f=c.assess(log,f"{key}/{event}/{side}/formal_cap",st,ds,law,side,lift(event),zero=True,
                                   cap=CAP,basis="highs-ds",certificate=True)
                        checks.append(dict(id=key,event=event,side=side,pose=z["pose"],fit=f))
                both={a["side"] for a in checks if a["id"]==key and a["event"]=="ground" and a["fit"]["accepted"]}
                if len(both)<2:
                    for side in SIDES:
                        v=[q for q in raw if q["id"]==key and q["side"]==side and q["event"]=="remaining" and q["fit"]["accepted"]]
                        a=min(v,key=raw_value,default=None)
                        if a is None:continue
                        r=cv.recheck(log,cfg,setup,"remaining",side,a["pose"],0.,"minimum_residual",a["stage"])
                        emit("正式独立配载与反作用.jsonl",r);all_proofs.append(r)
            print(key,"verify",log.count,flush=True)
    summary={a["id"]:a for a in cv.summary(all_proofs)}
    for key in e0:
        out=summary.setdefault(key,dict(id=key));out["E0"]=e0[key]
        for event in EV:
            e=out.setdefault(event,dict(worse=None,L=None,R=None,diff_R_minus_L=None,proof_R=None,proof_L=None))
            available={p["side"] for p in checks if p["id"]==key and p["event"]==event and p["fit"]["accepted"]}
            e["formal_both"]=out["E0"] and available==set(SIDES)
            e["formal_sides"]=sorted(available)
        if out["ground"]["formal_both"]:
            out["remaining"]=dict(worse=0.,L=0.,R=0.,origin="both independently zero in formal ground")
        else:out.setdefault("remaining",dict(worse=None,L=None,R=None))
    dump("九点正式独立验收.json",dict(points=summary,critical_cap_replays=checks,mirror=mirs))
    tab("正式左右镜像残差.csv",mirs)


def branch_edges(p):
    edges=[]
    for a,b in product(ARM,ARM):
        p0=f"O{a}P{b}"
        for i,j0 in ((1,0),(0,1)):
            if a+i not in ARM or b+j0 not in ARM:continue
            p1=f"O{a+i}P{b+j0}"
            for e in (*EV,"remaining"):
                v=p[p0][e];w=p[p1][e]
                delta=None if v["worse"] is None or w["worse"] is None else w["worse"]-v["worse"]
                edges.append(dict(from_id=p0,to_id=p1,axis="OC" if i else "PE",event=e,from_R_L=[v["R"],v["L"]],
                    to_R_L=[w["R"],w["L"]],delta_worst=delta,from_worst=v["worse"],to_worst=w["worse"],
                    from_pass=v.get("formal_both",False) if e!="remaining" else v["worse"]==0.,
                    to_pass=w.get("formal_both",False) if e!="remaining" else w["worse"]==0.,
                    direction_to_boundary=max(a+i,b+j0)==6,
                    note="uncovered or no accepted pressure witness" if delta is None else "same load and event"))
    return edges


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("action",choices=("screen","verify"))
    dict(screen=main_screen,verify=verify_main)[p.parse_args().action]()

