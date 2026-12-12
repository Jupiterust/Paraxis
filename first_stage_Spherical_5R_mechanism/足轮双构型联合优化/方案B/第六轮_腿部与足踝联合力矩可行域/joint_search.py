"""Finite posture refinements with exact normal-grid support and torque caps."""
import argparse
from functools import lru_cache
from joint_core import *
from joint_fixed import compact_metrics


def ankle_required(st,cg,total):
    g=n.gravity_axis(st,.18)
    load=np.array([0.,0.,total*s.G])
    cp=np.r_[cg[:2],0.]
    g[1]+=np.einsum("ij,ij->i",st["axes"][1],np.cross(cp-st["base"][1],load))
    return -g


def bounds():
    return (s.BOUNDS-s.E0[:,None])/s.COORD_SCALE[:,None]


def optimize(des,sc,feet,law,neutral,x0,cap_pair,ledger,label,maxiter,total=15.):
    support=p.reduced_hull(total,"body_only")

    @lru_cache(maxsize=96)
    def eval_at(x):
        st=s.pose(des,sc,feet,x,law,neutral)
        if st is None:
            return np.full(8,100.),np.full(4,-1.),np.full(9,-20.),np.full(len(p.NORM),-1.),np.full((2,3),100.)
        tau,cop=s.analytic_single(st,total,"body_only")
        cg,*_=s.load_setup(st,total,"body_only")
        local=((np.r_[cg[:2],0.]-st["stance"][1])@st["orientation"][1])[:2]
        return tau,cop,s.geometry_values(st),support-p.NORM@local,ankle_required(st,cg,total)

    def evaluate(z):
        return eval_at(tuple(z[:6]*s.COORD_SCALE+s.E0))

    def ineq(z):
        tau,cop,geo,cap,torque=evaluate(z)
        return np.r_[geo,cop/.025,(cap-2e-8)/.025,z[-1]-tau/20.,z[-1]+tau/20.,
                     np.concatenate([np.r_[k-torque[:,i],k+torque[:,i]]/4.
                                     for i,k in enumerate(cap_pair) if k not in (None,0.)] or [[]])]
    zeros=[i for i,k in enumerate(cap_pair) if k==0.]
    constraints=[dict(type="ineq",fun=ineq)]
    if zeros:
        # With left support absent, its Roll is identically 0 at this locked
        # Roll-first axis. Retain only independent equalities in SLSQP.
        constraints.append(dict(type="eq",fun=lambda z:evaluate(z)[4][1,zeros]/4.))
    raw=np.r_[(x0-s.E0)/s.COORD_SCALE,max(abs(eval_at(tuple(x0))[0]))/20.+.02]
    b=np.vstack((bounds(),[0.,6.]))
    raw=np.clip(raw,b[:,0],b[:,1])
    trace=[]

    def history(z):
        trace.append(dict(outer_step=len(trace)+1,epigraph_Nm=float(z[-1]*20.),
             minimum_scaled_margin=float(ineq(z).min()),pose=z[:6]*s.COORD_SCALE+s.E0))

    sol=ledger.run("SLSQP_single_resultant",label,minimize,lambda z:z[-1],raw,method="SLSQP",
                  bounds=b,constraints=constraints,callback=history,
                  options={"maxiter":maxiter,"ftol":3e-10,"eps":1e-8})
    x=sol.x[:6]*s.COORD_SCALE+s.E0
    return x,dict(status=int(sol.status),message=sol.message,iterations=sol.nit,nfev=sol.nfev,allowed_iterations=maxiter,
        minimum_inequality=float(ineq(sol.x).min()),ankle_equality=evaluate(sol.x)[4][1,zeros],
        epigraph_Nm=20.*sol.x[-1],pose=x,trace=trace,analytic_leg_peak_Nm=float(max(abs(evaluate(sol.x)[0]))))


def minimize_left(des,sc,feet,law,neutral,x0,ledger,label,maxiter):
    from single_endpoint import optimize_partial
    return optimize_partial(des,sc,feet,law,neutral,x0,ledger,label,maxiter)


def lower_mass_plans():
    a=archive()
    return [(f"mass{i}",a["ground"]["pose"],0.,[ank],1) for i,ank in enumerate(((None,None),(2.,21.)))]


def run(total):
    assert read("阶段I回归与传力核对.json")["ok"]
    label="端点有限复选" if total==15. else f"{total:g}kg有限复选"
    package="scan" if total==15. else "mass"
    previous_calls=n.readl(HERE/f"调用_{package}_{label}.jsonl")
    ledger=Ledger(package,label+"续" if previous_calls else label)
    reg=read("执行登记与输入指纹.json")
    if total==15.:
        work=[(x["seed"],x["start"],x["left_raise_m"],x["ankle_pairs"],2) for x in reg["search"]]
    else:
        work=lower_mass_plans()
    output=f"{total:g}kg限额内姿态重选.jsonl"
    # Charge the interrupted optimizer to the same seed; its pose variables
    # were not persisted, so rerun from the originally registered initial point.
    debits={q["key"].split("/")[1]:q["iterations"] for q in previous_calls
            if q["solver"]=="SLSQP_single_resultant"}
    if previous_calls:
        dump(f"{total:g}kg重启初值迭代扣减.json",dict(previous=previous_calls,seed_debits=debits,
             reason="post-optimization reconstruction had a duplicate argument; original solve counted",
             accounting="retry draws from unspent registered iterations of the same seed"))

    with n.free_roll_model():
        des,sc,feet,law,neutral=plan_state()
        for key,start,lift,ankle_pairs,phases in work:
            first=np.array(start)
            previous=first.copy()
            anchor=feet.copy();anchor[0,2]+=lift
            used=debits.get(key,0)
            for i,(rl,pl) in enumerate(ankle_pairs):
                lim=min(120-used, max(1,56-debits.get(key,0)) if i==0 and key not in debits else (56 if i==0 else 64))
                if lim<1:
                    append(output,dict(seed=key,i=i,disposition="budget_skip",cum_iters=used,
                            ankle_caps=[rl,pl],total_kg=total,left_raise_m=lift))
                    continue
                do_partial=total==15. and key=="R1" and i==1
                if do_partial:
                    # Start at the previous residual witness, not an extra seed.
                    x,trace=minimize_left(des,sc,anchor,law,neutral,first,ledger,f"{key}/partial",lim)
                    inc=trace["partial_iterations"]
                else:
                    # The alternate pair warm-starts from that seed's first stage.
                    x,trace=optimize(des,sc,anchor,law,neutral,previous,(rl,pl),
                            ledger,f"{total:g}/{key}/{i}/ankle",lim,total)
                    inc=trace["iterations"]
                    previous=x
                used+=inc
                accepted=used<=120
                data=dict(seed=key,i=i,disposition="solved" if accepted else "iteration_rejected",
                          cum_iters=used,ankle_caps=[None,None] if do_partial else [rl,pl],total_kg=total,left_raise_m=lift,
                          optimized_pose=x,mode="partial" if do_partial else "min_leg_peak",outer_trace=trace,checks=[])
                st=s.pose(des,sc,anchor,x,law,neutral)
                ms=None
                if accepted and not do_partial:
                    f=fit_pressure(ledger,f"{key}/{i}/zero_unbounded",st,des,law,cap=100.,
                           zero=True,total=total,abs_limits=(rl,pl),certificate=True)
                    ms=f.get("peak_Nm") if f["accepted"] else None
                    data["unconstrained_result"]=f
                for cap in CAPS:
                    if do_partial and cap!=11.16:
                        continue
                    if not do_partial and ms is None:
                        # A closed analytic posture may still carry partial load.
                        # Retain only the main diagnostic when the zero witness fails.
                        if cap!=11.16 or lift>0.:continue
                    rec=fit_pressure(ledger,f"{key}/{i}/cap{cap}",st,des,law,total=total,cap=cap,
                        zero=lift>0.,objective="peak" if lift>0. else "left",
                        abs_limits=(None,None) if do_partial else (rl,pl))
                    data["checks"].append(dict(leg_cap=cap,**compact_metrics(rec)))
                if st is not None and total!=15.:
                    data["mass_model"]=mass_items(st,des,total,"body_only")
                append(output,data)
                print(total,key,i,used,ms,[(c["leg_cap"],c["status"]) for c in data["checks"]],flush=True)
    print("refinement calls",ledger.count,flush=True)


if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("mass",type=float,choices=[15.,14.,13.])
    run(ap.parse_args().mass)

