"""Rebuild independent pressure systems, check mirrored axes and choose verified Pareto points."""
from center_core import *
from center_select import best_cases,data,full
from center_replay import mirror,geometry_checks


def branch_count():
    return best_cases(data())


def value(x,event):
    return x["unload_normal_N"] if event=="remaining" else x["peak_Nm"]


def recheck(ledger,cfg,setup,event,side,x,lift,method,orig):
    des,sc,feet,law,nt=setup
    st=pose_at(cfg,des,sc,feet,law,nt,x,side,lift)
    out=assess(ledger,f"{cfg['id']}/{event}/{side}/{method}",st,des,law,side,lift,zero=event!="remaining",
               cap=CAP if event=="remaining" else 100.,objective="left" if event=="remaining" else "peak",
               basis="highs-ds",certificate=True)
    mech=None;ok=False
    if out["accepted"]:
        mech=compare_power(st,out)
        geom=geometry_checks(st,des)
        ok=mech["combined_peak_error_Nm"]<1e-6 and geom["max_rod_residual_mm"]<=.05
    return dict(id=cfg["id"],event=event,support=side,method=method,pose=x,raise_m=lift,
                source=orig,fit=out,power_balance=mech,independent_accept=ok)


def summary(same):
    good=[q for q in same if q["independent_accept"]]
    r={}
    for x in good:
        k=x["id"],x["event"],x["support"]
        if k not in r or value(x["fit"],x["event"])<value(r[k]["fit"],x["event"]):
            r[k]=x
    vals=[]
    for id in dict.fromkeys(k[0] for k in r):
        row={"id":id}
        for event in ("remaining","ground","air"):
            mates=[r.get((id,event,i)) for i in ("R","L")]
            known=[x for x in mates if x]
            if not len(known):continue
            f=[value(x["fit"],event) if x else None for x in mates]
            row[event]=dict(worse=max(f) if len(known)==2 else None,R=f[0],L=f[1],
                        diff_R_minus_L=f[0]-f[1] if len(known)==2 else None,
                        proof_R=mates[0],proof_L=mates[1])
        vals.append(row)
    return vals


def run():
    v=branch_count()
    ledger=Ledger("verify","双侧端点独立重建")
    sweeps=[]
    mirror_rows=[]
    with n.free_roll_model():
        for id,Q in v.items():
            cfg=Q["config"];setup=case_setup(cfg)
            for event,both in Q["best"].items():
                held=[]
                for reform in both:
                    z=recheck(ledger,cfg,setup,event,reform["support"],reform["pose"],reform["raise_m"],
                              "selected_search_side",reform["trial"])
                    held.append(z);sweeps.append(z);emit("独立双侧复核逐案.jsonl",z)
                good=[q for q in held if q["independent_accept"]]
                if not good:continue
                if len(good)==2 and abs(value(good[0]["fit"],event)-value(good[1]["fit"],event))<=1e-7:
                    continue
                top=min(good,key=lambda q:value(q["fit"],event))
                org=top["support"];other="L" if org=="R" else "R"
                ext=recheck(ledger,cfg,setup,event,other,np.asarray(top["pose"])*BODY_MIRROR,top["raise_m"],
                            "reflected_better_side_same_conditions",org)
                if ext["independent_accept"]:
                    a=top["fit"];b=ext["fit"]
                    des,sc,feet,law,nt=setup
                    ss=pose_at(cfg,des,sc,feet,law,nt,top["pose"],org,top["raise_m"])
                    rt=pose_at(cfg,des,sc,feet,law,nt,ext["pose"],other,top["raise_m"])
                    axes=mirror(ss,rt)
                    pp=a["peak_Nm"]-b["peak_Nm"]
                    rr=a["unload_normal_N"]-b["unload_normal_N"]
                    # Optimal LP distributions can be nonunique. Both full
                    # witnesses and the compare deltas are kept.
                    motor_delta=np.asarray(a["torques_Nm"])[MOTOR_PERM]-np.asarray(b["torques_Nm"])
                    mirror_axis_sign=np.array([-1.,1.,-1.])
                    ankle_delta=(np.asarray(a["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[::-1]*mirror_axis_sign
                                 -b["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])
                    mirror_rows.append(dict(id=id,event=event,source_support=org,
                         geometry=axes,peak_delta_Nm=pp,normal_delta_N=rr,signed_motor_axis_diff_Nm=motor_delta,
                         signed_ankle_axis_diff_Nm=ankle_delta,source=top["pose"],reflected=ext["pose"]))

                sweeps.append(ext)
                emit("独立双侧复核逐案.jsonl",ext)
            print(id,"verify calls",ledger.count,flush=True)
    final=summary(sweeps)
    dump("双侧独立复核汇总.json",dict(comparison=final,mirror=mirror_rows,
           sign="reflect body in lateral plane and interchange the two active axes in each spherical group",
           distinct_LP_wrenches="alternative cell traction can give same optimum and acceptable symmetry differences"))
    tab("双侧镜像与机构残差.csv",mirror_rows)
    print("Verification used",ledger.count,flush=True)


if __name__=="__main__":run()

