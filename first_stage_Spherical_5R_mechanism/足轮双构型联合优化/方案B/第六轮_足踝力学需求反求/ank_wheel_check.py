"""Test isolated wheel events at exact zero/5 N and quantify stop reaction needs."""
from ank_common import *
from ank_events import forward_state,airborne


def variant(system,key):
    N=8*system["point_count"]
    ss=dict(system)
    if key=="short":
        ss["bounds"]=[*system["bounds"][:-1],(0.,30.47)]
    elif key=="remove_friction":
        ss["ub"]=system["ub"][N:];ss["u"]=system["u"][N:]
    elif key=="remove_CoP_inset":
        ss["ub"]=sparse.vstack([system["ub"][:N+20],system["ub"][N+28:]],format="csr")
        ss["u"]=np.r_[system["u"][:N+20],system["u"][N+28:]]
    elif key=="unlimited_pressure":
        bounds=list(system["bounds"])
        for i,(_,role,*_) in enumerate(system["points"]):
            if role==0: bounds[3*i+2]=(0.,None)
        ss["bounds"]=bounds
    return ss


def main():
    ledger=Ledger("wheel","接载精确复核")
    case=book()[PRIMARY]
    design,sc,feet=a.from_case(case)
    with free_roll_model():
        laws,neutral=d.setup()
        for row in readl(HERE/"切换候选逐事件.jsonl"):
            if row["case"]!=PRIMARY or row["geometry"]["status"]!="isolated_geometry":continue
            top=row["topology"];event=row["event"];mode=tuple(row["mode"])
            st=forward_state(design,sc,np.asarray(row["geometry"]["constructed_pose_parameters"]),top,laws,neutral)
            thresholds=[(0,1,0.)] if event=="W_zero" else [(0,2,0.)] if event=="A_zero" else (
                [(0,2,5.)] if event=="A_5N" else [(0,2,10.),(1,2,10.),(0,1,.001),(1,1,.001)])
            sys=build(st,design,mode,laws,targets=thresholds)
            if sys is None:continue
            strict=ledger.lp(f"{top}/{event}/cap_and_minimum_A",sys,sys["force"][0,2,2] if event=="A_5N" else None)
            vals=dict(at_least=metrics(sys,strict))
            if event=="A_5N":
                five=epigraph(sys,sys["force"][0,2,2][None],[5.])
                fit=ledger.lp(f"{top}/{event}/exact_five",five)
                vals["exact_5N"]=metrics(five,fit)
            if not strict.success:
                for v in ("short","remove_friction","remove_CoP_inset","unlimited_pressure"):
                    other=variant(sys,v)
                    f=ledger.lp(f"{top}/{event}/{v}",other)
                    vals[v]=metrics(other,f)
            stop=[]
            for j,tags in enumerate(mode):
                if "E" in tags:continue
                details,rest,k=airborne(st,top,laws,neutral,j)
                U,origin,R,cm,g,h=details(st["angles"][j,:2])
                # dU_s/da on the transformed sole coordinate, equivalent axis
                # torque on the shoe at a pose held fixed.
                kphi=k*(st["angles"][j,1]-rest)
                stop.append(dict(leg="LR"[j],fixture_pose_angles_deg=np.rad2deg(st["angles"][j]),
                                 sole_gap_mm=1000*h,required_stop_torque_on_shoe_Nm=-g-[0.,kphi,0.],
                                 gravity_axis_Nm=g,existing_pitch_spring_on_shoe_Nm=kphi,
                                 evidence="additional hold torque only; sign compatibility with a single real stop and its load path unknown"))
            stream("切换精确配载与收纳反力.jsonl",dict(topology=top,event=event,mode=mode,actual=vals,conditional_stop=stop))
    print("wheel exact",ledger.count,flush=True)


if __name__=="__main__":
    main()