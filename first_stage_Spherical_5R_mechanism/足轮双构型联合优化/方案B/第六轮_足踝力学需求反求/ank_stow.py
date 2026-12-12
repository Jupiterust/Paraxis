"""Separate a hypothetical local stop from the retained remote C2 reaction."""
from ank_common import *
from ank_events import forward_state
from paraxis_round5_final import signed_wheel_distance


def main():
    case=book()[PRIMARY]
    ds,sc,feet=a.from_case(case)
    ledger=Ledger("wheel","收纳支链试算")
    vals=[]
    with free_roll_model():
        laws,neutral=d.setup()
        for x in readl(HERE/"切换候选逐事件.jsonl"):
            if x["case"]!=PRIMARY or x["event"] not in ("W_terminal","A_5N"):continue
            event=x["event"]
            top=x["topology"]; mode=tuple(x["mode"])
            st=forward_state(ds,sc,np.asarray(x["geometry"]["constructed_pose_parameters"]),top,laws,neutral)
            target=([(0,2,5.)] if event=="A_5N" else [(0,2,10.),(1,2,10.),(0,1,.001),(1,1,.001)])
            system=build(st,ds,mode,laws,targets=target)
            extra=np.zeros(6)
            n=8*system["point_count"]
            for j,tag in enumerate(mode):
                if "E" in tag:continue
                axis=3*j+1
                extra[axis]=demanded_law(st,laws)[2*j+1]-system["q"][axis]
            correction=system["reaction"]@extra
            updated=system["u"].copy()
            updated[n:n+8]-=correction
            updated[n+8:n+16]+=correction
            variant=dict(system,u=updated,gravity=system["gravity"]+correction)
            res=ledger.lp(f"{top}/{event}/C2_remote_plus_local_stop",variant)
            selected=metrics(variant,res)
            selected["separate_C2_reference_correction_Nm"]=correction
            selected["interface"]="existing remote C2 stays installed. Fixture is hypothetical ideal local CPE stop."
            if not res.success:
                short=dict(variant,bounds=[*variant["bounds"][:-1],(0.,30.47)])
                res=ledger.lp(f"{top}/{event}/C2_remote_plus_local_stop_short",short)
                selected["short_diagnostic"]=metrics(short,res)
            for j in range(2):
                # Axis-aligned cylinder proxy, valid at these unswept planar snapshots.
                Ri=st["orientation"][j]
                wp=1000.*(st["st"]["xyz"][j,4:6]-st["stance"][j])@Ri
                sep=signed_wheel_distance(wp[None,:,:],[(-150.,30.,-50.,50.)],np.zeros(1),np.array([14.,20.]),
                                          1000.*np.array([ds.radius,ds.aux_radius]))
                vals.append(dict(event=event,topology=top,leg="LR"[j],signed_plate_wheel_proxy_mm=float(sep.item()),
                    evidence="N0372 plate and finite-cylinder external proxy, no swept bracket or hardware evidence"))
            stream("远端弹性与本地止挡分账.jsonl",dict(event=event,topology=top,assumed_stop=selected))
    tab("C021收纳板轮净距代理.csv",vals)
    print("stow reference checks",ledger.count,flush=True)


if __name__=="__main__":
    main()