"""Bounded mass contrasts and independent loaded path verification."""
from ank_common import *
from ank_events import forward_state,settle
from ank_contact import evaluate


def precision(sys,fit):
    if not fit.success: return dict(status=int(fit.status),message=str(fit.message))
    rec=metrics(sys,fit)
    rec["pitch_roll_constraint_margin_Nm"]=None
    return rec


def exact_balance(case,top,w,st,laws,ledger,**params):
    des,sc,feet=a.from_case(book()[case])
    system=build(st,des,params.pop("mode",("E","E")),laws,**params)
    if system is None:return dict(status="no_valid_contact_patch")
    fit=fit_legacy(system,st,laws)
    opt=ledger.lp(f"{case}/{top}/{w}/C2",fit,fit["force"][0,0,2])
    free=ledger.lp(f"{case}/{top}/{w}/inverse",system,system["force"][0,0,2])
    result=dict(archived_C2=precision(fit,opt),inverse=precision(system,free),
                chassis_nominal_kg=system["chassis_nominal_kg"],remaining_chassis_kg=(
                    system["chassis_nominal_kg"]-(15.-system["mass"]) if params.get("method")=="body_only"
                    else system["chassis_nominal_kg"]*system["mass"]/15.),
                center_of_mass_m=system["cm"])
    if opt.success:
        req=metrics(fit,opt)["required_transfer_Nm"].ravel()[list(QCONT)]
        result["archived_C2"]["pitch_roll_constraint_margin_Nm"]=float(ROLL_BAND-np.max(abs(req-demanded_law(st,laws))))
    if free.success:
        amount=metrics(system,free)["required_transfer_Nm"]
        result["reference_peak_Nm"]=float(max(abs(system["reaction"]@amount.ravel())))
    return result


def mass_sensitivity():
    ledger=Ledger("mass","代表姿态")
    laws,neutral=d.setup()
    b=book()
    archived=select_archive()
    wheel=readl(HERE/"切换候选逐事件.jsonl")
    for name in CASES:
        for top in TOPO if name==PRIMARY else (TOPO[0],):
            des,sc,feet=a.from_case(b[name])
            level=pose_state(des,sc,feet,[0,0,0,0,0,.8],top,laws,neutral)
            end=known_pose(archived[name,top][1][-1],b[name],top,laws,neutral)[3]
            events=[("horizontal_E0",level,("E","E"),[(0,0,5.),(1,0,5.)]),
                    ("unload_last",end,("E","E"),[])]
            wheel_snapshot=next((x for x in wheel if (x["case"],x["topology"],x["event"])==(name,top,"A_5N")
                                 and x["geometry"]["status"]=="isolated_geometry"),None)
            if wheel_snapshot is None:
                wheel_snapshot=next((x for x in wheel if (x["case"],x["topology"],x["event"])==(name,top,"W_zero")
                                     and x["geometry"]["status"]=="isolated_geometry"),None)
            if wheel_snapshot is not None and name==PRIMARY:
                event=wheel_snapshot["event"]
                st=forward_state(des,sc,np.asarray(wheel_snapshot["geometry"]["constructed_pose_parameters"]),top,laws,neutral)
                events += [(event,st,tuple(wheel_snapshot["mode"]),[(0,2,5.)] if event=="A_5N" else [(0,1,0.)])]
            for mass in (15.,14.,13.,12.):
                for method in ("uniform","body_only") if mass<15 else ("uniform",):
                    result=dict(mass_kg=mass,case=name,topology=top,scenario=method,
                                notes=("symbolic mass and gravity scaling; springs and limits fixed" if method=="uniform"
                                       else "remove mass at chassis CG only; 6.24 kg actuators and other parts retained; budget only"))
                    for tag,st,mode,targets in events:
                        result[tag]=exact_balance(name,top,f"{tag}/{mass}/{method}",st,laws,ledger,
                                                   mass=mass,method=method,mode=mode,targets=targets)
                    if name==PRIMARY:
                        result["airborne"] = settle(end,top,laws,neutral,0,ledger,f"{name}/{top}/{mass}/{method}/air",
                                                    mass=.18*mass/15 if method=="uniform" else .18)
                    stream("质量敏感性逐工况.jsonl",result)
    print("mass",ledger.count,flush=True)


def verify():
    ledger=Ledger("verify","加密与站立复核")
    laws,neutral=d.setup()
    b=book()
    history=select_archive()
    sampled=[]
    for name in CASES:
        for top in TOPO if name==PRIMARY else (min(TOPO,key=lambda t:history[name,t][0]["terminal_left_N"]),):
            des,sc,feet=a.from_case(b[name])
            coarse,src=history[name,top]
            poses=np.array([p["body_pose"] for p in src])
            times=np.linspace(0.,2.,33)
            fine=np.array([np.interp(times,np.linspace(0.,2.,17),poses[:,k]) for k in range(6)]).T
            measured=[]
            for i,p in enumerate(fine):
                st=pose_state(des,sc,feet,p,top,laws,neutral)
                if strict_geometry(st):
                    row=dict(status="geometry",reason=strict_geometry(st))
                    geom={} if st is None else frame_data(st)
                else:
                    system=build(st,des,("E","E"),laws,targets=[(0,0,5.),(1,0,5.)] if i==0 else [])
                    fitted=fit_legacy(system,st,laws)
                    f=ledger.lp(f"{name}/{top}/dense/{i}",fitted,fitted["force"][0,0,2])
                    row=precision(fitted,f)
                    geom=frame_data(st)
                measured.append(row)
                stream("独立加密逐帧.jsonl",dict(case=name,topology=top,source=coarse["path_id"],i=i,t=times[i],**geom,**row))
            calls_succeeded=all(x["status"]==0 for x in measured)
            delta=None
            if calls_succeeded:
                delta=float(abs(np.diff(np.array([x["forces_N"] for x in measured]),axis=0)).max())
            sampled.append(dict(case=name,topology=top,source=coarse["path_id"],
                     pass_33=calls_succeeded,increment_ok=delta is not None and delta<=13.75+1e-7,
                     largest_component_force_change_N=delta,
                     first_failure=next((i for i,z in enumerate(measured) if z["status"]!=0),None),
                     final_left_N=measured[-1]["forces_N"][0][0][2] if measured[-1]["status"]==0 else None))
    dump("独立加密验收.json",sampled)
    missing={x["key"] for x in readl(HERE/"水平与俯仰站立联合可行集.jsonl")}
    rows=read_json(OLD/"R62A_E0对位俯仰试案.json")
    for name in CASES:
        ds,sc,feet=a.from_case(b[name])
        for top in TOPO:
            for key,body in (("horizontal_E0",[0,0,0,0,0,.8]),
                             ("pitched_E0_counterfactual",next(x["pose"] for x in rows if x["case_id"]==name and x["topology"]==top))):
                mark=f"{name}/{top}/{key}"
                if mark in missing: continue
                st=pose_state(ds,sc,feet,body,top,laws,neutral)
                v=evaluate(name,top,ds,st,laws,ledger,mark,dirs=axis_dirs((0,1,3,4)),fit_archived=True,
                           evidence="verification package replay of an archived comparison")
                stream("水平与俯仰站立联合可行集.jsonl",v)
    print("verify",ledger.count,flush=True)


if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument("package",choices=("mass","verify"))
    with free_roll_model():
        globals()[{"mass":"mass_sensitivity","verify":"verify"}[parser.parse_args().package]]()