"""Bilateral anchored path replay, continuous pressure certificates and review gates."""
import argparse
from real_contact import *


def validated_path(r):
    return r and all(v["accepted"] for v in r)


def anchor_compare(ref,new):
    return fixed_anchors(ref,new,new["side"],new["lift_m"])


def neighbors(base,prev,new):
    diff=comparator(prev,new)
    points=np.asarray(new["state"]["centers_C_D_P_E_W_A_m"])-prev["state"]["centers_C_D_P_E_W_A_m"]
    roll=np.asarray(new["state"]["angles_deg"])
    floor=min(np.ravel(new["state"]["W_A_floor_mm"]))
    n_pass=(abs(diff["motor_angle_delta_deg"]).max()<15. and abs(points).max()<.085 and floor>.05-1.e-6 and
            min(np.ravel(new["transmission_sine"]))>s.TRANSMISSION_SINE-1.e-7 and
            min(np.ravel(new["upper_sigma_min"]))>s.UPPER_SVD-1.e-7 and
            anchor_compare(base,new))
    return bool(n_pass),diff


def return_route(cfg,bundle,spec,route,common,lp):
    side=route["side"]
    key=spec["id"]
    path="fixed"
    body_source=route["B"]
    main=[dict(common,side=side,path_id=route["id"],stage="B17",node=0,new_path_id=path)]
    if not common["accepted"]:
        return main,[]
    for i,raw in enumerate(body_source[1:],1):
        last=main[-1]
        history=np.asarray(raw["pressure_grid_N"])-body_source[i-1]["pressure_grid_N"]
        ref=np.asarray(last["ground_grid_N"])+history
        r=evaluate(lp,cfg,bundle,raw,spec,"actual",reference=ref,label=f"{key}/{side}/B17/{i}")
        if r["issue"]=="LP_4":
            r=evaluate(lp,cfg,bundle,raw,spec,"actual",reference=None,method="highs-ds",label=f"{key}/{side}/B17/{i}/retry")
        r.update(old_node=i,new_path_id=path)
        if r["accepted"]:
            continuity,diff=neighbors(main[0],last,r)
            r["difference_vs_prev"]=diff
            if not continuity:
                r.update(accepted=False,issue="anchor_or_branch_jump")
        main.append(r)
        if not r["accepted"]:
            break

    lift=[]
    if len(main)==17 and main[-1]["accepted"] and main[-1]["zero"]:
        lift=track_lift(cfg,bundle,spec,route,main,lp)
    return main,lift


def track_lift(cfg,bundle,spec,route,main,lp):
    side=route["side"]
    path=main[-1]["new_path_id"]
    key=spec["id"]
    lift=[dict(main[-1],stage="lift",node=0,s=0.)]
    fix_delta=np.asarray(main[-1]["pose"])-np.asarray(route["L"][0]["pose"])
    for i,raw in enumerate(route["L"][1:],1):
        last=lift[-1]
        pos=np.asarray(raw["pose"])+fix_delta
        r=evaluate(lp,cfg,bundle,raw,spec,"actual",reference=np.asarray(last["ground_grid_N"]),
                   label=f"{key}/{side}/lift/{i}",original_pose=pos)
        r.update(old_node=i,new_path_id=path)
        if r["accepted"]:
            continuity,diff=neighbors(main[0],last,r)
            r["difference_vs_prev"]=diff
            if not continuity:
                r.update(accepted=False,issue="anchor_or_branch_jump")
        lift.append(r)
        if not r["accepted"]:
            break
    return lift


def first_block(rows):
    return next((r for r in rows if not r["accepted"]),None)


def route_summary(main,lift):
    assert main
    ok=[x for x in main if x["accepted"]]
    z=[x for x in lift if x["accepted"]]
    blocked=first_block(main) or first_block(lift)
    last=ok[-1] if ok else None
    side=main[0]["side"]
    return dict(side=side,candidate=main[0]["candidate"],path_id=main[0]["path_id"],new_path_id=main[0]["new_path_id"],
                main_ok_frames=len(ok),main_pass=(len(ok)==17 and ok[-1]["zero"]),
                last_main_node=None if last is None else last["node"],
                last_unload_N=None if last is None else last["foot_load_N"][1-u.support(side)][2],
                lift_frames=len(z),lift_pass=(len(z)==9 and z[-1]["lift_m"]==.005),
                max_lift_mm=None if not z else max(f["lift_m"] for f in z)*1000.,
                issue=None if not blocked else blocked["issue"],
                first_failed_phase=None if not blocked else blocked["stage"],
                first_failed_node=None if not blocked else blocked["node"],
                first_failed_position=None if not blocked else blocked["pose"],
                blocking=blocked.get("analytic_single_support") if blocked else None,
                max_peak_Nm=max((r["peak_Nm"] for r in ok+z),default=None),
                min_active_angle_deg=min((r["margins"]["active49_deg"] for r in ok+z),default=None),
                min_passive_margin_Nm=min((r["margins"]["passive_balance_Nm"] for r in ok+z),default=None))


def fixed_paths():
    assert (HERE/"II_共同帧索引.json").exists()
    cfg,bundle=u.setup()
    routes=final_paths()
    lp=Ledger("path","六候选两侧归档路径回代")
    results={}
    for spec in specs():
        key=spec["id"]
        r0=routes["R"]["B"][0]
        common=evaluate(lp,cfg,bundle,r0,spec,"actual",
                 reference=np.asarray(r0["pressure_grid_N"]),label=f"{key}/E0 common distribution")
        before=lp.count
        result={}
        for side,z in routes.items():
            main,short=return_route(cfg,bundle,spec,z,common,lp)
            result[side]=route_summary(main,short)
            dump(f"{key}_{side}_归档路径逐帧.json",dict(main=main,lift=short,summary=result[side]))
            print("III",key,side,result[side]["last_main_node"],result[side]["max_lift_mm"],result[side]["issue"],flush=True)
        assert lp.count-before<=54
        results[key]=result
    dump("III_归档路径双侧判定及最长前缀.json",results)


def combined_state(cfg,bundle,spec,frame):
    st=u.state(cfg,bundle,frame["side"],frame["pose"],frame["lift_m"])
    return None if st is None else local_state(st,spec)[0]


def probe_mid(log,cfg,bundle,spec,frame,lo,hi,u0,label):
    st=combined_state(cfg,bundle,spec,frame)
    ref=.5*(np.asarray(lo["ground_grid_N"])+hi["ground_grid_N"])
    displacement=None
    if st is not None:
        ref,displacement=exact_interpolation(st,lo["ground_grid_N"],hi["ground_grid_N"],u0)
    p=evaluate(log,cfg,bundle,frame,spec,"actual",label=label,validate_given=ref)
    if not p["accepted"] and st is not None:
        p=evaluate(log,cfg,bundle,frame,spec,"actual",label=label+"/finite pressure reallocation",reference=ref,method="highs-ipm")
        p["continuation_method"]="finite pressure interior point L1"
    else:
        p["continuation_method"]="continuous stored pressure anchors and zero-net-pressure moment correction"
    p["cell_correction_N"]=displacement
    return p


def dense_side(cfg,bundle,spec,id,side,main,lift,route,lp,reselected=False):
    records=[]
    gaps=[]
    for i in range(33):
        f=route["C"][i]
        label=f"{id}/{side}/dense/{i}"
        if i%2==0:
            item=main[i//2]
            f=dict(f,pose=item["pose"])
            q=evaluate(lp,cfg,bundle,f,spec,"actual",label=label+"/exact archived balance",
                       validate_given=np.asarray(item["ground_grid_N"]))
            q["preserved_main_node"]=i//2
        else:
            lo,hi=main[i//2],main[i//2+1]
            if reselected:
                # A smooth transition is defined within each reselected interval.
                f=dict(f,pose=(np.asarray(lo["pose"])+hi["pose"])*.5)
            q=probe_mid(lp,cfg,bundle,spec,f,lo,hi,.5,label)
            q["preserved_main_node"]=None
        if q["accepted"]:
            ok=anchor_compare(main[0],q)
            if records:
                cont,d=neighbors(main[0],records[-1],q)
                q["difference_vs_prev"]=d
                ok &=cont
            if not ok:
                q.update(accepted=False,issue="anchor_or_branch_jump")
        records.append(q)
        if not q["accepted"]:
            break
    dense=len(records)==33 and records[-1]["accepted"]
    ext=[]
    if dense:
        foils=read(PRE/(route["id"]+"_65点解析续接复核.json"))
        for i in (0,7,15,23,27,29,30,31):
            row=foils[i]
            a,b=records[i:i+2]
            f=dict(row["row"],side=side,path_id=route["id"],stage="C65_extra",node=2*i+1,
                   s=sum(row["interval"])*.5)
            if reselected:
                f["pose"]=(np.asarray(a["pose"])+b["pose"])*.5
            ck=probe_mid(lp,cfg,bundle,spec,f,a,b,.5,f"{id}/{side}/dense_extra/{i}")
            ext.append(ck)
    ext_ok=dense and all(x["accepted"] for x in ext)
    lift_proof=[]
    if ext_ok and lift:
        lift_proof.append(dict(records[-1],stage="lift",node=0,s=0.))
        for i in range(1,2*len(lift)-1):
            if i%2==0:
                a=lift[i//2]
                if not a["accepted"]:
                    lift_proof.append(a)
                    break
                r=evaluate(lp,cfg,bundle,a,spec,"actual",label=f"{id}/{side}/lift_dense/{i}",
                           validate_given=np.asarray(a["ground_grid_N"]))
            else:
                a,b=lift[i//2:i//2+2]
                if not b["accepted"]:
                    break
                t0=(a["s"]+b["s"])*.5
                frame=dict(a,node=i,s=t0,lift_m=.005*t0,pose=(np.asarray(a["pose"])+b["pose"])*.5,
                           zero=True,stage="lift_mid")
                r=probe_mid(lp,cfg,bundle,spec,frame,a,b,.5,f"{id}/{side}/lift_mid/{i}")
            if r["accepted"]:
                ok,diff=neighbors(records[0],lift_proof[-1],r)
                r["difference_vs_prev"]=diff
                if not ok:
                    r.update(accepted=False,issue="anchor_or_branch_jump")
            lift_proof.append(r)
            if not r["accepted"]:
                break
    return dict(records=records,extra=ext,lift=lift_proof,dense_pass=ext_ok,
         nominal_C33_pass=dense,C65_probe_count=len(ext),C65_probe_pass=sum(q["accepted"] for q in ext),
         last_C33_pass=max((q["node"] for q in records if q["accepted"]),default=None),
         lift_pass=(len(lift_proof)==17 and lift_proof[-1]["accepted"]),
         max_lift_mm=max((q["lift_m"]*1000. for q in lift_proof if q["accepted"]),default=0.))


def review():
    fixed=read("III_归档路径双侧判定及最长前缀.json")
    routes=final_paths()
    cfg,bundle=u.setup()
    local=read("III_一次局部重选判定.json") if (HERE/"III_一次局部重选判定.json").is_file() else None
    q=[]
    for spec in specs():
        key=spec["id"]
        current=fixed[key]
        reroute=False
        if local and local["candidate"]==key and all(a["main_pass"] for a in local["sides"].values()):
            current=local["sides"]
            reroute=True
        if len(current)==2 and all(r["main_pass"] for r in current.values()):
            q.append(dict(spec=spec,sides=current,reroute=reroute,
                 leg_margin=CAP-max(t["max_peak_Nm"] for t in current.values()),
                 lift=min(t["max_lift_mm"] or 0. for t in current.values()),
                 mass=2.*sum(z["kg"] for z in spec["parts"])))
    q.sort(key=lambda r:(-r["leg_margin"],-r["lift"],r["mass"],r["spec"]["family"]!="B"))
    picked=q[:2]
    picked_list=[dict(candidate=x["spec"]["id"],**{k:v for k,v in x.items() if k!="spec"}) for x in picked]
    dump("IV_独立加密晋选登记.json",dict(candidates=picked_list,eligible_ids=[x["spec"]["id"] for x in q],
             evidence="same mirror hardware at both sides from shared E0 to B16, no physical qualification",
             brake="first two only; wheel separate"))
    lp=Ledger("review","候选双侧独立加密")
    x={}
    for row in picked:
        spec=row["spec"]
        key=spec["id"]
        results={}
        for side,route in routes.items():
            data=read(f"{key}_{side}_"+("局部重选逐帧.json" if row["reroute"] else "归档路径逐帧.json"))
            results[side]=dense_side(cfg,bundle,spec,key,side,data["main"],data["lift"],route,lp,row["reroute"])
            print("IV",key,side,results[side]["last_C33_pass"],results[side]["lift_pass"],flush=True)
        dump(f"{key}_独立加密及5mm复核.json",results)
        x[key]={side:{k:v for k,v in dat.items() if k not in ("records","extra","lift")} for side,dat in results.items()}
    dump("IV_独立加密结果汇总.json",x)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("phase",choices=["path","review"])
    with n.free_roll_model():
        {"path":fixed_paths,"review":review}[p.parse_args().phase]()

