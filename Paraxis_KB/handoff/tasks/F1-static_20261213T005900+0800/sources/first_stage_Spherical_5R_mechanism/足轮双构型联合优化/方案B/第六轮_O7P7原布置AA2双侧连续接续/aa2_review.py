"""D gate: alternate-basis audits, mirrored signs and bounded failure attribution."""
from aa2_dense import *


def dense_source(side,B,C):
    b=B[side]
    c0=C[side]
    ident=b["plan"]["id"]
    base=read(ident+"_17节点与区间.json")
    p0=HERE/(ident+"_33及65点独立重建.json")
    p1=HERE/(ident+"_离地短段逐案.json")
    w=read(p0) if p0.is_file() else dict(knots=[],additional_midpoints=[])
    d=read(p1) if p1.is_file() else dict(paths=[],chosen=None)
    choose=next((q for q in d["paths"] if q["id"]==d["chosen"]),None)
    return dict(side=side,B=b,C=c0,base=base,dense=w,lift=choose)


def chron(path):
    if path["dense"]["knots"]:
        main=[q for q in path["dense"]["knots"] if q["accepted"]]
        ex=[q for q in path["dense"]["additional_midpoints"] if q["accepted"]]
        case=sorted(main+ex,key=lambda q:q["s"])
    else:
        main=path["base"]["knots"]
        ex=[q for q in path["base"]["midpoints"] if q["accepted"]]
        case=sorted(main+ex,key=lambda q:q["s"])
    w=path["lift"]
    if w:
        last=w["last_continuous_node"]
        nodes=w["chain"][1:last+1]+w["additional_midpoints"][:last]
        case+=sorted(nodes,key=lambda q:q["s"])
    return case


def critical_frames(route):
    x=chron(route)
    u0=x[0]; term=next((q for q in x if q["stage"] in ("C33","B17") and q["zero"]),None)
    last=x[-1]
    basis=[("E0",u0),("last_verified",last)]
    if term:
        basis.append(("last_double_contact",max((p for p in x if p["lift_m"]==0. and not p["zero"]),key=lambda q:q["s"])))
        basis.append(("exact_zero_load",term))
        if route["lift"] and len(route["lift"]["chain"])>1 and route["lift"]["chain"][1]["accepted"]:
            basis.append(("initial_free_foot",route["lift"]["chain"][1]))
    for key in ("continuous_motor_Nm","active49_deg","theta_deg","foot_Pitch_Nm","combined_capacity_fraction",
                "pressure_kPa","CoP_mm","friction"):
        basis.append(("min_"+key,min(x,key=lambda r:r["margins"][key])))
    out={}
    for desc,r in basis:
        key=(r["stage"],r["node"],r["lift_m"])
        out.setdefault(key,dict(row=r,labels=[]))["labels"].append(desc)
    return list(out.values())


def mirror_check(log,cfg,bd,wt,frame):
    side="L" if frame["side"]=="R" else "R"
    a=fframe(side,np.asarray(frame["pose"])*e.MIRROR,frame["stage"],frame["node"],
             frame["lift_m"],frame["zero"],frame["s"],frame["path_id"])
    vals=u.mirrored_grid(np.asarray(frame["ground_grid_N"]))
    z=check(log,cfg,bd,wt,a,"mirror frozen cell vectors",values=vals)
    if not z["accepted"]:
        return dict(passed=False,result=z)
    leg=np.asarray(frame["net_legs_Nm"])[e.c.MOTOR_PERM]-z["net_legs_Nm"]
    ankle=np.asarray(frame["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[::-1]*[-1.,1.,-1.]-z["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"]
    angles=np.asarray(frame["state"]["ankle_intrinsic_deg"])[::-1]*[-1.,1.,-1.]-z["state"]["ankle_intrinsic_deg"]
    force=np.asarray(frame["foot_load_N"])[::-1]*[1.,-1.,1.]-z["foot_load_N"]
    return dict(passed=max(abs(a).max() for a in (leg,ankle,angles,force))<1.e-5,
                sign_difference=dict(leg_Nm=leg,ankle_Nm=ankle,ankle_deg=angles,contact_N=force),
                paired_geometry=z["state"],independent_added_power=z["errors"]["added_virtual_work"],model=z)


def diagnostic(q,log,cfg,bd,wt,side):
    branches=[]
    fail=q["base"]["status"]["failed"]
    if fail:
        branches.append(dict(phase="B",**fail))
    for phase,items in (("C33",q["dense"]["knots"]),("C65",q["dense"]["additional_midpoints"])):
        if items and not items[-1]["accepted"]:
            branches.append(dict(items[-1],phase=phase))
    if q["lift"]:
        for phase,seq in (("lift",q["lift"]["chain"]),("lift_mid",q["lift"]["additional_midpoints"])):
            if seq and not seq[-1]["accepted"]:
                branches.append(dict(seq[-1],phase=phase))
    out=[]
    for item in branches:
        f=fframe(side,item["pose"],item["stage"],item["node"],item.get("lift_m",0.),
                 item.get("zero",False),item["s"],q["B"]["plan"]["id"])
        st=u.state(cfg,bd,side,f["pose"],f["lift_m"])
        analytic=None if st is None else dict(geometry=s.geometry_margin(st))
        if st is not None and f["zero"]:
            analytic["single_support"]=e.prepare(cfg,bd,side,f["pose"],f["lift_m"],wt)[2]
        optional=None if st is None else cap_only_probe(log,cfg,bd,wt,f)
        out.append(dict(failure=item,pose_margin=analytic,mass_layer_reallocation=optional))
    return out


def audit():
    B=read("B_双侧选定路径及17点验收.json")
    C=read("C_双侧加密与短段验收.json")
    cfg,bd=u.setup();wt=e.spec();log=Budget("D","同帧配载与作用反作用")
    result={}
    for side in SIDES:
        route=dense_source(side,B,C)
        rows0=[]
        for a in critical_frames(route):
            row=a["row"]
            f=fframe(side,row["pose"],row["stage"],row["node"],row["lift_m"],row["zero"],row["s"],row["path_id"])
            ref=np.asarray(row["ground_grid_N"])
            recon=check(log,cfg,bd,wt,f,f"{side}/{row['stage']}/{row['node']}/rebuild fixed pressure",values=ref)
            # Keep the actual path untouched. The new distribution reports its
            # deviation explicitly, and does not certify the original intervals.
            alt=check(log,cfg,bd,wt,f,f"{side}/{row['stage']}/{row['node']}/alternate DS",ref=ref,method="highs-ds")
            if not alt["accepted"]:
                alt=check(log,cfg,bd,wt,f,f"{side}/{row['stage']}/{row['node']}/independent IPM",ref=ref,method="highs-ipm")
            m=mirror_check(log,cfg,bd,wt,row)
            change=None
            if alt["accepted"]:
                change=dict(pressure_cell_force_max_N=abs(np.asarray(alt["ground_grid_N"])-ref).max(),
                    resultant_max_N=abs(np.asarray(alt["foot_load_N"])-row["foot_load_N"]).max(),
                    leg_delta_Nm=np.asarray(alt["net_legs_Nm"])-row["net_legs_Nm"],
                    ankle_delta_Nm=np.asarray(alt["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])-row["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])
            rows0.append(dict(labels=a["labels"],stage=row["stage"],node=row["node"],s=row["s"],
                             sample_clearance_mm=row["lift_m"]*1000.,fixed_rebuild=recon,alternative=alt,
                             allocation_difference=change,mirror=m,pass_check=recon["accepted"] and alt["accepted"] and m["passed"]))
        result[side]=dict(critical_checks=rows0,diagnostics=diagnostic(route,log,cfg,bd,wt,side),
                          qualified=all(k["pass_check"] for k in rows0))
        print("D",side,result[side]["qualified"],len(rows0),log.count,flush=True)
    write("D_独立端点临界帧与失败区间.json",result)


if __name__=="__main__":
    with n.free_roll_model():
        audit()

