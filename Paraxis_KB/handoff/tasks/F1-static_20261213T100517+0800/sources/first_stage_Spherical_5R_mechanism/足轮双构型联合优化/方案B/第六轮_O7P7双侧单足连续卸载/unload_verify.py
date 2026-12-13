"""Independently rebuild the 33-node witness and its 5 mm lift branch."""
from unload_model import *
from unload_path import geometry_at, stamp, branch_ok, measure, fixed_anchors


def check_given(cfg,bundle,side,pose,label,grid,zero=False,lift=0.):
    st=state(cfg,bundle,side,pose,lift)
    issue=geom(st,side,lift)
    info=dict(accepted=False,issue=issue,pose=pose,side=side,zero=zero,lift_m=lift,label=label)
    if st is not None:
        info["state"]=n.frame_data(st)
        info["geometry_margins"]=s.geometry_margin(st)
    if issue:
        return info
    mat,ids=system(st,bundle,side,zero,lift)
    if mat is None:
        return dict(info,issue="pressure_geometry")
    y=np.r_[grid[ids].ravel(),CAP]
    info.update(balance_metrics(st,mat,ids,y,side,zero))
    return info


LOCAL_GRID=D.mask_grid("original")[0]
CLOUD=np.tile(LOCAL_GRID[:,:2],(2,1))


def exact_interpolation(st, f0, f1, u):
    """Continue the contact distribution and close the global CoM moment.

    The correction is vertical, has zero sum on each sole, and vanishes
    at both knots. Flat fixed soles give a common world contact plane.
    """
    grid=(1.-u)*np.asarray(f0)+u*np.asarray(f1)
    world=CLOUD+np.repeat(st["stance"][:,:2],CELLS,axis=0)
    target=TOTAL*st["st"]["cg"][:2]
    missing=target-grid[:,2]@world
    v=grid[:,2]
    weight=np.maximum(v,0.)*np.maximum(2.-v,0.)
    Q=np.zeros_like(world)
    for k in (0,1):
        block=slice(k*CELLS,(k+1)*CELLS)
        w=weight[block]
        if w.sum()>1.e-12:
            Q[block]=world[block]-(w@world[block])/w.sum()
    shape=(Q.T*weight)@Q
    if np.linalg.det(shape)<1.e-16:
        return grid, float(np.max(abs(missing)))
    adjustment=weight*(Q@np.linalg.solve(shape,missing))
    grid[:,2]+=adjustment
    return grid, float(np.max(abs(adjustment)))


def gate_c33(cfg,bundle,side,item,log):
    plan=item["plan"]
    base=read(plan["id"]+"_B17试案.json")
    assert len(base)==17 and all(p["accepted"] for p in base)
    trace=[]
    for j,f in enumerate(np.linspace(0.,1.,33)):
        f=float(f)
        pose=geometry_at(plan,f)
        if j%2==0:
            old=base[j//2]
            result=check_given(cfg,bundle,side,pose,f"{plan['id']}/C33/{j}/frozen",
                               np.asarray(old["pressure_grid_N"]),zero=j==32)
            result.update(old_main_node=j//2,source="independent columns and residuals for frozen load")
        else:
            lo,hi=base[j//2],base[j//2+1]
            st=state(cfg,bundle,side,pose)
            avg=(np.asarray(lo["pressure_grid_N"])+hi["pressure_grid_N"])/2.
            ref=avg if st is None else exact_interpolation(st,lo["pressure_grid_N"],hi["pressure_grid_N"],.5)[0]
            result=validate(log,cfg,bundle,side,pose,f"{plan['id']}/C33/{j}",reference=ref,method="highs-ipm")
            result.update(old_main_node=None,source="midpoint independent interior point reallocation",
                          interpolation_correction_peak_N=float(abs(ref-avg).max()))
            if result["accepted"]:
                result["allocation_change_peak_N"]=float(abs(result["pressure_grid_N"]-ref).max())
        stamp(result,plan,"C33",j,f)
        if result["accepted"]:
            result["anchors_pass"]=fixed_anchors(base[0],result,side)
            result["neighbor_pass"]=not trace or branch_ok(trace[-1],result)
            if not result["anchors_pass"] or not result["neighbor_pass"]:
                result.update(accepted=False,issue="anchor_or_branch_transition")
        trace.append(result)
        if not result["accepted"]:
            break
    return trace


def lift_track(cfg,bundle,side,trace,historical,log,plan_id):
    start=trace[-1]
    assert start["accepted"] and start["zero"]
    g=np.asarray(start["pose"])
    h=np.asarray(historical["pose"])
    # Both boundary poses use a single continuous chart and the same sole
    # attitude. Move the flattened, zero-load sole along world +Z.
    plan=dict(id=plan_id)
    tests=[("interpolation_to_archived_air",h,0.),("constant_body",g,0.),
           ("gentle_body_retarget",g+.55*(h-g),0.)]
    all_tracks=[]
    for label,end,bias in tests:
        proof=[stamp(dict(start),plan,"lift",0,0.)]
        for i,f in enumerate(np.linspace(0.,1.,9)[1:],1):
            f=float(f)
            body=(1.-f)*g+f*end
            rise=.005*f
            v=validate(log,cfg,bundle,side,body,f"{plan_id}/5mm/{label}/{i}",zero=True,lift=rise,
                       reference=np.asarray(proof[-1]["pressure_grid_N"]),method="highs-ipm")
            stamp(v,plan,"lift",i,f)
            v["lift_plan"]=label
            v["lift_rule"]="flat unloading sole translates along world +Z; body linear from actual node 32 to declared target"
            if v["accepted"]:
                v["anchors_pass"]=fixed_anchors(start,v,side,rise)
                v["neighbor_pass"]=branch_ok(proof[-1],v)
                if not v["anchors_pass"] or not v["neighbor_pass"]:
                    v.update(accepted=False,issue="anchor_or_branch_transition")
            proof.append(v)
            if not v["accepted"]:
                break
        all_tracks.append(proof)
        if len(proof)==9 and proof[-1]["accepted"]:
            break
    return all_tracks


def midpoint_audit(cfg,bundle,side,frames,name):
    out=[]
    for i,(lo,hi) in enumerate(zip(frames,frames[1:])):
        z=(lo["lift_m"]+hi["lift_m"])*.5
        pp=(np.asarray(lo["pose"])+hi["pose"])*.5
        if lo["stage"]=="C33":
            pp=geometry_at(name,(lo["s"]+hi["s"])*.5)
        st=state(cfg,bundle,side,pp,z)
        if st is None:
            out.append(dict(index=i,accepted=False,issue="closure"))
            continue
        ref,adjust=exact_interpolation(st,lo["pressure_grid_N"],hi["pressure_grid_N"],.5)
        o=check_given(cfg,bundle,side,pp,"analytic continuation",ref,lo["stage"]=="lift",z)
        deltas=lo["s"],hi["s"]
        out.append(dict(index=i, interval=deltas, pose=pp, accepted=o["accepted"],issue=o["issue"],
                   lift_mm=z*1000., correction_peak_N=adjust,
                   margins=o.get("margins",o.get("geometry_margins")), moment_error_Nm=o.get("moment_error_Nm"),
                   force_error_N=o.get("force_error_N"), row=o))
    return out


def gate_c(input_name="B_17节点初选及停点.json",label="初次同路径"):
    cfg,bundle=setup()
    picked=read(input_name)
    old=read("A_共同起点与历史四端点回归.json")
    log=Budget("C",label)
    summary={}
    for side in SIDES:
        row=picked.get(side)
        if not row or not row["E1_pass"]:
            continue
        plan_id=row["path_id"]
        t=gate_c33(cfg,bundle,side,row,log)
        dump(plan_id+"_C33复核.json",t)
        ok=len(t)==33 and t[-1]["accepted"]
        d=dict(path_id=plan_id,C33_pass=ok,last_C33=max(r["node"] for r in t if r["accepted"]),
               first_C33_fail=None if ok else t[-1].get("issue"), area_contact_changes=None)
        if ok:
            ext=midpoint_audit(cfg,bundle,side,t,row["plan"])
            dump(plan_id+"_65点解析续接复核.json",ext)
            d["extra32_pass"]=sum(q["accepted"] for q in ext)
            d["extra32_coverage"]=len(ext)
            if old["endpoints"][side+"/air"]["accepted"]:
                lift=lift_track(cfg,bundle,side,t,old["endpoints"][side+"/air"],log,plan_id)
                dump(plan_id+"_5mm离地短段.json",lift)
                best=max(lift,key=lambda path:sum(r["accepted"] for r in path))
                d.update(lift_pass=len(best)==9 and best[-1]["accepted"],
                         lift_last_mm=1000.*max(r["lift_m"] for r in best if r["accepted"]),
                         lift_first_fail=None if best[-1]["accepted"] else best[-1]["issue"])
                if d["lift_pass"]:
                    ext=midpoint_audit(cfg,bundle,side,best,None)
                    dump(plan_id+"_离地加密解析续接.json",ext)
                    d["lift_extra_pass"]=sum(q["accepted"] for q in ext)
                    d["lift_extra_coverage"]=len(ext)
        summary[side]=d
        print("C",side,d,flush=True)
    dump("C_加密停点_"+label+".json",summary)


if __name__=="__main__":
    with n.free_roll_model():
        gate_c()

