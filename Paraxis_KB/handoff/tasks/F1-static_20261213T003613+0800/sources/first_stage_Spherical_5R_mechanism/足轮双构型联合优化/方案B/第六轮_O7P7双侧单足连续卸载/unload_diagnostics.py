"""Signed ankle/force comparisons and bounded follow-up on key frames."""
from unload_model import *
from unload_path import measure
from unload_lift import detail, metrics
from itertools import combinations


def final_paths():
    pth=read("B_17节点初选及停点.json")
    other=HERE/"B_17节点最终及停点.json"
    if other.is_file():
        pth=read(other)
    c_results={}
    for p in sorted(HERE.glob("C_加密停点_*.json"),key=lambda q:q.stat().st_mtime_ns):
        c_results.update(read(p))
    output={}
    for side,item in pth.items():
        path=item["path_id"]
        B=read(path+"_B17试案.json")
        o=c_results.get(side,{})
        C=read(path+"_C33复核.json") if (HERE/(path+"_C33复核.json")).exists() else []
        L=[]
        if (HERE/(path+"_5mm离地短段.json")).exists():
            options=read(path+"_5mm离地短段.json")
            updated=HERE/(path+"_5mm离地局部重选.json")
            if updated.is_file():
                options.extend(read(updated))
            dense=HERE/(path+"_局部离地加密解析续接.json")
            if dense.is_file():
                proof=read(dense)
                for candidate in options:
                    if len(candidate)!=9 or not all(x["accepted"] for x in candidate):
                        continue
                    average=(np.asarray(candidate[0]["pose"])+candidate[1]["pose"])*.5
                    if np.max(abs(np.asarray(proof[0]["pose"])-average))<1.e-10:
                        L=candidate
                        o["lift_path"]=candidate[1]["lift_plan"]
                        break
                assert L
            else:
                L=max(options,key=lambda k:sum(x["accepted"] for x in k))
        output[side]=dict(side=side,id=path,plan=item["plan"],B=B,C=C,L=L,B_pass=item["E1_pass"],**{
            k:v for k,v in o.items() if k!="path_id"})
    return output


def effective(z,extension=True):
    p=z["C"] or z["B"]
    r=[x for x in p if x["accepted"]]
    if extension:
        r += [x for x in z["L"][1:] if x["accepted"]]
    return r


def pair_data(pth,tag):
    frames=[]
    for side,z in pth.items():
        for f in effective(z):
            for leg in (0,1):
                code="L" if leg==0 else "R"
                sign=np.array([1.,1.,1.]) if leg==0 else np.array([-1.,1.,-1.])
                fn=np.asarray(f["foot_load_N"])[leg]
                angles=np.asarray(f["state"]["angles_deg"])[leg]*sign
                torque=np.asarray(f["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])[leg]*sign
                sample=dict(path_id=z["id"],side=side,leg=code,index=leg,stage=f["stage"],
                            node=f["node"],s=f["s"],canonical_foot="support" if support(side)==leg else "unloading",
                            normal_N=fn[2],ground_F_world_N=fn,angles_deg=angles,torque_Nm=torque,
                            pose=f["pose"],lift_m=f["lift_m"],zero=f["zero"],
                            contact="positive" if fn[2]>1e-7 else ("flat zero" if f["lift_m"]==0. else "lifted zero"),
                            fiveR_theta_phi_deg=f["state"]["theta_phi_deg"][leg],
                            motor_angle_deg=f["state"]["motor_angles_deg"][leg],
                            motor_torque_Nm=f["torques_Nm"][4*leg:4*leg+4])
                frames.append(sample)
    grid=[]
    for a,b in combinations(frames,2):
        if abs(a["normal_N"]-b["normal_N"])<PAIR_LOAD_DIFF_N:
            continue
        angular=abs(a["angles_deg"][:2]-b["angles_deg"][:2])
        if (angular>PAIR_NEAR_DEG).all():
            continue
        exact=bool(max(angular)<=PAIR_EXACT_DEG)
        paired=bool(max(angular)<=PAIR_NEAR_DEG)
        grid.append(dict(type="equal_within_numeric_resolution" if exact else "both_near" if paired else
                          "roll_only" if angular[0]<=PAIR_NEAR_DEG else "pitch_only",
                          A=a,B=b,angle_absdiff_Roll_Pitch_deg=angular,
                          normal_diff_N=b["normal_N"]-a["normal_N"],
                          signed_axis_moment_diff_Nm=b["torque_Nm"]-a["torque_Nm"],
                          related_paths=a["path_id"]==b["path_id"]))
    return frames, grid


def normalized_rows(mat, leg):
    sign=np.array([1.,1.]) if leg==0 else np.array([-1.,1.])
    indices=[3*leg, 3*leg+1]
    return -mat["qF"][indices]*sign[:,None],-mat["q"][indices]*sign


def pair_feasible(log,cfg,bundle,pair,i):
    models=[]
    maps=[]
    gs=[]
    tasks=[]
    for k in ("A","B"):
        q=pair[k]
        st=state(cfg,bundle,q["side"],q["pose"],q["lift_m"])
        model,_=system(st,bundle,q["side"],q["zero"],q["lift_m"])
        models.append(model)
        t,g=normalized_rows(model,q["index"])
        maps.append(t)
        gs.append(g)
        # Keep both reported foot resultants fixed when projecting the target
        # ankle, so their different normal loads remain a fair comparison.
        fromload=model["force"][q["index"],0]
        model["eq"]=np.vstack([model["eq"],fromload])
        model["b"]=np.r_[model["b"],q["ground_F_world_N"]]
        ranges=[]
        for j,axis in enumerate(("Roll","Pitch")):
            val=[]
            for sign in (1.,-1.):
                r=log.lp(f"P{i}/{k}/{axis}/{sign:+}",dict(model,obj=sign*t[j]),method="highs-ipm")
                val.append(float(t[j]@r.x+g[j]) if r.success else None)
            ranges.append(val)
        tasks.append(ranges)
    sy=D.independent(models)
    constraint=np.hstack([maps[0],-maps[1]])
    m=dict(sy,eq=sparse.vstack([sy["eq"],constraint],format="csr"),b=np.r_[sy["b"],gs[1]-gs[0]])
    r=log.lp(f"P{i}/shared_normalized_RollPitch",m,method="highs-ipm")
    result=dict(pair_index=i,A=pair["A"],B=pair["B"],match=pair["type"],
        difference_deg=pair["angle_absdiff_Roll_Pitch_deg"],ranges_Nm=tasks,
        both_axes_common=bool(r.success),solver_status=int(r.status),message=r.message,
        interpretation="Feasible set intersection at the two specified poses and preserved ground resultant per sampled foot")
    if r.success:
        v=[len(mm["obj"]) for mm in models]
        r1,r2=r.x[:v[0]],r.x[v[0]:]
        result.update(common_Roll_Pitch_Nm=maps[0]@r1+gs[0],projection_match_error_Nm=maps[0]@r1+gs[0]-maps[1]@r2-gs[1],
                      joint_vector_A=r1,joint_vector_B=r2)
    return result


def main():
    pth=final_paths()
    cfg,bundle=setup()
    a=read("A_共同起点与历史四端点回归.json")
    log=Budget("diagnostic","同角可行集与失败节点")
    diagnostics=[]
    for p in sorted(HERE.glob("*_B17试案.json")):
        z=read(p)
        fail=z[-1]
        if fail["accepted"] or len(z)==1:
            continue
        side=fail["side"]
        end=a["endpoints"][side+"/ground"]
        i=fail["node"]
        v=1./(17-i)
        ref=(1.-v)*np.asarray(z[-2]["pressure_grid_N"])+v*np.asarray(end["pressure_grid_N"])
        alt=validate(log,cfg,bundle,side,fail["pose"],f"{fail['path_id']}/first blocked/{i}/IPM same geometry",
                     zero=i==16,reference=ref,method="highs-ipm")
        cases=[]
        if not alt["accepted"] and fail["issue"].startswith("LP_"):
            for label,kw in (("pitch",dict(pitch=16.290)),("leg",dict(cap=11.66)),("pressure",dict(pressure=85.))):
                r=validate(log,cfg,bundle,side,fail["pose"],f"{fail['path_id']}/blocked/{label}",
                           zero=i==16,reference=ref,method="highs-ipm",**kw)
                cases.append(dict(relax=label,result=r))
        diagnostics.append(dict(path=fail["path_id"],node=i, original=fail, same_model_other_basis=alt,
                                attribution="solver_basis" if alt["accepted"] else "unresolved_or_constraint",
                                counterfactuals=cases))
    direct=[]
    for side,z in pth.items():
        p=HERE/(z["id"]+"_5mm离地短段.json")
        if not p.is_file():
            continue
        for track in read(p):
            fail=track[-1]
            if not fail["accepted"]:
                mt=detail(metrics(cfg,bundle,side,fail["pose"],fail["lift_m"]))
                direct.append(dict(path=z["id"],side=side,trial=fail.get("lift_plan"),
                                   node=fail["node"],clearance_mm=fail["lift_m"]*1000.,
                                   issue=fail["issue"],residual=mt,pose=fail["pose"]))
    frames, pairs=pair_data(pth,"joint")
    dump("沿途足踝与接触配对样本.json",frames)
    dump("同角不同载荷全样本.json",pairs)
    # Diversify by canonical support/unloading role and whether paths match.
    exact=[p for p in pairs if p["type"]=="equal_within_numeric_resolution"]
    both=[p for p in pairs if p["type"]=="both_near"]
    selection=list(exact[:2])
    for same in (False,True):
        for support_roles in (False,True):
            subset=[p for p in both if p["related_paths"]==same and
                    (p["A"]["canonical_foot"]==p["B"]["canonical_foot"])==support_roles]
            p=max(subset,key=lambda x:abs(x["normal_diff_N"]),default=None)
            if p is not None:
                selection.append(p)
    result=[pair_feasible(log,cfg,bundle,p,i) for i,p in enumerate(selection)]
    dump("约束诊断及同角联合力矩可行集.json",dict(blocked=diagnostics,direct_lift=direct,pairs=result))
    print("diagnostics",[(d["path"],d["node"],d["attribution"]) for d in diagnostics],
          Counter(p["type"] for p in pairs),[(z["pair_index"],z["both_axes_common"]) for z in result],flush=True)


if __name__=="__main__":
    with n.free_roll_model():
        main()

