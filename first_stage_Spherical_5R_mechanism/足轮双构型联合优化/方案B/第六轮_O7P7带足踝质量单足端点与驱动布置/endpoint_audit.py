"""Independently audit signs, margins and same-pose layer differences."""
from endpoint_model import *


def arow(f):
    g=f["state"]
    w=f.get("hw")
    return dict(force_N=f["foot_load_N"],ground_moment_E_Nm=f["ground_moment_about_E_Nm"],
              pressure_area_mm2=f["active_pressure_area_mm2"],peak_pressure_kPa=f["peak_pressure_kPa"],
              CoP_m=f["CoP_world_m"],friction_fraction=f["max_friction_utilization"],
              sole_m=g["stance_reference_m"],min_sole_mm=g["foot_lowest_mm"],
              CPE_reaction_force_N=f["installed_total_force_about_E_N"],
              CPE_reaction_couple_Nm=f["installed_total_moment_about_E_Nm"],
              CPE_reaction_sign_axis_Nm=f["local_axis_action_on_CPE_Nm"],
              ankle_pivot_m=g["ankle_origins_m"],ankle_axes_world=g["ankle_axes_world"],
              ankle_angles_deg=g["ankle_intrinsic_deg"],signed_ankle_Roll_Pitch_Yaw_Nm=f["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"],
              drive_ankle_output_Nm=f["ankle_active_output_Nm"],drive_ankle_motor_static_Nm=f["motor_side_static_Nm"],
              component_leg_gravity_Nm=None if w is None else w["extra_power_Jacobian_Nm"],
              ankle_extra_gravity_projection_Nm=None if w is None else w["extra_ankle_gravity_projection_Nm"],
              required_leg_Nm=f["net_legs_Nm"],peak_leg_Nm=f["peak_Nm"],active_angles_deg=g["motor_angles_deg"],
              theta_phi_deg=g["theta_phi_deg"],wheel_gaps_mm=g["W_A_floor_mm"],COM_m=g["COM_m"],
              combination_utilization=f["active_combination_utilization"],
              anchor_fraction=f["margins"].get("combined_capacity_fraction"),residuals=f["errors"],
              mass_kg=None if w is None else w["total_kg"], first_moment_kgm=None if w is None else w["first_moment_kgm"],
              min_margins=f["margins"])


def difference(a,b):
    out={}
    for key in ("required_leg_Nm","peak_leg_Nm","signed_ankle_Roll_Pitch_Yaw_Nm","force_N","COM_m","ground_moment_E_Nm"):
        out[key]=np.asarray(b[key])-a[key]
    return out


def historical_a(wt):
    q=read("A_原姿态回归与三层复配.json")
    return {p["side"]:p["analytic"] for p in q["AA2"] if p["event"]=="E1"}


def check_law(full,side,event,settings,analysis_info):
    g=full["state"]
    foot=np.asarray(full["foot_load_N"]);motor=np.asarray(full["net_legs_Nm"])
    angle=np.asarray(g["motor_angles_deg"]);tp=np.asarray(g["theta_phi_deg"])
    limb=np.asarray(full["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])
    grid=np.asarray(full["ground_grid_N"])
    assert np.max(abs(motor))<=CAP+1.e-7 and abs(angle).max()<=49.+1.e-7
    assert np.max(abs(tp[...,0]-90.))<=10.+1.e-7 and abs(limb[:,1]).max()<=16.+1.e-7
    assert g["ankle_closure_mm"]<=.05+1.e-8
    assert np.max(grid[:,2]*40.)<=80.+1.e-6 and grid[:,2].min()>=-1.e-7
    assert np.max(abs(foot.sum(axis=0)-[0.,0.,TOTAL]))<1.e-5
    assert full["force_error_N"]<=1.e-5 and full["moment_error_Nm"]<=1.e-6 and full["errors"]["lp_inequality"]<=1.e-7
    assert full["errors"]["old_virtual_work_Nm"]<=1.e-6
    assert max(full["errors"]["added_virtual_work"]["motor_error_Nm"],
                full["errors"]["added_virtual_work"]["ankle_axis_error_Nm"])<=1.e-6
    assert min(np.ravel(g["W_A_floor_mm"]))>0.
    assert np.max((POLY@limb[:,:2].T)/FACET_BOUND)<=1.+1.e-7
    assert full["margins"]["CoP_mm"]>=-1.e-6 and full["margins"]["friction"]>=-1.e-7
    if settings is not None:
        assert np.max(abs(np.asarray(g["stance_reference_m"])-settings["state"]["stance_reference_m"]))<1.e-9
        assert np.max(abs(np.asarray(full["sole_orientation_world"])-settings["sole_orientation_world"]))<1.e-9
        assert abs(full["hw"]["total_kg"]-15.)<1.e-10 and abs(full["hw"]["net_both_kg"]-1.74)<1.e-10
    if event!="E0":
        k=u.support(side)
        assert max(abs(foot[1-k]))<1.e-5 and max(abs(grid[(1-k)*rm.CELLS:(2-k)*rm.CELLS]).ravel())<1.e-5
        assert abs(foot[k,2]-TOTAL)<1.e-5
        assert abs(g["foot_lowest_mm"][1-k]-(5. if event=="air" else 0.))<1.e-6
        assert np.max(abs(np.asarray(analysis_info["tau"])-motor))<1.e-6
    else:
        assert abs(foot[:,2]-TOTAL/2.).max()<1.e-5
        assert np.max(abs(tp[...,0]-90.))<1.e-6
    edge=POLY@limb[:,:2].T
    return dict(net_torques_Nm=motor,coP_margin_given_mm=full["margins"]["CoP_mm"],
                polygon_fraction=edge.max(axis=0)/FACET_BOUND,pressure_cell_count=int((grid[:,2]>1.e-7).sum()))


def main():
    loc=read("B_本地AA2_五事件验收.json")
    cfg,bundle=u.setup(); wt=spec(); route=source()
    log=Ledger("I","同姿态三层差值")
    proofs=[]
    checks=[]
    bounds=historical_a(wt)
    trace=n.readl(HERE/"B_本地AA2_外层逐次搜索.jsonl")
    refinement=[]
    for name,q in loc.items():
        side,event=("R","E0") if name=="E0" else name.split("/")
        fr=route[side]["B"][0] if event=="E0" else event_frame(route,side,event)
        if not q["passed"]:
            proofs.append(dict(event=event,side=side,accepted=False,closest=q.get("closest"),
                             held_endpoint=prepare(cfg,bundle,side,fr["pose"],fr["lift_m"],wt)[2] if event!="E0" else None))
            continue
        p=q["independent"] if event=="E0" else q["best"]["row"]
        aq=None if event=="E0" else q["best"]["analytic"]
        # E0 reuses the same balanced single array on both routes. Independent
        # optimizer checks forces on unchanged stand, but its pressure split may differ.
        if event=="E0":
            p=q["primary"]
        if event!="E0":
            candidates=sorted((item for item in trace if item["event"]==name and item["analytic"]
                     and item["analytic"]["minimum_other_margin"]>=-1.e-7),
                     key=lambda item:item["analytic"]["max_torque"])
            tried=[]
            for item in candidates:
                a1=item["analytic"]
                if a1["max_torque"]>=p["peak_Nm"]-1.e-8:
                    break
                if any(max(abs(np.asarray(old)-a1["pose"]))<1.e-8 for old in tried):
                    continue
                tried.append(a1["pose"])
                if len(tried)>5:
                    break
                r1=rc.evaluate(log,cfg,bundle,fr,wt,"actual",label=f"{name}/lower peak candidate/{item['seed']}/IPM",
                                 original_pose=a1["pose"])
                r2=None
                if r1["accepted"]:
                    r2=rc.evaluate(log,cfg,bundle,fr,wt,"actual",label=f"{name}/lower peak candidate/{item['seed']}/DS",
                                    original_pose=a1["pose"],method="highs-ds")
                refin_ok=(r2 is not None and r2["accepted"] and
                           np.max(abs(np.asarray(r1["net_legs_Nm"])-r2["net_legs_Nm"]))<1.e-6)
                refinement.append(dict(side=side,event=event,trace_seed=item["seed"],first=r1,independent=r2,adopted=refin_ok))
                if refin_ok:
                    p,aq=r2,a1
                    break
        v=check_law(p,side,event,fr,aq)
        method="highs-ipm"
        same_pose={}
        for key in ("ideal","mass","actual"):
            if key=="actual":
                v0=p
            else:
                v0=rc.evaluate(log,cfg,bundle,fr,None if key=="ideal" else wt,key,
                           label=f"{name}/same current pose/{key}",original_pose=p["pose"],method=method)
            same_pose[key]=v0
        assert same_pose["actual"]["accepted"]
        m={k:arow(vv) if vv["accepted"] else dict(issue=vv["issue"],solver_message=vv.get("solver_message"),
            analytical=vv.get("analytic_single_support")) for k,vv in same_pose.items()}
        deltas1=difference(m["ideal"],m["mass"]) if all(same_pose[q]["accepted"] for q in ("ideal","mass")) else None
        deltas2=difference(m["mass"],m["actual"]) if same_pose["mass"]["accepted"] else None
        same=prepare(cfg,bundle,side,fr["pose"],fr["lift_m"],wt)[2] if event!="E0" else None
        compare=None if same is None else dict(leg_Nm=np.asarray(p["net_legs_Nm"])-same["tau"],
                    peak_change_Nm=p["peak_Nm"]-same["max_torque"],ankle_Nm=np.asarray(p["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])-same["ankle"],
                    old_peak_Nm=same["max_torque"],old_pose=same["pose"],old_critical_axis=same["critical_axis"])
        row=dict(hardware="AA2",side=side,event=event,accepted=True,
              branch_source=fr["path_id"],pose=p["pose"],stage=fr["stage"],
              critical_axis=MOTORS[int(np.argmax(abs(np.array(p["net_legs_Nm"]))))],
              path_lift_mm=1000.*fr["lift_m"],data=m["actual"],
              mass_only_at_same_pose=m["mass"],ideal_at_same_pose=m["ideal"],
              mass_minus_ideal=deltas1,
              actual_minus_mass=deltas2,
              original_to_reselected=compare,recommended_continuous_output_constraint="concept AA2 output holding, no bench evidence",
              linked_independent_check_label=p["source"])
        if aq is not None:
            row["minimum_analytic_peak_in_search_Nm"]=q["closest"]["analytic"]["max_torque"]
        proofs.append(row)
        checks.append(dict(side=side,event=event,valid=v,comparison=compare,complete=same_pose))
        print("proof",name,row["critical_axis"],p["peak_Nm"],"capacity",m["actual"]["combination_utilization"],flush=True)
    dump("独立验收与三层复算.json",dict(rows=proofs,accepted=sum(x["accepted"] for x in proofs),
                                      checks=checks,historical_fixed=bounds,lower_peak_independent_checks=refinement))
    return proofs


if __name__=="__main__":
    with n.free_roll_model():
        main()

