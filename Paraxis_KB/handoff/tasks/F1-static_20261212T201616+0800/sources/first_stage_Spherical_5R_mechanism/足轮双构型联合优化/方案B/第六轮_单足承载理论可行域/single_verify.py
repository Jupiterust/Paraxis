"""Independent pressure and mapping verification, followed by authorized sensitivity."""
import argparse
from single_pressure import *
from single_replay import fd_balance


def study_files(name):
    return (HERE/f"{name}端点逐案.jsonl",HERE/f"{name}有限压力端点.jsonl")


def witnesses(name):
    source=[r for p in study_files(name) for r in n.readl(p)]
    zero=[]
    partial=[]
    iterations=Counter()
    for r in source:
        key=r["start"]["key"]
        count=r["coverage"]
        iterations[key]+=count.get("iterations",count.get("partial_iterations",0))
        if name=="C021" and iterations[key]>160:
            continue
        for row in r["trials"]:
            if not row.get("accepted"):continue
            tag=(r["start"]["key"],r["start"].get("left_sole_clearance_m",0.))
            if row["target_zero"]:zero.append((tag,row))
            else:partial.append((tag,row))
    return zero,partial


def chosen(name):
    zero,part=witnesses(name)
    ground=min((x for x in zero if x[0][1]==0.),key=lambda x:x[1]["peak_Nm"])
    air=min((x for x in zero if x[0][1]>0.),key=lambda x:x[1]["peak_Nm"],default=None)
    extra=min(part,key=lambda x:x[1]["foot_load_N"][0][2])
    return dict(ground=ground,air=air,partial=extra)


def verify():
    archived_pre_audit=(HERE/"关口I与独立复核.json").exists()
    l=Ledger("verify","预算口径复核" if archived_pre_audit else "单足及余载对照")
    results=[]
    with n.free_roll_model():
        law,nt=d.setup()
        for name,tag in zip(IDS,("C021","C022")):
            des,sc,base=case(name)
            for key,trial in chosen(tag).items():
                if trial is None:continue
                (seed,lift),original=trial
                p=np.asarray(original["pose"])
                anchors=base.copy(); anchors[0,2]+=lift
                zero=key!="partial"
                t=frame(l,f"{tag}/{key}/dual_simplex",des,sc,anchors,p,law,nt,
                        cap=100. if zero else CAP,zero=zero,airborne_left=lift>0.,
                        objective="torque" if zero else "left",basis="highs-ds",certificate=True)
                t["same_primal_metrics_delta"]=(t["peak_Nm"]-original["peak_Nm"] if zero
                    else t["foot_load_N"][0][2]-original["foot_load_N"][0][2]) if t.get("accepted") else None
                t["gate_11p16_at_same_pose"]=frame(l,f"{tag}/{key}/11.16_independent",des,sc,anchors,p,law,nt,
                      cap=CAP,zero=True,airborne_left=lift>0.,basis="highs-ds") if zero else None
                t.update(case_id=name, witness=key,registered_seed=seed,lift_m=lift)
                if t.get("accepted"):
                    state=pose(des,sc,anchors,p,law,nt)
                    t["virtual_work"]=fd_balance(state,t)
                    t["analytic_single_vs_exact_Nm"]=float(max(abs(analytic_single(state)[0]-t["torques_Nm"]))) if zero else None
                results.append(t)
                print(tag,key,t["status"],t.get("peak_Nm"),t.get("foot_load_N"),flush=True)
    gates=[r for r in results if r["case_id"]==IDS[0] and r.get("gate_11p16_at_same_pose",{} ) is not None
           and r["gate_11p16_at_same_pose"].get("accepted") and r.get("accepted")
           and r.get("virtual_work",{}).get("max_virtual_work_difference_Nm",1.)<1e-6]
    output="关口I与独立复核_审计后.json" if archived_pre_audit else "关口I与独立复核.json"
    write(output,dict(results=results,physical_gate_open=bool(gates),
                verified_startable_ground_endpoints=[r for r in gates if r["lift_m"]<=TOL],
                path_status="required if independently verified" if gates else "17/33 node path conditional package stopped; endpoint gate failed",
                method="fresh geometry, load bounds, pressure matrix, HiGHS dual simplex and virtual work differences"))
    print("independent",l.count,flush=True)


def mass_items(st,des,total,method):
    f=total/15. if method=="uniform" else 1.
    main=st["st"]
    component_cg,weights=m.m.link_mass_points(des,main["xyz"],main["hip"])
    component_cg[:,4]=st["stance"]+np.einsum("lij,j->li",st["orientation"],n.FOOT_CG)
    center=main["hip"].mean(axis=0)+main["gg"]["world_R"][0]@n.BODY_CG
    masses=[]
    for j in range(2):
        for k,label in enumerate(("OC","OD","CPE","DP","foot","main_wheel","aux_wheel")):
            masses.append((f"{'LR'[j]}_{label}",weights[j,k]*f,component_cg[j,k]))
        for k in range(4):
            masses.append((f"{'LR'[j]}_M{k+1}",.78*f,main["hip"][j]))
    baseline=15.-weights.sum()-6.24
    remaining=baseline*f if method=="uniform" else baseline-(15.-total)
    masses.append(("chassis_remainder",remaining,center))
    reconstructed=sum((mi*p for _,mi,p in masses),np.zeros(3))/total
    target=load_setup(st,total,method)[0]
    assert abs(sum(mi for _,mi,_ in masses)-total)<1e-10
    assert max(abs(reconstructed-target))<1e-8
    parts=[]
    for label,v,p in masses:
        r=p-target
        I=v*((r@r)*np.eye(3)-np.outer(r,r))
        parts.append(dict(component=label,mass_kg=v,instance_CG_m=p,gravity_N=[0.,0.,-v*G],
                          point_mass_inertia_about_robot_CG_kg_m2=I,local_intrinsic_inertia=None))
    return dict(chassis_remainder_kg=remaining,chassis_budget_deduction_kg=baseline-remaining,
                installed_joint_motors_kg=6.24*f,model_CG_m=target,
                point_mass_I_kg_m2=sum(p["point_mass_inertia_about_robot_CG_kg_m2"] for p in parts),
                parts=parts,extra_physical_ankle_hardware_mass_kg=0.,
                chassis_note="mass withdrawn from the unmeasured remaining body budget at body [0,0,75] mm; no component procurement claim")


def sensitivity(qualified_partial_only=False):
    ledger=Ledger("mass","审计后余载" if qualified_partial_only else "代表姿态与有限重选")
    with n.free_roll_model():
        law,neutral=d.setup()
        name=IDS[0]
        des,sc,feet=case(name)
        result=[]
        src_history=archived()
        choices=chosen("C021")
        scenes=[("E0",E0,0.),("B2_prior",src_history[0],0.),("C2_prior",src_history[1],0.)]
        scenes.extend((k,v[1]["pose"],v[0][1]) for k,v in choices.items() if v is not None)
        if qualified_partial_only:
            scenes=[row for row in scenes if row[0]=="partial"]
        for event,p,lift in scenes:
            anchors=feet.copy()
            anchors[0,2]+=lift
            s=pose(des,sc,anchors,p,law,neutral)
            for total in (15.,14.,13.,12.):
                for method in ("body_only","uniform") if total<15. else ("body_only",):
                    item=dict(stage="same_geometry",event=event,total_kg=total,method=method,
                              mass_ledger=mass_items(s,des,total,method))
                    item["single"]=frame(ledger,f"{event}/{total}/{method}/single",des,sc,anchors,p,law,neutral,
                          total=total,method=method,cap=100.,zero=True,airborne_left=lift>0.)
                    item["partial"]=frame(ledger,f"{event}/{total}/{method}/partial",des,sc,anchors,p,law,neutral,
                          total=total,method=method,objective="left") if lift==0. else None
                    result.append(item)
        p=choices["ground"][1]["pose"]
        for total in (() if qualified_partial_only else (14.,13.,12.)):
            for method in ("body_only","uniform"):
                new,cov=refine_single(des,sc,feet,law,neutral,p,ledger,f"reselect/{total}/{method}",55,total,method)
                st=pose(des,sc,feet,new,law,neutral)
                if st is None:
                    item=dict(stage="bounded_reselect",event="ground",total_kg=total,method=method,
                              coverage=cov,single=dict(status="closure",accepted=False),partial=None,mass_ledger=None)
                else:
                    item=dict(stage="bounded_reselect",event="ground",total_kg=total,method=method,
                              coverage=cov,mass_ledger=mass_items(st,des,total,method))
                    item["single"]=frame(ledger,f"reselect/{total}/{method}/finite_pressure",des,sc,feet,new,law,neutral,
                         total=total,method=method,cap=100.,zero=True,certificate=True)
                    if item["single"].get("accepted") and item["single"]["peak_Nm"]<=CAP+1e-7:
                        item["single"]["verify_cap_at_same_pose"]=frame(ledger,f"reselect/{total}/{method}/verify_cap",
                              des,sc,feet,new,law,neutral,total=total,method=method,zero=True,basis="highs-ds")
                    item["partial"]=None
                result.append(item)
                print("mass",total,method,item["single"]["status"],item["single"].get("peak_Nm"),flush=True)
    write("质量分账_审计后余载.json" if qualified_partial_only else "质量与部件分账.json",result)
    print("mass calls",ledger.count,flush=True)


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("phase",choices=["verify","mass","mass-qualified-partial"])
    phase=ap.parse_args().phase
    if phase=="verify":
        verify()
    else:
        sensitivity(qualified_partial_only=phase=="mass-qualified-partial")

