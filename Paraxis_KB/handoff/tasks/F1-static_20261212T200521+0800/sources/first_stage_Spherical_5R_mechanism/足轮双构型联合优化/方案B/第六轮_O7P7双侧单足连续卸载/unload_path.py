"""Run the approved A, B and C gates without mutating historical results."""
import argparse
from unload_model import *


def end_inputs():
    return {key: np.array(value["pose"]) for key,value in archived().items()}


def gate_a():
    if not (HERE/'执行登记与输入指纹.json').exists():
        register()
    cfg,bundle = setup()
    log = Budget("A","原样回归及共同起点")
    old = stand()
    body = old["geometry"]["body_pose"]
    original = check_old_vector(state(cfg,bundle,"R",body),bundle,old,log,"E0 archival allocation")
    ref = np.zeros((NGRID,3))
    ref[:,2] = TOTAL/NGRID
    common = validate(log,cfg,bundle,"R",body,"E0 shared new allocation",reference=ref,method="highs-ipm")
    ground = {}
    trials = []
    end = end_inputs()
    for side,event in product(SIDES,("ground","air")):
        lift = 0. if event=="ground" else .005
        k = support(side)
        ref = np.zeros((NGRID,3))
        ref[k*CELLS:(k+1)*CELLS,2] = TOTAL/CELLS
        v = validate(log,cfg,bundle,side,end[side,event],f"{side}/{event} archive",zero=True,
                     lift=lift,reference=ref,method="highs-ipm")
        op = archived()[side,event]["fit"]
        v["archival_delta"] = dict(peak_Nm=v.get("peak_Nm",-100.)-op["peak_Nm"],
            signed_ankle_max_abs_error_Nm=float(np.max(abs(
            np.asarray(v.get("ideal_on_foot_axis_Roll_Pitch_Yaw_Nm",[[100.]*3]*2))-
            op["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"]))))
        ground[side+"/"+event] = v
        print("A",side,event,v["accepted"],v.get("peak_Nm"),v.get("margins",{}).get("pitch_Nm"),flush=True)
    for x in read(DIAG):
        if x["id"]!="O7P7":
            continue
        v = x["fit"]
        trials.append(dict(side=x["side"],event=x["event"],pose=x["pose"],source=DIAG,
                           signed_ankle_Nm=v["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"],
                           peak_leg_Nm=v["peak_Nm"],capacity_Nm=v["pitch_capacity_Nm"],
                           clearance_Nm=CAP-v["peak_Nm"],in_formal_path=False,meets_16=v["pitch_capacity_Nm"]<=16.0))
    dump("A_共同起点与历史四端点回归.json",dict(E0=common,E0_archival=original,endpoints=ground,
         E0_old_pitch_Nm=old["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"],E0_old_peak_Nm=old["peak_Nm"],
         positive_margin_diagnostics=trials, cfg=cfg))
    print("A E0",common["accepted"], common.get("peak_Nm"),flush=True)


def geometry_at(plan, f):
    # All orientation angles remain in the original single Euler chart.
    # Recover at a fractional index by smooth-step on each declared knot span.
    q=np.array(plan["knots"],float)
    if plan["style"]=="linear":
        return np.array([np.interp(f,q[:,0],q[:,k]) for k in range(1,7)])
    if plan["style"]=="pchip":
        from scipy.interpolate import PchipInterpolator
        return PchipInterpolator(q[:,0],q[:,1:],axis=0)(f)
    i=min(np.searchsorted(q[:,0],f,side="right")-1,len(q)-2)
    u=(f-q[i,0])/(q[i+1,0]-q[i,0])
    u=u*u*(3.-2.*u)
    return (1.-u)*q[i,1:]+u*q[i+1,1:]


def plans(side,begin,end):
    mid=(begin+end)/2.
    early=mid.copy();early[5]=.836
    late=mid.copy();late[5]=.804
    return [dict(id=f"{side}{k}",style=style,knots=np.c_[fraction,nodes])
            for k,(style,fraction,nodes) in enumerate([
                ("smooth",[0.,1.],[begin,end]),
                ("linear",[0.,1.],[begin,end]),
                ("pchip",[0.,.5,1.],[begin,early,end]),
                ("pchip",[0.,.5,1.],[begin,late,end])],1)]


def archive_mirror(frame):
    return mirrored_grid(np.asarray(frame["pressure_grid_N"]))


def measure(a,b):
    ga,gb=a["state"],b["state"]
    dv=np.asarray(b["pressure_grid_N"])-a["pressure_grid_N"]
    q0,q1=np.asarray(ga["motor_angles_deg"]),np.asarray(gb["motor_angles_deg"])
    return dict(s0=a["s"],s1=b["s"],cell_change_N=float(abs(dv).max()),
            cell_total_L1_N=float(abs(dv).sum()),cell_normal_L1_N=float(abs(dv[:,2]).sum()),
            foot_reaction_delta_N=np.asarray(b["foot_load_N"])-a["foot_load_N"],
            motor_delta_deg=(q1-q0+180.)%360.-180.,
            motor_delta_Nm=np.asarray(b["torques_Nm"])-a["torques_Nm"],
            ankle_delta_deg=np.asarray(gb["angles_deg"])-ga["angles_deg"],
            sole_position_delta_mm=1000.*(np.asarray(gb["stance_reference_m"])-ga["stance_reference_m"]),
            change_loaded_cells=int(np.sum((np.asarray(a["pressure_grid_N"])[:,2]>1.e-8)!=
                (np.asarray(b["pressure_grid_N"])[:,2]>1.e-8))))


def branch_ok(a,b):
    diff=measure(a,b)
    ga,gb=a["state"],b["state"]
    leg=np.asarray(gb["centers_C_D_P_E_W_A_m"])-ga["centers_C_D_P_E_W_A_m"]
    return (np.max(abs(diff["motor_delta_deg"]))<15. and np.max(abs(leg))<.085
            and np.max(abs(diff["sole_position_delta_mm"][:,:2]))<1.e-6
            and min(b["transmission_sine"])>s.TRANSMISSION_SINE-1e-8
            and min(np.ravel(b["upper_sigma_min"]))>s.UPPER_SVD-1e-8)


def stamp(row,plan,stage,i,f):
    row.update(path_id=plan["id"],side=plan["id"][0],geometry="O7P7",stage=stage,node=i,s=f)
    return row


def fixed_anchors(a,b,side,lift=0.):
    i=1-support(side)
    expected=np.asarray(a["state"]["stance_reference_m"]).copy()
    expected[i,2]+=lift
    return (np.max(abs(np.asarray(b["state"]["stance_reference_m"])-expected))<1.e-9
            and np.max(abs(np.asarray(b["sole_orientation_world"])-a["sole_orientation_world"]))<1.e-9)


def run17(cfg,bundle,side,plan,e0,end,log,seeded=None):
    trace=[stamp(dict(e0,side=side),plan,"B17",0,0.)]
    finish=np.asarray(end["pressure_grid_N"])
    for i,f in enumerate(np.linspace(0.,1.,17)[1:],1):
        prev=trace[-1]
        body=geometry_at(plan,float(f))
        last=np.asarray(prev["pressure_grid_N"])
        # Blend previous pressure plus the known terminal distribution.
        # Keep the two flat grids in world coordinates throughout unloading.
        r=last.copy()
        remain=1./(17-i)
        r=(1.-remain)*r+remain*finish
        if seeded is not None and i in seeded:
            r=np.asarray(seeded[i]["pressure_grid_N"])
        v=validate(log,cfg,bundle,side,body,f"{plan['id']}/B17/{i}",zero=i==16,reference=r)
        stamp(v,plan,"B17",i,float(f))
        if v["accepted"]:
            v["anchors_pass"]=fixed_anchors(trace[0],v,side)
            v["neighbor_pass"]=branch_ok(prev,v)
            if not v["anchors_pass"] or not v["neighbor_pass"]:
                v.update(accepted=False,issue="anchor_or_branch_transition")
        trace.append(v)
        if not v["accepted"]:
            break
    return trace


def summarize(plan,trace):
    prefix=[x for x in trace if x["accepted"]]
    last=prefix[-1]
    return dict(path_id=plan["id"],plan=plan,side=plan["id"][0],last=last["node"],
                E1_pass=last["node"]==16 and last["zero"],
                leftover_N=last["foot_load_N"][1-support(plan["id"][0])][2],
                fail=None if trace[-1]["accepted"] else trace[-1]["issue"],
                failed_pose=None if trace[-1]["accepted"] else trace[-1]["pose"],
                first_fail=None if trace[-1]["accepted"] else trace[-1]["node"])


def gate_b():
    cfg,bundle=setup()
    a=read("A_共同起点与历史四端点回归.json")
    selected={}
    if not a["E0"]["accepted"]:
        dump("B_17节点选定及停点.json",selected)
        return
    log=Budget("B","首轮两侧配对延拓")
    begin=np.asarray(a["E0"]["pose"])
    for side in SIDES:
        end=a["endpoints"][side+"/ground"]
        if not end["accepted"]:
            continue
        choices=[]
        for plan in plans(side,begin,np.asarray(end["pose"])):
            trace=run17(cfg,bundle,side,plan,a["E0"],end,log)
            out=summarize(plan,trace)
            dump(plan["id"]+"_B17试案.json",trace)
            stream("B_试案索引.jsonl",out)
            choices.append(out)
            print("B",side,plan["id"],out["last"],out["leftover_N"],out["fail"],flush=True)
            if out["E1_pass"]:
                break
        selected[side]=max(choices,key=lambda r:(r["last"],-r["leftover_N"]))
    dump("B_17节点初选及停点.json",selected)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("phase",choices=("A","B"))
    args=cli.parse_args()
    with n.free_roll_model():
        (gate_a if args.phase=="A" else gate_b)()

