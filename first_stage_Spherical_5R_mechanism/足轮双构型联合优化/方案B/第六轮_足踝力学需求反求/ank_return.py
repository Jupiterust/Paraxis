"""Airborne representatives, equal-angle counterfactual, and source-specific CAD lever mapping."""
from ank_common import *
from ank_events import settle


def airborne_side(des,sc,feet,body,z,dx,top,laws,neutral):
    p=np.array(body)
    p[5]+=z
    new=feet.copy()
    new[0]+=[dx,0.,z]
    return pose_state(des,sc,new,p,top,laws,neutral)


def evaluate_air():
    laws,neutral=d.setup()
    cfg=book()[PRIMARY]
    ds,sc,feet=a.from_case(cfg)
    ledger=Ledger("air","抬摆代表")
    ix=Ledger("intersection","站立和无载同角")
    for top in TOPO:
        seq=select_archive()[PRIMARY,top][1]
        e0=pose_state(ds,sc,feet,[0.,0.,0.,0.,0.,.8],top,laws,neutral)
        s0=build(e0,ds,("E","E"),laws,targets=[(0,0,5.),(1,0,5.)])
        # Independent and coupled left-ankle intersections retain the
        # right foot's simultaneous pressure and actor limits.
        free=-np.asarray(gravity_axis(e0,.18))[0]
        wanted=-free
        for nodes in ((0,),(1,),(0,1)):
            H=s0["qF"][list(nodes)]
            base=s0["q"][list(nodes)]
            assembly=epigraph(s0,H,wanted[list(nodes)]-base,ROLL_BAND)
            fit=ix.lp(f"{top}/identical_E0_angle/{nodes}",assembly)
            result=dict(status=int(fit.status))
            if fit.success:
                result["allocation"]=metrics(assembly,fit)
            else:
                K=len(s0["bounds"])
                X=sparse.vstack([s0["ub"],sparse.csr_matrix(np.r_[H,-H])],format="csr")
                gain=np.r_[np.zeros(s0["ub"].shape[0]),-np.ones(2*len(nodes))]
                ext=dict(obj=np.r_[np.zeros(K),1.],ub=sparse.hstack([X,sparse.csr_matrix(gain[:,None])],format="csr"),
                         u=np.r_[s0["u"],wanted[list(nodes)]-base+ROLL_BAND,
                                 -wanted[list(nodes)]+base+ROLL_BAND],
                         eq=sparse.hstack([sparse.csr_matrix(s0["eq"]),sparse.csr_matrix((len(s0["b"]),1))],format="csr"),
                         b=s0["b"],bounds=[*s0["bounds"],(0.,None)])
                f=ix.lp(f"{top}/same_angle_minimax/{nodes}",ext)
                if f.success:
                    result["extra_loss_Nm"]=float(f.x[-1])
                    result["closest_loaded"]=metrics(s0,type("Fit",(),dict(success=True,x=f.x[:-1]))())
            stream("同角承载与悬空必要扳手.jsonl",dict(topology=top,axes=[LABELS[k] for k in nodes],
                   exact_angle_deg=np.rad2deg(e0["angles"][0,:2]),air_required_transfer_Nm=wanted,
                   scope="same ankle angle and leg orientation, unloading counterfactual. Not a validated motion constraint for return.",
                   **result))
        for j,tag in ((0,"unload_posture_lift"),(8,"swing_snapshot"),(16,"landing_approach")):
            body=seq[j]["body_pose"]
            z,dx=(.028,0.) if j==0 else (.085,.025) if j==8 else (.022,.012)
            st=airborne_side(ds,sc,feet,body,z,dx,top,laws,neutral)
            if st is None:
                stream("抬脚摆动再落脚代表姿态.jsonl",dict(topology=top,tag=tag,frame=j,status="closure"))
                continue
            cm=gravity_axis(st,.18)
            fixed=build(st,ds,("","E"),laws)
            status=None
            if fixed is not None:
                f=ledger.lp(f"{top}/{tag}/right_support",fit_legacy(fixed,st,laws))
                status=int(f.status)
            val=settle(st,top,laws,neutral,0,ledger,f"{top}/{tag}")
            stream("抬脚摆动再落脚代表姿态.jsonl",dict(topology=top,tag=tag,frame=j,
                   z_change_mm=1000*z,status="isolated pose",
                   right_support_C2_status=status,geometry_condition=strict_geometry(st),
                   assumed_left_shoe_gravity_axis_Nm=cm[0],**frame_data(st),free_sole=val))
    print("air additional",ledger.count,"same angles",ix.count,flush=True)


def reference_paths():
    a=read_json(CAD/"E5_脚掌轴序与OC_CE安装候选.json")
    out=[]
    keys=set(("213.L","233.R","254.R","255.R","264.R","393.L","393.R"))
    for key,r in a.items():
        if key not in keys:continue
        E=np.asarray(r["pitch_point"]); axis=np.asarray(r["pitch_axis"])
        F=np.asarray(r["candidate_pitch_input_location_mm"])
        for tag,p in (("OC",r["reference_attachment_oc_mm"]),("CE_C",r["reference_attachment_ce_c_mm"]),
                      ("CE_E",r["reference_attachment_ce_e_mm"])):
            source=np.asarray(p)
            line=(source-F)/np.linalg.norm(source-F)
            lever=float(axis@np.cross(F-E,line))
            if abs(lever)<=1e-8:force=None; warning="reference line singular"
            else:force=1000./lever; warning="two-force reference-link assumption"
            out.append(dict(case="N0372",native_key=key,side=r["leg"],reference=tag,
                            point_mm=F,anchor_mm=source,pitch_axis=axis,
                            force_line_unit_world=line,signed_lever_mm=lever,
                            axial_force_N_per_Nm=force,note=warning,
                            return_on_anchor_N_per_Nm=None if force is None else -force*line,
                            evidence="archived geometric pose and hypothetical two-force interface. No C021 anchor or structural capacity assumption."))
    tab("原生参考端力臂与反力映射.csv",out)


if __name__=="__main__":
    with free_roll_model():
        airborne_and_yaw = evaluate_air()
    reference_paths()