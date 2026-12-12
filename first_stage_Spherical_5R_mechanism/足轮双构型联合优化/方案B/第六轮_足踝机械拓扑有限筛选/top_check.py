"""Track/mass contrasts, independent 33-point replay, and kinematic interface checks."""
from dataclasses import replace
from top_model import *
from top_fixed import named_states,clearances,shape_at
from top_path import verify_positions
from scipy.spatial.transform import Rotation


def solve_mass():
    ledger=Ledger("mass","同参数质量")
    fixed=n.read_json(HERE/"六概念固定筛选.json")
    picked=n.read_json(HERE/"筛选分数与连续试案.json")["selected_for_investigation"]
    result=[]
    with free_roll_model():
        law,neutral=d.setup()
        for datum in fixed:
            v=BYNAME[datum["name"]]
            p=np.asarray(datum["mechanical_parameters"]); home=np.asarray(datum["distance_reference_m"])
            for case in CASES:
                ds,sc,feet,frames=named_states(case,v,law,neutral)
                for total,kind in [(15.,"body_only"),*[(f,k) for f in (14.,13.,12.)
                              for k in ("body_only","uniform") if v.name in picked]]:
                    for event in ("level","unload_16"):
                        st=frames[event]
                        label=f"{v.name}/{case}/{total}/{kind}/{event}"
                        if st is None or n.strict_geometry(st):continue
                        target=[(0,0,5.),(1,0,5.)] if event=="level" else []
                        sys,_,_=pressure_system(st,ds,v,law,("E","E"),target,total,kind)
                        if sys is None: continue
                        f,_=analyze(st,ds,v,p,home,ledger,label,law,targets=target,total=total,method=kind,
                                    objective=sys["force"][0,0,2] if event!="level" else None)
                        chassis0=n.mass_config(st,kind,total)[2]
                        allowance=2*sum(v.part_masses_kg)
                        chassis=(chassis0-allowance)-(15-total) if kind=="body_only" else (chassis0-allowance)*total/15.
                        result.append(dict(hardware=v.name,case=case,event=event,
                            mass_kg=total,method=kind,remaining_chassis_kg=chassis,
                            source_of_reduction="body CG point-mass engineering allowance" if kind=="body_only"
                            else "uniform mathematical scaling of full 15 kg assembly",
                            left_foot_N=f.get("forces_N",[[[None]*3]])[0][0][2],
                            evidence="same fixed hardware parameters, no geometry/force law refit",
                            **f))
                if case==CASES[1]:
                    ends=m.flat_endpoints(ds,sc)
                    if ends:
                        end=ends[0][0]; q=end["q"]; pose=np.r_[q[:,:,0].ravel(),.45,0.,0.,0.]
                        st=forward_state(ds,sc,pose,v.topology,law,neutral)
                        targets=[(0,2,10.),(1,2,10.),(0,1,.001),(1,1,.001)]
                        f,_=analyze(st,ds,v,p,home,ledger,f"{v.name}/C022/w_end",law,
                                    mode=("WA","WA"),targets=targets,ideal_stop=True)
                        result.append(dict(hardware=v.name,case=case,event="W_terminal",mass_kg=15.,
                            method="body_only",plate_clearance=[clearances(st,ds,j) for j in range(2)],
                            evidence="isolated horizontal pose, original foot orientation",**f))
    dump("部件质量及轨距对照.json",result)
    table("部件质量及轨距对照.csv",result)
    print("mass calls",ledger.count,flush=True)


def verify():
    ledger=Ledger("verify","独立加密")
    fixed=n.read_json(HERE/"六概念固定筛选.json")
    path=n.read_json(HERE/"卸载阶段验收.json")
    result=[]
    with free_roll_model():
        law,neutral=d.setup()
        for name in dict.fromkeys(q["hardware"] for q in path):
            best=max((r for r in path if r["hardware"]==name),key=lambda r:(r["joined_count"],r["zero_pass"],
                       -(r.get("joined_L_terminal_N") if r.get("joined_L_terminal_N") is not None else 1e6)))
            info=next(x for x in fixed if x["name"]==name)
            npass=best["joined_count"]
            if npass<2:
                result.append(dict(hardware=name,coarse_prefix=npass,actual_dense_horizon=1,
                            scope="no multi-node prefix to refine",zero_pass=False))
                continue
            src=best["frames"][:npass]
            previous=np.array([x["pose"] for x in src]);t=np.array([x["t"] for x in src])
            times=np.linspace(t[0],t[-1],2*npass-1)
            positions=np.array([np.interp(times,t,previous[:,i]) for i in range(6)]).T
            x=verify_positions(positions,times,CASES[0],info,ledger,"dense",law,neutral)
            result.append(dict(x,coarse_label=best["label"],coarse_prefix=npass,actual_dense_horizon=len(times),
                               full_33=len(times)==33))
    dump("独立加密卸载验收.json",result)
    print("verify calls",ledger.count,[(r["hardware"],r.get("joined_count"),r["actual_dense_horizon"]) for r in result],flush=True)


def axis_geometry():
    g=[]; checks=[]
    with free_roll_model():
        law,neutral=d.setup()
        for case in CASES:
            for v in VERSIONS:
                ds,sc,feet,sts=named_states(case,v,law,neutral)
                for label,st in sts.items():
                    if st is None:continue
                    M=st["st"]
                    q=M["q"]
                    for j in range(2):
                        base=dict(hardware=v.name,case=case,event=label,leg="LR"[j],group_angles=st["theta_phi"],
                                  ankle_angles_deg=np.rad2deg(st["angles"][j]),axis_points_m=st["base"][j],
                                  axis_directions=st["axes"][j],
                                  closed_loop_residual_mm=st["closure_m"]*1000,
                                  local_foot_dof=2,locked_yaw=True,
                                  lowest_ground_gap_mm=st["pressure_lowest_m"][j]*1000,
                                  interface_evidence="joint centers and analytical local mounting coordinates, actual seat and bracket undefined")
                        if v.basis=="CPE":
                            g.append(dict(base,anchor_local_coordinates_m=[-.04,0,0],
                                terminal_local_coordinates_m=[-.026,0,.018],
                                force_path="local torsional springs between shoe and CPE",
                                reference_loop_closure_eq=0,independent_position_constraints=0))
                            continue
                        arm=anchor_geom(st,v,j)
                        station_M=arm["A"]-M["hip"][j]
                        alpha=arm["unit"]
                        FJ=arm["reference_rate_per_q"]
                        derivative=[]
                        for k in range(4):
                            p=q.copy();pp=q.copy()
                            p[j,k//2,k%2]+=1e-6;pp[j,k//2,k%2]-=1e-6
                            v1=m.world_state(ds,sc,p,M["hip"].mean(0),M["gg"]["world_R"][0])
                            v2=m.world_state(ds,sc,pp,M["hip"].mean(0),M["gg"]["world_R"][0])
                            Ls=[]
                            offset=arm["F"]-st["E"][j]
                            for sub in (v1,v2):
                                add=(sub["AA"][j][:,k]*1e-6)*(1. if sub is v1 else -1.)
                                terminal=sub["xyz"][j,3]+Rotation.from_rotvec(add).apply(offset)
                                ref= sub["hip"][j]+v.pivot_fraction*(sub["xyz"][j,0 if v.basis=="OC" else 1]-sub["hip"][j])
                                Ls.append(np.linalg.norm(ref-terminal))
                            derivative.append((Ls[0]-Ls[1])/2.e-6)
                        norm_constraint=np.linalg.norm(arm["unit"])
                        checks.append(dict(hardware=v.name,case=case,event=label,leg="LR"[j],
                                           analytic_m_per_rad=FJ,finite_difference_m_per_rad=derivative,
                                           max_difference_m_per_rad=float(max(abs(FJ-derivative)))))
                        g.append(dict(base,anchor_world_m=arm["A"],terminal_world_m=arm["F"],
                                      anchor_local_radial_m=float(np.linalg.norm(station_M)),anchor_parent=v.basis,
                                      terminal_local_coordinates_m=v.offset,anchor_centerline_without_bracket=True,
                                      rod_length_m=arm["length"],signed_pitch_lever_mm=1000*arm["lever"][1],
                                      signed_roll_lever_mm=1000*arm["lever"][0],
                                      line_action_world=alpha,reference_rate_per_q=FJ,
                                      spherical_end_joints="S-P-S spring line; ideal axial motion plus free internal spin",
                                      position_closure_eq="length − norm(anchor − terminal) = 0",
                                      length_variable_coefficient=1.,position_constraint_rank=1,
                                      resultant_extra_constraints_when_prismatic_free=0,
                                      stop_rank_increment_when_active=1 if v.stop_deg is not None else 0,
                                      velocity_norm=np.linalg.norm(FJ),nonzero_unit_direction=norm_constraint>0.99,
                                      potential_singularity=bool(abs(arm["lever"][1])<.005)))
    table("锚点轴线闭环及自由度.csv",g)
    table("参考端差分独立验证.csv",checks)
    print("interfaces",len(g),"derivative maximum",max(x["max_difference_m_per_rad"] for x in checks),flush=True)


if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument("command", choices=("mass","verify","geometry"))
    globals()[{"mass":"solve_mass","verify":"verify","geometry":"axis_geometry"}[p.parse_args().command]]()