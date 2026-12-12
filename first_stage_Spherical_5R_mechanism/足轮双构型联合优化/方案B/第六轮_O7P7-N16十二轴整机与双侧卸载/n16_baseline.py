"""Two signed archival regressions before any new optimization."""
import numpy as np
import n16_model as m
from n16_model import hp,df,cd

IDS=[226,227,230,231,232,233,234,235,236,237,238,239]
def need(condition,key,data=None):
    if not condition:
        raise RuntimeError((key,data))

def peak(z):
    return float(np.max(np.abs(z)))

def original_A(files,ctx):
    _,bd,spec,_,handoff,_=ctx
    table=m.rows(files[19])
    full=m.rows(files[22])
    out=[]
    for side,i in (("L",0),("L",64),("R",64)):
        focus=f"C-{side}-balanced-2/{side}/{i:03d}"
        fpath=hp.OUT/"逐帧见证"/("B_"+focus.replace("/","_")+".json")
        source=m.read(fpath)
        st=hp.u.state(ctx[0],bd,side,source["frozen_body_m_rad"],0.)
        need(hp.u.geom(st,side,0.) is None,focus)
        need(peak(st["motor_deg"]-source["frozen_active_deg"])<1e-6,focus,"angles")
        archived=source["groups"]["slot_mass"]
        grid=np.zeros((1440,3))
        for r in full:
            if r["frame_id"]==focus and r["group"]=="slot_mass":
                j=int(r["physical_leg"]=="R")*720+int(r["cell_id"])
                grid[j]=[float(r[k]) for k in ("force_X_world_N","force_Y_world_N","normal_N")]
        args=dict(side=side,zero=i==64,lift_m=0.,index=i,foot_load_N=archived["foot_ground"])
        mat,ids,hw,*_=hp.pressure_model(st,args,"slot_mass",bd,spec)
        force=np.r_[grid[ids].ravel(),archived["leg_peak_Nm"]]
        actual=hp.direct(st,mat,ids,force,hw,"slot_mass",True)
        expected=next(r for r in table if r["frame_id"]==focus and r["group"]=="slot_mass")
        e=max(peak(archived["leg_net_Nm"]-np.array(actual["leg_net_Nm"])),
              peak(archived["ankle_signed_Nm"]-actual["ankle_signed_Nm"]))
        need(hp.check_res(actual) and e<=1e-6 and abs(actual["leg_peak_Nm"]-float(expected["leg_peak_Nm"]))<=1e-6,
             focus,(e,actual["checks"]))
        out.append(dict(frame=focus,source=str(fpath),version="slot_mass 历史本侧路径",
                        force=grid,leg_tau=actual["leg_net_Nm"],ankle_tau=actual["ankle_signed_Nm"],
                        errors=actual["checks"],max_torque_difference=e))
    st,_=hp.wheel_state(ctx[0],bd,handoff)
    fpath=hp.OUT/"逐帧见证"/"C_O7P7-AA2-JM-v1.0_wheel_0.json"
    case=m.read(fpath)["groups"]["slot_mass"]
    st1,hw=hp.augmented(st,spec)
    mat=hp.n.build(st1,bd[0],("WA","WA"),bd[3],reference="local_CPE",mass=15.,method="body_only",
                   cap=11.16,targets=[(0,2,10.),(1,2,10.),(0,1,.001),(1,1,.001)])
    mat["gravity"]+=hw["extra_power_Jacobian_Nm"]
    n=8*mat["point_count"]
    mat["u"][n:n+16]=np.r_[-mat["gravity"],mat["gravity"]]
    mat["q"]=np.ravel(hp.n.gravity_axis(st1,.18)+hw["extra_ankle_gravity_projection_Nm"])
    mat["qF"]=np.zeros((6,len(mat["obj"])))
    x=np.r_[np.asarray(case["point_forces_N"]).ravel(),case["epigraph_Nm"]]
    z=hp.direct(st,mat,None,x,hw,"slot_mass",False)
    e=peak(case["leg_net_Nm"]-np.array(z["leg_net_Nm"]))
    need(hp.check_res(z,False) and e<=1e-6,"wheel",(e,z["checks"]))
    yw=m.rows(files[20])
    need(any(r["group"]=="slot_mass" for r in yw),"wheel table")
    out.append(dict(frame=hp.WHEEL,source=str(fpath),version="slot_mass 原轮载",
                    force=case["point_forces_N"],leg_tau=z["leg_net_Nm"],ankle_tau=z["ankle_signed_Nm"],
                    errors=z["checks"],max_torque_difference=e))
    return out

def archived_N16(files,ctx):
    table={row["call"]:row for row in m.rows(files[3])}
    ctl={row["call"]:row for row in m.rows(files[4])}
    wr=m.rows(files[5])
    wanted={f"B-explicit-{i:04d}" for i in IDS}
    out=[]
    def v(r,k):
        return np.array(m.json.loads(r[k])) if isinstance(r[k],str) else np.array(r[k])
    with files[28].open(encoding="utf8") as src:
        for line in src:
            arc=m.json.loads(line)
            call=arc["call"]
            if call not in wanted:
                continue
            ref=table[call]
            d=arc["data"]
            k=d["q_rad"]
            g=ctx[-1][ref["side"]]
            axis=g["physical_outward"]
            q=np.array(k)
            load=np.array(d["Q_Nm"])
            fit=df.inverse(g,q,load)
            close=df.independent(g,q,fit["theta_rad"],load)
            act=g["axis_sign"]*close["tau_Nm"]
            act_ref=np.array([float(ref[f"tau{i}_Nm"]) for i in (1,2)])
            torques=peak(act-act_ref)
            angles=peak(g["axis_sign"]*fit["theta_rad"]-v(d,"physical_theta_rad"))
            forces = -close["f_N"][:,None]*fit["n"]
            moments = np.cross(close["c_m"]-g["o"],forces)
            seats=[m.axis_support(g,i,F,M) for i,(F,M) in enumerate(zip(forces,moments))]
            directF=forces.sum(axis=0)
            directM=np.cross(close["c_m"]-g["F"],forces).sum(axis=0)
            errf=max(peak(a["force_res"]) for a in seats)
            errm=max(peak(a["moment_res"]) for a in seats)
            Qm=peak((fit["J"].T@close["tau_Nm"])-load)
            native=g["R_native_to_comp"].T
            source_w={r["reference"]:r for r in wr if r["call"]==call}
            frow=source_w["F"]
            F_ref=np.array([float(frow["F"+k+"_N"]) for k in "xyz"])
            M_ref=np.array([float(frow["M"+k+"_Nm"]) for k in "xyz"])
            ef=peak(native@directF-F_ref)
            em=peak(native@directM-M_ref)
            ne=peak(np.array([np.linalg.norm(a["near"]) for a in seats])-
                    np.array([a["near_combined_N"] for a in d["force_and_mount"]["axes"]]))
            bounds=(torques<=1e-7 and angles<=1e-10 and errf<=1e-8 and errm<=1e-8
                    and ef<=1e-8 and em<=1e-8 and ne<=1e-8 and Qm<=1e-8)
            if call in ctl:
                bounds &= ctl[call]["result"]=="通过"
            need(bounds,call,[torques,angles,ef,em,ne,Qm])
            out.append(dict(call=call,frame=ref["frame"],side=ref["side"],force_key=ref["force_key"],
                 angle_deg=np.rad2deg(g["axis_sign"]*fit["theta_rad"]),torque=act,
                 close=close["length_residual_m"],O_force=forces,O_moment=moments,
                 F_force=directF,F_moment=directM,support=seats,reference=frow,
                 errs=dict(force=errf,moment=errm,F_force=ef,F_moment=em,near=ne,torque=torques,angle=angles,Q=Qm)))
    need(len(out)==len(wanted),"archived T1 coverage",len(out))
    return out

def run(files,ctx):
    old=original_A(files,ctx)
    archive=archived_N16(files,ctx)
    st,_,_=m.state(ctx,"L",0)
    feet=m.foot_geometry(st,ctx[-1],False)
    p=m.prepare(st,ctx,feet,("E","E"),left_eq=73.575)
    gird=old[0]["force"]
    x=np.r_[gird.ravel(),0.]
    check=m.evaluate(p,x)
    oldtau=-p["gravity0"]-p["matrix"]@x
    need(peak(oldtau[:8]-np.array(old[0]["leg_tau"]))<=1e-6,"old leg map",oldtau)
    need(max(check["checks"][k] for k in ("legs","ankle","rodf","rodm","passive","assembly"))<=1e-6,
         "twelve-axis model free body",check["checks"])
    m.save("A0_两层原始回归与新质量固定格力诊断.json",dict(old=old,archived_N16=archive,
            oldE0_in_N16=oldtau,newE0_on_old_grid=check,new_and_old_mass=p["mass"],
            note="旧格力下的新质量诊断允许浮基剩余力矩，不进入正式 E0 验收"))
