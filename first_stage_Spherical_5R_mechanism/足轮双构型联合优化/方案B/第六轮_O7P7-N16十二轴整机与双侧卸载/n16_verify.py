"""Postprocess matched archival grids, rigid-body gravity checks and D forward solves."""
import numpy as np
from scipy.optimize import OptimizeResult
import n16_run as r
import n16_model as m

def redo_fk(ctx,row,side):
    tag=row["token"]
    sd="L" if side=="C" else side
    st,_,_=r.key_state(ctx,sd,row["frame"],np.array(row["pose"]))
    feet=m.foot_geometry(st,ctx[-1],False)
    rec=[]
    for f in feet:
        g,k,q=f["g"],f["k"],f["q"]
        def Newton():
            ans=m.df.forward_newton(g,k["theta_rad"],q+np.array([.002,-.002]),24)
            return OptimizeResult(x=ans["q_rad"],status=0 if ans["success"] else 1,nit=ans["iterations"],
                                  message=str(ans["residual_m"].tolist()))
        sol,idx=r.call("D",side,tag+"_"+g["side"]+"_偏初值正解","closed-chain Newton",Newton)
        backward=m.df.inverse(g,sol.x)
        err=np.max(abs(m.df.WRAP(backward["theta_rad"]-k["theta_rad"]))) if not backward["stop"] else None
        rec.append(dict(side=g["side"],call=idx,q_error_rad=np.max(abs(sol.x-q)),motor_error_rad=err,
                        passed=bool(sol.status==0 and err is not None and err<=1e-5 and np.max(abs(sol.x-q))<=1e-5)))
    return rec

def exact_archive(files,ctx):
    from n16_stages import result
    bank=m.read(files[32])
    mats=np.load(files[31],allow_pickle=False)
    Cbank=m.read(files[13])
    C_mats=np.load(files[12],allow_pickle=False)
    control=m.read(r.OUT/"A0_两层原始回归与新质量固定格力诊断.json")["archived_N16"]
    bundle=[]
    for sd in "LR":
        for i in (0,1,16,32,48,63,64):
            ix=f"{i:03d}_{sd}_"+("A_replay" if i in (0,64) else "IPM")
            rows=m.read(r.OUT/f"B_{sd}_覆盖与相邻格力.json")
            witness=next((z for z in rows if z["index"]==i and z["passed"]),None)
            if witness is None:continue
            w=result(witness["key"])
            if np.max(abs(np.asarray(w["offset"])))>1e-10:
                bundle.append(dict(frame=i,direction=sd,source=ix,new_pose=w["pose"],old_pose=w["anchor"],
                                   status="姿态不同，不能用旧格力和新格力直接分列"))
                continue
            p,issue,_,_,_=r.problem(ctx,sd,i,space=False)
            ids=mats[ix+"_grid_global_0based"]
            xyz=mats[ix+"_points_world_m"]
            ordered=np.argsort(ids)
            g0=mats[ix+"_force_world_N"][ordered]
            # The compared archives must use the physical foot ordering and the actual cell centroids.
            position_error=np.max(abs(xyz[ordered]-p["xyz"]))
            if position_error>1e-7:
                bundle.append(dict(frame=i,direction=sd,source=ix,status="归档实际格位与模型超差",position_error_m=position_error))
                continue
            f0=np.r_[g0.ravel(),0.]
            f1=np.r_[np.asarray(w["metrics"]["slot_contact_force"]).ravel(),0.]
            def expand(f,grav):
                return -grav-p["matrix"]@f
            t0,tF,t1=expand(f0,p["gravity0"]),expand(f0,p["gravity1"]),expand(f1,p["gravity1"])
            legacy_N16=[z for z in control if z["force_key"]==ix]
            torque_ref_diff=None
            if len(legacy_N16)==2:
                legacy_N16.sort(key=lambda z:z["side"])
                torque_ref_diff=np.max(abs(t0[8:]-np.r_[legacy_N16[0]["torque"],legacy_N16[1]["torque"]]))
            mask=np.asarray(p["cell"])>=0
            static=m.evaluate(p,f0)
            row=dict(frame=i,direction=sd,source=ix,source_frame=bank[ix]["frame_id"],pass_key=w["token"],
                 old_mass_old_contact=t0,new_mass_old_contact=tF,new_mass_new_contact=t1,
                 delta_gravity=p["gravity0"]-p["gravity1"],delta_reallocation=-p["matrix"]@(f1-f0),
                 attribution_res=(tF-t0)+(t1-tF)-(t1-t0),position_error_m=position_error,
                 archive_N16_axis_difference_Nm=torque_ref_diff,
                 no_virtual_reaction=float(np.max(abs(static["floating"]))),
                 old_contact_floating=static["floating"],axis_names=m.NAMES)
            if i==63:
                alternative=f"063_{sd}_CI"
                maxcop=f"063_{sd}_CD"
                row["alternative_replays"]={}
                for key in (alternative,maxcop):
                    gg=C_mats[key+"_force_world_N"][np.argsort(C_mats[key+"_grid_global_0based"])]
                    fr=np.r_[gg.ravel(),0.]
                    row["alternative_replays"][key]=dict(source_frame=Cbank[key]["frame_id"],old_grid_only=True,
                         previous_mass_same_grid=expand(fr,p["gravity0"]),new_mass_same_grid=expand(fr,p["gravity1"]),
                         weak_N=np.sum(gg[(1-int(sd=="R"))*720:(2-int(sd=="R"))*720,2]))
            bundle.append(row)
    m.save("逐键同姿重力与格力归因.json",bundle)

def virtual_mass(ctx,pose,sd,i):
    st,_,_=r.key_state(ctx,sd,i,pose)
    feet=m.foot_geometry(st,ctx[-1],False)
    m.mass_book(st,ctx,feet)
    grav=[]
    step=1.e-6
    for i,fc in enumerate(feet):
        q,g,R,E=(fc[k] for k in ("q","g","R","E"))
        groups=fc["new_parts"]
        def rotated(shift):
            v=[]
            for part in groups:
                host=part["host"]
                p=part["local"]
                if host=="S":
                    p=m.df.ry(-shift[0])@(m.df.Z+
                       m.df.rx(-(1-2*i)*(shift[1]-q[1]))@(m.df.ry(q[0])@p-m.df.Z))
                elif host=="I":
                    p=m.df.ry(q[0]-shift[0])@p
                elif host in ("长杆","曲柄"):
                    z=m.df.inverse(g,shift)
                    ix=int(part["name"][-1])-1
                    p=(z["c_m"][ix]+(z["p_m"][ix] if host=="长杆" else g["o"][ix]))/2.
                v.append(part["m"]*m.G*(E+R@p)[2])
            return sum(v)
        expected=sum(p["D"].T@(p["m"]*(R.T@[0.,0.,-m.G])) for p in groups)
        num=-np.array([(rotated(q+step*d)-rotated(q-step*d))/(2*step) for d in np.eye(2)])
        grav.append(dict(physical=g["side"],step_rad=step,analytic_Nm=expected,energy_derivative_Nm=num,
                         error_Nm=np.max(abs(num-expected)),
                         total_weight_N=sum(e["m"]*m.G for e in groups)))
    return grav
