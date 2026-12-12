"""450 mm wheel-supported endpoints and geometric stow/ground proxies."""
from center_core import *
from center_replay import geometry_checks
from center_select import best_cases,data
sys.path.insert(0,str(s.top.HERE))
from top_fixed import shape_at,clearances
from top_space import shares
from scipy.spatial.transform import Rotation


def flat_geometry_roots(des,sc,law,nt):
    direction=np.array([des.caster_offset[0]-des.wheel_ratio*des.lengths[2],des.caster_offset[1]])
    scale=np.linalg.norm(direction)
    target=(des.aux_radius-des.radius)/scale
    if abs(target)>1.:return []
    arg=np.arcsin(target);phase=np.arctan2(direction[1],direction[0])
    sol=[]
    for k,angle in enumerate((arg-phase,np.pi-arg-phase)):
        ce=np.array([np.cos(angle),np.sin(angle)])*des.lengths[2]
        cz=des.radius-.450-des.wheel_ratio*ce[1]
        if abs(cz)>=des.lengths[0]:continue
        c=np.array([-np.sqrt(des.lengths[0]**2-cz**2),cz])
        p=c+des.row[4]*ce
        dpoint,legal=m.intersect_from_origin(p,des.lengths[1],des.lengths[3],m.SIDES[1])
        if not legal:continue
        phases=np.deg2rad([m.planar.azimuth(c),m.planar.azimuth(dpoint)])
        q=m.m.orientations(np.tile(phases,(2,1)))
        xyz=m.m.leg_geometry(des,q)[0][0]
        if np.max(abs(xyz[3,[0,2]]-(c+ce)))>s.TOL:continue
        st=n.archived_fixed_axes(des,sc,q,np.array([0.,0.,.45]),np.eye(3),0.,d.STANCE,s.TOP,law,nt)
        if st is None:continue
        st["design"]=des
        sol.append(dict(root=f"wheel_root_{k}",s=st,forward_q_rad=q,phase_min=phases))
    return sol


def reconstruct_state(st,des,angle=None):
    cur=st
    if angle is not None:
        for side in range(2):
            cur=shape_at(cur,np.deg2rad([0.,angle,0.]),side)
    return centered_state(cur,des)


def geometric_proxy(st,des):
    legs=shares(st,s.top.BYNAME["A_CPE"],des)
    q=list(legs)
    exact=geometry_checks(st,des)
    tyre=[clearances(st,des,i) for i in range(2)]
    wheel_dp=m.geo.audit3.distance_components(des,np.asarray(st["st"]["q"])[None])
    names=m.geo.audit3.PROJECTED_3D
    return dict(sole_mm=[x["sole_gap_mm"] for x in tyre],
                sole_wheel_each=[x["plate_W_A_sample_mm"] for x in tyre],
                sole_wheel_lower_each=[x["guaranteed_proxy_lower_mm"] for x in tyre],
                min_sole_proxy_mm=float(min(np.min(x["plate_W_A_sample_mm"]) for x in tyre)),
                signed_proxy_bounds=legs,legacy_2d_proxies_mm={name:float(1000.*np.min(wheel_dp[...,i])) for i,name in enumerate(names)},
                closure=exact,
                worst_named_proxy=min(q,key=lambda z:z["sample_signed_mm"]) if q else None,
                categorization="sampled capsules (7 mm rod radius) and finite-width ideal wheel cylinders; conditional no native C021 construction")


def case_load(l,key,st,des,law,cap=CAP,basis="highs-ipm"):
    angle_margin=50.-float(abs(st["motor_deg"]).max())
    theta_margin=10.-float(abs(st["theta_deg"]-90.).max())
    w,a=m.wheel_contacts(st["st"],des)
    wheel_z=np.asarray([[min(w[i][:,2]),min(a[i][:,2])] for i in (0,1)])
    gap=max(abs(wheel_z).ravel())
    dat=dict(angle_deg=angle_margin,theta_deg=theta_margin,wheel_gap_mm=1000.*wheel_z,
             roll_deg=30.-float(np.rad2deg(abs(st["angles"][:,0])).max()),
             yaw_left_deg=np.rad2deg(st["angles"][:,2]),geom=n.frame_data(st),
             signed_wheel_contacts=dict(W=w,A=a),reference_capacity_Nm=cap)
    if gap>s.TOL:return dict(dat,status="wheel_contact_mismatch",accepted=False)
    if angle_margin< -1e-6 or theta_margin< -1e-6 or dat["roll_deg"]< -1e-6:
        return dict(dat,status="joint_window",accepted=False)
    yaw=np.max(abs(np.rad2deg(st["angles"][:,2])))
    if yaw>.050001 or np.max(abs(np.rad2deg(st["angles"][:,1])))>110.:
        return dict(dat,status="ankle_proxy_range",accepted=False)
    sys=n.build(st,des,("WA","WA"),law,reference="local_CPE",mass=15.,method="body_only",cap=cap,
                targets=[(0,2,10.),(1,2,10.),(0,1,.001),(1,1,.001)])
    if sys is None:return dict(dat,status="pressure_geometry",accepted=False)
    res=l.lp(key,sys,method=basis)
    if not res.success:return dict(dat,status=int(res.status),accepted=False,message=res.message)
    met=n.metrics(sys,res)
    force=np.asarray(met["forces_N"]); drive=[]
    tire_points=[]
    for i,(side,g,band,point,_) in enumerate(sys["points"]):
        if g!=1:continue
        f=res.x[3*i:3*i+3]
        axle=st["st"]["gg"]["norm"][0][side]
        drive.append([side,float(axle@np.cross(point-st["st"]["xyz"][side,4],f))])
        tire_points.append(dict(side=side,point_m=point,F_N=f))
    drive_sum=[sum(y for x,y in drive if x==i) for i in (0,1)]
    ok=met["force_error_N"]<=1e-5 and met["moment_error_Nm"]<=1e-6 and min(force[:,2,2])>=10.-1e-7 and (
        max(abs(force[:,2,:2]).ravel())<1e-7 and max(abs(np.asarray(drive_sum)))<=4.+1e-7 and
        met["constraint_max_violation"]<=1e-7 and met["peak_Nm"]<=cap+1.e-7)
    return dict(dat,**met,accepted=bool(ok), W_drive_out_Nm=drive_sum,W_contacts_with_forces=tire_points,
                foot_vehicle_force_N=force[:,0],aux_force_per_side_N=force[:,2],
                local_ideal_ankle_held_torque_Nm=met["physical_torque_on_foot_Nm"])


def run():
    variants=best_cases(data())
    choice=read("C_D代表几何登记.json")["variants"]
    ledger=Ledger("compat","水平450毫米四轮")
    summary=[]
    with n.free_roll_model():
        for cfg in choice:
            ds,sc,feet,law,nt=case_setup(variants[cfg]["config"])
            roots=flat_geometry_roots(ds,sc,law,nt)
            if not roots:
                emit("D轮式兼容逐案.jsonl",dict(id=cfg,stage="no_wheel_pair_root",status="geometry"))
                continue
            for root in roots:
                st=root["s"]
                g={"wheel_root":root["root"],"q_phi_theta_rad":root["forward_q_rad"]}
                # Pick the best clearance-balanced park on a uniform 2 deg grid.
                # This is an ideal held foot angle only, without a stop force model.
                choices=[]
                for pitch in np.arange(-100.,101.,2.):
                    v=reconstruct_state(st,ds,pitch)
                    terrain=np.min(v["pressure_lowest_m"])*1000.
                    gaps=np.asarray([clearances(v,ds,i)["plate_W_A_sample_mm"] for i in (0,1)])
                    choices.append((min(terrain,gaps.min()),terrain,gaps.min(),pitch))
                chosen=max(choices,key=lambda p:(p[0],p[1]))
                terrain_choice=max(choices,key=lambda p:(p[1],p[2]))
                emit("D收纳角度代理网格.jsonl",dict(id=cfg,**g,columns=["joint_score_mm","ground_mm","wheel_proxy_mm","pitch_deg"],
                     evaluated=choices,criterion="deterministic unoptimized sample; pressure not included in rank"))
                for kind,pitch in (("horizontal_plate",None),("joint_proxy_park",chosen[3]),
                                   ("maximum_ground_only",terrain_choice[3])):
                    v=reconstruct_state(st,ds,pitch)
                    proxy=geometric_proxy(v,ds)
                    f=case_load(ledger,f"{cfg}/{root['root']}/{kind}",v,ds,law)
                    sep=min(proxy["sole_mm"]); proxy_ok=proxy["min_sole_proxy_mm"]>=0. and min(np.ravel(proxy["sole_wheel_lower_each"]))>=0.
                    valid=f["accepted"] and sep>=-0.05 and proxy_ok
                    emit("D轮式兼容逐案.jsonl",dict(id=cfg,**g,mode=kind,park_intrinsic_pitch_deg=pitch,
                        pose=v["body"],support=f,status=f["status"],proxy=proxy,ground_minimum_mm=sep,
                        grade=39 if valid and sep>=39 else 20 if valid and sep>=20 else 0,
                        equilibrium_450=f["accepted"], mathematically_no_floor_penetration=sep>=-.05,
                        wheel_plate_proxy_positive=proxy_ok,
                        evidence="ideal fixed posture, computed plate envelope, no native geometry or transition"))
                    if f["accepted"]:
                        independent=case_load(ledger,f"{cfg}/{root['root']}/{kind}/independent",v,ds,law,basis="highs-ds")
                        emit("D轮式独立复核.jsonl",dict(id=cfg,**g,mode=kind,result=independent))
                    print(cfg,root["root"],kind,f["status"],round(sep,4),proxy["min_sole_proxy_mm"],flush=True)
    print("Wheel calls",ledger.count)


if __name__=="__main__":run()



