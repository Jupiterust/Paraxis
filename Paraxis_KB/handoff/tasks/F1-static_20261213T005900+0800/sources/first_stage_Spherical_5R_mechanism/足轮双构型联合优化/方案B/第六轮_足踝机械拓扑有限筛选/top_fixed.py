"""Fixed pose calibration, finite stress screening, and free-return analysis."""
import argparse

from scipy.optimize import minimize
from top_model import *


def get_path(case,v,laws,neutral):
    data=n.select_archive()[case,v.topology]
    raw=np.asarray([r["body_pose"] for r in data[1]])
    # The approved E0 is horizontal. Remove the archived initial pitch for
    # the first nodes continuously, preserving the target and anchored feet.
    u=np.linspace(0.,1.,17)
    path=raw-(1.-u[:,None])**2*(raw[0]-np.r_[np.zeros(5),.8])
    return path


def shape_at(st,angles,j):
    v=st["st"]
    leg=n.chart_of(st)["rot"][j]
    orient=leg@m.ankle.REST[j].T@Rotation.from_euler("XYZ",angles).inv().as_matrix()
    start=np.vstack((st["angles"]))
    start[j]=angles
    ax,bases,delta=m.ankle.axes_and_offset(start,m.ankle.OPTIONS[4])
    p=v["xyz"][j,3]-orient@delta[j]
    new=dict(st)
    for tag in ("orientation","stance","axes","base","angles","pressure_lowest_m"):
        new[tag]=st[tag].copy()
    oldcg=st["stance"][j]+st["orientation"][j]@n.FOOT_CG
    new["orientation"][j]=orient
    new["stance"][j]=p
    new["angles"][j]=angles
    new["axes"][j]=ax[j]@orient.T
    new["base"][j]=p+bases[j]@orient.T
    new["pressure_lowest_m"][j]=float((d.CORNERS@orient.T+p)[:,2].min())
    body=dict(v)
    body["cg"]=v["cg"]+(.18/15.)*(p+orient@n.FOOT_CG-oldcg)
    new["st"]=body
    return new


def clearances(st,design,j):
    p=st["stance"][j]; R=st["orientation"][j]
    axis=st["st"]["gg"]["norm"][0][j]
    # Sample the whole 8 mm solid. The Euclidean signed distance field
    # is 1-Lipschitz. A grid covering radius bounds a missed minimum.
    coords=np.stack(np.meshgrid(np.linspace(-.15,.03,37),np.linspace(-.05,.05,21),
                                np.linspace(-.05,-.042,3),indexing="ij"),axis=-1).reshape(-1,3)
    xyz=p+coords@R.T
    distances=[]
    for k,r,hw in ((4,design.radius,.014),(5,design.aux_radius,.020)):
        v=xyz-st["st"]["xyz"][j,k]
        z=v@axis
        radial=np.linalg.norm(v-z[:,None]*axis,axis=1)-r
        ends=abs(z)-hw
        S=np.stack((radial,ends),axis=-1)
        sdf=np.linalg.norm(np.maximum(S,0.),axis=1)+np.minimum(np.max(S,axis=1),0.)
        distances.append(float(sdf.min()))
    cover=np.linalg.norm([.0025,.0025,.002])
    return dict(plate_W_A_sample_mm=1000*np.asarray(distances),
                guaranteed_proxy_lower_mm=1000*(np.asarray(distances)-cover),
                sole_gap_mm=float(st["pressure_lowest_m"][j]*1000.),
                evidence="rigid 180x100x8 plate and full cylinders, caster full-cylinder bound; brackets and sweep not certified")


def air_equilibrium(st,design,v,param,lhome,j,budget,label,total=15.,method="body_only"):
    angles=st["angles"][j]
    yaw=angles[2]
    f=total/15. if method=="uniform" else 1.
    a_min=np.deg2rad(v.stop_deg) if v.stop_deg is not None else np.deg2rad(-110.)
    bounds=[(-np.pi/6,np.pi/6),(a_min,np.deg2rad(110.))]
    def read(x):
        w=shape_at(st,[*x,yaw],j)
        q,up,parts=element_metrics(w,v,param,lhome)
        at=w["stance"][j]+w["orientation"][j]@n.FOOT_CG
        b=bracket_point(w,v)[j]
        energy=parts[j]["energy_J_relative"]+9.81*f*(.18*at[2]+v.part_masses_kg[1]*b[2])
        force=[0.,0.,-9.81*f]
        grav=(n.gravity_axis(w,.18*f)[j]+np.einsum("ij,ij->i",w["axes"][j],np.cross(b-w["base"][j],
                                                              np.array(force)*v.part_masses_kg[1])))
        return w,energy,grav,q[j],parts[j],up[j*4:j*4+4]
    initial=np.clip(angles[:2],np.array(bounds)[:,0],np.array(bounds)[:,1])
    first=budget.run("bounded equilibrium energy",label,minimize,lambda x:read(x)[1],initial,
                     method="L-BFGS-B",bounds=bounds,options=dict(maxiter=55,ftol=1.e-12))
    w,energy,grav,Q,parts,up=read(first.x)
    e=np.eye(2)*1.e-4
    H=np.asarray([[(read(first.x+a+b)[1]-read(first.x+a-b)[1]-read(first.x-a+b)[1]+read(first.x-a-b)[1])/(4.e-8)
                  for b in e] for a in e])
    at_stop=v.stop_deg is not None and first.x[1]<a_min+1.e-6
    resid=grav+Q
    stop=(-resid[1]) if at_stop else None
    free_indices=[0] if at_stop else [0,1]
    acceptable=first.success and max(abs(resid[free_indices]))<=.020 and (not at_stop or stop<=.020)
    eig=np.linalg.eigvalsh(H[np.ix_(free_indices,free_indices)])
    mech=clearances(w,design,j)
    return dict(status=int(first.status),angles_deg=np.rad2deg(w["angles"][j]),mechanism_on_shoe_Nm=Q,
                gravity_on_shoe_Nm=grav,free_axis_balance_Nm=resid,required_yaw_lock_Nm=-resid[2],
                stop_active=at_stop,stop_reaction_on_shoe_Nm=stop,
                energy_relative_J=float(energy),local_hessian_eig=eig,balanced=bool(acceptable),
                stable_small_perturbations=bool(acceptable and eig.min()>0),parts=parts,
                motor_remote_reference_Nm=up,**mech)


def named_states(case,v,laws,neutral):
    ds,sc,feet=cam_case(case)
    path=get_path(case,v,laws,neutral)
    states={"level":home_for(case,v,laws,neutral)}
    for k in SAMPLE_FRAMES[1:]:
        states[f"unload_{k}"]=n.pose_state(ds,sc,feet,path[k],v.topology,laws,neutral)
    if case==CASES[0]:
        for r in n.readl(PRIOR/"抬脚摆动再落脚代表姿态.jsonl"):
            if r["topology"]!=v.topology or "body_pose" not in r:continue
            target=np.asarray(r["stance_reference_m"])
            states[r["tag"]]=n.pose_state(ds,sc,target,r["body_pose"],v.topology,laws,neutral)
        for r in n.readl(PRIOR/"切换候选逐事件.jsonl"):
            if (r["case"],r["topology"])==(case,v.topology) and r["event"] in ("A_zero","A_5N","W_terminal"):
                states[r["event"]]=forward_state(ds,sc,np.array(r["geometry"]["constructed_pose_parameters"]),v.topology,laws,neutral)
    return ds,sc,feet,states


def directions(s):
    Q=s["qF"]
    I=np.eye(6)
    ids=(0,1,3,4)
    return [("min_effort",s["obj"]),
            *[("moment_"+str(i)+("_max" if sign<0 else "_min"),sign*Q[i]) for i in ids for sign in (-1,1)],
            ("left_load_min",s["force"][0,0,2]),
            ("pitch_diff",Q[1]-Q[4])]


def calibrate(states,ds,v,lhome,laws,ledger):
    grouped=[]
    for stage in FIT_FRAME_NAMES:
        st=states[stage]
        if st is None or n.strict_geometry(st):
            continue
        targets=[(0,0,5.),(1,0,5.)] if stage=="level" else []
        s,staged,_=pressure_system(st,ds,v,laws,("E","E"),targets,cap=30.47)
        if s is None:continue
        vertices=[]
        for tag,obj in directions(s):
            fit=ledger.lp(f"{v.name}/{stage}/{tag}",s,obj)
            if fit.success:
                F=np.asarray(n.metrics(s,fit)["forces_N"])
                torque=-(s["motor"]@fit.x+s["gravity"])
                transfer=s["q"]+s["qF"]@fit.x
                vertices.append(dict(label=tag,net=torque,ankle=transfer,forces=F))
        if vertices:
            T,R,_=spring_map(staged,v,lhome)
            grouped.append(dict(stage=stage,vertices=vertices,T=T,R=R))
    widths=[len(q["vertices"]) for q in grouped]
    assert widths and grouped[0]["stage"]=="level"
    cum=np.r_[0,np.cumsum(widths)]
    ext=len(grouped)
    L=int(cum[-1])+8+ext
    bias=np.zeros(L)
    eq=[]; b=[]; ub=[]; u=[]
    for i,data in enumerate(grouped):
        local=data["vertices"]
        coeff=np.array([r["net"] for r in local])
        external=np.array([r["ankle"] for r in local])
        row=np.zeros(L)
        row[cum[i]:cum[i+1]]=1.
        eq.append(row); b.append(1.)
        slack=int(cum[-1])+8+i
        bias[slack]=35. if data["stage"]=="level" else 1.
        for a in (0,1,3,4):
            for sign in (1.,-1.):
                t=np.zeros(L)
                t[cum[i]:cum[i+1]]=sign*external[:,a]
                t[cum[-1]:cum[-1]+8]=sign*data["T"][a]
                t[slack]=-1.
                ub.append(t);u.append(.020)
        for a in range(8):
            for sign in (1.,-1.):
                t=np.zeros(L)
                t[cum[i]:cum[i+1]]=sign*coeff[:,a]
                t[cum[-1]:cum[-1]+8]=-sign*data["R"][a]
                t[slack]=-1.
                ub.append(t);u.append(CAP)
        if data["stage"]=="unload_16":
            # Encourage, but do not assert, small remaining left-foot load.
            bias[cum[i]:cum[i+1]]=.004*np.array([q["forces"][0,0,2] for q in local])
    # A common nonnegative stiffness across sides. Preload can be set on each
    # side by a mechanical adjustment and remains fixed for all later tests.
    for column in (1,3):
        row=np.zeros(L); row[cum[-1]+column]=1.;row[cum[-1]+4+column]=-1.
        eq.append(row); b.append(0.)
        bias[cum[-1]+column]=1e-6
    bounds=[(0.,1.)]*int(cum[-1])+parameter_bounds(v)*2+[(0.,None)]*ext
    book=dict(obj=bias,eq=sparse.csr_matrix(eq),b=b,ub=sparse.csr_matrix(ub),u=u,bounds=bounds)
    result=ledger.lp(f"{v.name}/fit_fixed_hardware",book)
    if not result.success:raise RuntimeError(result.message)
    k=result.x[cum[-1]:cum[-1]+8]
    fit=[dict(stage=q["stage"],slack_Nm=float(result.x[cum[-1]+8+i]),vertices=len(q["vertices"]),
              weights=result.x[cum[i]:cum[i+1]]) for i,q in enumerate(grouped)]
    return k,fit


def fixed_wheel_states(ds,v,states,param,lhome,ledger,laws):
    mapping={"A_zero":(("EWA","E"),[(0,2,0.)]),"A_5N":(("WA","E"),[(0,2,5.)]),
             "W_terminal":(("WA","WA"),[(0,2,10.),(1,2,10.),(0,1,.001),(1,1,.001)])}
    rows=[]
    for event,(mode,tgt) in mapping.items():
        if states.get(event) is None:continue
        st=states[event]
        trial,_=analyze(st,ds,v,param,lhome,ledger,f"{v.name}/{event}/fixed",laws,mode=mode,targets=tgt)
        rows.append(dict(event=event,evidence="snapshot ankle orientation from previous phase; contact sequence not connected",**trial))
    return rows


def fixed():
    budget=Ledger("fixed","六概念")
    approvals=[]
    with free_roll_model():
        laws,neutral=d.setup()
        for v in VERSIONS:
            ds,sc,feet,states=named_states(CASES[0],v,laws,neutral)
            length=anchors_at_home(CASES[0],v,laws,neutral)
            p,fit=calibrate(states,ds,v,length,laws,budget)
            evaluated=[]
            for stage in FIT_FRAME_NAMES:
                st=states[stage]
                if st is None or n.strict_geometry(st):
                    evaluated.append(dict(stage=stage,status="geometry",details=n.strict_geometry(st)))
                    continue
                targets=[(0,0,5.),(1,0,5.)] if stage=="level" else []
                shot,_=analyze(st,ds,v,p,length,budget,f"{v.name}/{stage}/exact",laws,targets=targets)
                evaluated.append(dict(stage=stage,**shot))
                if stage=="unload_16":
                    zero,_=analyze(st,ds,v,p,length,budget,f"{v.name}/{stage}/zero",laws,targets=[(0,0,0.)])
                    evaluated.append(dict(stage="E1_exact",**zero))
            air=[]
            for name in ("unload_posture_lift","swing_snapshot","landing_approach"):
                if states.get(name) is not None:
                    air.append(dict(stage=name,**air_equilibrium(states[name],ds,v,p,length,0,budget,f"{v.name}/{name}")))
            w=fixed_wheel_states(ds,v,states,p,length,budget,laws)
            info=dict(name=v.name,model=v.__dict__,axis_order="Roll-first, native 14 mm, yaw locked",
                      mechanical_parameters=p,distance_reference_m=length,fitted_support=fit,
                      fixed_samples=evaluated,air_samples=air,wheel_snapshots=w)
            approvals.append(info)
            append("固定姿态逐概念.jsonl",info)
            print(v.name,"E0",evaluated[0].get("status"),"fit",np.round([c["slack_Nm"] for c in fit],3),
                  "air",[(s["stage"],round(s["sole_gap_mm"],1)) for s in air],flush=True)
    dump("六概念固定筛选.json",approvals)
    print("fixed calls",budget.count,flush=True)


if __name__=="__main__":
    if not (HERE/"执行登记与输入指纹.json").exists():registration()
    fixed()