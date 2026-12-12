"""Reconstruct the signed endpoint and differentiate its fixed analytic family."""
import math
import numpy as np
from mpmath import iv
from step_a import *
iv.dps=50
UP=np.array([0.,0.,1.])
KEEP=(0,2,3)
WKEY=("WM-L","WA-L","WM-R","WA-R")
DEG=math.pi/180.

def yrot(x):return Rotation.from_rotvec([0.,x,0.])
def rz(v):return np.array([-v[1],v[0]])
def pr(v):return vec(v)[[0,2]]
def rotation_of(p):return Rotation.from_euler("xyz",vec(p)[2:5]*[1,-1,1])
def numerator_ctor(calc,x,cal):
    P=calc["tangent"]["points"]
    out={}
    sz=x["body_start"]
    for i,Q in enumerate(P):
        sig=np.sign(rz(pr(Q["P"])-pr(Q["O"]))@(pr(Q["D"])-pr(Q["O"])))
        a=pr(Q["E"])-pr(Q["C"])
        out[i]=dict(ce=a,D_signed=sig,Y=Q["O"][1],rmain=Q["W"][2],raux=x["start"]["wheel"][2*i+1]["radius"])
    return out

def terms(j,lam,in_,cfg,p,kind=None):
    """Same signed two circle construction at a fixed input.
    A scalar outward evaluation uses intervals only for arithmetic uncertainties
    at that input, not a path box or an additional pose probe.
    """
    if kind is None:
        sqrt,sin,cos=math.sqrt,math.sin,math.cos
        u=lambda v:float(v)
    else:
        sqrt,sin,cos=iv.sqrt,iv.sin,iv.cos
        def u(v):
            z=iv.mpf(float(v))
            return z+iv.mpf([-2e-12,2e-12])
    oc,od,ce,cp,dp,w=(u(cfg[k]) for k in ("OC","OD","CE","CP","DP","w"))
    A,B=(u(q) for q in cfg["aux"])
    xx=u(p[j]["ce"][0]);zz=u(p[j]["ce"][1])
    beta=(.04 if j==0 else 0.)*lam
    if kind:beta=iv.mpf(.04 if j==0 else 0.)*iv.mpf(lam)
    vx=xx*cos(beta)+zz*sin(beta)
    vz=zz*cos(beta)-xx*sin(beta)
    ox=u(in_["body_start"][0])+u(in_["v0"][0])*lam
    oz=u(in_["body_start"][5])+u(in_["v0"][2])*lam
    cz=u(p[j]["rmain"])-oz-w*vz
    cdisc=oc*oc-cz*cz
    cx=-sqrt(cdisc)
    px=cx+cp/ce*vx; pz=cz+cp/ce*vz
    P=sqrt(px*px+pz*pz)
    dpar=(od*od-dp*dp+P*P)/(2*P)
    ddisc=od*od-dpar*dpar
    dt=float(p[j]["D_signed"])*sqrt(ddisc)
    dx=(dpar*px-dt*pz)/P; dz=(dpar*pz+dt*px)/P
    points={"O":(ox,oz),"C":(ox+cx,oz+cz),"D":(ox+dx,oz+dz),"P":(ox+px,oz+pz),
        "E":(ox+cx+vx,oz+cz+vz),"W":(ox+cx+w*vx,oz+cz+w*vz),
        "A":(ox+cx+(A*vx-B*vz)/ce,oz+cz+(A*vz+B*vx)/ce)}
    return dict(points=points,relative_C=(cx,cz),relative_P=(px,pz),ce=(vx,vz),cdisc=cdisc,ddisc=ddisc,
                P_norm=P,dpar=dpar,dtrans=dt)

def closure_oracle(j,in_,k,p,T):
    # Exact derivative of the closed formulas at the archived start.
    vx,vz=T["ce"]
    db=.04 if j==0 else 0.
    q=np.array([vx,vz]); vce=db*np.array([vz,-vx])
    dx,dz=in_["v0"][[0,2]]
    cx,cz=T["relative_C"]
    c_z=-dz-k["w"]*vce[1]
    c_x=-cz*c_z/cx
    cc=np.array([c_x,c_z])
    cp=cc+k["CP"]/k["CE"]*vce
    u=vec(T["relative_P"])/T["P_norm"]
    L=T["P_norm"]; Ld=u@cp
    du=(cp-u*Ld)/L
    da=(1-(k["OD"]**2-k["DP"]**2)/L**2)*Ld/2.
    dt=-T["dpar"]*da/T["dtrans"]
    dd=da*u+T["dpar"]*du+dt*rz(u)+T["dtrans"]*rz(du)
    return dict(C=cc+[dx,dz],D=dd+[dx,dz],E=cc+vce+[dx,dz],
        W=cc+k["w"]*vce+[dx,dz],A=cc+k["aux"][0]*vce/k["CE"]+k["aux"][1]*rz(vce)/k["CE"]+[dx,dz],
        phase=[(-cz*cc[0]+cx*cc[1])/k["OC"]**2,
            (-float(T["points"]["D"][1]-T["points"]["O"][1])*dd[0]+float(T["points"]["D"][0]-T["points"]["O"][0])*dd[1])/k["OD"]**2])

def outward(x):
    return [np.nextafter(float(x.a),-np.inf),np.nextafter(float(x.b),np.inf)]
def hull_delta(est,box):return max(abs(est-b) for b in outward(box))
def wc(h,j):return h[j]["points"]
def compose(j,root,ep):
    return {k:np.array([p[0],ep[j]["Y"],p[1]]) for k,p in root["points"].items()}
def xyzh(r):
    return np.array([[q[k] for k in ("C","D","P","E","W","A")] for q in r])

def construct(r,in_,calc,start,cal,appendix):
    in_["start"]=start
    patches={}
    for f in r.j(appendix[33])["features"]:
        q=f["properties"]
        if q.get("profile")=="HPT_slot32":
            patches[q["physical_leg"]]=np.c_[vec(f["geometry"]["coordinates"][0][:-1])*.001,np.full(8,q["z_contact_mm"]*.001)]
    lam=in_["lambda_target"]
    ep=numerator_ctor(calc,in_,cal)
    native=[(t,[terms(j,t,in_,cal,ep) for j in range(2)]) for t in (0.,lam)]
    paths=[[compose(j,x[j],ep) for j in range(2)] for t,x in native]
    angles=np.array([0.,0.])
    for j in range(2):
        for k in paths[0][j]:
            assert mx(paths[0][j][k]-calc["tangent"]["points"][j][k])<1e-12
    palt=in_["body_target"]
    cpeR=[]; soles=[]; gs=[]; bounds=[]; sole_x=[]
    for j in range(2):
        xyz=paths[1][j]
        U=(xyz["E"]-xyz["C"])/cal["CE"]
        cpeR.append(np.column_stack((U,[0,1,0],np.cross(U,[0,1,0]))))
        soles.append(xyz["E"])
        gs.append(np.min((xyz["E"]+patches["LR"[j]])[:,2]))
        angles[j]=math.atan2(-U[2],U[0])
    soles=np.array(soles)
    ref=vec(start["ref_foot"])
    e=soles-ref
    ea=vec(start["sole_xyz"])-ref
    gap0=calc["gap_left_mm"]/1000
    d0=calc["abs_delta_X_mm"]/1000
    gap1=gs[0]; d1=abs(e[1,0]-e[0,0])
    for zz,t in enumerate((0.,lam)):
        RR=[terms(j,t,in_,cal,ep,"iv") for j in range(2)]
        feet=vec(start["sole_xyz"]) if zz==0 else soles
        gf=gap0 if zz==0 else gap1
        face_z=iv.mpf(-.050)+iv.mpf([-2e-12,2e-12])
        px=[]
        for j,x in enumerate(RR):
            E=x["points"]["E"]
            # Horizontal sole world transform is the identity. For a 2 prad
            # input rotation uncertainty bound each face extreme by R*max_arm.
            force_arm=max(np.linalg.norm(v) for v in patches["LR"[j]])
            dzr=iv.mpf([-1.,1.])*iv.mpf(2e-12*force_arm)
            p_ref=iv.mpf(float(ref[j,0]))+iv.mpf([-2e-12,2e-12])
            px.append(E[0]+dzr-p_ref)
            if j==0:eg=hull_delta(gf,E[1]+face_z+dzr)
        ef=feet-ref
        eps=[hull_delta(ef[j,0],px[j]) for j in range(2)]
        bounds.append(dict(eps_g_mm=1000*eg,eps_X_mm=1000*vec(eps),eps_d_mm=1000*sum(eps),
            closed_root_scalar_enclosures=[{"C_disc_m2":outward(q["cdisc"]),"D_disc_m2":outward(q["ddisc"]),
                "E_world_m":[outward(v) for v in q["points"]["E"]]} for q in RR]))
    ee=1e-10
    G=1000*(gap0-gap1); S=1000*(d0-d1)
    pg=sum(v["eps_g_mm"] for v in bounds)+ee
    pd=sum(v["eps_d_mm"] for v in bounds)+ee

    vv=np.zeros(24);vv[:3]=vec(in_["v0"])[:3]
    dv=[];d4=[]
    for j,T in enumerate(native[0][1]):
        q=closure_oracle(j,in_,cal,ep,T);dv.append(q)
        vv[6+4*j:10+4*j:2]=q["phase"]
        b=.04 if j==0 else 0.
        vv[15+3*j]=b
        for kk,k in enumerate(("W","A")):
            wheel=2*j+kk
            if wheel in KEEP:
                rr=start["wheel"][wheel]["radius"]
                vv[20+wheel]=-q[k][0]/rr+b
    t_raw=vec(calc["tangent"]["raw"])
    original=vec(in_["v0"])
    scale=vec(in_["column_scale"])
    aerr=vv-original
    rr=t_raw@vv
    rscaled=mx(rr/vec(in_["row_scale"]))
    vscaled=mx(aerr/scale)
    assert max(rscaled,vscaled)<1e-8,(aerr,rr)
    rate_foot=np.array([t["E"] for t in dv])
    scalar=[rate_foot[0,1],rate_foot[1,0]-rate_foot[0,0]]
    assert mx(vec(scalar)-[in_["full_direction"]["g_dot_mps"],in_["full_direction"]["d_dot_mps"]])<1e-10
    a_ankle=vec(calc["tangent"]["foot"])@vv
    phase=[]
    family=[]
    for j in range(2):
        e0=native[0][1][j]
        speed_ce=.04*cal["CE"] if j==0 else 0.
        upper_cz=abs(e0["relative_C"][1])+lam*(abs(vv[2])+cal["w"]*speed_ce)
        min_cx=np.sqrt(cal["OC"]**2-upper_cz**2)
        assert min_cx>0
        z_rate=abs(vv[2])+cal["w"]*speed_ce
        P_slope=z_rate*np.hypot(1,upper_cz/min_cx)+cal["CP"]/cal["CE"]*speed_ce
        reach=[e0["P_norm"]-lam*P_slope,e0["P_norm"]+lam*P_slope]
        seed=cal["DP"]-cal["OD"]; far=cal["DP"]+cal["OD"]
        assert 0<seed<reach[0]<reach[1]<far
        # Machine-scope global scalar inequalities come from Lipschitz bounds
        # on the explicit family, with no intermediate configuration generated.
        family.append(dict(leg="LR"[j],min_abs_C_x_m=min_cx,
            distance_OP_m_bound=reach,OD_DP_circle_limits_m=[seed,far],
            CPE_rotation_rate_rad_per_lambda=.04 if j==0 else 0.,
            opposing_foot_constant=j==1,
            contact_scope="在整个参数段，水平共轴轮、双主轮轮心高度固定，右 CPE 方向固定且右辅轮保持触地"))
    for i in KEEP:
        wheel=start["wheel"][i]
        j=i//2;k="W" if i%2==0 else "A"
        dx=paths[1][j][k]-paths[0][j][k]
        axis=vec(wheel["axis"])
        host=UP*0.
        host[1]=(.04 if j==0 else 0.)*lam
        dtheta=np.dot(dx,np.cross(axis,UP))/wheel["radius"]-host@axis
        qeq=dx+np.cross(host+dtheta*axis,-wheel["radius"]*UP)
        patches_w=[]
        for pp in wheel["contact_xyz_m"]:
            arm=vec(pp)-wheel["center"]
            res=dx+np.cross(host+dtheta*axis,arm)
            patches_w.append(dict(start_point_m=pp,end_ground_point_m=vec(pp)+dx,analytic_material_conveyor_residual_m=res,
                                  roll_residual_m=res@wheel["longitudinal"],lateral_residual_m=res@wheel["lateral"]))
        phase.append(dict(key=WKEY[i],axle=axis,hub_displacement_m=dx,from_rad=in_["start_wheel_phase"][WKEY[i]],
             to_rad=in_["start_wheel_phase"][WKEY[i]]+dtheta,delta_phase_rad=dtheta,host_rotation_world_rad=host,
             target_motion_minus_linear_rad=dtheta-lam*vv[20+i],materials=patches_w,
             aggregate_residual_m=qeq,no_slip_model_error_bound_m=2e-10))
    left_lt=abs(.04)*lam*np.linalg.norm(paths[0][0]["A"]-paths[0][0]["W"])
    release_low=start["wheel"][1]["contact_gap_m"]-left_lt
    assert release_low>0 and min(gs)>0
    response=dict(key=KEY,s=in_["s"],lam=lam,stations=paths,profile=patches,endpoint_body=palt,
        raw_improvement=dict(g0_mm=1000*gap0,g1_mm=1000*gap1,d0_mm=1000*d0,d1_mm=1000*d1,
            G_mm=G,D_mm=S,G_bound_mm=[G-pg,G+pg],D_bound_mm=[S-pd,S+pd],
            first_order_predicted_mm=-1000*lam*vec(scalar),left_right_offset_before_mm=1000*ea,
            left_right_offset_after_mm=1000*e,mean_before_after_mm=1000*np.array([ea[:,0].mean(),e[:,0].mean()]),
            actual_AB_delta_from_tangent_mm=np.array([G,S])+1000*lam*vec(scalar)),
        uncertainty=dict(per_end=bounds,subtraction_mm=ee,scope="冻结名义模型、两端标量有向舍入；没有实物尺寸公差"),
        tangent=dict(physical=vv,original=original,scaled_max_difference=vscaled,scaled_equation_residual=rscaled,
            raw_difference=aerr,raw_row_residual=rr,sole_rate_XZ=rate_foot,scalar_rate_mm_per_lambda=1000*vec(scalar),
            N16_angle_rate_rad_per_lambda=a_ankle),
        planar_continuation=dict(geometry=family,valid_wheel_roll_and_no_lateral_slip=True,
            WA_L_gap_lower_bound_m=release_low,left_gap_lower_bound_m=gs[0]-1e-9,right_gap_lower_bound_m=gs[1]-1e-9,
            solved_interior_points=0,certified_continuous_static=False),phase=phase,foot_gaps_m=gs)
    return response,cpeR,paths,angles

