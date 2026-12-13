"""Read-only rigid-body and uniqueness checks."""
from phase2 import *
from itertools import product

def cross(v):
    x,y,z=np.moveaxis(np.asarray(v),-1,0)
    k=np.zeros_like(x)
    return np.array([[k,-z,y],[z,k,-x],[-y,x,k]]).transpose(np.arange(x.ndim+2).tolist()[2:]+[0,1])

def active_ids(p):
    return np.flatnonzero(np.asarray([hi!=0. for lo,hi in p["bounds"][2:-1:3]]))
def groups(p):
    return [np.flatnonzero(p["legs"]==j) for j in range(2)]
def wrench_matrix(p,ix,origin=np.zeros(3)):
    points=p["xyz"][ix]-origin
    return np.vstack((np.tile(np.eye(3),(len(ix),1)).T.reshape(3,len(ix)*3),
                       cross(points).transpose(1,0,2).reshape(3,-1)))
def wrench_vector(p,x):
    return [wrench_matrix(p,ix)@x[:-1].reshape(-1,3)[ix].ravel() for ix in groups(p)]

def independent_wrench_map(p):
    st=p["st"]
    shape=st["st"]
    D=[]
    for j,foot in enumerate(p["feet"]):
        dc=np.zeros((12,6))
        center=shape["xyz"][j,3]
        dc[4*j:4*j+4]=-shape["dec"][j]@np.hstack((shape["J"][j,3].T-shape["AA"][j].T@cross(center),
                                                      shape["AA"][j].T))
        q,R,E,k,g=(foot[i] for i in ("q","R","E","k","g"))
        roll_in_comp=n16.df.ry(-q[0])@n16.df.EX
        axes=R@np.stack((-n16.df.EY,-(1-2*j)*roll_in_comp),axis=1)
        centers=np.array([E,E+R@(n16.df.ry(-q[0])@n16.df.Z)])
        Jq=np.c_[-np.einsum("ji,jik->jk",axes.T,cross(centers)),axes.T]
        independent=n16.df.independent(g,q,k["theta_rad"],None)
        Jphys=g["axis_sign"][:,None]*independent["J"]
        dc[8+2*j:10+2*j]=-np.linalg.solve(Jphys.T,Jq)
        D.append(dc)
    return D

def ranks(X):
    U,s,V=np.linalg.svd(X,full_matrices=False)
    tol=max(X.shape)*np.finfo(float).eps*s[0]
    return [int(np.sum(s>tol*k)) for k in (.1,1,10,100)],s,U,V,tol

def hinge_basis(axis):
    axis=np.asarray(axis)/np.linalg.norm(axis)
    seed=np.eye(3)[np.argmin(abs(axis))]
    v=np.cross(axis,seed);v/=np.linalg.norm(v)
    return np.array([v,np.cross(axis,v)])

def closed_chain(p):
    st=p["st"]
    hats=st["st"]["q"]
    heel=st["st"]["xyz"]
    out=[]
    max_power_error=0.
    for i,foot in enumerate(p["feet"]):
        group=[]
        for j,(al,be) in enumerate(((60,50),(65,45))):
            phi,theta=hats[i,j]
            F=n16.hp.D.m.kinematics([al]*2,[be]*2,np.array([np.rad2deg(theta)]),float(np.rad2deg(phi)))[0][:,0]
            e=np.array([np.cos(theta),np.sin(theta)*np.cos(phi),np.sin(theta)*np.sin(phi)])
            axes=[np.eye(3)[0],F[0],e,F[1],np.eye(3)[0]]
            J=np.zeros((25,24))
            drive=np.zeros((2,24))
            for k,(axis,aa,bb) in enumerate(zip(axes,[-1,0,1,2,3],[0,1,2,3,-1])):
                B=hinge_basis(axis)
                for block,factor in ((aa,-1),(bb,1)):
                    if block<0:continue
                    J[k*5:k*5+3,block*6:block*6+3]=factor*np.eye(3)
                    J[k*5+3:k*5+5,block*6+3:block*6+6]=factor*B
                    if k in (0,4):drive[int(k==4),block*6+3:block*6+6]=factor*axis
            # Rows: point velocities divided by .10 m/s for a unit rad/s,
            # hinge-axis projections in rad/s. Columns: v/.10, omega.
            sv=ranks(J)
            aug=ranks(np.vstack((J,drive)))
            _,_,_,kV,_=sv
            kernel=kV[sv[0][1]:].T
            drivetrain=drive@kernel
            group.append(dict(axes=axes,constraint_rows=J,drive_rows=drive,rank=sv[0],aug_rank=aug[0],
                singular=sv[1],aug_singular=aug[1],passive_axis_det=np.linalg.det(np.stack(axes[1:4],axis=1)),
                self_stress_dim=25-sv[0][1],drive_only_projection_sv=np.linalg.svd(drivetrain,compute_uv=False)))
        C,D,P,E=heel[i,:4]
        n=np.cross(C-st["st"]["hip"][i],D-st["st"]["hip"][i])
        n=n/np.linalg.norm(n)
        K=np.stack(((P-C)/np.linalg.norm(P-C),(P-D)/np.linalg.norm(P-D),n),axis=0)
        k=foot["k"]
        pV,pU=n16.df.physical_coords(foot["q"],foot["g"],k["theta_rad"])
        check=n16.df.independent(foot["g"],foot["q"],k["theta_rad"],None)
        Jp=foot["g"]["axis_sign"][:,None]*check["J"]
        Cn=np.hstack((check["A_m_rad"],-np.diag(check["B_m_rad"]*foot["g"]["axis_sign"])))/.10
        ankle_drive=np.c_[np.zeros((2,2)),np.eye(2)]
        out.append(dict(side="LR"[i],spherical=group,lower_rank=ranks(K)[0],lower_singular=ranks(K)[1],lower_K=K,
                        n16_rank=ranks(Cn)[0],n16_extended_rank=ranks(np.vstack((Cn,ankle_drive)))[0],
                        n16_matrix=Cn,n16_drive=ankle_drive,n16_sv=ranks(Cn)[1],
                        n16_J_error=maxabs(Jp-foot["Jp"]),n16_eyes=[pU,pV],
                        lower_constraint="固定C/D及原腿平面，P满足两杆距和共面，E由刚性CPE决定"))
    return out

def rigid_check(p,x):
    """Compare independent wrench projection, rigid-point power, and normalized rank."""
    ix=active_ids(p)
    H=wrench_matrix(p,ix)
    D=independent_wrench_map(p)
    T=-p["matrix"][:,:-1].reshape(12,-1,3)[:,ix].reshape(12,-1)
    factor=np.zeros_like(T)
    for side in range(2):
        k=np.flatnonzero(p["legs"][ix]==side)
        cols=(k[:,None]*3+[0,1,2]).ravel()
        factor[:,cols]=D[side]@wrench_matrix(p,ix[k])
    resid=T-factor
    H1=H if p["fi"] not in (0,63,63.5) else np.vstack((H,(H[2].reshape(-1,3)*(p["legs"][ix]==0)[:,None]).ravel()))
    # Force variables bounded elementwise using pressure cap and each orthogonal octagon facet.
    ub=np.array([p["bounds"][3*k+2][1] for k in ix])
    ub=np.c_[ub*.45,ub*.45,ub].ravel()
    # Column scaling per component to one grid cell characteristic 2 N.
    scales=np.r_[[TOTAL]*3,[MOM]*3,([TOTAL] if len(H1)==7 else [])]
    G=2.*H1/scales[:,None]
    R=2.*T/CAPS[:,None]
    rg,sg,U,V,t=ranks(G)
    mix=G.T@np.linalg.pinv(G@G.T,rcond=1e-14)
    DA=R@mix
    null_norm=maxabs(R-DA@G)
    ranks_aug,saug,*_=ranks(np.vstack((G,R)))
    use=independent_wrench_map(p)
    singly=p["fi"] not in (0,63,63.5)
    # D residual uses geometry-derived D, with load-independent finite variable bounds.
    factor_r=np.abs(resid)@ub
    exact_ref=-p["mass"][1]["gravity_world_origin"]
    geom_res=np.asarray([maxabs(p["feet"][j]["resolution"]["power_W"]) for j in range(2)])
    fg=x[:-1].reshape(-1,3)
    U=np.linspace(-1.,1.,12)*.37
    grid_power=float(U@T@fg[ix].ravel())
    wrench_power=float(sum(U@D[j]@w for j,w in enumerate(wrench_vector(p,x))))
    probe=np.sin(np.arange(T.shape[1],dtype=float)*.31)
    variation=probe-mix@(G@probe)
    sample_null=maxabs(G@variation)
    sample_tau=T@variation
    if singly:
        pd=use[int(p["side"]=="R")]
        torque_prediction=-p["gravity1"]+pd@exact_ref
        eqmap_error=np.abs(pd)@np.r_[[1e-5]*3,[1e-6]*3]
        # Allow independent-mapping tolerance plus half-open floating guard.
        error=factor_r+eqmap_error+1e-6+2e-10
        improvement=2.*maxabs(error/CAPS)
    else:
        torque_prediction=None;error=None;improvement=None
    return dict(G_shape=G.shape,T_shape=T.shape,active_point_indices=ix,columns_unit="N, scale 2 N",
                row_scales_wrench=scales,row_scales_torque=CAPS,
                threshold_factors=[.1,1,10,100],singular_threshold=t,rank_G=rg,rank_augmented=ranks_aug,
                singular_G=sg,singular_augmented=saug,rank_gap_G=float(sg[rg[1]-1]),
                T_null_residual_normalized=null_norm,raw_residual_Nm_per_N=maxabs(resid),T_minus_DG_Nm_per_N=resid,
                D_wrench_to_Nm=D,max_DG_propagation_Nm=factor_r,constructed_G_null_residual=sample_null,
                constructed_null_torque_Nm=sample_tau,constructed_null_is_admissible=False,
                independent_point_power_W=grid_power,wrench_power_W=wrench_power,power_difference_W=abs(grid_power-wrench_power),
                n16_independent_power_W=geom_res,single_support=singly,
                single_torque_Nm=torque_prediction,numerical_torque_bound_Nm=error,
                improvement_bound=improvement)

def check_closed(cc):
    return all(all(s["rank"]==[22]*4 and s["aug_rank"]==[24]*4 for s in limb["spherical"])
               and limb["n16_rank"]==[2]*4 and limb["n16_extended_rank"]==[4]*4 and limb["lower_rank"]==[3]*4
               for limb in cc)

def residuals(q):
    return {k:e for k,e in q["checks"].items() if k not in ("ub","bound")}
def contact_checks(p,x):
    vals=x[:-1].reshape(-1,3)
    grid=np.zeros((1440,3));grid[p["cell"]]=vals
    pts,area=n16.hp.CELLDATA["HPT_slot32"]
    area=np.tile(area,2)
    planes=np.c_[np.cos(np.arange(8)*np.pi/4),np.sin(np.arange(8)*np.pi/4)]
    valid=grid[:,2]>0.
    den=.45*np.cos(np.pi/8)*grid[:,2]
    rho=np.divide(grid[:,:2]@planes.T,den[:,None],out=np.zeros((1440,8)),where=valid[:,None])
    pressure=np.divide(grid[:,2],area*1000,out=np.zeros(1440),where=area>0)
    no_contact=int(np.sum(~valid))
    off=~valid
    return dict(pressure_kPa=pressure,friction_faces=rho,grid=grid,area_mm2=area*1e6,local_centroids_m=np.tile(pts,(2,1)),
                force_without_normal_max_N=maxabs(grid[off,:2]),positive_normal_count=1440-no_contact,
                max_face=float(np.max(rho,initial=0.)),max_pressure=float(np.max(pressure,initial=0.)),
                touching_pressure_indices=np.flatnonzero(pressure>=80.-1e-6),
                touching_facet_indices=np.argwhere(rho>=1.-1e-7))
def witness(p,x,key,pack,extra=None,require_capacity=True):
    q=n16.evaluate(p,x)
    ct=contact_checks(p,x)
    cap=maxabs(np.maximum(abs(q["torque"])-p["cap"],0.))
    independent=residuals(q)
    geo=nr.geometry_summary(p)
    valid=all(e<=q["limits"][k] for k,e in independent.items()) and ct["force_without_normal_max_N"]<=1e-7
    if require_capacity:valid=valid and cap<=1e-7
    valid=bool(valid and ct["max_face"]<=1+1e-7 and ct["max_pressure"]<=80+1e-6 and
           all(z is None or z["edge_mm"]>=5.-1e-6 for z in q["cop"]))
    data=dict(pass_=valid,axis_capacity_pass=cap<=1e-7,phase=pack,source=p["source"],frame=p["fi"],side=p["side"],
              x_world_m_rad=p["pose"],anchor=p["anchor"],offset_world_mm_deg=p["offset"],version=p["version"],
              grid_units="N and mm²; index 0–719 physical L, 720–1439 physical R",
              lowest_m=p["lift"],contact=ct,geometry=geo,limits=p["cap"],result=q,extra=extra,
              wrench_points="O1/O2/F/E points and action ends per Stage I. On CPE at F/E. On support at O. Positive drive axis outward.")
    save("同帧见证/"+key+".json",data)
    return data

def execute_A(ctx):
    WIT.mkdir(exist_ok=True)
    rec=[]
    for side,fi in [("L",0),*((s,k) for s in "LR" for k in (63,64,65,80))]:
        p,issue,src=problem(ctx,side,fi)
        if p is None:
            rec.append(dict(side=side,frame=fi,issue=issue,passed=False))
            continue
        x=grid_vector(p,src["metrics"]["slot_contact_force"])
        key=f"A_{'C' if fi==0 else side}_{fi:03}"
        a=witness(p,x,key,"A")
        y=a["result"]
        cc=closed_chain(p)
        rg=rigid_check(p,x)
        # Check named source angles, force-side transfer and references directly.
        u=src["metrics"]
        delta_tau=maxabs(np.asarray(u["torque"])-y["torque"])
        delta_angle=max(maxabs(np.asarray(u["axes_deg"])-y["axes_deg"]),maxabs(np.asarray(u["N16_deg"])-y["N16_deg"]))
        delta_pose=maxabs(np.asarray(src["geometry"]["foot_R"])-a["geometry"]["foot_R"])
        fM=[]
        for z,y0 in zip(u["support"],y["support"]):
            for item in ("O_on_support","F_on_CPE","E_on_CPE","rod_force_on_rod_U","rod_force_on_rod_V"):
                fM.append(maxabs(np.asarray(z[item])-y0[item]))
        cg=p["mass"][1]["CG_m"]
        w=wrench_vector(p,x)
        wk=w[int(side=="R")]
        sole_wrench_delta=maxabs(wk+p["mass"][1]["gravity_world_origin"]) if rg["single_support"] else None
        co=y["cop"][int(side=="R")]
        cg_xy=(cg-p["st"]["stance"][int(side=="R")])@p["st"]["orientation"][int(side=="R")]
        cop_projection=maxabs(co["xy_m"]-cg_xy[:2]) if rg["single_support"] else None
        value=dict(witness=key,side=side,frame=fi,source=p["source"],independent=rg,
                   full_closed_chain=cc,rank_check_closed=check_closed(cc),sole_wrench_world=w,gravity_wrench_world=p["mass"][1]["gravity_world_origin"],
                   supported_wrench_error=sole_wrench_delta,cop_projection_error_m=cop_projection,
                   torque_archive_difference=delta_tau,angle_archive_difference_deg=delta_angle,foot_R_archive_difference=delta_pose,
                   interface_archive_max=fM,cg_archive_difference_m=maxabs(cg-np.asarray(src["cg_m"])),checks=y["checks"])
        value["passed"]=bool(a["pass_"] and value["rank_check_closed"] and delta_tau<=1e-6 and delta_angle<=1e-6
                         and delta_pose<1e-8 and max(fM)<1e-6 and rg["power_difference_W"]<=1e-8 and
                         (not rg["single_support"] or (sole_wrench_delta<=1e-6 and cop_projection<1e-7)))
        value["conclusion"]="解析轴矩唯一（定几何、确定实际支撑与全机重力）。球面共心环存在被动自应力。" if rg["single_support"] else "双足分扳手自由；代数零空间方向须另验可行"
        save(f"矩阵_{key}.json",value)
        rec.append({k:v for k,v in value.items() if k not in ("independent","full_closed_chain")})
    save("A_基线验收.json",rec)
    return rec
