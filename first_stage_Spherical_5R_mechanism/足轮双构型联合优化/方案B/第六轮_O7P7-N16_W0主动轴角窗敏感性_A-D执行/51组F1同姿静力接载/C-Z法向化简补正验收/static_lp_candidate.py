"""Sparse 51-group models and one-shot physical certification."""
from math import fsum
import numpy as np
from scipy import sparse

from mechanics import AXES,W,skew

DIR=np.c_[np.cos(np.arange(8)*np.pi/4),np.sin(np.arange(8)*np.pi/4)]
BETA=.45*np.cos(np.pi/8)
PRESSURE=80000.
# Small inward reservations cover the registered floating arithmetic and bounded correction.
FRIC_INSET=5e-5
PRESSURE_INSET=2e-5
QUERY_INSET=2e-8
COP_INSET=2e-8
MARGIN_INSET=2e-7
POINT_ROUND_M=2e-12
MASS_FIRST_ROUND_KGM=1e-11
TAU_COEF_ROUND=2e-11
TAU_OFFSET_ROUND=2e-9


def maxabs(a):
    return float(np.max(abs(np.asarray(a)),initial=0.))


def dense_row(n,indices,coeffs):
    q=np.zeros(n)
    q[indices]=coeffs
    return q


def setup(m,kind):
    n=len(m["area"])
    size=n*3+1
    side=np.asarray(m["sides"])
    pressure=PRESSURE*m["area"]
    active=(pressure>0)
    if kind=="Z":active &= side==0
    fg=[]
    for j,x in enumerate(active):
        if x:fg.extend([(None,None),(None,None),(0.,pressure[j]*(1.-PRESSURE_INSET))])
        else:fg.extend([(0.,0.)]*3)
    fg.append((MARGIN_INSET,1.))
    eq=np.column_stack((m["Aeq"],np.zeros(6)))
    Fblock=np.c_[DIR,np.full(8,-BETA*(1.-FRIC_INSET))]
    local=sparse.hstack((sparse.kron(sparse.eye(n),Fblock,format="csr"),
                         sparse.csr_matrix((8*n,1))),format="csr")
    cop=[]
    for s in (0,1):
        axes=m["local"][side==s,:2]
        ids=3*np.flatnonzero(side==s)+2
        for coeff in (axes[:,0]-.025,-.145-axes[:,0],axes[:,1]-.045,-.045-axes[:,1]):
            cop.append(dense_row(size,ids,coeff+COP_INSET))
    cap=m["caps"]
    restraint=np.vstack((np.c_[m["motor_map"],cap],np.c_[-m["motor_map"],cap]))
    extra=np.vstack((cop,restraint))
    extra_b=np.r_[np.zeros(8),cap-m["gravity"],cap+m["gravity"]]
    query=dense_row(size,3*np.flatnonzero(side==1)+2,1.)
    if kind=="P":
        extra=np.vstack((extra,query));extra_b=np.r_[extra_b,1.-QUERY_INSET]
        c=-query
    else:
        c=np.zeros(size);c[-1]=-1.
    mat=sparse.vstack((local,extra),format="csr")
    return dict(c=c,Aeq=eq,b=m["b"],Aub=mat,bub=np.r_[np.zeros(8*n),extra_b],bounds=fg,
                m=m,kind=kind,query=query,pressure=pressure,active=active)


def longdot(A,x):
    return np.array([fsum(a*b for a,b in zip(v,x) if a!=0. and b!=0.) for v in A])


def correct(lp,xx):
    """At most one six-column fixed-order balance correction; exact zeros stay fixed."""
    m=lp["m"]
    n=len(m["area"])
    f=xx[:-1].copy()
    vec=f.reshape(n,3)
    # Only strict interior load coordinates are eligible; never enable a cut or zero-load cell.
    margin=BETA*vec[:,2]-(vec[:,:2]@DIR.T).max(axis=1)
    capacity=lp["pressure"]-vec[:,2]
    eligible=np.flatnonzero((m["sides"]==0)&lp["active"]&(vec[:,2]>1e-6)&(capacity>1e-6)&(margin>1e-6))
    A=m["Aeq"]
    r=m["b"]-longdot(A,f)
    selected=[]
    normalized=np.r_[[1.]*3,[10.]*3]
    for cell in eligible:
        for c in (3*cell,3*cell+1,3*cell+2):
            candidate=selected+[c]
            B=A[:,candidate]*normalized[:,None]
            sv=np.linalg.svd(B,compute_uv=False)
            if min(sv)>1e-4:selected=candidate
            if len(selected)==6:break
        if len(selected)==6:break
    if len(selected)!=6:
        raise ValueError("no single well-conditioned correction basis with positive pre-correction local slack")
    B=A[:,selected]
    B_inv=np.linalg.solve(B,np.eye(6))
    defect=maxabs(np.eye(6)-B@B_inv)
    if defect>1e-10:
        raise ValueError("six-column inverse residual exceeds bound")
    delta=B_inv@r
    f[selected]+=delta
    residual=m["b"]-longdot(A,f)
    # ΔA acts on force through the fixed material-point world displacement.
    # Δb covers the fixed 15 kg first moment and arithmetic of the selected origin.
    g_bound=np.r_[[4e-13]*3,[9.81*MASS_FIRST_ROUND_KGM]*3]
    products=np.abs(A)@abs(f)
    delta_A=np.r_[[0.]*3,[2*POINT_ROUND_M*fsum(abs(f))]*3]
    rho=np.abs(residual)+g_bound+delta_A+64*np.finfo(float).eps*products
    component_bound=np.abs(B_inv)@rho/(1.-defect)
    numerical=np.zeros_like(f)
    numerical[selected]=component_bound
    return f,numerical,dict(one_correction=True,columns=selected,basis_condition=float(np.linalg.cond(B)),
                           inverse_residual=defect,raw_residual_6=r,deterministic_delta_N=delta,
                           corrected_residual_6=residual,source_and_roundoff_rhs_bound=rho,
                           correction_component_bound_N=component_bound)


def gyro_report(weight,force,points,feet,helpers):
    _,_,_,n16,_=helpers
    groups=[]
    for i,side in enumerate(("L","R")):
        start=720*i
        F=np.sum(force[start:start+720],axis=0)
        exact_E=feet[i]["E"]
        T=np.cross(points[start:start+720]-exact_E,force[start:start+720]).sum(axis=0)
        x=n16.ankle_independent(feet[i],F,T,i)
        groups.append(x)
    return groups


def certify_contacts(lp,x,weight,*,correction_fn=correct):
    m=lp["m"]
    n=len(m["area"])
    x=x.copy()
    if maxabs(lp["Aeq"]@x-lp["b"])>1e-5:
        raise ValueError("uncorrected solver equality residual outside signed limit")
    if max(0.,float(np.max(lp["Aub"]@x-lp["bub"])))>1e-7:
        raise ValueError("uncorrected solver inequality residual outside signed limit")
    fixed=(~lp["active"])
    if np.any(x[:-1].reshape(n,3)[fixed]!=0.):
        raise ValueError("solver supplied nonzero force at an exact-zero cell")
    f,e,correction=correction_fn(lp,x)
    force=f.reshape(-1,3)
    band=e.reshape(-1,3)
    fl=force-band
    fu=force+band
    if np.any(force[fixed]!=0.) or np.any(band[fixed]!=0.):
        raise ValueError("strict zero changed during arithmetic balance")
    eps=32*np.finfo(float).eps
    cap=lp["pressure"]
    # Verify all original inequalities including the zero-force branch.
    abs_z=np.abs(force[:,2])
    fr=force[:,:2]@DIR.T - BETA*force[:,2,None]
    fr_err=band[:,:2]@abs(DIR.T)+BETA*band[:,2,None]+eps*(
           abs(force[:,:2])@abs(DIR.T)+BETA*abs_z[:,None])
    pressure_mm=80000*m["area"]-fu[:,2]-eps*(abs_z+cap)
    pressure_mm[fixed]=0.
    # For exact-zero cells all original cone rows are exactly zero throughout.
    nlo=fl[:,2]-eps*abs_z
    valid=dict(normal=float(nlo.min()),pressure_N=float(pressure_mm.min()),
               friction_N=float(np.min(-fr-fr_err)))
    tau=-(m["motor_map"]@f+m["gravity"])
    tau_err=np.abs(m["motor_map"])@e+TAU_COEF_ROUND*fsum(abs(f))+TAU_OFFSET_ROUND+eps*np.abs(tau)
    tau_lo=m["caps"]-abs(tau)-tau_err
    sides=m["sides"]
    world=m["points"]
    floating=np.r_[force.sum(axis=0),np.cross(world,force).sum(axis=0)]+weight["weight_world_origin"]
    normal=[]
    cop=[]
    weighted_bounds=[]
    for side in (0,1):
        sel=sides==side
        fz=force[sel,2]
        enz=band[sel,2]
        F=fsum(fz);bound=fsum(enz)+eps*fsum(abs(fz))
        normal.append(dict(nominal_N=F,lower_N=F-bound,upper_N=F+bound))
        local=m["local"][sel,:2]
        K=np.c_[local[:,0]-.025,-.145-local[:,0],local[:,1]-.045,-.045-local[:,1]]
        xy=K.T@fz
        guard=abs(K).T@enz+POINT_ROUND_M*fsum(abs(fz))+eps*(abs(K).T@abs(fz))
        weighted_bounds.append((-xy-guard).tolist())
        cop.append((fz@local/F).tolist() if F>0. else None)
    issues=[]
    if min(valid.values())<0.:issues.append("conservative nonnegativity/pressure/friction margin")
    if min(tau_lo)<0.:issues.append("conservative signed axis capacity")
    if min(w for z in weighted_bounds for w in z)<0.:issues.append("conservative weighted CoP")
    if maxabs(floating[:3])>1.e-5 or maxabs(floating[3:])>1.e-6:issues.append("floating rigid-body equilibrium")
    if normal[0]["lower_N"]<=0.:issues.append("left support not strictly positive")
    if lp["kind"]=="Z":
        if normal[1]["lower_N"]!=0. or normal[1]["upper_N"]!=0. or np.any(force[sides==1]!=0.):
            issues.append("right foot must retain exact three-component zero")
        if abs(normal[0]["nominal_N"]-147.15)>1e-5:issues.append("left foot must carry full 15 kg")
    if lp["kind"]=="P" and (normal[1]["lower_N"]<=0. or normal[1]["upper_N"]>1.):
        issues.append("right foot has no strictly positive bounded query witness")
    pressures=np.divide(force[:,2],m["area"]*1000,out=np.zeros(n),where=m["area"]>0)
    return dict(passed=not issues,issues=issues,foot_grid_force_N=force,component_guard_N=band,
             body_floating_force_moment=floating,wheel_forces_N=np.zeros((4,3)),normal=normal,local_cop_m=cop,
             weighted_cop_lower_Nm=weighted_bounds,other_conservative_margins=valid,
             peak_pressure_kPa=float(max(pressures)),twelve_axis_effort_Nm=tau,axis_capacity_lower_Nm=tau_lo,
             axis_names=AXES,axes_uncertainty_Nm=tau_err,correction=correction)


def certify_ports(lp,contacts,weight,feet,helpers):
    """Original independent O1/O2/F/E and rod checks without a second balance correction."""
    world=lp["m"]["points"]
    force=contacts["foot_grid_force_N"]
    tau=contacts["twelve_axis_effort_Nm"]
    issues=contacts["issues"]
    wrenches=gyro_report(weight,force,world,feet,helpers)
    effort_diff=maxabs(np.r_[*(q["tau"] for q in wrenches)]-tau[8:])
    interfaces={key:max(maxabs(q[k]) for q in wrenches) for key,k in (
        ("rod_force_N","rod_force_res_N"),("rod_moment_Nm","rod_moment_res_Nm"),("assembly","E_map_res"))}
    supports=max(max(maxabs(a["force_res"]) for a in q["support"]) for q in wrenches)
    supportmom=max(max(maxabs(a["moment_res"]) for a in q["support"]) for q in wrenches)
    passive=max(maxabs([q["passive_Roll_Nm"],q["passive_Pitch_Nm"]]) for q in wrenches)
    if (effort_diff>1e-6 or interfaces["rod_force_N"]>1e-5 or interfaces["rod_moment_Nm"]>1e-6 or
            interfaces["assembly"]>1e-6 or supports>1e-5 or supportmom>1e-6 or passive>1e-6):
        issues.append("independent ankle/rod/support balance")
    return dict(contacts,passed=not issues,
                N16_part_force_check=dict(ports_and_ends=wrenches,max_effort_diff_Nm=effort_diff,
                 residual=interfaces,support_N=supports,support_Nm=supportmom,passive_Nm=passive))


def certify(lp,x,weight,feet,helpers):
    return certify_ports(lp,certify_contacts(lp,x,weight),weight,feet,helpers)
