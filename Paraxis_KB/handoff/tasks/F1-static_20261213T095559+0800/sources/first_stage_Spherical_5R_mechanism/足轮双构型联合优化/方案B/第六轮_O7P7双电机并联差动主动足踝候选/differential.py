"""O7P7 signed v1.0. Rigid ankle and two independent fixed-length links."""
import math
import numpy as np
from scipy.spatial.transform import Rotation

H=.014
Z=np.array([0.,0.,H])
EX,EY,EZ=np.eye(3)
MIR=np.diag([1.,-1.,1.])
PARAMS=dict(lam=.45,b=32.,h=12.,beta=0.,gamma=0.,rho=24.,phi=45.,x=0.,y=30.,z=12.)
DIFFS=[{},dict(lam=.25),dict(lam=.70),dict(b=20.,y=40.),dict(b=48.,y=20.),
       dict(rho=14.),dict(rho=36.),dict(phi=-45.),dict(phi=135.),dict(beta=20.),
       dict(beta=20.,gamma=90.),dict(x=25.,z=20.),dict(x=-25.,z=20.),
       dict(lam=.30,rho=32.,phi=100.,y=40.),dict(lam=.65,beta=25.,gamma=90.,phi=75.,z=22.),
       dict(b=45.,h=-15.,rho=30.,phi=-75.,x=15.,y=35.)]
WRAP=lambda x:(x+np.pi)%(2*np.pi)-np.pi

def unit(v):
    return np.asarray(v)/np.linalg.norm(v)

def rx(angle):
    co,si=np.cos(angle),np.sin(angle)
    return np.array([[1.,0.,0.],[0.,co,-si],[0.,si,co]])

def ry(angle):
    co,si=np.cos(angle),np.sin(angle)
    return np.array([[co,0.,si],[0.,1.,0.],[-si,0.,co]])

def coordinates(q,side):
    p,r=q
    sign=1. if side=="L" else -1.
    return ry(-p),rx(-sign*r),sign

def points(q,g,side):
    U,X,sg=coordinates(q,side)
    d=(g["sole_points"]-Z)@X.T
    v=(d+Z)@U.T
    D=np.stack((np.cross(-EY,v), np.cross(-sg*(U@EX),d@U.T)),axis=-1)
    return v,D

def side_geometry(name,params,neutral,e0_q,pe_m,side,top=-.042):
    s=1. if side=="L" else -1.
    joint=neutral["joints_world_m"]
    E=np.array(joint["E"]); C=np.array(joint["C"])
    R0=np.array(neutral["footplate"]["R_world_from_local"])
    sole0=np.array(neutral["footplate"]["origin_world_m"])
    # Body-frame implementation uses the absolute sole-to-CPE angle. P0
    # converts the E0-aligned geometry to that fixed computational frame.
    u0=unit(R0.T@(C-E))
    v0=unit(EY-u0*(u0@EY)); w0=np.cross(u0,v0)
    P0=ry(-e0_q[0])@rx(-s*e0_q[1])
    axes0=np.array([u0,v0,w0]).T
    mirror_args=MIR if side=="R" else np.eye(3)
    lam,b,h,be,ga,rho,ph,x,y,z=(params[k] for k in ("lam","b","h","beta","gamma","rho","phi","x","y","z"))
    be,ga,ph=np.deg2rad([be,ga,ph])
    # Construct the common L-oriented hardware, then apply the same-foot
    # and cross-foot reflections, including axial-vector parity.
    base=lam*pe_m*u0+.001*(b*v0+h*w0)
    a=np.cos(be)*v0+np.sin(be)*(np.cos(ga)*u0+np.sin(ga)*w0)
    e=unit(u0-a*(a@u0))
    e=(rho/1000.)*(np.cos(ph)*e+np.sin(ph)*np.cross(a,e))
    dref=R0.T@(E-sole0)
    pivot_boxes=np.array([[x,y,z],[x,-y,z]])*.001+[dref[0],dref[1],top]
    pair=np.array([base,MIR@base])@mirror_args.T
    axes=np.array([a,-MIR@a])@(s*mirror_args.T)
    cranks=np.array([e,MIR@e])@mirror_args.T
    g=dict(seed=name,side=side,params=params,rho_m=rho/1000.,P0=P0,
           u0=u0,v0=v0,w0=w0,neutral_v_basis=axes0,e0_q=e0_q,
           o=pair@P0.T,a=axes@P0.T,e=cranks@P0.T,sole_points=(pivot_boxes-dref*np.array([1,1,0]))@mirror_args.T,
           sole_projection_xy_mm=pivot_boxes[:,:2]*1000,projected_E0_sole_xy_mm=dref[:2]*1000)
    # Coordinate shifts dref in XY of a nominal E0 are numerical zero;
    # preserve the actual pole throughout the coordinate roundtrip.
    assert np.linalg.norm(dref)<5e-12 and np.max(abs(u0[1]))<1e-12
    g["sole_points"][:,0:2]+=dref[:2]
    g["v"]=np.cross(g["a"],g["e"])
    p0,_=points(e0_q,g,side)
    g["L"]=np.linalg.norm(p0-g["o"]-g["e"],axis=1)
    g["branch"]=np.sign(np.einsum("ij,ij->i",p0-g["o"],g["v"]))
    g["centerline_station_m"]=float(lam*pe_m)
    g["motor_axis_center_distance_to_CPE_line_mm"]=math.hypot(b,h)
    g["mask"]="CPE 棒料外形可追溯；专用电机底座、承力面及孔系欠证"
    return g

def inverse(g,q,load=None):
    side=g["side"]
    p,D=points(q,g,side)
    d=p-g["o"]
    U=np.einsum("ij,ij->i",d,g["e"])
    V=np.einsum("ij,ij->i",d,g["v"])
    K=(np.einsum("ij,ij->i",d,d)+g["rho_m"]**2-g["L"]**2)/2
    mass=U**2+V**2
    disc=mass-K*K
    out=dict(inverse_discriminant_m4=disc,normalized_discriminant=np.divide(disc,mass,out=np.zeros(2),where=mass>0),
             equation_UVK_m2=np.c_[U,V,K],p_m=p,assembly_sign=g["branch"],q_rad=q,
             branch_roots_rad=None,stop=None)
    if np.min(mass)<=1e-27 or np.any(disc<0.) or np.any(g["branch"]==0):
        out["stop"]="曲柄圆与杆球面无实交或分支退化"
        return out
    alpha=np.arccos(np.clip(K/np.sqrt(mass),-1.,1.))
    theta=WRAP(np.arctan2(V,U)-g["branch"]*alpha)
    other=WRAP(np.arctan2(V,U)+g["branch"]*alpha)
    crank=g["e"]*np.cos(theta)[:,None]+g["v"]*np.sin(theta)[:,None]
    c=g["o"]+crank
    rr=p-c
    n=rr/g["L"][:,None]
    A=np.einsum("ij,ijk->ik",n,D)
    B=np.einsum("ij,ij->i",n,np.cross(g["a"],crank))
    svA=np.linalg.svd(A,compute_uv=False)
    out.update(theta_rad=theta,branch_roots_rad=np.c_[theta,other],branch_separation_rad=abs(WRAP(other-theta)),
               c_m=c,n=n,A_m_rad=A,B_m_rad=B,A_singular_m_rad=svA,B_over_rho=B/g["rho_m"],
               residual_m=np.linalg.norm(rr,axis=1)-g["L"],
               rod_direction_at_plate=-n,rod_direction_at_crank=n)
    if min(svA[-1],min(abs(B)))<=1e-11:
        out["stop"]="A 或 B 奇异"
        return out
    J=A/B[:,None]
    sJ=np.linalg.svd(J,compute_uv=False)
    out.update(J=J,J_singular=sJ,J_cond=sJ[0]/sJ[1],mix_matrix=.5*np.array([[1.,1.],[1.,-1.]])@J,
               unit_crank_capacity_polygon_Nm=np.array([[1,1],[1,-1],[-1,-1],[-1,1]])@J)
    if load is not None:
        f=np.linalg.solve(A.T,load)
        tau=B*f
        out.update(f_N=f,tau_Nm=tau,Q_Nm=load,
                   common_drive_hold_Nm=np.max(abs(tau)),rod_peak_N=np.max(abs(f)),
                   Euler_EI_min_Nm2_per_SF_K2=np.maximum(f,0.)*g["L"]**2/np.pi**2,
                   power_map_error_Nm=np.max(abs(J.T@tau-load)))
    return out

def physical_coords(q,g,theta):
    """Independent point transport, using homogeneous transforms and Rotation."""
    s=1. if g["side"]=="L" else -1.
    p,r=q
    def T(rot,d):
        x=np.eye(4);x[:3,:3]=rot;x[:3,3]=d
        return x
    I=np.eye(3)
    # Inverting the chain expresses S in the CPE frame.
    Tc=T(I,Z)@T(Rotation.from_rotvec(s*r*EX).as_matrix(),np.zeros(3))@T(I,-Z)@T(
         Rotation.from_rotvec(p*EY).as_matrix(),np.zeros(3))
    point=(np.linalg.inv(Tc) @ np.c_[g["sole_points"],np.ones(2)].T).T[:,:3]
    c=g["o"]+Rotation.from_rotvec(g["a"]*theta[:,None]).apply(g["e"])
    return point,c

def forward_newton(g,theta,initial,limit=24):
    q=initial.copy()
    c=g["o"]+Rotation.from_rotvec(g["a"]*theta[:,None]).apply(g["e"])
    for it in range(1,limit+1):
        p,D=points(q,g,g["side"])
        n=p-c
        ell=np.linalg.norm(n,axis=1)
        res=ell-g["L"]
        if max(abs(res))<=1e-12:
            return dict(success=True,q_rad=q,iterations=it,residual_m=res)
        L=np.einsum("ij,ijk->ik",n/ell[:,None],D)
        if abs(np.linalg.det(L))<1e-15:
            break
        q-=np.linalg.solve(L,res)
    return dict(success=False,q_rad=q,iterations=it,residual_m=res)

def independent(g,q,theta,Q):
    p,c=physical_coords(q,g,theta)
    dp=p-c
    lengths=np.linalg.norm(dp,axis=1)
    n=dp/lengths[:,None]
    Ry=Rotation.from_rotvec(-q[0]*EY).as_matrix()
    roll_axis=Ry@EX
    roll_pivot=Ry@Z
    sigma=1. if g["side"]=="L" else -1.
    arms=np.cross(p,n)
    A=np.stack((-arms@EY,-sigma*(np.cross(p-roll_pivot,n)@roll_axis)),axis=1)
    B=np.einsum("ij,ij->i",np.cross(c-g["o"],n),g["a"])
    J=A/B[:,None]
    test=np.array([[1.,0.],[0.,1.],[.6,-.8]])
    base=dict(p_m=p,c_m=c,length_residual_m=lengths-g["L"],A_m_rad=A,B_m_rad=B,J=J)
    if Q is None:
        return base
    f=np.linalg.solve(A.T,Q)
    tau=np.einsum("ij,ij->i",np.cross(c-g["o"],f[:,None]*n),g["a"])
    return dict(base,f_N=f,tau_Nm=tau,Q_recovered_Nm=J.T@tau,qd_rad_s=test,
                motor_power_W=(test@J.T)@tau,ankle_power_W=test@Q)

def polygon_inside(p,poly):
    a,b=poly,np.roll(poly,-1,axis=0)
    x,y=p
    cond=((a[:,1]>y)!=(b[:,1]>y))
    xx=a[cond,0]+(y-a[cond,1])*(b[cond,0]-a[cond,0])/(b[cond,1]-a[cond,1])
    return (np.count_nonzero(x<xx)%2)==1

def pair_distance(a,b,c,d):
    u=b-a;v=d-c
    def point(p,x,w):
        return np.linalg.norm(p-x-w*np.clip((p-x)@w/(w@w),0,1))
    values=[point(a,c,v),point(b,c,v),point(c,a,u),point(d,a,u)]
    L=np.array([[u@u,-u@v],[-u@v,v@v]])
    if np.linalg.det(L)>1e-18:
        l=np.linalg.solve(L,[-u@(a-c),v@(a-c)])
        if np.all((l>=0)&(l<=1)):
            values.append(np.linalg.norm(a+l[0]*u-c-l[1]*v))
    return min(values)

def cylinder_sdf(P,center,axis,low,high,radius,inner=0.):
    v=P-center
    h=v@axis
    radius_of_point=np.linalg.norm(v-h[...,None]*axis,axis=-1)
    axial=np.maximum(low-h,h-high)
    radial=radius_of_point-radius
    if inner:
        radial=np.maximum(radial,inner-radius_of_point)
    return np.hypot(np.maximum(axial,0),np.maximum(radial,0))+np.minimum(np.maximum(axial,radial),0)

