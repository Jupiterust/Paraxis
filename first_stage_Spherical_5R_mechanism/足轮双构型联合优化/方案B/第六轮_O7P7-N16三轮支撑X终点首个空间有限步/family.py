"""Closed K012 coordinates with validated analytic left wheel steering integral."""
import mpmath as mp
from mpmath import iv
from audit import *
mp.mp.dps=72
iv.dps=55

class Series:
    """A truncated formal power series about the archived endpoint."""
    def __init__(self,c):self.c=tuple(map(mp.mpf,c))
    @property
    def n(self):return len(self.c)-1
    def other(self,v):
        return v if isinstance(v,Series) else Series([v]+[0]*self.n)
    def __add__(self,v):return Series([a+b for a,b in zip(self.c,self.other(v).c)])
    __radd__=__add__
    def __neg__(self):return Series([-x for x in self.c])
    def __sub__(self,v):return self+-self.other(v)
    def __rsub__(self,v):return self.other(v)+-self
    def __mul__(self,v):
        b=self.other(v).c
        return Series([sum(self.c[j]*b[k-j] for j in range(k+1)) for k in range(self.n+1)])
    __rmul__=__mul__
    def reciprocal(self):
        assert self.c[0]!=0
        r=[1/self.c[0]]
        for k in range(1,self.n+1):r.append(-sum(self.c[j]*r[k-j] for j in range(1,k+1))/self.c[0])
        return Series(r)
    def __truediv__(self,b):return self*self.other(b).reciprocal()
    def __rtruediv__(self,b):return self.other(b)*self.reciprocal()
    def cossin(self):
        s=[mp.sin(self.c[0])];c=[mp.cos(self.c[0])]
        for k in range(1,self.n+1):
            s.append(sum(j*self.c[j]*c[k-j] for j in range(1,k+1))/k)
            c.append(-sum(j*self.c[j]*s[k-j] for j in range(1,k+1))/k)
        return Series(c),Series(s)
    def sqrt(self):
        r=[mp.sqrt(self.c[0])]
        for j in range(1,self.n+1):
            r.append((self.c[j]-sum(r[k]*r[j-k] for k in range(1,j)))/(2*r[0]))
        return Series(r)
    def derivative(self):
        return Series([(j+1)*self.c[j+1] for j in range(self.n)]+[0])
    def at(self,t):
        return mp.polyval(self.c[::-1],t)

def co(x):
    if isinstance(x,Series):return x.cossin()[0]
    if isinstance(x,type(iv.mpf(0))):return iv.cos(x)
    return mp.cos(x)
def si(x):
    if isinstance(x,Series):return x.cossin()[1]
    if isinstance(x,type(iv.mpf(0))):return iv.sin(x)
    return mp.sin(x)
def rt(x):
    if isinstance(x,Series):return x.sqrt()
    if isinstance(x,type(iv.mpf(0))):return iv.sqrt(x)
    return mp.sqrt(x)

def hip(t,j,C):
    y=-1 if j==0 else 1
    a=C["yaw"]*t
    return (C["body"][0]+C["dx"]*t-y*C["half"]*si(a),
           C["ORy"]+(y-1)*C["half"]*co(a), C["body"][2]+C["dz"]*t)
def orient_ce(t,chi,j,C):
    gamma=C["gamma"][j]+(C["beta"]*t if j==0 else 0.)
    T=si(gamma)/co(gamma)*co(chi)
    X=C["CE"]/rt(1+T*T)
    return X,-X*T
def core(t,chi,j,C):
    O=hip(t,j,C)
    vx,vz=orient_ce(t,chi,j,C)
    wz=C["main_radius"][j]
    cz=wz-O[2]-C["w"]*vz
    cx=-rt(C["OC"]*C["OC"]-cz*cz)
    return O,vx,vz,cx,cz,cx+C["w"]*vx

def f(t,chi,C):
    _,_,_,_,_,arm=core(t,chi,0,C)
    ox=C["dx"]+C["half"]*C["yaw"]*co(C["yaw"]*t)
    oy=2*C["half"]*C["yaw"]*si(C["yaw"]*t)
    return (ox*si(chi)-oy*co(chi))/arm,ox*co(chi)+oy*si(chi)

def fixed_input(X,k,plan,func):
    z=ar(X["body"])[[0,1,5]]
    p=X["position_reconstructed"]
    body=[func(x) for x in z]
    y=ar(plan["fixed_full_input"])
    vals={key:func(k[key]) for key in ("OC","OD","CE","CP","DP","w")}
    out_=dict(**vals,dx=func(y[0]/1000),dz=func(y[1]/1000),beta=func(y[2]),yaw=func(y[5]),
         gamma=[func(float(np.arctan2(-(u["E"][2]-u["C"][2]),u["E"][0]-u["C"][0]))) for u in p],
         body=body,half=func(k["track"]/2.),ORy=func(p[1]["O"][1]),
         main_radius=[func(X["wheels"][j]["radius"]) for j in (0,2)],
         aux=[func(x) for x in k["aux"]],
         signed=[int(g["D_branch"]) for g in X["root"]])
    return out_

def point(t,chi,j,C):
    O,vx,vz,cx,cz,arm=core(t,chi,j,C)
    aa,bb=C["aux"]
    px=cx+C["CP"]/C["CE"]*vx
    pz=cz+C["CP"]/C["CE"]*vz
    d=rt(px*px+pz*pz)
    dx0=(C["OD"]*C["OD"]-C["DP"]*C["DP"]+d*d)/(2*d)
    dz0=C["signed"][j]*rt(C["OD"]*C["OD"]-dx0*dx0)
    dx=(dx0*px-dz0*pz)/d
    dz=(dx0*pz+dz0*px)/d
    c=co(chi);s=si(chi)
    def pp(x,z):return [O[0]+c*x,O[1]+s*x,O[2]+z]
    return dict(**{"O":O,"C":pp(cx,cz),"D":pp(dx,dz),"P":pp(px,pz),"E":pp(cx+vx,cz+vz),
                   "W":pp(arm,cz+C["w"]*vz),
                   "A":pp(cx+(aa*vx-bb*vz)/C["CE"],cz+(aa*vz+bb*vx)/C["CE"])},
            Cx=cx,Cz=cz,P_=d,Ddisc=C["OD"]*C["OD"]-dx0*dx0,CE_x=vx,CE_z=vz,arm=arm)

def arc_proof(C,X):
    R=.5; chir=.004; ball=.002
    psi=abs(float(C["yaw"]))*R
    assert psi<.01274
    ce_delta=[]
    for j in range(2):
        gamma=float(C["gamma"][j]);d=abs(float(C["beta"]))*R if j==0 else 0.
        # On a complex disc, cos has deviation no larger than exp(d)-1.
        cos_min=abs(np.cos(gamma))-(np.exp(d)-1)
        tdiff=d/cos_min**2
        T0=abs(np.tan(gamma))
        max_T=(T0+tdiff)*np.cosh(chir if j==0 else 0.)
        Tdiff=tdiff*np.cosh(chir if j==0 else 0.)+T0*(np.cosh(chir if j==0 else 0.)-1)
        assert cos_min>.98 and max_T<.14
        Xb=float(C["CE"])*max_T*Tdiff/(1-max_T**2)**1.5
        Zb=float(C["CE"])*Tdiff/(1-max_T**2)**1.5
        cz=abs(float(X["position_reconstructed"][j]["C"][2]-X["position_reconstructed"][j]["O"][2]))
        cz_err=abs(float(C["dz"]))*R+float(C["w"])*Zb+5e-10
        oc=float(C["OC"])
        safe=np.sqrt(oc**2-(cz+cz_err)**2)
        Xc=(cz+cz_err)/safe*cz_err+5e-10
        err_arm=Xc+float(C["w"])*Xb
        arm0=float(X["position_reconstructed"][j]["W"][0]-X["position_reconstructed"][j]["O"][0])
        cp_ratio=float(C["CP"]/C["CE"])
        pe=np.hypot(Xc,cz_err)+cp_ratio*np.hypot(Xb,Zb)
        r0=np.linalg.norm(ar(X["position_reconstructed"][j]["P"])-X["position_reconstructed"][j]["O"])
        assert r0-pe>float(C["DP"]-C["OD"]) and r0+pe<float(C["DP"]+C["OD"])
        ce_delta.append(dict(side="LR"[j],ce_x_max_delta_m=Xb,ce_z_max_delta_m=Zb,cx_min_abs_m=safe,cx_delta_m=Xc,
           cz_delta_m=cz_err,longitudinal_W_relative_O_abs_lower_m=abs(arm0)-err_arm,
           OP_norm_real_interval_m=[r0-pe,r0+pe],OD_DP_real_tangency_m=[float(C["DP"]-C["OD"]),float(C["DP"]+C["OD"])]))
    lower=ce_delta[0]["longitudinal_W_relative_O_abs_lower_m"]
    vx=abs(float(C["dx"]))+float(C["half"]*abs(C["yaw"]))*np.cosh(psi)
    vy=float(2*C["half"]*abs(C["yaw"]))*np.sinh(psi)
    F=(vx*np.sinh(chir)+vy*np.cosh(chir))/lower
    dF=F/.0019;dI=vx*np.cosh(chir)+vy*np.sinh(chir)
    assert lower>.13 and F<.001 and R*F<ball and R*dF<.27 and dI<.005
    # Source uncertainty is from prior 1 nm nominal root coordinates.
    # Perturbations are propagated as scalar terms, not a configuration box.
    T0b=1e-8;RefF=(vx*np.sinh(chir)+vy*np.cosh(chir))*1e-7/lower**2
    assert RefF<T0b
    return dict(radius_complex_tau=R,chi_proof_domain_rad=chir,chi_fixed_point_ball_rad=ball,
        variable_bounds=ce_delta,body_oblique_hip_rate_abs_m=[vx,vy],ode_F_bound=F,ode_dF_bound_by_Cauchy=dF,
        Picard_contraction=R*dF,maps_into_ball_bound_rad=R*F,
        nonanalytic_avoidance="|cos γ|>0，1+T²不含零，OC负根解析；纵向 W−O 始终与零分离",
        rolling_integral_bound_m=R*dI,F_geometry_error_guard=1e-8,
        endpoint_chi_source_error_bound=.1*1e-8/(1-.1*dF),
        tail_method="Taylor coefficients at 0, |tail|≤M (tau/R)^(n+1)/(1−tau/R)",
        note="半径为数学复变量的解析性界，非另一个物理进度；区间盒、积分采样和中间姿态均为0")

def endpoint(X,k,plan):
    C=fixed_input(X,k,plan,mp.mpf)
    proof=arc_proof(C,X)
    depth=19;t0=mp.mpf(".1")
    t=Series([0,1]+[0]*(depth-1))
    coef=[mp.mpf(0)]*(depth+1)
    for j in range(depth):
        prefix=Series(coef[:j+1])
        tj=Series(t.c[:j+1])
        coef[j+1]=f(tj,prefix,C)[0].c[j]/(j+1)
    s=Series(coef)
    ff,long=f(t,s,C)
    eq=[s.derivative().c[j]-ff.c[j] for j in range(depth)]
    assert max(abs(x) for x in eq)<mp.mpf("1e-65")
    integers=Series([0]+[long.c[j]/(j+1) for j in range(depth)])
    tail=mp.mpf(proof["chi_fixed_point_ball_rad"])*(t0/proof["radius_complex_tau"])**(depth+1)/(1-t0/proof["radius_complex_tau"])
    phase_tail=mp.mpf(proof["rolling_integral_bound_m"])*(t0/proof["radius_complex_tau"])**(depth+1)/(1-t0/proof["radius_complex_tau"])
    chi=s.at(t0);path=integers.at(t0)
    # Derive the identical initial direction in world coordinates from the
    # same analytic IVP rather than taking a finite difference.
    init=[point(t,s,0,C),point(t,Series([0]*(depth+1)),1,C)]
    a0=[];d0=[]
    for p in init:
        a0.append({k0:[float(x.c[0]) if isinstance(x,Series) else float(x) for x in p[k0]] for k0 in "OCDPEWA"})
        d0.append({k0:[float(x.c[1]) if isinstance(x,Series) else 0. for x in p[k0]] for k0 in "OCDPEWA"})
    f0=[]
    for j,q in enumerate(a0):
        for k0 in q:assert mx(ar(q[k0])-X["position_reconstructed"][j][k0])<1e-12
    assert abs(float(coef[1]))<1e-65
    assert abs(d0[0]["E"][2]+.001)<1e-12
    roots=[point(t0,chi,0,C),point(t0,mp.mpf(0),1,C)]
    roots=[{k0:ar([float(x) for x in v]) if k0 in "OCDPEWA" else float(v) for k0,v in r.items()} for r in roots]
    pitch=lambda R:mp.atan2(-R["CE_z"],R["CE_x"])
    old_ce=[point(mp.mpf(0),mp.mpf(0),j,C) for j in range(2)]
    Lph=-(float(path)+roots[0]["arm"]-float(old_ce[0]["arm"]))/float(C["main_radius"][0]) + float(pitch(roots[0])-pitch(old_ce[0]))
    deltas=np.array([Lph,0.,-(roots[1]["W"][0]-a0[1]["W"][0])/float(C["main_radius"][1]),
                     -(roots[1]["A"][0]-a0[1]["A"][0])/X["wheels"][3]["radius"]])
    proof.update(order=depth,chi_at_0_derivative_rad=float(coef[1]),chi_end_rad=float(chi),chi_Taylor_tail_rad=float(tail),
          chi_series_rad=[str(c) for c in coef],O_L_heading_integral_series_m=[str(c) for c in integers.c],
          O_L_heading_integral_end_m=float(path),O_L_heading_integral_tail_m=float(phase_tail),
          first_unmatched_order=depth,coefficient_equation_error=float(max(abs(x) for x in eq)),
          position_input_guard_m=1e-9,source_error_material="来自9日前专项的冻结点坐标传递误差；半径、轴心和尺度额外保护 1 nm")
    return C,roots,proof,a0,d0,deltas

def prop_bounds(X,k,plan,proof):
    def box(x):
        return iv.mpf(float(x))+iv.mpf([-1e-9,1e-9])
    # Use exact signed motion; rounding - including mm to m - is well within
    # the scalar pad recorded at the inputs.
    V=fixed_input(X,k,plan,box)
    V["dx"],V["dz"],V["beta"],V["yaw"]=(iv.mpf(float(V0)) for V0 in np.asarray(plan["fixed_full_input"])[[0,1,2,5]]*[.001,.001,1.,1.])
    g=proof["endpoint_chi_source_error_bound"]+proof["chi_Taylor_tail_rad"]+1e-14
    chi=iv.mpf(proof["chi_end_rad"])+iv.mpf([-g,g])
    t=iv.mpf(".1")
    def bnd(v):return [np.nextafter(float(v.a),-np.inf),np.nextafter(float(v.b),np.inf)]
    p=[point(t,chi,0,V),point(t,iv.mpf(0),1,V)]
    return [dict(**{name:[bnd(x) for x in v[name]] for name in "OCDPEWA"},Cdisc=bnd(v["Cx"]**2),Ddisc=bnd(v["Ddisc"])) for v in p]

