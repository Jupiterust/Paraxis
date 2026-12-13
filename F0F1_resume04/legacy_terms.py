from ports import native
"""Static source slices, no archived top-level execution. See build.json."""
import numpy as np, math
from scipy.spatial.transform import Rotation
from types import SimpleNamespace
EX,EY,EZ=np.eye(3)
MIR=np.diag([1.,-1.,1.])
H=.014
Z=.014*EZ
WRAP=lambda x:(x+np.pi)%(2*np.pi)-np.pi
GeometryEvidenceError=ValueError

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

@native("n16_inverse")
def inverse(g,q,load=None):
    __import__('ports').enter(locals())
    assert load is None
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
    assert (disc>0).all() and (abs(K/np.sqrt(mass))<1).all()
    alpha=np.arccos(K/np.sqrt(mass))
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

def overlap_radial(w,v,a,limit):
    """Closed interval of t where orthogonal distance to a line <= limit."""
    d=w-(w@a)*a; e=v-(v@a)*a
    A=e@e; B=d@e; C=d@d-limit*limit
    if A<=1e-28:
        return (0.,1.) if C<=0 else None
    center=-B/A
    # Vertex form avoids cancellation where the shaft-axis passing point
    # is near the rim. Floating ambiguity within 1e-14 m² is kept separate.
    h=limit*limit-np.linalg.norm(d+center*e)**2
    if h<0:
        return None
    dt=np.sqrt(h/A)
    lo,hi=max(0.,center-dt),min(1.,center+dt)
    return (lo,hi) if lo<=hi else None

def without_inner(outer,inner):
    if outer is None:return []
    if inner is None:return [outer]
    A,B=outer; a,b=inner
    return [(l,h) for l,h in ((A,min(B,a)),(max(A,b),B)) if h>=l]

def projection(wheel,a,up,start,end,epsilon):
    w=start-wheel; v=end-start
    disk=overlap_radial(w,v,a,.08350718781016766)
    hts=None
    if disk is not None:
        up=unit(up-(up@a)*a)
        hts=[float(up@(w+t*v)) for t in disk]
    crosses=disk is not None and disk[0]>1e-12 and disk[1]<1.-1e-12 and disk[1]-disk[0]>1e-12 and hts[0]>1e-10 and hts[1]<-1e-10
    if disk is None:tag="投影空集"
    elif disk[1]-disk[0]<=1e-12:tag="相切"
    elif disk==(0.,1.):tag="整杆在投影内"
    elif disk[0]<=1e-12 or disk[1]>=1.-1e-12:tag="至少一眼在投影区"
    elif crosses:tag="上方进入，下方离开"
    else:tag="有交段，未满足上进下出"
    inner=overlap_radial(w,v,a,.038)
    collections=[("胎环",without_inner(disk,inner),.014),("轮毂",[] if inner is None else [inner],.01825)]
    side=[]
    for kind,intervals,half in collections:
        vals=[(epsilon*(w+t*v)@a-half,t) for lo,hi in intervals for t in (lo,hi)]
        gap,t=min(vals,default=(None,None))
        side.append(dict(component=kind,t_intervals=intervals,signed_side_gap_mm=1000*gap if gap is not None else None,t_tight=t))
    return dict(side=int(epsilon),disk_t=disk,disk_status=tag,entry_exit_vertical_mm=None if hts is None else np.asarray(hts)*1000.,
                full_cross=bool(crosses),material=side)

def xy_polygon_sdf(q,poly):
    a,b=poly,np.roll(poly,-1,axis=0)
    off=q[:,None,:]-a
    d=b-a
    z=np.clip(np.einsum("nki,ki->nk",off,d)/np.einsum("ki,ki->k",d,d),0.,1.)
    mag=np.linalg.norm(off-z[...,None]*d,axis=-1).min(axis=1)
    y=q[:,1,None]
    pred=(a[:,1]>y)!=(b[:,1]>y)
    dx=np.divide(b[:,0]-a[:,0],b[:,1]-a[:,1],out=np.zeros(len(a)),where=(b[:,1]!=a[:,1]))
    second=q[:,0,None]<(a[:,0]+(y-a[:,1])*dx)
    return np.where(np.count_nonzero(pred&second,axis=1)%2,-mag,mag)

def extrude_sdf(q,poly,zmin,zmax):
    a=xy_polygon_sdf(q[:,:2],poly)
    b=np.maximum(zmin-q[:,2],q[:,2]-zmax)
    return np.hypot(np.maximum(a,0),np.maximum(b,0))+np.minimum(np.maximum(a,b),0.)

def box_sdf(p,o,b):
    dd=abs(p-o)-b
    return np.linalg.norm(np.maximum(dd,0),axis=1)+np.minimum(dd.max(axis=1),0.)

def obstacle_list(g,f,peer):
    W,A=g["neutral_joints"]["W"],g["neutral_joints"]["A"]
    a=g["aw"]
    props=list(g["rail"])+[
        ("主轮胎环",W,a,-.014,.014,.08350718781016766,.038),("主轮轮毂",W,a,-.01825,.01825,.038,0.),
        ("辅轮正带",A,a,.012,.020,.06416565212421119,.00509),("辅轮负带",A,a,-.020,-.012,.06416565212421119,.00509),
        ("辅轮中芯",A,a,-.020,.020,.012,.00509)]
    use_world=f.get("R") is not None and f.get("actual_joints") is not None
    if use_world:
        R,E=f["R"],f["Ep"]
        for tag,keys,d in (("DP",("D","P"),.007),("OC",("C","O"),.006),("OD",("D","O"),.006)):
            J=f["actual_joints"]
            if "O" not in J and tag in ("OD","OC"):continue
            v,w=(R.T@(J[k]-E) for k in keys)
            props.append((tag,v,unit(w-v),0.,np.linalg.norm(w-v),d,0.))
    near=f.get("neighbor")
    if use_world and near is not None:
        nr,ne=near["R"],near["Ep"]
        props.extend(("邻腿"+label,R.T@(nr@v+ne-E),R.T@(nr@b),lo,hi,r,inside)
                     for label,v,b,lo,hi,r,inside in peer["rail"])
        J=near["actual_joints"]
        for label,lo,hi,r,inr,p0 in (("邻腿主轮胎环",-.014,.014,.08350718781016766,.038,"W"),
                                     ("邻腿主轮毂",-.01825,.01825,.038,0.,"W"),
                                     ("邻腿辅轮占位",-.020,.020,.06416565212421119,0.,"A")):
            props.append((label,R.T@(J[p0]-E),R.T@nr@peer["aw"],lo,hi,r,inr))
        v,w=(R.T@(J[k]-E) for k in ("D","P"))
        props.append(("邻腿DP",v,unit(w-v),0.,np.linalg.norm(w-v),.007,0.))
    py,roll,_=coordinates(f["q"],g["side"])
    def evaluation(x):
        v={tag:cylinder_sdf(x,pos,b,lo,hi,r,inside) for tag,pos,b,lo,hi,r,inside in props}
        xp=x@py
        z=np.array([0.,0.,.014])
        for j,(_,_,*b) in enumerate(g["stock"]["carrier"],1):
            c=np.array([b[0],b[1],b[2]+b[-1]/2])*.001
            v[f"I盒{j}"]=box_sdf(xp,c,np.array(b[-3:])*.0005)
        v["A板"]=extrude_sdf((xp-z)@roll+z,g["board_poly_m"],-.05,-.042)
        if use_world:
            v["地面"]=(x@R.T+E)[:,2]
        if use_world and near is not None and "q" in near:
            near_p,near_r,_=coordinates(near["q"],peer["side"])
            yp=((x@R.T+E-ne)@nr)@near_p
            v["邻腿A板"]=extrude_sdf((yp-z)@near_r+z,peer["board_poly_m"],-.05,-.042)
        return v
    return evaluation,use_world,props

def min_witness(xs, n, measure, radius, tag, seg, r, store, allow=(), axial_length=None):
    X=np.linspace(xs[0],xs[1],n)
    uncertainty=np.linalg.norm(xs[1]-xs[0])*1000/(2*(n-1))
    for name,val in measure(X).items():
        if name in allow:continue
        i=int(val.argmin())
        e=0. if name=="地面" else uncertainty
        d=float(val[i]*1000)
        point=X[i]
        rec=dict(piece=tag, rod=r, section=seg, obstacle=name,sample=i,sample_t=i/(n-1),
                 point_comp_mm=point*1000, signed_sample_mm=d,lower_mm=d-e,uncertainty_mm=e,
                 shape_proxy_outer_radius_mm=radius,
                 residual_proxy_lower_mm=d-e-radius, axis_witness_in_obstacle=d < -1e-5)
        # Summaries of this same frozen sample vector only. Include ties.
        if n==1025 and tag in ("杆轴中心线","曲柄中心线"):
            assert val.shape==(n,) and np.isfinite(val).all()
            rec["second_mm"]=float(np.partition(val,1)[1]*1000)
            if tag=="杆轴中心线":
                assert axial_length is not None
                station=axial_length*(np.arange(n)/(n-1))
                mask=np.minimum(station,axial_length-station)>=.048
                assert mask.any()
                rec["tube_min_mm"]=float(val[mask].min()*1000)
        store.append(rec)

def pins(g,f,k):
    py,roll,_=coordinates(f["q"],g["side"])
    dirs={"crank":Rotation.from_rotvec(-g["a"]*k["theta_rad"][:,None]).apply(k["n"]),
          "sole":-k["n"]@py@roll}
    py0,rx0,_=coordinates(g["e0_q"],g["side"])
    p0,_=points(g["e0_q"],g,g["side"])
    n0=(p0-g["o"]-g["e"])/g["L"][:,None]
    zero={"crank":n0,"sole":-n0@py0@rx0}
    records=[]
    for label in ("sole","crank"):
        for i,a in enumerate((EY,EY) if label=="sole" else g["a"]):
            v,ref=dirs[label][i],zero[label][i]
            theta=math.degrees(math.atan2(v@a,np.linalg.norm(np.cross(a,v))))
            ang=math.degrees(math.atan2(a@np.cross(ref,v),ref@v-(a@v)*(a@ref)))
            records.append(dict(end=label,rod=i+1,axis=a,signed_tilt_deg=theta,free_spin_deg=ang,
                           install_ref_E0=ref,local_dir=v,rod_signed_N=k["f_N"][i] if "f_N" in k else None,
                           scope="固定销坐标的需求。真实偏摆容量和外壳首碰待实物接口"))
    return records

@native("n16_proxy")
def geometry(g,f,k,peer,n=1025):
    __import__('ports').enter(locals())
    R,E=f.get("R"),f.get("Ep")
    up=R.T@EZ if R is not None else g["P0"]@EZ
    p,c=k["p_m"],k["c_m"]
    evaluator,use_world, props=obstacle_list(g,f,peer)
    a=g["aw"]; w=g["neutral_joints"]["W"]
    new=g["seed"].startswith("N")
    geom=[]
    projection_rows=[]
    raw=[]
    segmented=[]
    counterpart=[]
    for i in range(2):
        eps=np.sign((g["o"][i]-g["center"])@a)
        projection_rows.append(projection(w,a,up,c[i],p[i],eps))
        min_witness((c[i],p[i]),n,evaluator,0.,"杆轴中心线","全段",i+1,raw,axial_length=g["L"][i])
        min_witness((g["o"][i],c[i]),n,evaluator,0.,"曲柄中心线","全段",i+1,raw)
        v=c[i]; y=p[i]
        def X(s):return v+(y-v)*s/g["L"][i]
        L=g["L"][i]
        items=[(0,0,11.9,"曲柄眼包络"),(.011,.0365,6.25,"曲柄侧颈"),(.0365,.043,8.,"曲柄侧尾"),
               (.043,.048,9.,"曲柄侧转接"),(.048,L-.048,4.,"中间管体"),
               (L-.048,L-.043,9.,"足板端转接"),(L-.043,L-.0365,8.,"足板端尾"),
               (L-.0365,L-.011,6.25,"足板端颈"),(L,L,11.9,"足板眼包络")]
        for u0,u1,rr,label in items:
            if u1>=u0:
                min_witness((X(u0),X(u1)),65,evaluator,rr,label,[1000*u0,1000*u1],i+1,segmented)
        outward=g["physical_outward"][i]
        py,rx,_=coordinates(f["q"],g["side"])
        for tag,O,ax in (("曲柄",c[i],outward),("足板",p[i],py@rx@EY)):
            for sign in (-1,1):
                endpoints=tuple(O+sign*x*.001*ax for x in (17,29))
                min_witness(endpoints,65,evaluator,8.,tag+"工具代理",f"{sign:+d} 17–29 mm",i+1,geom)
        # A 10-mm radius housing, short inward from each output plane, is
        # compared as a shape diagnostic, with no assumption of commercial fit.
        a0=g["o"][i]
        for label,l0,l1,rad in (("壳体代理",-16,0,10),("近站座代理",9,15,8),("远站座代理",27,33,8)):
            endpoints=tuple(a0+x*.001*outward for x in (l0,l1))
            min_witness(endpoints,65,evaluator,rad,label,[l0,l1],i+1,geom)
        # Allocate a fixed CPE-normal bridge above the two split pad bands.
        # Intentional pad contacts are confined to the signed z-range; the
        # bridge shape is merely an assumed stub, separated from contact.
        if new:
            root=g["F"]+.008*g["nw"]
            shaft=g["o"][i]-.016*outward
            mid=root+((shaft-root)@a)*a
            min_witness((root,mid),65,evaluator,2.,"横桥试算",[8,g["h_mm"]],i+1,geom)
            min_witness((mid,shaft),65,evaluator,2.,"法向连接试算",[8,g["h_mm"]],i+1,geom)
    for name,x,y,u,v in (("两杆",c[0],p[0],c[1],p[1]),("两曲柄",g["o"][0],c[0],g["o"][1],c[1]),
                         ("杆1对曲柄2",c[0],p[0],g["o"][1],c[1]),("杆2对曲柄1",c[1],p[1],g["o"][0],c[0])):
        counterpart.append(dict(pair=name,centerline_distance_mm=1000*pair_distance(x,y,u,v)))
    best=lambda pool:min(pool,key=lambda m:m["lower_mm"])
    rods=[m for m in raw if m["piece"]=="杆轴中心线"]
    cranks=[m for m in raw if m["piece"]=="曲柄中心线"]
    cpe=lambda m:m["obstacle"].startswith("CPE")
    wheel=lambda m:m["obstacle"] in ("主轮轮毂","主轮胎环")
    hits=[z for z in raw if z["axis_witness_in_obstacle"]]
    # Intrusion of a rod axis alone does not locate material in a hollow tube.
    # A contained cross section in a named solid gives a stronger proxy witness.
    for z in hits:
        z["solid_proxy_witness"] = z["piece"]=="曲柄中心线" or z["signed_sample_mm"] < -11.9
        if z["piece"]=="杆轴中心线" and not z["solid_proxy_witness"]:
            i=z["rod"]-1
            t=z["sample_t"]
            s0=g["L"][i]*t
            nearest=min(s0,g["L"][i]-s0)
            if nearest>=.048:
                d=(p[i]-c[i])/g["L"][i]
                v=unit(np.cross(d,EY)) if abs(d@EY)<.99 else unit(np.cross(d,EX))
                u=np.cross(d,v)
                aa=np.arange(24)*math.pi/12
                x=np.array(z["point_comp_mm"])*.001+.0035*(np.cos(aa)[:,None]*v+np.sin(aa)[:,None]*u)
                vv=evaluator(x)[z["obstacle"]]
                off=int(vv.argmin())
                z.update(ring_min_m=vv[off],ring_arg=off,orientation_axis=float(d@EY))
                if vv[off] < -1e-8:
                    z["solid_proxy_witness"]=True
                    z["tube_annulus_mm"]=x[off]*1000
                    z["tube_annulus_signed_mm"]=float(vv[off]*1000)
    model_structural=[z for z in geom if "工具" not in z["piece"]]
    tools=[z for z in geom if "工具" in z["piece"]]
    pivot_projection=[z for zz in projection_rows for z in zz["material"] if z["signed_side_gap_mm"] is not None]
    side_min=min((z["signed_side_gap_mm"] for z in pivot_projection),default=None)
    radial_stations=[m for m in geom if m["piece"] in ("近站座代理","远站座代理")]
    vol_limit=lambda s:min(s,key=lambda row:row["residual_proxy_lower_mm"])
    return dict(crossing=projection_rows,min_wheel=best([z for z in rods if wheel(z)]),min_cpe=best([z for z in raw if cpe(z)]),
                min_crank=best(cranks),min_overall=best(raw),min_side_mm=side_min,axis_hits=hits,
                segment_tight=vol_limit(segmented),structure_tight=vol_limit(model_structural),tool_tight=vol_limit(tools),
                by_pair_axis=raw,by_segment=segmented,mounts_and_tools=geom,counterpart=counterpart,
                finite_circle_station_OD_limit_mm=2*min(z["lower_mm"] for z in radial_stations),
                trial_total_axial_width_mm=g["width_mm"]+66.,
                scope="已查同帧世界DP、地面与邻腿代理" if use_world else "局部映射，无世界地面和邻腿；OC/OD、活动支承细节及完整机构扫掠待核")

@native("proxy_from_points")
def distance_components_from_points(design, world, hip):
    __import__('ports').enter(locals())
    """Exact same 13 distances, using rigid invariance and cached points."""
    c, d, p, e, w, a = np.moveaxis(np.asarray(world) - np.asarray(hip)[..., None, :], -2, 0)
    def norm(v):
        return np.linalg.norm(v, axis=-1)

    def segment(target, lo, hi):
        delta = hi - lo
        p = np.sum((target - lo) * delta, axis=-1)
        t = np.clip(p / np.maximum(np.sum(delta * delta, axis=-1), 1e-10), 0., 1.)
        return norm(target - lo - t[..., None] * delta)

    O = np.zeros_like(c)
    near_C = c * .084562 / design.lengths[0]
    near_D = d * .084562 / design.lengths[1]
    r, ra = design.radius, design.aux_radius
    return np.stack((
        segment(O, c, e)-.060, segment(O, d, p)-.060, segment(w, d, p)-r-.007,
        segment(w, near_C, c)-r-.007, segment(w, near_D, d)-r-.007,
        norm(w)-r-.053, norm(w-e)-r-.05, norm(a-w)-ra-r,
        segment(a, d, p)-ra-.007, norm(a)-ra-.053, segment(a, near_D, d)-ra-.007,
        norm(a-e)-ra-.05, segment(e, d, p)-.057), axis=-1)

def near(actual, expected, tolerance, label):
    error = float(np.max(np.abs(np.asarray(actual) - np.asarray(expected))))
    if not math.isfinite(error) or error > tolerance:
        raise GeometryEvidenceError(f"{label}: residual {error:.9g} exceeds {tolerance:.9g}")

def spherical_ray(q):
    phi, theta = q
    sp, cp = math.sin(phi), math.cos(phi)
    st, ct = math.sin(theta), math.cos(theta)
    ray = np.array([st * sp, ct, -st * cp])
    derivatives = np.array([[st * cp, ct * sp],
                            [0., -st],
                            [st * sp, -ct * cp]])
    return ray, derivatives

def columns_cross(left, right):
    return np.cross(left.T, right).T

def differentiate_leg(design, q, points, hip, normal, world_from_body):
    d = design
    R = np.asarray(world_from_body, dtype=float)
    near(R.T @ R, np.eye(3), 2e-12, "body rotation orthogonality")
    near(np.linalg.det(R), 1., 2e-12, "body rotation handedness")
    if not 0 < d.fraction < 1 or min(d.oc, d.od, d.ce, d.dp) <= 0 or abs(d.branch) != 1:
        raise GeometryEvidenceError("invalid lengths or frozen assembly pole")
    if np.shape(q) != (2, 2) or np.shape(points) != (6, 3):
        raise GeometryEvidenceError("expected two spherical rays and six named points")
    C, D, P, E, W, A = np.asarray(points, dtype=float)
    O = np.asarray(hip, dtype=float)
    normal = np.asarray(normal, dtype=float)
    u, du = spherical_ray(q[0])
    v, dv = spherical_ray(q[1])
    near(C - O, d.oc * (R @ u), 2e-9, "OC ray")
    near(D - O, d.od * (R @ v), 2e-9, "OD ray")

    raw = np.cross(u, v)
    length = float(np.linalg.norm(raw))
    if length <= 1e-6 or abs(raw[1]) <= 1e-10:
        raise GeometryEvidenceError("leg plane or sign is unresolved")
    sign = 1. if raw[1] < 0. else -1.
    n = sign * (R @ raw) / length
    near(normal, n, 2e-10, "signed leg normal")

    raw_derivative = np.column_stack((columns_cross(du, v), np.cross(u, dv.T).T))
    dn = sign * ((np.eye(3) - np.outer(n, n)) @ R @ raw_derivative) / length
    JC = np.column_stack((d.oc * (R @ du), np.zeros((3, 2))))
    JD = np.column_stack((np.zeros((3, 2)), d.od * (R @ dv)))

    cp, dp = P - C, P - D
    near(np.linalg.norm(cp), d.fraction * d.ce, 2e-9, "CP length")
    near(np.linalg.norm(dp), d.dp, 2e-9, "DP length")
    near(n @ (P - O), 0., 2e-9, "coplanarity")
    signed_root = float(np.cross(D - C, P - C) @ n)
    if signed_root * d.branch <= 1e-10:
        raise GeometryEvidenceError("wrong or ambiguous P circle branch")
    M = np.stack((cp, dp, n))
    row_scale = np.linalg.norm(M, axis=1)
    if min(row_scale) <= 1e-9:
        raise GeometryEvidenceError("degenerate lower-loop rows")
    Mn = M / row_scale[:, None]
    smin = float(np.linalg.svd(Mn, compute_uv=False)[-1])
    if smin <= 1e-8:
        raise GeometryEvidenceError("P closure Jacobian is singular")
    rhs = np.stack((cp @ JC, dp @ JD, -(P - O) @ dn))
    JP = np.linalg.solve(Mn, rhs / row_scale[:, None])
    near(M @ JP, rhs, 2e-10, "differential P closure")
    JE = JC + (JP - JC) / d.fraction
    e = (E - C) / d.ce
    de = (JE - JC) / d.ce
    near(E, C + cp / d.fraction, 2e-9, "E attachment")
    near(np.linalg.norm(e), 1., 2e-10, "CE axis")
    near(W, C + d.wheel_ratio * (E - C), 2e-9, "main-wheel dependency")
    h, k = d.caster
    near(A, C + h * e + k * np.cross(n, e), 2e-9, "auxiliary-wheel dependency")
    JW = JC + d.wheel_ratio * (JE - JC)
    JA = JC + h * de + k * (columns_cross(dn, e) + np.cross(n, de.T).T)

    y, dy = -n, -dn
    z = np.cross(e, y)
    dz = columns_cross(de, y) + np.cross(e, dy.T).T
    angular = .5 * (np.cross(e, de.T) + np.cross(y, dy.T) + np.cross(z, dz.T)).T
    near(np.cross(angular.T, e).T, de, 2e-9, "CPE angular compatibility")
    near(np.cross(angular.T, y).T, dy, 2e-9, "CPE signed normal rate")
    J = np.stack((JC, JD, JP, JE, JW, JA))
    return J, angular, dict(lower_scaled_smin=smin, signed_P_branch_m2=signed_root,
                            plane_cross_norm=length)

def upper_drive(q, groups_deg, phase_rad):
    """Analytic signed J1/J5 chart, same sign order as the archive."""
    q = np.asarray(q, dtype=float)
    angle = np.empty((2, 2, 2))
    inverse_transpose = np.zeros((2, 4, 4))
    card = []
    signs = np.array([-1., 1.])
    for g, (alpha, beta) in enumerate(np.deg2rad(groups_deg)):
        for side in range(2):
            phi, theta = q[side, g]
            st, ct = math.sin(theta), math.cos(theta)
            sa, sb = math.cos(alpha), math.sin(beta)
            cb = math.cos(beta)
            if abs(st * sb) <= 1e-10:
                raise GeometryEvidenceError("singular upper chart denominator")
            c = (-sa - signs * cb * ct) / (sb * st)
            c0 = -sa / sb
            margin = 1. - c * c
            if min(margin) <= 1e-10 or abs(c0) >= 1.:
                raise GeometryEvidenceError("upper signed branch is not resolved")
            gain = (signs * cb + sa * ct) / (sb * st**2 * np.sqrt(margin))
            V = np.column_stack((np.ones(2), gain))
            if abs(gain[1] - gain[0]) <= 1e-9:
                raise GeometryEvidenceError("upper drive map is singular")
            angle[side, g] = phi - phase_rad[g] - np.arccos(c) + math.acos(c0)
            i = 2 * g
            inverse_transpose[side, i:i + 2, i:i + 2] = np.linalg.solve(V.T, np.eye(2))
            card.append(dict(side=side, group=g, closure_discriminant=margin.tolist(), gain=gain.tolist()))
    return angle.reshape(8), inverse_transpose, card
