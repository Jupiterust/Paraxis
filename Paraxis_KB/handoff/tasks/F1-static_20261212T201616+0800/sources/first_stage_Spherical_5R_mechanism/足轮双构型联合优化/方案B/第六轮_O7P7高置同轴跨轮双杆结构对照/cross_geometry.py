"""Frozen G08 transforms and common A/B centerline checks (m, rad, N)."""
import math
import numpy as np
from differential import unit, points, coordinates, cylinder_sdf, pair_distance, inverse, independent, forward_newton
from scipy.spatial.transform import Rotation

EY=np.array([0.,1.,0.])
UP=np.array([0.,0.,1.])
MIR=np.diag([1.,-1.,1.])
VARIANTS=[(.25,{}),(.50,{}),(.75,{}),(.50,{"b":48.}),(.50,{"b":60.}),(.50,{"rho":18.}),
          (.50,{"rho":32.}),(.50,{"phi":90.}),(.50,{"phi":165.}),(.50,{"x":20.}),(.50,{"y":40.}),(.50,{"h":0.})]

def B_seed(name,side,left,xi,override,origin):
    # Nominal parameters are created once in the E0 world-aligned frame.
    # P0 maps that frame to the fixed computational CPE frame.
    p=left["params"]|override
    u=left["u0"]; a=left["v0"]; w=left["w0"]
    P0=left["P0"]
    projection_W=u@(P0.T@left["neutral_joints"]["W"])
    projection_C=u@(P0.T@left["neutral_joints"]["C"])
    o=projection_W+xi*(projection_C-projection_W)
    r0=(o*u+p["h"]*.001*w)
    co,si=np.cos(np.deg2rad(p["phi"])),np.sin(np.deg2rad(p["phi"]))
    rvec=.001*p["rho"]*(co*u+si*np.cross(a,u))
    pair=np.array([r0+.001*p["b"]*a,r0-.001*p["b"]*a])
    cranks=np.array([rvec,MIR@rvec])
    shaft=np.array([a,-MIR@a])
    sole=np.array([[p["x"],p["y"],-42+p["z"]],[p["x"],-p["y"],-42+p["z"]]])*.001
    M=np.eye(3) if side=="L" else MIR
    sign=1 if side=="L" else -1
    g=dict(origin,seed=name,params=p,xi=xi,centerline_station_m=o,rho_m=p["rho"]*.001,
           o=pair@M.T@origin["P0"].T,a=sign*(shaft@M.T@origin["P0"].T),
           e=cranks@M.T@origin["P0"].T,sole_points=sole@M.T)
    g["v"]=np.cross(g["a"],g["e"])
    # Freeze L at theta=0. A/B explicit call budgets start after preparation.
    p0=points(g["e0_q"],g,side)[0]
    g["L"]=np.linalg.norm(p0-g["o"]-g["e"],axis=1)
    g["branch"]=np.sign(np.einsum("ij,ij->i",p0-g["o"],g["v"]))
    return g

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

def stock_cylinders(g,include_wheel=True):
    # Aa2 shape source: local +z goes towards C, local x across the pair.
    frame=np.array([g["P0"]@g["v0"],g["P0"]@g["w0"],g["P0"]@g["u0"]]).T
    objs=[]
    for tag in ("CPE","CPE_other"):
        for k,(_,_,*v) in enumerate(g["stock"][tag]):
            objs.append((f"{tag}.{k}",frame@np.array(v[:3])*.001,frame@np.array(v[3:6]),0.,v[7]*.001,v[6]*.001,0.))
    if include_wheel:
        a=g["wheel_axis_local"]
        W=g["neutral_joints"]["W"];A=g["neutral_joints"]["A"]
        objs+= [("主轮胎环",W,a,-.014,.014,.08350718781016766,.038),("主轮轮毂",W,a,-.01825,.01825,.038,0.),
                 ("辅轮正胎带",A,a,.012,.020,.06416565212421119,.00509),
                 ("辅轮负胎带",A,a,-.020,-.012,.06416565212421119,.00509),
                 ("辅轮中芯",A,a,-.020,.020,.012,.00509)]
    return objs

def box_sdf(p,o,b):
    dd=abs(p-o)-b
    return np.linalg.norm(np.maximum(dd,0),axis=1)+np.minimum(dd.max(axis=1),0.)

def restrictions(g,f,p,c,peer_g=None,order=257):
    ds=[]; wheel=[]; cross=[]
    pair=(p,c,g["o"])
    a=g["wheel_axis_local"];W=g["neutral_joints"]["W"]
    up=f["R"].T@UP if f.get("R") is not None else g["P0"]@UP
    RY,RX,_=coordinates(f["q"],g["side"])
    z=np.array([0.,0.,.014])
    obstacles=g["obstacles"]
    if peer_g is not None and f.get("neighbor") is not None:
        oR,oE=f["neighbor"]; R=f["R"];E=f["Ep"]
        obstacles=obstacles+[(f"邻腿 {tag}",R.T@(oR@x+oE-E),R.T@oR@b,l,h,r,inn)
                              for tag,x,b,l,h,r,inn in peer_g["obstacles"] if tag.startswith("CPE")]
    for i in range(2):
        epsilon=np.sign((g["o"][i]-g["o"].mean(axis=0))@a)
        cross.append(projection(W,a,up,c[i],p[i],epsilon))
        for nm,x,y in (("杆",c[i],p[i]),("曲柄",g["o"][i],c[i])):
            t=np.linspace(0.,1.,order)
            pos=x+t[:,None]*(y-x)
            half_step=np.linalg.norm(y-x)/(2*(order-1))
            def evidence(tag,v,ex=0.):
                idx=int(np.argmin(v))
                q=dict(pair=f"{nm}{i+1}/{tag}",kind=nm,rod=i+1,t_sample=float(t[idx]),point_local_m=pos[idx],
                       signed_sample_mm=float(v[idx]*1000),lower_bound_mm=float(1000*(v[idx]-half_step-ex)),
                       positive_intrusion=bool(v[idx]<-1e-8))
                ds.append(q)
                if tag in ("主轮胎环","主轮轮毂") and nm=="杆":
                    wheel.append(q)
            for tag,o,n,L,H,r,R in obstacles:
                evidence(tag,cylinder_sdf(pos,o,n,L,H,r,R))
            for k,ssd in enumerate(g["stock"]["carrier"]):
                _,_,*v=ssd
                xyz=pos@RY
                cen=np.array([v[0],v[1],v[2]+v[-1]/2])*.001
                evidence(f"I研究盒{k+1}",box_sdf(xyz,cen,np.array(v[-3:])*.0005))
            local=(pos@RY-z)@RX+z
            evidence("A板",extrude_sdf(local,g["board_poly_m"],-.05,-.042))
            if f.get("R") is not None:
                h=(pos@f["R"].T+f["Ep"])[:,2]
                idx=int(np.argmin(h))
                # Ground is a plane so endpoints give the exact minimum.
                ds.append(dict(pair=f"{nm}{i+1}/地面",kind=nm,rod=i+1,t_sample=float(t[idx]),point_local_m=pos[idx],
                     signed_sample_mm=float(h[idx]*1000),lower_bound_mm=float(h[idx]*1000),positive_intrusion=bool(h[idx]<-1e-8)))
    for label,a0,b0,c0,d0 in (("杆/对杆",c[0],p[0],c[1],p[1]),("曲柄/对曲柄",g["o"][0],c[0],g["o"][1],c[1]),
              ("杆1/对曲柄",c[0],p[0],g["o"][1],c[1]),("杆2/对曲柄",c[1],p[1],g["o"][0],c[0])):
        d=pair_distance(a0,b0,c0,d0)
        ds.append(dict(pair=label,kind="成对中心线",signed_sample_mm=1000*d,lower_bound_mm=1000*d,
                       positive_intrusion=bool(d<1e-10),relative_radius=True))
    margin=min(ds,key=lambda x:x["lower_bound_mm"])
    wmin=min(wheel,key=lambda x:x["lower_bound_mm"])
    s=[d["signed_side_gap_mm"] for x in cross for d in x["material"] if d["signed_side_gap_mm"] is not None]
    # Rod-rod and rod-crank need allocated combined radii (not universally half).
    rr=next(d["lower_bound_mm"] for d in ds if d["pair"]=="杆/对杆")
    station=min(d["lower_bound_mm"] for d in ds if d["kind"]=="杆")
    lr=min(rr/2.,station)
    return dict(projection=cross, min_side_gap_mm=min(s,default=None),min_rod_mainwheel=wmin,min_all_proxy=margin,
                nominal_rod_radius_ceiling_with_other_crank_zero_mm=max(0.,lr),
                rod_radius_rule="r_rod ≤ min(定件净距,双同径杆中心距/2,杆-异曲柄中心距−r_crank)−余量；接头与包络待定",
                hard_hits=[d for d in ds if d["positive_intrusion"]],
                proxy_pairs=ds,world_context="同帧世界" if f.get("R") is not None else "仅局部，地面和邻腿未知",
                max_distance_sample_error_mm=max(float(np.linalg.norm(p[i]-c[i]))*1000/(2*(order-1)) for i in range(2)))

