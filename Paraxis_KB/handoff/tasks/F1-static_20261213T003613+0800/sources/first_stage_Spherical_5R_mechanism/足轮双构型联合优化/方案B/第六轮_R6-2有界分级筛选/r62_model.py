"""Kinematics, contact assembly and solver accounting for R6-2."""
from collections import Counter
from dataclasses import replace
import json
import sys

import numpy as np
from scipy import sparse
from scipy.optimize import linprog, minimize, root_scalar
from scipy.spatial.transform import Rotation

from r62_catalog import HERE, ROOT

sys.path.insert(0, str(ROOT))
import paraxis_contact_model as m
import paraxis_round4_lateral as lat
import paraxis_stage_b_geometry as geo
import paraxis_stage_b_ankle as ankle
import paraxis_stage_e_ankle as e3
import paraxis_staged_foot as foot
import search_footwheel as planar
from screen_planar_stance import intersect_from_origin

CAP = 11.16
SHORT = 30.47
MU = .45
G = 9.81
UP = np.array([0.,0.,1.])
H = .05
SOLID = (-.150,.030,.05)
BASE_ROW = geo.BASE.row
SIDES = planar.constants(BASE_ROW[:10])[2:]
ANCHORS = (-.012,-.020,.012,.020)
PREP_PHASES = ((45.,5.),(50.,10.))
FACE = np.column_stack((np.cos(np.arange(8)*np.pi/4),
                        np.sin(np.arange(8)*np.pi/4),
                        np.full(8,-MU*np.cos(np.pi/8))))
TOL = 5e-5

class BudgetLimit(RuntimeError):
    pass

class Budget:
    def __init__(self, stage, maximum, prior=0):
        self.stage, self.maximum, self.prior = stage, maximum, prior
        self.counts = Counter()
        self.per_candidate = Counter()
        self.entry = "setup"
        self.candidate_cap = None
        self.start_count = 0
        self.path = HERE/f"R6-2_调用_{stage}.jsonl"

    @property
    def count(self):
        return sum(self.counts.values())

    def select(self, label, limit=None):
        self.entry,self.candidate_cap,self.start_count = label,limit,self.count

    def run(self, category, f, *args, **kwargs):
        if self.count>=self.maximum or self.prior+self.count>=24000:
            raise BudgetLimit(f"{self.stage} budget exhausted")
        if self.candidate_cap is not None and self.count-self.start_count>=self.candidate_cap:
            raise BudgetLimit(f"{self.entry} allowance exhausted")
        self.counts[category]+=1
        self.per_candidate[self.entry]+=1
        number=self.count
        status="exception"
        iterations=None
        try:
            result=f(*args,**kwargs)
            status=int(getattr(result,"status",0 if getattr(result,"converged",True) else 1))
            nit=getattr(result,"nit",getattr(result,"iterations",None))
            iterations=int(nit) if nit is not None else None
            return result
        finally:
            with self.path.open("a",encoding="utf-8") as log:
                log.write(json.dumps(dict(call=number, stage=self.stage,config=self.entry,
                    method=category,status=status,iterations=iterations),ensure_ascii=False)+"\n")

    def lp(self, system, method="highs"):
        label={"highs":"LP_HiGHS","highs-ipm":"LP_HiGHS_IPM","highs-ds":"LP_HiGHS_DS"}[method]
        return self.run(label,linprog,system["obj"],A_ub=system.get("ub"),
                        b_ub=system.get("u"),A_eq=system["eq"],b_eq=system["b"],
                        bounds=system["bounds"],method=method,
                        options={"primal_feasibility_tolerance":1e-8,
                                 "dual_feasibility_tolerance":1e-8})

    def optimize(self, objective, x, bounds, constraints=(), iterations=70):
        return self.run("SLSQP",minimize,objective,x,method="SLSQP",bounds=bounds,
                        constraints=constraints,options={"maxiter":iterations,"ftol":3e-8})

    def root(self, fun, bracket):
        return self.run("Brent_scalar",root_scalar,fun,bracket=bracket,method="brentq",xtol=2e-8,maxiter=60)

    def summary(self):
        return dict(calls=self.count, methods=dict(self.counts),per_configuration=dict(self.per_candidate))

def make_design(record):
    if "row" in record:
        row=np.zeros(max(len(record["row"]),22))
        row[:len(record["row"])]=record["row"]
        d=m.Design(record["id"],row)
        return d if min(d.lengths)>0 and d.branch==SIDES[2] else None
    oc,od,ce,dp,ratio,r,w,a0,ra,a1=record["params"]
    e=np.array([0.,-750.])
    c,okc=intersect_from_origin(e,oc,ce,SIDES[0])
    p=c+ratio*(e-c)
    d,okd=intersect_from_origin(p,od,dp,SIDES[1])
    if not (okc and okd) or np.sign(planar.cross(d-c,p-c))!=SIDES[2]:
        return None
    row=np.zeros(22)
    row[:13]=[oc,od,planar.azimuth(c),planar.azimuth(d),ratio,r,w,450.,0.,0.,a0,ra,a1]
    return m.Design(record["id"],row)

def track_cases(record):
    track=record.get("track",.4)
    return (("coupled",track),("fixed",.4)) if record.get("compact") else (("nominal",track),)

def scenario(record, feet, active=50.,theta=10.,height=.8):
    return lat.Scenario(track=record.get("track",.4),foot_track=feet,width=.10,
                        theta=theta,height=height,mass=15.,drive_window=active)

def points_on_tyre(center,n,radius,positions):
    projected=UP-n*n[2]
    length=np.linalg.norm(projected)
    if length<1e-8:
        return np.empty((0,3))
    return center-radius*projected/length+np.asarray(positions)[:,None]*n

def wheel_contacts(st,d):
    normals=st["gg"]["norm"][0]
    main,aux=[],[]
    for j,n in enumerate(normals):
        pos=[-.014*np.sign(n[2])] if abs(n[2])>1e-10 else [0.]
        main.append(points_on_tyre(st["xyz"][j,4],n,d.radius,pos))
        aux.append(points_on_tyre(st["xyz"][j,5],n,d.aux_radius,ANCHORS))
    return main,aux

def world_state(d,sc,q,origin,rotation,feet=None):
    local,n,regular=m.leg_geometry(d,q)
    if not np.all(regular):
        return None
    hip=np.array([[0.,-sc.track/2,0.],[0.,sc.track/2,0.]])@rotation.T+origin
    xyz=local@rotation.T+hip[:,None,:]
    n=n@rotation.T
    q_act,_=m.spherical(q,d)
    if not np.isfinite(q_act).all():
        return None
    masses,weights=m.link_mass_points(d,xyz,hip)
    cm=(masses*weights[:,:,None]).sum(axis=(0,1))+3.12*hip.sum(axis=0)
    cm+=(15.-6.24-weights.sum())*(origin+rotation@[0.,0.,.075])
    sole=xyz[:,3] if feet is None else feet
    gg=dict(q=[q],world_R=[rotation],hip=[hip],points=[xyz],norm=[n],feet=[sole],com=[cm/15.])
    return geo.state(d,gg,sc)

def stance_geometry(d,sc,pose,feet=None):
    try:
        g=geo.geometry(d,np.asarray(pose),sc,feet,mark_only=True)
    except (FloatingPointError,ValueError,np.linalg.LinAlgError):
        return None
    if not g["reg"][0] or not np.isfinite(g["points"]).all():
        return None
    return g

def flat_endpoints(d,sc):
    r=d.radius
    a=d.caster_offset
    cpe=d.lengths[2]
    direction=np.array([a[0]-d.wheel_ratio*cpe,a[1]])
    denominator=np.linalg.norm(direction)
    if abs(d.aux_radius-r)>denominator or denominator<1e-12:
        return []
    shift=np.arctan2(direction[1],direction[0])
    t=np.arcsin((d.aux_radius-r)/denominator)
    angles=[t-shift,np.pi-t-shift]
    out=[]
    for angle in angles:
        evec=np.array([np.cos(angle),np.sin(angle)])*cpe
        cz=r-.450-d.wheel_ratio*evec[1]
        if abs(cz)>=d.lengths[0]:
            continue
        for sign in (-1,):
            c=np.array([sign*np.sqrt(d.lengths[0]**2-cz*cz),cz])
            dpoint,valid=intersect_from_origin(c+d.row[4]*evec,d.lengths[1],d.lengths[3],SIDES[1])
            if not valid:
                continue
            phases=np.deg2rad([planar.azimuth(c),planar.azimuth(dpoint)])
            q=m.orientations(np.tile(phases,(2,1)))
            check=m.leg_geometry(d,q)[0][0,3,[0,2]]
            if np.max(abs(check-(c+evec)))>TOL:
                continue
            st=world_state(d,sc,q,np.array([0.,0.,.450]),np.eye(3))
            if st is None:
                continue
            net=st["xyz"][:,3,2]-.05
            active=max(abs(np.rad2deg(st["phase"])))
            if min(net)>=.02-TOL and active<=sc.drive_window+1e-6:
                out.append((st,float(min(net))))
    return sorted(out,key=lambda x:max(abs(x[0]["phase"])))

def mask_grid(shape, full=True):
    # Tilings use the actual clipped material rectangles to bound cell pressure.
    if shape=="slot32":
        width,depth=.032,.020
    elif shape=="slot36":
        width,depth=.036,.022
    else:
        width,depth=0.,0.
    x0,x1,Y=SOLID
    rectangles=[(x0+depth,x1,-Y,Y)] if width else [(x0,x1,-Y,Y)]
    if width:
        rectangles.extend([(x0,x0+depth,-Y,-width/2),(x0,x0+depth,width/2,Y)])
    pts,masses=[],[]
    for a,b,c,d in rectangles:
        nx=int(np.ceil(round((b-a)/.005,9)))
        ny=int(np.ceil(round((d-c)/.005,9)))
        xs=np.linspace(a,b,nx+1); ys=np.linspace(c,d,ny+1)
        for xl,xr in zip(xs,xs[1:]):
            for yl,yr in zip(ys,ys[1:]):
                pts.append(((xl+xr)/2,(yl+yr)/2,-H))
                masses.append((xr-xl)*(yr-yl))
    if not full:
        return np.array([[x,y,-H] for x in (x0+.005,x1-.005) for y in (-Y+.005,Y-.005)]),None
    return np.asarray(pts),np.asarray(masses)

def cross_matrix(v):
    return np.cross(v,np.eye(3)).T

def contact_system(st,d,mode,sole,orient,*,shape="original",full=True,cap=CAP,
                   targets=(),axis_data=None,motor_extra=None):
    # Joint moment at the force arm, local pressure caps, and world friction.
    main,aux=wheel_contacts(st,d)
    xyz=st["xyz"]; points=[]
    for j, tags in enumerate(mode):
        if "E" in tags:
            local,areas=mask_grid(shape,full)
            u=local@orient[j].T+sole[j]
            if min(u[:,2]) < -TOL:
                return None
            for i,v in enumerate(u):
                if v[2]>TOL:
                    continue
                points.append((j,0,-1,v,None if areas is None else 100000.*areas[i]))
        for section,tag,wheel in ((1,"W",main),(2,"A",aux)):
            if tag not in tags:
                continue
            for k,v in enumerate(wheel[j]):
                if abs(v[2])<=TOL:
                    band=0 if section==2 and k<2 else 1 if section==2 else -1
                    points.append((j,section,band,v,None))
    if not points:
        return None
    N=len(points)
    length=3*N+1
    eq=np.zeros((6,length))
    drive=np.zeros((2,length))
    ankle_rows=np.zeros((2,2,length))
    forces=np.zeros((2,3,3,length))
    bands=np.zeros((2,2,length))
    mot=np.zeros((8,length))
    cop=np.zeros((2,4,length))
    limits=[]
    for i,(j,k,band,v,capacity) in enumerate(points):
        sl=slice(3*i,3*i+3)
        center=xyz[j,(3,4,5)[k]]
        force_jac=st["J"][j,(3,4,5)[k]]+np.cross(st["AA"][j].T,v-center).T
        eq[:3,sl]=np.eye(3)
        eq[3:,sl]=cross_matrix(v-st["cg"])
        forces[j,k,:,sl]=np.eye(3)
        mot[4*j:4*j+4,sl]=st["dec"][j]@force_jac.T
        if k==0:
            xy=(v-sole[j])@orient[j]
            if full:
                cop[j,:,3*i+2]=[xy[0]-(.030-.005),(-.150+.005)-xy[0],
                                 xy[1]-(.05-.005),(-.05+.005)-xy[1]]
            if axis_data is not None:
                axes,origins,_=axis_data
                for ax in range(2):
                    ankle_rows[j,ax,sl]=axes[j,ax]@cross_matrix(v-origins[j,ax])
        if k==1:
            drive[j,sl]=st["gg"]["norm"][0][j]@cross_matrix(v-center)
        if k==2:
            bands[j,band,3*i+2]=1.
        limits.extend([(0.,0.)]*2 if k==2 else [(None,None)]*2)
        limits.append((0.,capacity))
    obj=np.zeros(length); obj[-1]=1.
    gravity=st["gravity"].ravel().copy()
    if motor_extra is not None:
        gravity+=motor_extra
    ub=[sparse.hstack((sparse.kron(sparse.eye(N),FACE,format="csr"),sparse.csr_matrix((8*N,1))),format="csr"),
        sparse.csr_matrix(np.vstack((mot-obj,-mot-obj,drive,-drive,cop.reshape(8,length))))]
    u=[np.zeros(8*N), np.r_[-gravity,gravity,[4.]*4,np.zeros(8)]]
    eqrows=[eq]; rhs=[np.r_[[0.,0.,15.*G],np.zeros(3)]]
    if axis_data is not None:
        goal=axis_data[2]
        ub.append(sparse.csr_matrix(np.r_[ankle_rows.reshape(4,length),-ankle_rows.reshape(4,length)]))
        u.append(np.r_[goal.ravel(),-goal.ravel()]+.02)
    for side,group,threshold in targets:
        row=forces[side,group,2]
        if threshold==0.:
            eqrows.append(row[None]); rhs.append(np.array([0.]))
        else:
            ub.append(sparse.csr_matrix(-row[None])); u.append(np.array([-threshold]))
    limits.append((0.,cap))
    return dict(obj=obj,ub=sparse.vstack(ub,format="csr"),u=np.concatenate(u),eq=np.vstack(eqrows),
                b=np.concatenate(rhs),bounds=limits,force=forces,bands=bands,motor=mot,gravity=gravity,
                ankle_rows=ankle_rows,ankle_target=None if axis_data is None else axis_data[2],
                pressure_cells=sum(k==0 for _,k,_,_,_ in points), point_count=N, points=points)

def independent(systems):
    return dict(obj=np.concatenate([x["obj"] for x in systems]),
                ub=sparse.block_diag([x["ub"] for x in systems],format="csr"),
                eq=sparse.block_diag([x["eq"] for x in systems],format="csr"),
                u=np.concatenate([x["u"] for x in systems]),
                b=np.concatenate([x["b"] for x in systems]),
                bounds=[v for x in systems for v in x["bounds"]])

def result_metrics(system,values):
    f=system["force"]@values
    eq=system["eq"]@values-system["b"]
    mot=-(system["motor"]@values+system["gravity"])
    ankle_err=None if system["ankle_target"] is None else (system["ankle_rows"]@values-system["ankle_target"]).tolist()
    points=system["points"]
    cop=[]
    for j in range(2):
        p=np.array([v for side,k,_,v,_ in points if side==j and k==0])
        n=np.array([values[3*i+2] for i,(side,k,*_) in enumerate(points) if side==j and k==0])
        cop.append((n@p/n.sum()).tolist() if len(n) and n.sum()>1e-8 else None)
    fric=max((float(np.linalg.norm(values[3*i:3*i+2])/(MU*values[3*i+2]))
              for i in range(len(points)) if values[3*i+2]>1e-7),default=0.)
    pressure=[]; area=[]
    for side in range(2):
        v=[(values[3*i+2],limit) for i,(j,k,_,_,limit) in enumerate(points)
           if j==side and k==0 and limit is not None]
        pressure.append(max((100*f/limit for f,limit in v if limit>0),default=0.))
        area.append(sum(limit/100000. for f,limit in v if f>1e-7)*1e6)
    return dict(peak_Nm=float(max(abs(mot))),torques_Nm=mot.tolist(),forces_N=f.tolist(),
                normal_bands_N=(system["bands"]@values).tolist(),force_error_N=float(max(abs(eq[:3]))),
                moment_error_Nm=float(max(abs(eq[3:6]))),signed_passive_error_Nm=ankle_err,
                CoP_world_m=cop, max_friction_utilization=fric,peak_pressure_kPa=pressure,
                active_pressure_area_mm2=area)


