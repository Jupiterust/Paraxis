"""Read-only frozen-branch reconstruction. No pose probes or solver calls."""
from dataclasses import replace
from pathlib import Path
import sys
from unittest.mock import patch
import numpy as np
import scipy.optimize as opt
from scipy.spatial.transform import Rotation

sys.dont_write_bytecode = True
OUT = Path(__file__).resolve().parent
BASE = OUT.parent
TU = BASE / "第六轮_O7P7_TUlip双拉簧与姿态联合"
sys.path.insert(0, str(TU))
import joint_study as legacy

W = 147.15
SIG = np.array([1., -1.])
MIRROR = np.array([1., -1., 1.])
BODY_MIRROR = np.array([1., -1., -1., 1., -1., 1.])
WINDOW = legacy.bounds
H = .014
AXES = np.eye(3)
BRANCH = "O7P7/14mm XYZ/锁Yaw/原圆交根与两组球面根"

def blocked(*args, **kwargs):
    raise RuntimeError("Budget 0: optimizer, solver or finite-difference Jacobian invoked")

def modules():
    for name in ("linprog","minimize","least_squares","root","root_scalar",
                 "differential_evolution","milp","fsolve","brentq","bisect"):
        setattr(opt, name, blocked)
    sys.path.insert(0, str(legacy.frozen))
    import frozen as F
    old = F.old
    remote = old.u.c.d
    law = remote.m.foot.Elastic(0., 0., 0., 0.)
    with patch.object(remote, "setup", return_value=((law, law), np.zeros(2))):
        study = F.source.C.study_from_source()
    assert np.array_equal(old.m.BODY, BODY_MIRROR)
    return old, study

def rotation(body):
    return Rotation.from_euler("xyz", body[[2,3,4]] * [1,-1,1]).as_matrix()

def closed_roll(body, feet, track):
    """Locked yaw. R transforms body axes into the world; feet in world."""
    R = rotation(body)
    u = np.array([[0., -track/2, 0.], [0., track/2, 0.]]) @ R.T
    hip = body[[0,1,5]] + u
    a = hip[:,2] - feet[:,2] - H
    b = feet[:,1] - hip[:,1]
    r = np.arctan2(b, a)
    flip_root_safe = np.all(a > 0.)
    rx = Rotation.from_euler("x", r).as_matrix()
    offset = np.array([0.,0.,H]) - rx @ np.array([0.,0.,H])
    E = feet + offset
    psi = np.zeros(2)
    # World-left perturbation gives d(Rv) = dw cross Rv.
    Jhip = np.concatenate([np.broadcast_to(AXES, (2,3,3)),
                           np.cross(AXES[None,:,:], u[:,None,:]).transpose(0,2,1)], axis=-1)
    rho = np.hypot(a,b)
    Jr = (-a[:,None]*Jhip[:,1,:] - b[:,None]*Jhip[:,2,:])/rho[:,None]**2
    Jq = SIG[:,None]*Jr
    # Direct derivative with respect to each foot's own y and z.
    Jfoot = np.stack([a/rho**2, b/rho**2], axis=1)
    return dict(R=R, hip=hip, u=u, a=a, b=b, r=r, q=SIG*r, rx=rx, offset=offset, E=E, psi=psi,
                rho=rho, Jr=Jr, Jq=Jq, Jfoot_r_yz=Jfoot, valid=flip_root_safe)

def geometry(old, study, body, roll):
    des, sc, feet, *_ = study.bd
    model = old.u.s.n.d.m
    geo = model.geo
    rest = model.ankle.REST
    assert np.max(abs(rest[:,:,1]-[0.,1.,0.])) < 1e-12
    sc = replace(sc, height=float(body[5]))
    pose = np.r_[body[:5], roll["psi"]]
    # Projected ex lies in the yaw-locked leg plane. psi=0 selects the
    # normal whose world-y sign agrees with the frozen branch.
    g = geo.geometry(des, pose, sc, roll["E"], mark_only=True)
    q = g["q"][0]
    xyz, n = g["points"][0], g["norm"][0]
    assert np.max(abs(g["hip"][0]-roll["hip"])) < 1e-12
    oc, od, ce, dp = des.lengths
    dist = np.linalg.norm(roll["E"]-roll["hip"], axis=-1)
    cp_ratio = des.row[4]
    distance_P = np.linalg.norm(xyz[:,2]-roll["hip"],axis=-1)
    def circle_h2(dist, a, b):
        return a*a-((a*a-b*b+dist*dist)/(2.*dist))**2
    # Compute the second inverse circle using the actual first inverse circle,
    # even if the forward model later rejects the lower/upper root.
    import search_footwheel as inverse
    local, ik = inverse.inverse(np.tile(des.row[:10],(2,1)),np.c_[np.zeros(2),-dist*1000.])
    inverse_pd = np.linalg.norm(local[2],axis=1)/1000.
    c_h2 = circle_h2(dist,oc,ce)
    d_h2 = circle_h2(inverse_pd,od,dp)
    root_cross = inverse.cross(local[1]-local[0],local[2]-local[0])*des.branch
    dirs = model.ankle.geom.support.s.m.vectors(q)
    normal0 = np.cross(dirs[:,0],dirs[:,1])
    point_cross = np.linalg.norm(normal0,axis=-1)
    entry_q = q[:, :,1]
    al,be=np.deg2rad([60.,65.]),np.deg2rad([50.,45.])
    sphere_cos=(-np.cos(al)[None,:,None]-np.cos(be)[None,:,None]*np.cos(entry_q)[:,:,None]*[-1.,1.]) / (np.sin(be)[None,:,None]*np.sin(entry_q)[:,:,None])
    lower_ok = bool(np.all(ik) and np.min(c_h2)>0. and np.min(d_h2)>0. and np.min(point_cross)>1e-6)
    upper_ok = bool(np.all(np.isfinite(sphere_cos)) and np.all(np.abs(sphere_cos)<1.-1e-8))
    Eerr = np.linalg.norm(xyz[:,3]-roll["E"],axis=1).max()
    candidate = dict(lower_ok=lower_ok,upper_ok=upper_ok,source_reg=bool(g["reg"][0]),
                     inverse_C_h2_m2=c_h2,inverse_D_h2_m2=d_h2,P_root_signed_mm2=root_cross,
                     forward_hip_to_P_m=distance_P,upper_circle_sine_sq_min=float(np.min(1-sphere_cos**2)),
                     ankle_E_residual_mm=Eerr*1000.,theta_deg=np.rad2deg(entry_q))
    if not (lower_ok and upper_ok and g["reg"][0] and roll["valid"]):
        return candidate, None
    assert np.max(abs(n+(roll["rx"]@np.array([0.,1.,0.]))))<1e-10
    LF = np.stack(((xyz[:,3]-xyz[:,0])/ce,-n,np.cross((xyz[:,3]-xyz[:,0])/ce,-n)),axis=-1)
    a = Rotation.from_matrix(LF@rest.transpose(0,2,1)).as_euler("XYZ")
    assert np.max(abs(a[:,0]-roll["r"]))<1e-10 and np.max(abs(a[:,2]))<1e-10
    axes, local_pivots, delta = model.ankle.axes_and_offset(a,model.ankle.OPTIONS[4])
    assert np.max(abs(delta-roll["offset"]))<1e-11
    orientation = np.repeat(np.eye(3)[None],2,axis=0)
    E, sole = xyz[:,3], feet
    state_dict = exact_state(model.ankle.geom.support.s.m, des, g)
    wheel = model.wheel_contacts(state_dict, des)
    gaps = np.array([[min(wheel[i][j][:,2]) for i in (0,1)] for j in range(2)])
    st = dict(st=state_dict,E=E,angles=a,axes=axes,base=sole[:,None]+local_pivots,
              motor_deg=np.rad2deg(state_dict["phase"]).reshape(2,2,2),theta_deg=candidate["theta_deg"],
              pressure_lowest_m=sole[:,2]-.05,wheel_gaps=gaps,
              closure_m=float(np.max(abs(E-sole-delta))),stance=sole,orientation=orientation,design=des,
              body=body,drive_window=sc.drive_window,theta_window=sc.theta,
              theta_phi=np.rad2deg(q[:,:,::-1]).tolist())
    return candidate, old.u.c.centered_state(st,des)

def unit_delta(vec, tangent):
    length = np.linalg.norm(vec,axis=-1)
    direction = vec / length[:,None]
    radial = np.einsum("ij,ijk->ik",direction,tangent)
    return direction,(tangent-direction[:,:,None]*radial[:,None,:])/length[:,None,None],radial

def dcross(a,b,da,db):
    return (np.cross(da.transpose(0,2,1),b[:,None,:])+np.cross(a[:,None,:],db.transpose(0,2,1))).transpose(0,2,1)

def exact_state(contact, des, g):
    """Analytic virtual work at the archived point. No perturbed posture."""
    q,R,xyz,n = g["q"][0],g["world_R"][0],g["points"][0],g["norm"][0]
    ph,th = np.moveaxis(q,-1,0)
    directions = contact.vectors(q)@R.T
    direction_ph = np.stack((np.sin(th)*np.cos(ph),np.zeros_like(ph),np.sin(th)*np.sin(ph)),axis=-1)@R.T
    direction_th = np.stack((np.cos(th)*np.sin(ph),-np.sin(th),-np.cos(th)*np.cos(ph)),axis=-1)@R.T
    C,D,P,E,Wp,Ap = np.moveaxis(xyz,1,0)
    oc,od,ce,dp = des.lengths
    dc,dd = np.zeros((2,3,4)),np.zeros((2,3,4))
    dc[...,0],dc[...,1] = oc*direction_ph[:,0],oc*direction_th[:,0]
    dd[...,2],dd[...,3] = od*direction_ph[:,1],od*direction_th[:,1]
    cr = np.cross(directions[:,0],directions[:,1])
    crd = dcross(directions[:,0],directions[:,1],dc/oc,dd/od)
    nv,dn,_ = unit_delta(cr,crd)
    dn *= np.sign(np.einsum("ij,ij->i",nv,n))[:,None,None]
    line = D-C
    u,du,ds = unit_delta(line,dd-dc)
    span = np.linalg.norm(line,axis=-1)
    cp = ce*des.row[4]
    along = .5*(span+(cp*cp-dp*dp)/span)
    dalong = .5*(1.-(cp*cp-dp*dp)/span**2)[:,None]*ds
    altitude = np.sqrt(cp*cp-along**2)
    daltitude = -along[:,None]*dalong/altitude[:,None]
    ort = np.cross(n,u)
    dort = dcross(n,u,dn,du)
    dP = (dc+u[:,:,None]*dalong[:,None,:]+along[:,None,None]*du
          +des.branch*(ort[:,:,None]*daltitude[:,None,:]+altitude[:,None,None]*dort))
    dE = dc+(dP-dc)/des.row[4]
    dW = dc+des.wheel_ratio*(dE-dc)
    x,X = (E-C)/ce,(dE-dc)/ce
    y,Y = -n,-dn
    z,Z = np.cross(x,y),dcross(x,y,X,Y)
    dA = dc+des.caster_offset[0]*X+des.caster_offset[1]*dcross(n,x,dn,X)
    aa = .5*sum(np.cross(vec[:,None,:],vel.transpose(0,2,1)).transpose(0,2,1)
                for vec,vel in ((x,X),(y,Y),(z,Z)))
    J = np.stack((dc,dd,dP,dE,dW,dA),axis=1)
    lam, inv = contact.spherical(q,des)
    dec = np.zeros((2,4,4))
    dec[:,:2,:2] = np.linalg.inv(np.swapaxes(inv[:,0],-1,-2))
    dec[:,2:,2:] = np.linalg.inv(np.swapaxes(inv[:,1],-1,-2))
    massJ = (.52*oc*dc/2 + .52*od*dd/2 + .40*ce*(dc+dE)/2
             + .48*dp*(dd+dP)/2 + .18*dE + dW + .23*dA)
    gravity = np.einsum('nij,nj->ni',dec,-contact.G*massJ[:,2])
    return dict(q=q,J=J,AA=aa,dec=dec,gravity=gravity,massJ=massJ,angle=np.arctan2(x[:,2],x[:,0]),
                hip=g["hip"][0],gg=g,phase=lam.flatten(),feet=g["feet"][0],cg=g["com"][0],xyz=xyz)

