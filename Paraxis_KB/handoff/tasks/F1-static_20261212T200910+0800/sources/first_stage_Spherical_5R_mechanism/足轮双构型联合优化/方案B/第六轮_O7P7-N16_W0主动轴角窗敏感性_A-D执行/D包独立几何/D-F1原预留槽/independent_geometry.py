"""D-only world-frame construction from the frozen actuator and attachment data."""
from dataclasses import dataclass
import math
import numpy as np
from scipy.spatial.transform import Rotation

UNIT=np.eye(3)
X,Y,Z=UNIT
LABELS=tuple(f"{side}_M{i}" for side in "LR" for i in range(1,5))
POINTS=("C","D","P","E","W","A")


@dataclass(frozen=True)
class Design:
    lengths: tuple
    row: tuple
    track: float
    side: tuple
    radius: float
    aux_radius: float
    wheel_ratio: float
    caster_offset: tuple


def norm(v):
    return float(np.linalg.norm(v))


def unit(v):
    d=norm(v)
    if not d>1e-11:
        raise ValueError("undefined direction")
    return v/d


def Rx(q):
    return Rotation.from_rotvec(X*q).as_matrix()


def Ry(q):
    return Rotation.from_rotvec(Y*q).as_matrix()


def transverse(a,b):
    return unit(a-float(a@b)*b)


def circle(center_vector, normal, own, other, sign):
    d=norm(center_vector)
    if not d>1e-9:
        raise ValueError("concentric circles")
    along=(d+(own**2-other**2)/d)/2
    # Product of the two signed triangle factors gives the perpendicular height.
    area_factors=((own+other)**2-d*d)*(d*d-(own-other)**2)
    if area_factors<=0:
        raise ValueError("circle branch not strictly real")
    h=math.sqrt(area_factors)/(2*d)
    axis=center_vector/d
    return along*axis+sign*h*np.cross(normal,axis),h


def one_frame(des,origins,world_R,hits,directions=None):
    oc,od,ce,dp=des.lengths
    f=des.row[4]
    frames=[]
    for i,(o,e) in enumerate(zip(origins,hits)):
        v=e-o
        a=unit(v)
        b=transverse(X,a) if directions is None else directions[i]
        n_chart=unit(np.cross(a,b))
        c,hc=circle(v,n_chart,oc,ce,des.side[0])
        p=(1-f)*c+f*v
        d,hd=circle(p,n_chart,od,dp,des.side[1])
        original_root=float(n_chart@np.cross(d-c,p-c))
        if original_root*des.side[2]<=1e-10:
            raise ValueError("verified lower P branch reversed")
        n=unit(np.cross(c,d))
        if n@world_R[:,1]>0:
            n=-n
        if abs(n@world_R[:,1])<1e-8:
            raise ValueError("body lateral no longer determines the wheel axis sign")
        cpe=unit(v-c)
        w=(1-des.wheel_ratio)*c+des.wheel_ratio*v
        ax,ay=des.caster_offset
        caster=c+ax*cpe+ay*np.cross(n,cpe)
        xyz=np.stack((c,d,p,v,w,caster))+o
        r=np.stack((cpe,-n,np.cross(cpe,-n)),axis=-1)
        residual=np.array([norm(c)-oc,norm(d)-od,norm(v-c)-ce,norm(p-d)-dp,n@(p-c)])
        if np.max(abs(residual))>2e-10:
            raise ValueError("world-frame lower loop residual")
        frames.append(dict(side=("L","R")[i],xyz=xyz,n=n,CPE=r,a=a,b=b,chart_normal=n_chart,heights=[hc,hd],
                           p_root=original_root,residual=residual,
                           sine=norm(np.cross(c-p,d-p))/(norm(c-p)*norm(d-p))))
    return frames


def selected_directions(neutral,sole,rest):
    b=[]; twists=[]
    for i,frame in enumerate(neutral):
        a=frame["a"]
        b0=frame["b"]
        n_chart=frame["chart_normal"]
        flat=sole[i]
        if max(abs(rest[i,:,1]-Y))>2e-12:
            raise ValueError("reference Y axis does not permit independent yaw construction")
        n_target=unit(np.cross(a,flat[:,0]))
        parity=1 if frame["CPE"][:,1]@n_chart>0 else -1
        opts=[]
        for k in (-1,1):
            heading=k*parity*np.cross(n_target,a)
            angle=math.atan2(float(heading@n_chart),float(heading@b0))
            if abs(angle)<=.75+1e-9:
                opts.append((heading,angle))
        if len(opts)!=1:
            raise ValueError("yaw block has no unique solution on original chart")
        heading,angle=opts[0]
        b.append(heading);twists.append(angle)
    return b,twists


def four_updates(des,body,feet,sole,rest,slot):
    world_R=Rotation.from_euler("xyz",body[2:5]*[1.,-1.,1.]).as_matrix()
    orig=body[[0,1,5]]+np.array([[0.,-des.track/2,0.],[0.,des.track/2,0.]])@world_R.T
    target=feet.copy()
    steps=[]
    for j in range(4):
        with slot.measure("circle_frame",f"{j+1}/neutral"):
            initial=one_frame(des,orig,world_R,target)
        directions,twist=selected_directions(initial,sole,rest)
        with slot.measure("circle_frame",f"{j+1}/selected"):
            state=one_frame(des,orig,world_R,target,directions)
        foot_angles=[]
        for i,f in enumerate(state):
            rel=sole[i].T@f["CPE"]@rest[i].T
            angles=Rotation.from_matrix(rel).as_euler("XYZ")
            if abs(angles[2])>1e-9:
                raise ValueError("independent yaw constraint residual")
            foot_angles.append(angles)
        foot_angles=np.array(foot_angles)
        offset=np.array([.014*(Z-Rx(row[0])@Z) for row in foot_angles])
        next_target=feet+np.einsum("lij,lj->li",sole,offset)
        steps.append(dict(twist=twist,target=target.copy(),offset=offset,
                          closure_inf_m=float(np.max(abs(next_target-target))),
                          p_root=[r["p_root"] for r in state],branch_height_m=[r["heights"] for r in state]))
        last=target
        target=next_target
    cross_body=np.einsum("lij,jk->lik",np.array([s["xyz"][:2] for s in state])-orig[:,None,:],world_R)
    data=dict(origins=orig,world_R=world_R,target=last,body_rays=cross_body,
              frames=state,foot_angles=foot_angles,steps=steps,closure_m=steps[-1]["closure_inf_m"])
    return data


def upper(frame):
    """Intersect each fixed-alpha cone with both native signed driver circles."""
    out=[]; thetas=[]; q=[]; card=[]
    for rays in frame["body_rays"]:
        shaft=[]; tilt=[]; qry=[]; rows=[]
        for v,(a,b,zero) in zip(rays,((60.,50.,-70.),(65.,45.,65.))):
            dx,dy,dz=unit(v)
            theta=math.atan2(math.hypot(dx,dz),dy)
            phi=math.atan2(dx,-dz)
            qry.append((phi,theta))
            tilt.append(math.degrees(theta))
            tr=np.array([math.cos(phi),math.sin(phi)])
            tv=np.array([-tr[1],tr[0]])
            ca=math.cos(math.radians(a))
            cb=math.cos(math.radians(b))
            sb=math.sin(math.radians(b))
            reference=math.acos(-ca/sb)
            gains=[]; disks=[]; dirvectors=[]
            for pole in (-1.,1.):
                x=pole*cb
                projection=(-ca-x*math.cos(theta))/(sb*math.sin(theta))
                disc=1-projection**2
                if disc<=1e-10:
                    raise ValueError("upper fixed-alpha cone has no regular signed root")
                vv=projection*tr-math.sqrt(disc)*tv
                driver=np.r_[x,sb*vv]
                output=np.r_[math.cos(theta),math.sin(theta)*tr]
                if abs(float(driver@output)+ca)>1e-12:
                    raise ValueError("fixed-alpha driver dot residual")
                raw=math.atan2(vv[1],vv[0])
                delta=(raw-math.radians(zero)+reference+math.pi)%(2*math.pi)-math.pi
                shaft.append(math.degrees(delta))
                dirvectors.append(driver)
                gains.append((x+ca*math.cos(theta))/(sb*math.sin(theta)**2*math.sqrt(disc)))
                disks.append(disc)
            smin=float(np.linalg.svd(np.c_[np.ones(2),gains],compute_uv=False)[-1])
            rows.append(dict(group_alpha_deg=a, group_beta_deg=b, reference_phi_deg=zero,
                             driver_axis=dirvectors,discriminant=disks,min_singular=smin))
        out.extend(shaft);thetas.append(tilt);q.append(qry);card.append(rows)
    return dict(signed_deg=out,theta_deg=thetas,q=np.array(q),native_axis_evidence=card)


def crank(seed,ankle_angles,side):
    roll,pitch,_=ankle_angles
    py,rx=Ry(-pitch),Rx(-roll)
    off=.014*Z
    pin0=seed["sole_points"]-off
    plate=(py@(rx@pin0.T+off[:,None])).T
    axis=seed["a"]
    d=plate-seed["o"]
    ax_component=np.einsum("ij,ij->i",d,axis)
    # Intersect each rod sphere with the physical crank plane. Then intersect
    # its resulting planar circle with the crank-radius circle.
    crank_targets=d-ax_component[:,None]*axis
    lever=np.linalg.norm(crank_targets,axis=1)
    rho=seed["rho_m"]
    plane_r2=seed["L"]**2-ax_component**2
    if np.any(plane_r2<=0) or np.any(lever<=1e-11):
        raise ValueError("N16 sphere does not cut crank plane")
    cosine=(rho**2+lever**2-plane_r2)/(2*rho*lever)
    discriminant=1-cosine*cosine
    if np.any(discriminant<=0):
        raise ValueError("N16 fixed branch is not real")
    uv=crank_targets/lever[:,None]
    rot_dir=np.cross(axis,uv)
    arm=rho*(cosine[:,None]*uv-(seed["branch"]*np.sqrt(discriminant))[:,None]*rot_dir)
    theta=np.arctan2(np.einsum("ij,ij->i",axis,np.cross(seed["e"],arm)),
                     np.einsum("ij,ij->i",seed["e"],arm))
    c=seed["o"]+arm
    delta=plate-c
    rod_residual=np.linalg.norm(delta,axis=1)-seed["L"]
    n=delta/seed["L"][:,None]
    sign=1. if side=="L" else -1.
    J_eye=np.stack((np.cross(-Y,plate),np.cross(-sign*(py@X),pin0@rx.T@py.T)),axis=-1)
    A=np.einsum("ij,ijk->ik",n,J_eye)
    leverage=np.einsum("ij,ij->i",n,np.cross(axis,arm))
    smin=float(np.linalg.svd(A,compute_uv=False)[-1])
    if min(smin, min(abs(leverage)))<=1e-11 or max(abs(rod_residual))>1e-6:
        raise ValueError("independent rod residual or transmission singularity")
    physical_deg=np.rad2deg(theta*seed["axis_sign"])
    usable=dict(p_m=plate,c_m=c,n=n,theta_rad=theta)
    return usable,dict(physical_deg=physical_deg,crank_math_deg=np.rad2deg(theta),
                       phase_e0_deg=[0.,0.],outward_axis=seed["physical_outward"],
                       assembly_branch=seed["branch"],eye_distance_residual_m=rod_residual,
                       min_A=smin,min_abs_B=min(abs(leverage)),discriminant=discriminant)


def material_wheels(frame,design,feet,R,seed):
    material=[]; wheels=[]
    for i,side in enumerate("LR"):
        pts=seed[side]["board_poly_m"]
        board=feet[i]+np.c_[pts,np.full(len(pts),-.05)]@R[i].T
        material.append(board)
        s=frame["frames"][i]
        n=s["n"]
        u=unit(Z-(n@Z)*n)
        for k,(tag,r) in enumerate((("WM",design.radius),("WA",design.aux_radius))):
            center=s["xyz"][4+k]
            band=([-.014*np.sign(n[2])] if abs(n[2])>1e-10 else [0.]) if k==0 else [-.012,-.020,.012,.020]
            mat=center-r*u+np.asarray(band)[:,None]*n
            wheels.append(dict(wheel=tag+"-"+side,centroid=center,axis=n,contact_xyz_m=mat,
                                contact_gap_m=float(mat[:,2].min())))
    return np.array(material),wheels


def lower_proxy(frame,design):
    def seg(pt,a,b):
        v=b-a
        tau=np.clip((pt-a)@v/(v@v),0.,1.)
        return norm(pt-(a+tau*v))
    result=[]
    for i,s in enumerate(frame["frames"]):
        c,d,p,e,w,a=s["xyz"]
        o=frame["origins"][i]
        ne_c=o+.084562*unit(c-o)
        ne_d=o+.084562*unit(d-o)
        r=design.radius;ra=design.aux_radius
        arr=[seg(o,c,e)-.060,seg(o,d,p)-.060,seg(w,d,p)-r-.007,
             seg(w,ne_c,c)-r-.007,seg(w,ne_d,d)-r-.007,norm(w-o)-r-.053,
             norm(w-e)-r-.050,norm(a-w)-ra-r,seg(a,d,p)-ra-.007,norm(a-o)-ra-.053,
             seg(a,ne_d,d)-ra-.007,norm(a-e)-ra-.050,seg(e,d,p)-.057]
        result.append(dict(non_DP_min_m=min(arr[:2]+arr[3:]),wheel_DP_risk_marker_m=arr[2],ordered_proxy_m=arr))
    return result
