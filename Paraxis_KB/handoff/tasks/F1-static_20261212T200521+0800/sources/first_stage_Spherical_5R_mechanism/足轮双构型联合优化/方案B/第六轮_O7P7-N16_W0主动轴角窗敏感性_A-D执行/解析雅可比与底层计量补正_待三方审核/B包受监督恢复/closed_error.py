"""Analytic local error envelope using one returned geometry, with no new pose probe."""
import math
import numpy as np


def bounds(state,design,source_guard_m=1e-9):
    # The anchored chart parameter is the locked-yaw ankle target E.
    # A 10 um target neighbourhood is checked using norm inequalities only.
    # The global norm argument is applied separately to both local circle roots.
    radius=1e-5
    q=state["st"]["q"]
    g=state["st"]["gg"]
    body=np.asarray(g["world_R"][0])
    xyz=np.asarray(state["st"]["xyz"])
    hips=state["st"]["hip"]
    target=np.asarray(g["feet"][0])
    R=state["orientation"]
    closure=float(state["closure_m"])
    if not math.isfinite(closure) or closure < 0.:
        raise ValueError("nonfinite closure")
    oc,od,ce,dp=design.lengths
    f=design.row[4]
    axisz=body[:,1]
    data=[]
    for i in range(2):
        c,d,p,e,w,a=xyz[i]-hips[i]
        v=target[i]-hips[i]
        n0=g["norm"][0,i]
        de=float(np.linalg.norm(v))
        axis=v/de
        yc=float(np.linalg.norm(np.cross(axis,R[i,:,0])))
        # Unit-vector differential norm <= 1 / min_length.
        axis_rate=1./(de-radius)
        yc_floor=yc-radius*axis_rate
        if yc_floor <= .35:
            raise ValueError("locked yaw normalization lacks a branch margin")
        n_rate=axis_rate/yc_floor
        tangent_rate=axis_rate+n_rate
        # The signed normal may not flip on the frozen local branch.
        if abs(n0@axisz) <= n_rate*radius+1e-8:
            raise ValueError("normal orientation may flip")
        y=-n0
        y_expected=np.cross(axis,R[i,:,0]); y_expected/=np.linalg.norm(y_expected)
        if min(np.linalg.norm(y-y_expected),np.linalg.norm(y+y_expected))>2e-7:
            raise ValueError("archived yaw-lock plane is inconsistent with O--E")
        # Roll is atan2 of the two components of the yaw-locked unit normal.
        # Enclose its horizontal/vertical component norm over the same neighbourhood.
        yr=R[i].T@y
        roll_chart=float(np.linalg.norm(yr[1:]))-n_rate*radius
        if roll_chart <= .8:
            raise ValueError("roll atan2 chart is not bounded")
        contraction=.014*n_rate/roll_chart
        residual=math.sqrt(3.)*closure+float(np.linalg.norm(xyz[i,3]-target[i]))
        if contraction>=1 or residual+source_guard_m > (1-contraction)*radius:
            raise ValueError("14 mm offset map lacks local contraction evidence")
        err=(residual+source_guard_m)/(1-contraction)+source_guard_m
        x_c=float(c@axis)
        hc=float(np.linalg.norm(c-x_c*axis))
        xc_rate=.5+abs(oc**2-ce**2)/(2*(de-radius)**2)
        xc_hi=abs(x_c)+xc_rate*radius+source_guard_m
        hc_lo=math.sqrt(max(0.,oc**2-xc_hi**2))
        if min(hc,hc_lo)<=1e-6:
            raise ValueError("C circle branch is unresolved")
        Jc=xc_rate*(1.+xc_hi/hc_lo)+oc*tangent_rate+xc_hi*axis_rate
        Jp=(1-f)*Jc+f
        pn=float(np.linalg.norm(p))
        pn_floor=pn-Jp*radius-source_guard_m
        if pn_floor <= 0.:
            raise ValueError("P-ray norm is unresolved")
        xp=float(d@(p/pn))
        xd_rate=.5+abs(od**2-dp**2)/(2*pn_floor**2)
        xp_hi=abs(xp)+xd_rate*Jp*radius+source_guard_m
        hd_lo=math.sqrt(max(0.,od**2-xp_hi**2))
        if hd_lo <= 1e-6:
            raise ValueError("D circle branch is unresolved")
        pa_rate=Jp/pn_floor
        Jd=xd_rate*Jp*(1.+xp_hi/hd_lo)+od*(n_rate+pa_rate)+xp_hi*pa_rate
        ds=[Jc,Jd]
        angle_bounds=[]
        theta_guards=[]
        for j,(alpha,beta,link) in enumerate(((60.,50.,oc),(65.,45.,od))):
            ts=abs(float(q[i,j,1])-math.pi/2)+ds[j]/link*radius
            if ts > math.radians(11.):
                raise ValueError("tube exceeds the analytical theta chart")
            sin_t=math.cos(ts)
            ca=math.cos(math.radians(alpha)); cb=math.cos(math.radians(beta)); sb=math.sin(math.radians(beta))
            c_range=(ca+cb*math.sin(ts))/(sb*sin_t)
            if c_range>=1.:
                raise ValueError("sphere circle discriminant not bounded")
            gain=(cb+ca*math.sin(ts))/(sb*sin_t**2*math.sqrt(1.-c_range*c_range))
            # Both driven angles have d/dphi=1; the two signed theta slopes
            # are bounded by the same conservative group envelope.
            b=math.degrees((1/sin_t+gain)*ds[j]/link*err)+1e-8
            angle_bounds.extend([b,b])
            theta_guards.append(math.degrees(ds[j]/link*err)+1e-8)
        Jce=(1+Jc)/ce
        xoff,yoff=map(abs,design.caster_offset)
        Jw=(1-design.wheel_ratio)*Jc+design.wheel_ratio
        Ja=Jc+(xoff+yoff)*Jce+yoff*n_rate
        # Height of the supporting point of a cylindrical width envelope.
        zmax=abs(n0[2])+n_rate*radius
        if zmax>=.95:
            raise ValueError("wheel support chart approaches vertical axle")
        Jz=zmax/math.sqrt(1-zmax*zmax)*n_rate
        wz=[(Jw+design.radius*Jz+.020*n_rate)*err+source_guard_m,
            (Ja+design.aux_radius*Jz+.020*n_rate)*err+source_guard_m]
        data.append(dict(contraction=contraction,closed_target_bound_m=err,angle_deg=angle_bounds,
                         theta_guard_deg=theta_guards,wheel_guard_m=wz,
                         link_z_guard_m=max(ds+[Jp])*err+source_guard_m,
                         J_C=Jc,J_D=Jd,J_P=Jp,small_neighbourhood_m=radius,C_root_height_lower_m=hc_lo,
                         D_root_height_lower_m=hd_lo,yaw_chart_lower=yc_floor))
    return data
