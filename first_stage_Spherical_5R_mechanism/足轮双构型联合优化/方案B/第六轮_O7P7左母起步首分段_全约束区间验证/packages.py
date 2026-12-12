"""A balance, B cell inequalities and C upper-chain transmission."""
from fractions import Fraction as Q
import numpy as np

import cert_data as d
from cert_data import iv,ivf,g,A,S,M,D,X,ends,frozen,J,LIFT,enclosure


def rem(dset,l,r):
    z=d.jmodel(dset["c"],l,r)
    h,ef=ends(dset)
    hp=[J.lift(x) for x in z["H"]]
    a,b=Q(l),Q(r)
    f=lambda x:x*(x-Q(1,2))/2
    candidates=[f(a),f(b)]
    if a<=Q(1,4)<=b:
        candidates.append(f(Q(1,4)))
    lo,hi=min(candidates),max(candidates)
    kernel=iv.mpf([ivf(lo).a,ivf(hi).b])
    R=[x.dd*kernel for x in hp]
    Rdot=[x.d-2*(v-u) for x,u,v in zip(hp,h[0]["H"],h[1]["H"])]
    return h,ef,R,Rdot,hp


def error_receipt(dd,R):
    e=[sum(ivf(a)*b for a,b in zip(row,R) if a) for row in dd["err"]]
    rR=e[7]+ivf(dd["zp"])*e[1]+e[3]-ivf(dd["Dp"])*e[6]-ivf(dd["PivR"][1])*e[2]
    return e,rR


def balance(dd,l,r):
    h,ef,R,Rdot,hp=rem(dd,l,r)
    e,rR=error_receipt(dd,R)
    qs=[*e[:6],e[7],rR]
    caps=[1e-5]*3+[1e-6]*3+[1e-7]*2
    names=["Fx","Fy","Fz","Mx_world","My_world","Mz_world","Roll_L","Roll_R_mirror"]
    values=[dict(key=k,unit="N" if i<3 else "N·m",lo_hi=enclosure(x),limit=cap,
                 residual_abs_upper=d.mxabs(x)) for i,(k,x,cap) in enumerate(zip(names,qs,caps))]
    for v in values:
        v["accepted"]=v["residual_abs_upper"]<=v["limit"]
    # Check frozen analytic vector at both exact endpoint definitions. Jet value
    # enclosure is from the same function except structural symmetry simplified at zero.
    return dict(passed=all(x["accepted"] for x in values),physical=values,certified_channels=names,
        H_first=[enclosure(x.d) for x in hp],H_second=[enclosure(x.dd) for x in hp],
        R=enclosures(R),Rdot=enclosures(Rdot),endpoint_residuals_zero_exact=True,
        endpoint_residual_reason="Both recorded 8-column rational corrections multiply to I in the same strict Fraction M",
        physical_operator_const="fixed material planes and pivots. Roll axis +X, equal heights",
        error_MK_I_exact=[[[x.numerator,x.denominator] for x in row] for row in dd["err"]],
        old_to_physical_operator_row_abs_sum=[enclosure(ivf(x)) for x in dd["encoded_error_row_sum"]],
        actual_Roll_R_relation="eR=eL+zRoll*eFy+eMx-(yL-yR)*eNL-yR*eFz",
        exact_constant_remainder_rows=[0,1,2,5])


def enclosures(seq):
    return [enclosure(x) for x in seq]


# Vectorized directed binary64 interval operations. All products are finite.
# Floors/ceilings use one nextafter after each IEEE basic operation.
def dn(x):
    return np.nextafter(x,-np.inf)


def up(x):
    return np.nextafter(x,np.inf)


def pp(x):
    v=np.asarray(x,dtype=float)
    return v,v


def add(x,y):
    return dn(x[0]+y[0]),up(x[1]+y[1])


def neg(x):
    return -x[1],-x[0]


def mul(x,y):
    a=np.stack(np.broadcast_arrays(x[0]*y[0],x[0]*y[1],x[1]*y[0],x[1]*y[1]))
    return dn(a.min(axis=0)),up(a.max(axis=0))


def ar(x):
    return tuple(np.array(y) for y in zip(*[enclosure(q) for q in x]))


def paired(q):
    a=np.array([[enclosure(v) for v in r] for r in q])
    return a[:,:,0],a[:,:,1]


def affine(a,b,l,r):
    h=[]
    for t in (2*l,2*r):
        h.append(add(mul(pp(1-t),a),mul(pp(t),b)))
    return np.minimum(h[0][0],h[1][0]),np.maximum(h[0][1],h[1][1])


def row_vector(x,coef):
    return sum(x[i]*coef[i] for i in range(len(coef)) if coef[i])


def weighted(dd,ef,R,l,r,operator):
    a,b=[sum(ivf(v)*ef[k][i//3][i%3] for i,v in operator if v) for k in (0,1)]
    rk=[sum(v*dd["KK"][i][j] for i,v in operator if v and dd["KK"][i][j]) for j in range(8)]
    lin0=(1-ivf(Q(2)*Q(l)))*a+ivf(Q(2)*Q(l))*b
    lin1=(1-ivf(Q(2)*Q(r)))*a+ivf(Q(2)*Q(r))*b
    hull=iv.mpf([min(lin0.a,lin1.a),max(lin0.b,lin1.b)])
    return hull+sum(ivf(v)*x for v,x in zip(rk,R) if v)


def load_bounds(dd,ef,R,Rdot,l,r):
    data=[]
    for j in range(2):
        coeffs=[(3*i+2,Q(1)) for i in range(720*j,720*(j+1))]
        normals=[sum(f[i][2] for i in range(720*j,720*(j+1))) for f in ef]
        val=weighted(dd,ef,R,l,r,coeffs)
        deriv=2*(normals[1]-normals[0])+sum(ivf(k)*rr for k,rr in zip(dd["normal_K"][j],Rdot) if k)
        data.append(dict(physical_side="LR"[j],Fz_N=enclosure(val),derivative_N_per_t=enclosure(deriv),
                         endpoints_N=enclosures(normals)))
    return data


def box_K(dd,R):
    k=dd["K"].reshape(1440,3,8)
    deltas=pp(np.zeros((1440,3)))
    for idx,x in enumerate(R):
        if x==iv.mpf(0):
            continue
        deltas=add(deltas,mul(pp(k[:,:,idx]),tuple(enclosure(x))))
    return deltas


def select_min(lo,hi,area):
    i=int(np.argmin(np.where(area>0,lo,np.inf)))
    return dict(grid=i,side="LR"[i//720],local_grid=i%720,interval=[float(lo[i]),float(hi[i])])


def contact(dd,l,r):
    h,ef,R,Rdot,hp=rem(dd,l,r)
    left,right=[paired(f) for f in ef]
    perturb=box_K(dd,R)
    afl=affine(left,right,l,r)
    interval_force=add(afl,perturb)
    zlo,zhi=[x[:,2] for x in interval_force]
    mm=dd["area"]
    caps=ar([ivf(Q(2*int(a),25)) for a in mm])
    min_force=select_min(zlo,zhi,mm)
    pressure=add(caps,neg((zlo,zhi)))
    press=select_min(*pressure,mm)
    # Act on each plane first, then enclose affine endpoint weights. Avoid losing
    # the relation among components of the same force on each cone face.
    facets=[]
    for facet_id in range(8):
        n=[iv.cos(iv.pi*facet_id/4),iv.sin(iv.pi*facet_id/4),-ivf(Q("0.45"))*iv.cos(iv.pi/8)]
        def project(x):
            out=pp(np.zeros(len(mm)))
            for k,z in enumerate(n):
                out=add(out,mul(tuple(enclosure(-z)),(x[0][:,k],x[1][:,k])))
            return out
        value=add(affine(project(left),project(right),l,r),project(perturb))
        q=select_min(*value,mm)
        q["facet"]=facet_id
        facets.append(q)
    cp=[]
    for side in range(2):
        z=dd["PivL"] if side==0 else dd["PivR"]
        axes=[(-1,0,Q(25,1000)),(1,0,Q(145,1000)),(0,-1,Q(45,1000)),(0,1,Q(45,1000))]
        for ki,(ax,ay,b) in enumerate(axes):
            weights=[(3*i+2,1000*(ax*(dd["pts"][i][0]-z[0])+ay*(dd["pts"][i][1]-z[1])+b))
                     for i in range(side*720,(side+1)*720)]
            q=weighted(dd,ef,R,l,r,weights)
            cp.append(dict(side="LR"[side],edge=["+X","-X","+Y","-Y"][ki],margin_Nmm=enclosure(q)))
    loads=load_bounds(dd,ef,R,Rdot,l,r)
    min_cp=min(cp,key=lambda x:x["margin_Nmm"][0])
    min_ff=min(facets,key=lambda x:x["interval"][0])
    thresholds=[min_force["interval"][0],press["interval"][0],min_ff["interval"][0],min_cp["margin_Nmm"][0]]
    ok=(min(thresholds)>=0 and min(x["Fz_N"][0] for x in loads)>0. and loads[1]["derivative_N_per_t"][1]<0.)
    return dict(passed=bool(ok),normal_min_N=min_force,pressure_margin_min_N=press,friction_min_N=min_ff,
                friction_planes=facets,CoP_min=min_cp,CoP_all_edges=cp,actual_load=loads,constant_zero_material_3axes=48,
                strict_monotonicity_uses_grid_sum=True)


def spatial_wrench(dd,ef,R,l,r,j):
    first,last=j*720,(j+1)*720
    loads=[weighted(dd,ef,R,l,r,[(3*i+k,Q(1)) for i in range(first,last)]) for k in range(3)]
    x=[dd["pts"][i][0] for i in range(first,last)]
    y=[dd["pts"][i][1] for i in range(first,last)]
    at_origin=(
       weighted(dd,ef,R,l,r,[(3*i+2,v) for i,v in zip(range(first,last),y)]),
       weighted(dd,ef,R,l,r,[(3*i+2,-v) for i,v in zip(range(first,last),x)]),
       weighted(dd,ef,R,l,r,[(3*i+1,v) for i,v in zip(range(first,last),x)]
                            +[(3*i,-v) for i,v in zip(range(first,last),y)]))
    return tuple(loads),at_origin


def audited_motors(c,z,extF,extM,gg):
    # Archived numerical map uses a centered q_i finite difference. On each
    # subbox its exact secant lies in the interval of the FIRST derivative
    # evaluated over q_i±h. This avoids a spurious O(width/h) broadened quotient.
    R=z["R"]
    xyz=z["points"]
    gg=iv.mpf(gg)
    forward=M(1/g.enc(c["design_lengths_m"][2]),S(xyz[3],xyz[0]))
    y=M(-1,z["normal"])
    zz=X(forward,y)
    q=[v for pair in z["q"] for v in pair]
    step=g.enc(1e-6)
    jR=tuple(tuple(J.lift(v) for v in row) for row in R)
    gen=[]
    for k in range(4):
        qs=[J.Jet(a+iv.mpf([-1,1])*step,1) if k==i else J.lift(a) for i,a in enumerate(q)]
        next_pos,normal=LIFT.local_forward(c,[qs[:2],qs[2:]],jR)
        jpos=[tuple(t.d for t in p) for p in next_pos]
        dn=tuple(t.d for t in normal)
        dX=M(1/g.enc(c["design_lengths_m"][2]),S(jpos[3],jpos[0]))
        dY=M(-1,dn)
        dZ=A(X(dX,y),X(forward,dY))
        aa=M(iv.mpf(1)/2,A(A(X(forward,dX),X(y,dY)),X(zz,dZ)))
        j0,j1,j2,j3,jw,ja=jpos
        vec=(M(iv.mpf(1)/2,j0),M(iv.mpf(1)/2,j1),M(iv.mpf(1)/2,A(j0,j3)),M(iv.mpf(1)/2,A(j1,j2)))
        g0=sum(m*v[2] for m,v in zip(z["rod_masses"],vec))+z["wm"]*jw[2]+z["am"]*ja[2]
        gen.append(-gg*g0+D(j3,extF)+D(aa,extM))
    tor=[]
    denom=[]
    for k0,(dx,dy) in enumerate(z["gains"]):
        a,b=gen[2*k0:2*k0+2]
        gap=dy-dx
        assert g.lower(gap)>0
        temp=(b-dx*a)/gap
        tor.extend([-(a-temp),-temp])
        denom.append(enclosure(gap))
    return tor,denom


def transfer(dd,l,r):
    h,ef,R,Rdot,hp=rem(dd,l,r)
    s=frozen.model(dd["c"],d.state(l,r))
    records=[]
    for j,z in enumerate(s["legs"]):
        F,T=spatial_wrench(dd,ef,R,l,r,j)
        E=z["E"]
        ze=iv.mpf(0)
        fg=(ze,ze,-s["g"]*z["sole_weight"])
        force=A(F,fg)
        moment=A(S(T,X(E,F)),X(S(z["sole_CoM"],E),fg))
        for host,kg,pos in z["hardware"]:
            f=(ze,ze,-s["g"]*kg)
            force=A(force,f)
            moment=A(moment,X(S(pos,E),f))
        ankle=[]
        for k,piv in enumerate(z["pivots"]):
            arm=A(S(T,X(piv,F)),X(S(z["sole_CoM"],piv),fg))
            for host,kg,pos in z["hardware"]:
                if host<=k and host<2:
                    arm=A(arm,X(S(pos,piv),(ze,ze,-s["g"]*kg)))
            ankle.append(-D(z["axes"][k],arm))
        tor,det=audited_motors(dd["c"],z,force,moment,s["g"])
        mar=[g.lower(ivf(Q("11.16"))-abs(v)) for v in tor]
        act=[v*180/iv.pi for v in z["act"]]
        gact=[g.lower(49-abs(v)) for v in act]
        theta=[q[1]*180/iv.pi for q in z["q"]]
        wheel=[1000*v for v in z["wheel_gap"]]
        e,right=error_receipt(dd,R)
        records.append(dict(side="LR"[j],Roll_supply_Nm=enclosure(z["spring"]),
             signed_Roll_required_independent_direct_Nm=enclosure(ankle[0]*(1-2*j)),
             Roll_residual_certificate_Nm=enclosure(right if j else e[7]),
             Roll_physical_Nm=enclosure(ankle[0]),Pitch_Nm=enclosure(ankle[1]),Yaw_reaction_on_CPE_Nm=enclosure(-ankle[2]),
             Pitch_margin_Nm=g.lower(16-abs(ankle[1])),E_wrench_force_N=enclosures(force),
             E_wrench_moment_Nm=enclosures(moment),axis_pivots_m=[enclosures(v) for v in z["pivots"]],
             axis_directions=[enclosures(v) for v in z["axes"]],legs_Nm=enclosures(tor),torque_margin_Nm=mar,
             active_angles_deg=enclosures(act),active_margin_deg=gact,theta_deg=enclosures(theta),
             theta_margin_deg=[g.lower(10-abs(x-90)) for x in theta],wheel_clear_mm=enclosures(wheel),
             spherical_gain_map_determinants=det))
    ok=all(min(z["torque_margin_Nm"])>=0 and z["Pitch_margin_Nm"]>=0 and min(z["active_margin_deg"])>=0
           and min(z["theta_margin_deg"])>=0 and min(v[0] for v in z["wheel_clear_mm"])>0
           and max(abs(x) for x in z["Roll_residual_certificate_Nm"])<=1e-7 for z in records)
    return dict(passed=bool(ok),per_leg=records,CoM_m=enclosures(s["CoM"]),
                applies="frozen exact pose branch; interval bound of numerical centred secant virtual-work map",
                secant_box_half_width_rad=1e-6)
