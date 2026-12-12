"""Strict endpoint construction and auditor. Raw data is a rational base plus a finite exact correction."""
from collections import Counter
import json

import numpy as np
import sympy as sp
from scipy import sparse
from scipy.linalg import qr

import setup_strict as src
import strict_model as st
from setup_strict import OUT,HIST,old,f,iv,ivf,P,g,save,tab,box,middle,journal
from strict_model import A,S,M,D,X

NORMALS=np.c_[np.cos(np.arange(8)*np.pi/4),np.sin(np.arange(8)*np.pi/4)]
FACET=.45*np.cos(np.pi/8)


def rational_grid(c):
    loc,area=src.area_grid()
    res=[]
    for foot in c["frozen_feet_world_m"]:
        res.extend((p[0]+P(foot[0]),p[1]+P(foot[1]),P(0)) for p in loc)
    return res,np.array(area*2)


def world_operator(c,points):
    n=len(points)*3
    out=[[P(0) for _ in range(n)] for k in range(8)]
    p_y=P(c["frozen_feet_world_m"][0][1])
    p_z=P(c["frozen_feet_world_m"][0][2])+P(c["offset_m"])
    for j,(x,y,z) in enumerate(points):
        k=3*j
        for h in range(3):
            out[h][k+h]=P(1)
        out[3][k+1],out[3][k+2]=-z,y
        out[4][k],out[4][k+2]=z,-x
        out[5][k],out[5][k+1]=-y,x
        if j<720:
            out[6][k+2]=P(1)
            out[7][k+1],out[7][k+2]=z-p_z,p_y-y
    return out


def upper_limit(q):
    return g.upper(abs(q))


def val_range(a):
    return [g.bounds(iv.mpf(t)) for t in a]


def right_inverse(Mf,area):
    full=np.asarray(Mf,dtype=float)
    feasible=np.flatnonzero(np.repeat(area>0,3))
    q,r,order=qr(full[:,feasible],pivoting=True,mode="economic")
    cols=[int(feasible[k]) for k in order[:8]]
    mat=sp.Matrix([[sp.Rational(row[j].numerator,row[j].denominator) for j in cols] for row in Mf])
    inv=mat.inv()
    assert mat*inv==sp.eye(8)
    return cols,[[P(int(x.p),int(x.q)) for x in inv.row(i)] for i in range(8)]


def solve_interior(s,calc,area,pack,method,tag):
    target=np.array([middle(x) for x in calc["H"]])
    normal=np.r_[target[6],147.15-target[6]]
    base=f.source.C.prior_contact.split_model(s,dict(exact_Fz_LR_N=normal),True)
    # Same frozen structure. A margin objective seeks a strict material-cell witness.
    # In the warm model the Roll values have rounding-scale error at E0 and mid;
    # final exact 8-column correction and independent audit use only the strict root.
    cap=area/1000*80
    B=np.vstack(([0.,0.,-1.],[0.,0.,1.],np.c_[NORMALS,np.full(8,-FACET)]))
    block=sparse.kron(sparse.eye(len(area),format="csr"),B,format="csr")
    cells=np.flatnonzero(area>0)
    chosen=(cells[:,None]*10+np.arange(10)).ravel()
    cap_rhs=np.zeros((len(cells),10)); cap_rhs[:,1]=cap[cells]
    scaled=sparse.hstack([block[chosen],sparse.csr_matrix((len(chosen),1)),
                          np.repeat(cap[cells],10).reshape(-1,1)],format="csr")
    ub=sparse.vstack([sparse.hstack([base["ub"],sparse.csr_matrix((len(base["u"]),1))]),scaled],format="csr")
    u=np.r_[base["u"],cap_rhs.ravel()]
    bounds=list(base["bounds"])+[(0.,.5)]
    bounds[-2]=(0.,11.159)
    for k,z in enumerate(cap):
        bounds[3*k+2]=(0.,z)
    # Equal rigid poses, fixed normal split from strict branch. Candidate constraints
    # derive the strict left Roll target and right opposing local convention.
    transient=np.c_[src.previous.q.wrench_map(s),np.zeros((8,2))]
    m=dict(ub=ub,u=u,eq=sparse.csr_matrix(transient),
           b=target,bounds=bounds,obj=np.r_[np.zeros(len(base["obj"])),-1.])
    lp=src.lp(pack,tag,m,method)
    if not lp.success:
        return None,dict(status=int(lp.status),message=lp.message)
    x=lp.x[:-2].reshape(-1,3)
    assert np.all(x[area==0]==0.)
    return x,dict(status=0,relative_margin_candidate=float(lp.x[-1]),method=method)


def record_candidate(name,t,base,Mf,area,points,tag):
    cols,inv=right_inverse(Mf,area)
    # Inactive material variables are identically zero by construction.
    assert np.all(base[area==0]==0.)
    changes_path=OUT/(name+"_候选基向量.npy")
    np.save(changes_path,base,allow_pickle=False)
    data=dict(name=name,semantics="binary64 base exact rational, plus 8-column rational inverse correction from one common strict H(t_i)",
         base_file=changes_path.name,base_sha256=src.previous.digest(changes_path),t=t,method=tag,
         world_operator="exact material centroids; rows Fx,Fy,Fz,Mx,My,Mz,physical L Fz,physical L Roll holding reaction (negative contact moment)",
         columns=cols,correction_inverse=[[[v.numerator,v.denominator] for v in row] for row in inv],
         predecessor_fixed_matrix="000_L_router[0] reused only in the curve; endpoint correction is separate")
    save(name+"_精确表示.json",data)
    return data


def evaluate_repr(data,calc,Mf):
    path=OUT/data["base_file"]
    assert src.previous.digest(path)==data["base_sha256"]
    base=np.load(path,allow_pickle=False).ravel()
    rational=[P(float(v)) for v in base]
    raw=[sum(a*b for a,b in zip(row,rational) if a and b) for row in Mf]
    inv=[[P(a,b) for a,b in r] for r in data["correction_inverse"]]
    cols=data["columns"]
    assert all(sum(Mf[i][cols[j]]*inv[j][k] for j in range(8))==int(i==k)
               for i in range(8) for k in range(8))
    h=calc["H"]
    e=[a-ivf(b) for a,b in zip(h,raw)]
    ivforce=[ivf(x) for x in rational]
    for j,i in enumerate(cols):
        ivforce[i]+=sum(ivf(p)*d for p,d in zip(inv[j],e) if p)
    return [tuple(ivforce[i:i+3]) for i in range(0,len(ivforce),3)], e


def check(data,c,Mf,points,area,orientation):
    calc=st.model(c,ivf(P(data["t"])))
    q,e=evaluate_repr(data,calc,Mf)
    normals=[(iv.cos(iv.pi*k/4),iv.sin(iv.pi*k/4)) for k in range(8)]
    facet=ivf(P("0.45"))*iv.cos(iv.pi/8)
    gp=[src.vector(v) for v in points]
    active=[]
    fx=[];moment=[]
    for j in range(2):
        f3=tuple(sum(q[i][k] for i in range(j*720,(j+1)*720)) for k in range(3))
        fx.append(f3)
        moment.append(tuple(sum(z[k] for z in (X(gp[i],q[i]) for i in range(j*720,(j+1)*720))) for k in range(3)))
    for i,(force,ar) in enumerate(zip(q,area)):
        if ar==0:
            assert all(v==iv.mpf(0) for v in force)
            continue
        fx0,fy0,z=force
        pressure=ivf(P(2*int(ar),25))-z
        ff=[facet*z-n[0]*fx0-n[1]*fy0 for n in normals]
        crit=min(range(len(ff)),key=lambda k:g.lower(ff[k]))
        active.append(dict(grid=i,leg="LR"[i//720],local_grid=i%720,
                normal_lower_N=g.lower(z),pressure_margin_lower_N=g.lower(pressure),
                pressure_margin_lower_kPa=g.lower(pressure*1000/int(ar)),
                friction_margin_lower_N=g.lower(ff[crit]),facet_at_minimum=crit))
    min_keys=("normal_lower_N","pressure_margin_lower_N","pressure_margin_lower_kPa","friction_margin_lower_N")
    mins={k:min(active,key=lambda r:r[k]) for k in min_keys}
    legs=[]
    for j,(z,loads,m0) in enumerate(zip(calc["legs"],fx,moment)):
        E=z["E"]
        ankle=[]
        grav=(0,0,-calc["g"]*z["sole_weight"])
        FE=A(loads,grav)
        ME=A(S(m0,X(E,loads)),X(S(z["sole_CoM"],E),grav))
        for host,kg,pos in z["hardware"]:
            force_g=(0,0,-calc["g"]*kg)
            FE=A(FE,force_g)
            ME=A(ME,X(S(pos,E),force_g))
        for k in range(3):
            pivot=z["pivots"][k]
            mv=S(m0,X(pivot,loads))
            mv=A(mv,X(S(z["sole_CoM"],pivot),grav))
            for host,kg,pos in z["hardware"]:
                if host<=k and host<2:
                    mv=A(mv,X(S(pos,pivot),(0,0,-calc["g"]*kg)))
            ankle.append(-D(z["axes"][k],mv))
        active_degs=[v*180/iv.pi for v in z["act"]]
        theta_degs=[v[1]*180/iv.pi for v in z["q"]]
        leg=st.leg_motors(c,z,FE,ME,calc["g"])
        # COP global numerator evaluated directly from the same certified fz;
        # minimum absolute edge distances are relative to each sole pivot.
        CoP=tuple(sum(gp[i][k]*q[i][2] for i in range(j*720,(j+1)*720))/loads[2] for k in range(2))
        bx,by=S(CoP,z["sole"][:2])
        lo_edges=[(bx+ivf(P(".150")))*1000,(ivf(P(".030"))-bx)*1000,(by+ivf(P(".05")))*1000,(ivf(P(".05"))-by)*1000]
        torque_margin=[g.lower(ivf(P("11.16"))-abs(v)) for v in leg]
        angle_margin=[g.lower(49-abs(v)) for v in active_degs]
        k1=int(np.argmin(torque_margin))
        k2=int(np.argmin(angle_margin))
        roll=z["spring"]-ankle[0]*(1-2*j)
        legs.append(dict(leg="LR"[j],F_xyz_N=val_range(loads),CoP_world_m=val_range(CoP),
              CoP_edges_mm=val_range(lo_edges),CoP_margin_min_mm=min(g.lower(x-5) for x in lo_edges),
              roll_need_Nm=g.bounds(ankle[0]*(1-2*j)),roll_provided_Nm=g.bounds(z["spring"]),
              roll_residual_abs_upper_Nm=upper_limit(roll),pitch_Nm=g.bounds(ankle[1]),
              pitch_margin_lower_Nm=g.lower(16-abs(ankle[1])),yaw_reaction_CPE_Nm=g.bounds(-ankle[2]),
              E_force_on_CPE_N=val_range(FE),E_moment_on_CPE_Nm=val_range(ME),actual_axes_world=[val_range(v) for v in z["axes"]],
              actual_axis_points_m=[val_range(v) for v in z["pivots"]],
              leg_torque_Nm=val_range(leg),leg_margin_lower_Nm=torque_margin[k1],
              leg_axis_at_min=f'{"LR"[j]}_M{k1+1}',active_angle_deg=val_range(active_degs),
              angle_margin_deg=angle_margin[k2],angle_axis_at_min=f'{"LR"[j]}_M{k2+1}',
              theta_deg=val_range(theta_degs),theta_margin_deg=min(g.lower(10-abs(x-90)) for x in theta_degs),
              wheel_gap_mm=val_range([x*1000 for x in z["wheel_gap"]])))
    F_err=S(A(*fx),(0,0,calc["W"]))
    M_err=S(A(*moment),X(calc["CoM"],(0,0,calc["W"])))
    werr=max(upper_limit(v) for v in F_err)
    merr=max(upper_limit(v) for v in M_err)
    yes=(werr<=1e-5 and merr<=1e-6 and all(v[k]>0. for k,v in mins.items()) and
         all(l["F_xyz_N"][2][0]>0. and l["roll_residual_abs_upper_Nm"]<=1e-7
             and l["pitch_margin_lower_Nm"]>=0 and l["leg_margin_lower_Nm"]>=0 and
             l["angle_margin_deg"]>=0 and l["theta_margin_deg"]>=0 and l["CoP_margin_min_mm"]>=0
             and min(w[0] for w in l["wheel_gap_mm"])>0. for l in legs))
    return dict(name=data["name"],orientation=orientation,t=data["t"],passed=bool(yes),
         world_force_error_abs_upper_N=werr,world_moment_error_abs_upper_Nm=merr,
         CoM_m=val_range(calc["CoM"]),H_intervals=val_range(calc["H"]),
         foot_normal_identity="exact eight-row rational inverse, total 147.15, left = H6, right = total - H6",
         zero_material_cells=48,minimum_cell_margins=mins,per_leg=legs,
         basis_correction_target_delta=val_range(e),
         force_bounds_N=np.array([[g.bounds(v) for v in row] for row in q]))
