"""Validated branch continuation by exact elimination of locked yaw and Roll offset."""
import argparse
from collections import Counter
import math
import time
import numpy as np
import mpmath as mp

import inputs as io
from inputs import OUT, save, rows, write, f, old

iv=mp.iv


def enc(x):
    return iv.mpf(float(x))


def vector(x):
    return tuple(enc(y) for y in x)


def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))


def mul(x,a):
    return tuple(x*y for y in a)


def norm(a):
    return iv.sqrt(sum(x**2 for x in a))


def unit(a):
    return mul(1/norm(a),a)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def cross(a,b):
    return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])


def cross2(a,b):
    return a[0]*b[1]-a[1]*b[0]


def mxv(m,a):
    return tuple(dot(x,a) for x in m)


def trans(m):
    return tuple(zip(*m))


def rx(r):
    c,s=iv.cos(r),iv.sin(r)
    return ((1,0,0),(0,c,-s),(0,s,c))


def ry(r):
    c,s=iv.cos(r),iv.sin(r)
    return ((c,0,s),(0,1,0),(-s,0,c))


def rz(r):
    c,s=iv.cos(r),iv.sin(r)
    return ((c,-s,0),(s,c,0),(0,0,1))


def rotation(body):
    cols=[mxv(rz(body[4]),mxv(ry(-body[3]),mxv(rx(body[2]),e))) for e in
          ((1,0,0),(0,1,0),(0,0,1))]
    return trans(cols)


def lower(x):
    return float(np.nextafter(float(x.a),-np.inf))


def upper(x):
    return float(np.nextafter(float(x.b),np.inf))


def bounds(x):
    return [lower(x),upper(x)]


def box(a,b):
    return iv.mpf([float(a),float(b)])


def acos(x):
    return iv.atan2(iv.sqrt(1-x**2),x)


def cc(aim,r,d,side):
    length=norm(aim)
    axis=mul(1/length,aim)
    along=(r**2-d**2+length**2)/(2*length)
    v=r**2-along**2
    assert lower(v)>0.
    return add(mul(along,axis),mul(enc(side)*iv.sqrt(v),(-axis[1],axis[0]))),v,length


def check_leg(c,t,j):
    body=[enc(a)+t*(enc(b)-enc(a)) for a,b in zip(c["standard_reference_body"],c["next_reference_body"])]
    h=enc(c["offset_m"])
    R=rotation(body)
    sole=vector(c["frozen_feet_world_m"][j])
    assert c["frozen_stance"][j]==[[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]]
    o=add((body[0],body[1],body[5]),mxv(R,(0,enc(c["frozen_track_m"])*enc(2*j-1)/2,0)))
    a=o[2]-sole[2]-h
    b=sole[1]-o[1]
    # With locked yaw and psi=0 the Roll-first position-offset equations cancel h*sin(r)*cos(r).
    assert lower(a)>0.
    r=iv.atan2(b,a)
    c_r=a/iv.sqrt(a**2+b**2)
    s_r=b/iv.sqrt(a**2+b**2)
    E=add(sole,(0,h*s_r,h*(1-c_r)))
    d=norm(sub(E,o))
    axis=mul(1/d,sub(E,o))
    ex=(1,0,0)
    U=sub(ex,mul(axis[0],axis))
    u=unit(U)
    v=unit(cross(axis,u))
    # Normal sign retained by the deployed local scheme in the entire allowed twist chart.
    psi=box(-.75,.75)
    ntwist=add(mul(iv.cos(psi),v),mul(-iv.sin(psi),u))
    ny=mxv(trans(R),ntwist)[1]
    yaw_slope=iv.cos(psi)*u[0]
    # Since REST y column and row are canonical eY, R01(psi)=u_x*sin(psi).
    # At psi=0 yaw=0; R00>0 below excludes the Euler pi branch.
    legs=vector(c["design_lengths_m"])
    signs=c["frozen_fivebar_planar_signs"]
    g=enc(c["design_row"][4])
    pe=(0,-d)
    C,hc,lc=cc(pe,legs[0],legs[2],signs[0])
    P=add(mul(1-g,C),mul(g,pe))
    D,hd,ld=cc(P,legs[1],legs[3],signs[1])
    dc,pc=sub(D,C),sub(P,C)
    pdisc=enc(signs[2])*cross2(dc,pc)
    uv=unit(dc)
    projection=( (g*legs[2])**2-legs[3]**2+norm(dc)**2)/(2*norm(dc))
    hf=(g*legs[2])**2-projection**2
    X=unit(sub(pe,C))
    legX=add(mul(X[0],u),mul(-X[1],axis))
    legY=mul(-1,v)
    legZ=cross(legX,legY)
    # N0372 REST frame is planar by geometry, independently recomputed in rest().
    RR=rest(c)
    plus_x=dot((legX[0],legY[0],legZ[0]),RR[0])
    ankle_yz_cos_pitch=plus_x
    pitch=iv.atan2(dot((legX[0],legY[0],legZ[0]),RR[2]),plus_x)
    # Force reference, wheel geometry and the spherical relative phases use the same C/D outputs.
    def world(p):
        return add(o,add(mul(p[0],u),mul(-p[1],axis)))
    W=add(world(C),mul(enc(c["design_row"][6]),sub(E,world(C))))
    direction=unit(sub(E,world(C)))
    A=add(world(C),add(mul(enc(c["design_row"][10])/1000,direction),
                       mul(enc(c["design_row"][12])/1000,cross(v,direction))))
    axial=z_component=v[2]
    # Each finite cylinder's lowest point is ≥ center_z - radius sqrt(1-nz²) - halfwidth |nz|.
    wheels=[]
    for p,rad,half_width in ((W,enc(c["design_row"][5])/1000,enc(.014)),
                             (A,enc(c["design_row"][11])/1000,enc(.011))):
        wheels.append(p[2]-rad*iv.sqrt(1-axial**2)-half_width*abs(axial))
    current=[]
    for k,pt in enumerate((C,D)):
        ray=mul(1/legs[k],mxv(trans(R),sub(world(pt),o)))
        phi=iv.atan2(ray[0],-ray[2])
        theta=acos(ray[1])
        a_deg,b_deg=((60,50),(65,45))[k]
        aa,bb=iv.pi*a_deg/180,iv.pi*b_deg/180
        cc0=-iv.cos(aa)/iv.sin(bb)
        sin_th=iv.sqrt(1-ray[1]**2)
        ar,discrimination,gains=[],[],[]
        for si in (-1,1):
            cosine=(-iv.cos(aa)-si*iv.cos(bb)*ray[1])/(iv.sin(bb)*sin_th)
            h0=1-cosine**2
            assert lower(h0)>0.
            angle=phi-iv.pi*enc(c["active_reference_deg"][k])/180+acos(cc0)-acos(cosine)
            ar.append(angle*180/iv.pi)
            discrimination.append(h0)
            gains.append((si*iv.cos(bb)+iv.cos(aa)*ray[1])/(iv.sin(bb)*sin_th**2*iv.sqrt(h0)))
        current.append(dict(q_phi_theta_rad=[bounds(phi),bounds(theta)],
                            theta_deg=bounds(theta*180/iv.pi),active_deg=[bounds(x) for x in ar],
                            sphere_discriminants=[bounds(x) for x in discrimination],
                            dq_active_det=bounds(gains[1]-gains[0]),
                            angle_chart_minus_rayZ=bounds(-ray[2])))
    # Exact scalar derivative dF/dr = a cos r + b sin r across the explicit Roll state box.
    rollbox=box(-.02,.02)
    dr=a*iv.cos(rollbox)+b*iv.sin(rollbox)
    valid=(lower(yaw_slope)>1e-6 and upper(ny)<0. and lower(plus_x)>0.
         and lower(pdisc)>0. and lower(hf)>1e-9 and lower(dr)>0.
         and min(lower(i) for i in wheels)>0.
         and all(80.<x["theta_deg"][0]<=x["theta_deg"][1]<100. and
                 all(-49.<u0<=u1<49. for u0,u1 in x["active_deg"]) and
                 x["dq_active_det"][0]>0. and x["angle_chart_minus_rayZ"][0]>0. for x in current))
    return dict(physical_side="LR"[j],roll_root_rad=bounds(r),twist_root_rad=[0.,0.],
                pitch_rad=bounds(pitch),yaw_exact_rad=0,discrete_assembly={
                  "c_circle":signs[0],"d_circle":signs[1],"p_circle":signs[2],
                  "body_normal_Y_full_twist_chart":bounds(ny),"sphere_angles":current},
                closure_box={"roll_rad":[-.02,.02],"twist_rad":[-.75,.75]},
                roll_root_interior=(lower(r)>-.02 and upper(r)<.02),roll_yaw_chart_cos_pitch=bounds(ankle_yz_cos_pitch),
                roll_unique_derivative_m_per_rad=bounds(dr),yaw_unique_derivative_full_chart=bounds(yaw_slope),
                hip_to_E_norm_m=bounds(d),projected_world_X_norm=bounds(norm(U)),P_norm_m=bounds(ld),
                C_circle_discriminant_m2=bounds(hc),D_circle_discriminant_m2=bounds(hd),
                P_circle_discriminant_m2=bounds(hf),P_oriented_branch_m2=bounds(pdisc),
                wheel_gap_bound_mm=[bounds(x*1000) for x in wheels],pass_all=bool(valid and lower(r)>-.02 and upper(r)<.02))


def rest(c):
    # Source porjection: geometry(BASE, old.poses()[0]) at body X=.038, zero angles,
    # psi=0 and matching body/foot tracks. It is exactly a y-axis rotation.
    rp=c["rest_generation_pose"]
    assert all(x==0 for x in rp[1:]) and c["rest_track_m"]==c["rest_foot_track_m"]
    l=vector(c["base_lengths_m"])
    xx=enc(-rp[0])
    zz=enc(.05)-enc(c["rest_height_m"])
    v=(xx,0,zz)
    d=norm(v)
    ax=unit(v)
    U=unit(sub((1,0,0),mul(ax[0],ax)))
    # The actual rest branch can be recovered from its N0372 C circle sign.
    C,_,_=cc((0,-d),l[0],l[2],c["base_inverse_signs"][0])
    a=add(mul(C[0],U),mul(-C[1],ax))
    X=unit(sub(v,a))
    Y=(0,1,0)
    Z=cross(X,Y)
    return trans((X,Y,Z))


def evaluate(c,l,r,depth,precision,label):
    previous=rows(io.LEDGER)
    assert len(previous)<io.CAP[1] and depth<=16 and all(v["gate"]==1 for v in previous)
    start=time.perf_counter()
    iv.prec=precision
    row=dict(id=len(previous)+1,gate=1,t=[l,r],depth=depth,precision_bit=precision,
             method="精确消元＋向外舍入分支判别式与导数",purpose=label)
    try:
        t=box(l,r)
        legs=[check_leg(c,t,j) for j in (0,1)]
        row.update(legs=legs,accepted=all(x["pass_all"] for x in legs))
    except (ValueError,ZeroDivisionError,AssertionError) as ex:
        row.update(accepted=False,failure=repr(ex))
    row["elapsed_s"]=time.perf_counter()-start
    write(io.LEDGER,row)
    print(row["id"],row["t"],precision,row["accepted"],flush=True)
    return row


def contains_target(leg,endpoint):
    return all(a<=b0<=b1<=c for (a,c),(b0,b1) in zip(
               [leg["closure_box"]["roll_rad"],leg["closure_box"]["twist_rad"]],
               [endpoint["roll_root_rad"],endpoint["twist_root_rad"]]))


def run():
    assert not rows(io.LEDGER)
    c=f.read(OUT/"冻结几何常数与已归档点值.json")
    c["base_inverse_signs"]=list(io.lat.k.constants(np.asarray(c["base_row"])[:10])[2:])
    iv.prec=128
    rr=rest(c)
    archive=np.array(c["baseline_rest_matrix_archived"])
    a=np.array([[float(v.mid) if hasattr(v,"mid") else v for v in row] for row in rr])
    delta=float(np.max(abs(a-archive)))
    assert delta<1e-12
    save("姿态零位几何与由来.json",dict(source="REST 为归档 BASE 圆交点求得的水平纯 Y 轴旋转",
        nominal_interval_128=[[bounds(v) if hasattr(v,"mid") else [v,v] for v in row] for row in rr],
        original_encoded_matrix=archive,archived_form_difference_max_abs=delta,base_inverse_signs=c["base_inverse_signs"],
        explanation="采用原几何定义的实数延拓，归档浮点矩阵只用来对应原坐标图"))
    queue=[(0.,.5,0)]
    found=[]
    pending=[]
    while queue:
        l,r,d=queue.pop(0)
        if len(rows(io.LEDGER))>=150:
            pending.append([l,r])
            continue
        row=evaluate(c,l,r,d,53,"首段分支与窗口")
        if row["accepted"]:
            found.append(row)
        elif d<8:
            mid=(l+r)*.5
            queue.extend([(l,mid,d+1),(mid,r,d+1)])
        else:
            pending.append([l,r])
    found.sort(key=lambda x:x["t"][0])
    joints=sorted({x for z in found for x in z["t"]})
    same=[]
    for x in joints:
        if len(rows(io.LEDGER))>=io.CAP[1]:
            break
        check=evaluate(c,x,x,0,128,"公共端点同根／归档分支对应")
        ends=[z for z in found if x in z["t"]]
        accepted=check["accepted"] and all(contains_target(ep,cur) for z in ends for ep,cur in zip(z["legs"],check["legs"]))
        match=next((r for r in c["historical_samples"] if r["t"]==x),None)
        agreement=None
        if match is not None and check["accepted"]:
            agreement=[]
            for j,leg in enumerate(check["legs"]):
                r0=match["angles_rad"][j][0]
                r1=sum(leg["roll_root_rad"])/2
                agreement.append(dict(side="LR"[j],historical_roll_rad=r0,exact_root_rad=leg["roll_root_rad"],
                   center_difference_rad=r1-r0,original_approx_in_reference_box=leg["closure_box"]["roll_rad"][0]<r0<leg["closure_box"]["roll_rad"][1],
                   historical_twist_rad=match["twists_rad"][j],
                   historical_numeric_closure_mm=match["closure_mm"]))
        same.append(dict(t=x,checks_box_ids=[z["id"] for z in ends],evaluation=check["id"],same_root=accepted,archive_agreement=agreement))
    covered=(not pending and bool(found) and found[0]["t"][0]==0. and found[-1]["t"][1]==.5 and
             all(x["t"][1]==y["t"][0] for x,y in zip(found,found[1:])) and
             len(same)==len(joints) and all(x["same_root"] for x in same))
    save("关口一闭环证书及公共端点.json",dict(certified=covered,boxes=found,unresolved=pending,endpoint_joins=same,
         case="000_L, 第0段, t∈[0,1/2]",calc="严格消元，Roll解析唯一根与Yaw独立单调根，CAD没有修改"))
    print("gate 1",covered,"segments",len(found),"endpoint checks",len(same),flush=True)


if __name__=="__main__":
    run()
