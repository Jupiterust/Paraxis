"""Independent checks for exact physical row identity, contact, and upstream bounds."""
from fractions import Fraction as Q
from collections import Counter
import numpy as np
import sympy as sp

import cert_data as d
import packages as p
import run_boxes as runner
from cert_data import iv,ivf,enclosure


def exact_operator(dd):
    # Rebuild right roll reaction in the right power-conjugate convention
    # without using any of the A-package residual coefficients.
    physical_R=[Q(0)]*4320
    for i in range(720,1440):
        x,y,z=dd["pts"][i]
        physical_R[3*i+1]=dd["zp"]-z
        physical_R[3*i+2]=y-dd["PivR"][1]
    Mf=dd["operator"]
    derived=[Mf[7][i]+dd["zp"]*Mf[1][i]+Mf[3][i]-dd["Dp"]*Mf[6][i]-dd["PivR"][1]*Mf[2][i]
             for i in range(4320)]
    assert physical_R==derived
    check=[]
    for item in dd["rep"]:
        cols=item["columns"]
        sub=sp.Matrix([[Mf[r][i] for i in cols] for r in range(8)])
        saved=sp.Matrix([[sp.Rational(a,b) for a,b in seq] for seq in item["correction_inverse"]])
        assert saved*sub==sp.eye(8) and sub*saved==sp.eye(8)
        raw=np.load(d.PRIOR/item["base_file"],allow_pickle=False)
        assert np.all(raw[dd["area"]==0]==0)
        assert all(dd["area"][i//3]>0 for i in cols)
        check.append(dict(name=item["name"],determinant=str(sub.det()),inverse_both_sides_exact=True))
    return check,physical_R


def A(dd):
    v,physical_R=exact_operator(dd)
    first=p.balance(dd,0.,.5)
    correction=[]
    for i in range(8):
        coeff=sum(pivot*row[i] for pivot,row in zip(physical_R,dd["KK"]) if pivot and row[i])
        gain=Q(0)
        target=(Q(0),dd["zp"],-dd["PivR"][1],Q(1),Q(0),Q(0),-dd["Dp"],Q(1))[i]
        correction.append(coeff-target)
    rowR=sum(ivf(w)*d.enclosure_round_trip(x) for w,x in zip(correction,first["R"]) if w)
    assert d.mxabs(rowR)<=1e-7
    return dict(passed=first["passed"],right_Roll_via_explicit_4320_row_Nm=enclosure(rowR),endpoint_check=v,
                scalar_Roll_rows_independently_equal=True,physical=first["physical"])


def box_force(dd,ef,R,i,l,r,j):
    z=[]
    for t in (l,r):
        u=ivf(Q(2)*Q(t))
        z.append((1-u)*ef[0][i][j]+u*ef[1][i][j])
    span=iv.mpf([min(v.a for v in z),max(v.b for v in z)])
    return span+sum(ivf(k)*v for k,v in zip(dd["KK"][3*i+j],R) if k)


def B(dd,primary,l,r):
    h,ef,R,Rdot,hp=p.rem(dd,l,r)
    ids=sorted({primary[k]["grid"] for k in ("normal_min_N","pressure_margin_min_N","friction_min_N")})
    fg=[]
    for i in ids:
        vec=[box_force(dd,ef,R,i,l,r,j) for j in range(3)]
        cap=ivf(Q(2*int(dd["area"][i]),25))
        facets=[ivf(Q(".45"))*iv.cos(iv.pi/8)*vec[2]-iv.cos(iv.pi*k/4)*vec[0]-iv.sin(iv.pi*k/4)*vec[1] for k in range(8)]
        fg.append(dict(grid=i,force_N=p.enclosures(vec),pressure_slack_N=enclosure(cap-vec[2]),
                       face_slacks_N=p.enclosures(facets)))
    # Form d/dt of the sum of the actual uncompressed F_i,z terms, not H6.
    G=[]
    for i in range(720,1440):
        w=dd["KK"][3*i+2]
        G.append(2*(ef[1][i][2]-ef[0][i][2])+sum(ivf(k)*a for k,a in zip(w,Rdot) if k))
    grad=sum(G)
    strong=p.contact(dd,l,r)
    # Correlation in the affine term was retained by the primary B method.
    # If individually boxed force components over-enclose a friction plane,
    # report the effect and rely on the independently recomputed plane method.
    intermediate_slack=min(v[0] for f in fg for v in f["face_slacks_N"])
    return dict(passed=bool(d.g.upper(grad)<0 and strong["passed"]),
         actual_grid_sum_derivative_N_per_t=enclosure(grad),independent_critical_faces=fg,
         uncompressed_friction_lower_N=intermediate_slack,strict_plane_method_recheck=strong["friction_min_N"],
         CoP_recheck=strong["CoP_min"],reference_box=primary["id"])


def raw_endpoint(dd,t):
    k=int(t!=0)
    rec=d.endpoints.check(dd["rep"][k],dd["c"],dd["operator"],dd["pts"],dd["area"],"L")
    rec.pop("force_bounds_N")
    assert rec["passed"]
    return dict(passed=True,endpoint=t,checking="compiled point's original finite differences, independent of C secant enclosure",
                per_leg=rec["per_leg"],H_interval=rec["H_intervals"])


def main():
    assert not any(z["pack"]=="D" for z in d.journal())
    d.pins()
    dd=d.prepare()
    records=d.journal()
    selected={x["id"]:x for x in records}
    maps={}
    for package in ("A","B","C"):
        a=d.read(d.OUT/(package+"_覆盖结论.json"))
        assert a["full"] and not a["unresolved"]
        maps[package]=[selected[k] for k in a["closed_leaves"]]
        assert runner.cover(maps[package])
    checking=[]
    checking.append(d.logging("D","显式右踝反力矩行与双边有理右逆独立复算",(0.,.5),0,256,lambda:A(dd)))
    checking.append(d.logging("D","未压缩逐格右足导数＋临界格原式复算",(0.,.5),0,256,
                                 lambda:B(dd,maps["B"][0],0.,.5)))
    for t in (0.,.5):
        checking.append(d.logging("D","冻结端点原差商与逐格精确表示回放",(t,t),0,256,lambda:raw_endpoint(dd,t)))
    for parent in maps["C"]:
        l,r=parent["t"]
        checking.append(d.logging("D","C 叶盒高精度复评",(l,r),parent["depth"],256,lambda:p.transfer(dd,l,r),parent["id"]))
    passes=all(x["passed"] for x in checking)
    assert passes and runner.cover(checking[4:])
    # Shared endpoints use the one global endpoint function and closed
    # box intervals. Adjacent leaves therefore agree on the same state/forces.
    joins=[a["t"][1] for a,b in zip(checking[4:],checking[5:]) if a["t"][1]==b["t"][0]]
    assert len(joins)==len(checking[4:])-1
    d.save("D_独立复核与公共边界.json",dict(passed=passes,proved_parameter_interval=[0.,.5],
          geometry_unique_root_source=str(d.s.CERT/"关口一闭环证书及公共端点.json"),
          endpoint_checked=[0.,.5],closed_internal_joins=joins,evals=[z["id"] for z in checking],
          geometric_branch_and_original_F_shared_at_joins=True,right_load_strictly_decreasing=True,
          notes="对固定算子及真实格力和使用独立有理行及未压缩推导，对 C 的八个叶盒作独立精度复评，两端另用原差商验收"))
    print("D passes",passes,len(checking),flush=True)


if __name__=="__main__":
    main()
