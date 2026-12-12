"""Independent audits of the chart-wide sign and the frozen endpoint mismatch."""
from fractions import Fraction
from time import perf_counter
import mpmath as mp
import numpy as np

import branch_certificate as g
import transfer_endpoint as tr
from inputs import OUT,HIST,old,f,write,rows,save,CAP,LEDGER

iv=mp.iv


def add(gate,method,results,start,state,interval):
    ledger=rows(LEDGER)
    assert sum(x["gate"]==gate for x in ledger)<CAP[gate]
    row=dict(id=len(ledger)+1,gate=gate,t=interval,depth=0,precision_bit=128,method=method,
             state_box=state,results=results,elapsed_s=perf_counter()-start)
    write(LEDGER,row)
    return row


def statebox(c):
    start=perf_counter()
    iv.prec=128
    t=g.box(0.,.5)
    roll=g.box(-.02,.02)
    psi=g.box(-.75,.75)
    bp=[g.enc(a)+t*(g.enc(b)-g.enc(a)) for a,b in zip(c["standard_reference_body"],c["next_reference_body"])]
    R=g.rotation(bp)
    out=[]
    for j in (0,1):
        h=g.enc(c["offset_m"])
        sole=g.vector(c["frozen_feet_world_m"][j])
        hip=g.add((bp[0],bp[1],bp[5]),g.mxv(R,(0,g.enc(c["frozen_track_m"])*(2*j-1)/2,0)))
        E=g.add(sole,(0,h*iv.sin(roll),h*(1-iv.cos(roll))))
        EE=g.sub(E,hip)
        e=g.unit(EE)
        U=g.unit(g.sub((1,0,0),g.mul(e[0],e)))
        V=g.cross(e,U)
        n=g.add(g.mul(iv.cos(psi),V),g.mul(-iv.sin(psi),U))
        ny=g.mxv(g.trans(R),n)[1]
        slope=U[0]*iv.cos(psi)
        a,b,_=tr.exact_local(c,t,j)
        assert g.upper(ny)<0. and g.lower(slope)>1e-6
        assert g.upper(EE[2])<0.
        test=[a*iv.sin(x)-b*iv.cos(x) for x in (g.enc(-.02),g.enc(.02))]
        assert g.upper(test[0])<0. and g.lower(test[1])>0.
        out.append(dict(side="LR"[j],body_normal_y_entire_statebox=g.bounds(ny),
                        yaw_radian_slope_entire_statebox=g.bounds(slope),hip_to_E_z_m=g.bounds(EE[2]),
                        roll_equation_left_face_m=g.bounds(test[0]),roll_equation_right_face_m=g.bounds(test[1])))
    return add(1,"独立检查全状态盒法向符号及Yaw导数／Roll两端异号",out,start,
               {"r_L_r_R":[-.02,.02],"psi_L_psi_R":[-.75,.75]},[0.,.5])


def verifier_h(c):
    start=perf_counter()
    iv.prec=128
    A,B,_=tr.exact_local(c,iv.mpf("0.5"))
    v=B/A
    assert g.lower(v)>0. and g.upper(v)<1.
    # Alternating atan: S4 <= atan(v) <= S5 for positive |v|<1.
    p4=v-v**3/3+v**5/5-v**7/7
    p5=p4+v**9/9
    r=iv.mpf([p4.a,p5.b])
    with np.load(HIST/"BC_连续纠偏系数及端点原始格力.npz",allow_pickle=False) as z:
        h_arch=float(z["000_L_targets"][1,7])
        M=z["000_L_world_matrix"]
        K=z["000_L_router"][0]
    err=g.enc(old.BP)-g.enc(old.KP)*r-g.enc(h_arch)
    assert g.upper(err)<0.
    nz=np.flatnonzero(np.any(K!=0,axis=1))
    mk=[[sum(Fraction(float(M[i,j]))*Fraction(float(K[j,k])) for j in nz if M[i,j] and K[j,k])
         for k in range(8)] for i in range(8)]
    scales=[1,1,1,20,20,20,1,20]
    exact_inf=max(sum(abs((mk[j][i]-int(j==i))*scales[j]/scales[i]) for i in range(8)) for j in range(8))
    assert exact_inf<Fraction(1)
    return add(2,"独立atan交错级数区间和精确二进制有理矩阵乘积",dict(
       atan_x_ratio_interval=g.bounds(v),roll_interval_including_tail_rad=g.bounds(r),
       sign_resolved_left_H_delta_Nm=g.bounds(err),exact_memory_matrix_residual_as_ratio=[exact_inf.numerator,exact_inf.denominator],
       exact_memory_matrix_residual_high=np.nextafter(float(exact_inf),np.inf),
       H7_required_not_stored=True,encoded_K_full_column_rank=True),start,
       {"roll_left_rad":g.bounds(r),"psi_left_rad":[0.,0.]},[.5,.5])


def main():
    c=f.read(OUT/"冻结几何常数与已归档点值.json")
    assert not any("独立atan" in x["method"] for x in rows(LEDGER))
    out=[statebox(c),verifier_h(c)]
    save("两关独立符号与端点复算.json",out)
    print(out[1]["results"]["sign_resolved_left_H_delta_Nm"],out[1]["results"]["exact_memory_matrix_residual_high"],flush=True)


if __name__=="__main__":
    main()
