"""Evaluate the stored curve and independently re-solve critical point diagnostics."""
from collections import Counter
import numpy as np

import curve as Q
from frozen import OUT,FULL,old,read,save,writer,system


def sample(study,i,side,t,coeff):
    s=system(study,i,side,t)
    rhs,expected,roll=Q.rhs(study,s)
    f,gap=Q.evaluate_coeff(rhs,coeff,t)
    acceptance=Q.checks(s,f)
    weak=int(side=="L")
    return dict(i=i,side=side,t=t,computed_fz_unloading_N=acceptance["per_foot_force_N"][weak,2],
        demanded_fz_unloading_N=expected[weak], rhs_correction_scaled_inf_N=np.max(abs(Q.SCALE*gap)),
        weak_cell_abs_xyz_max_N=np.max(abs(f[s["ids"]//720==weak]),axis=0),
        endpoint_match_exact=bool(np.array_equal(f,coeff[1][0 if t==0. else -1])) if t in (0.,1.) else None,
        **acceptance),f


def main():
    calls=Q.journal()
    assert not any(r["pack"]=="D" for r in calls)
    data=np.load(OUT/"BC_连续纠偏系数及端点原始格力.npz",allow_pickle=False)
    study=Q.F.source.C.study_from_source()
    records=[]
    witnesses={}
    faults=[]
    for i,side in Q.F.CASES:
        k=Q.case_id(i,side)
        c=tuple(data[k+"_"+v] for v in ("times","anchors","targets","router"))
        lo,hi=c[0][:-1],c[0][1:]
        times=sorted(set(c[0])|set(lo+(hi-lo)/4)|set((lo+hi)/2)|set(lo+3*(hi-lo)/4))
        rs=[]
        all_forces={}
        for t in times:
            r,f=sample(study,i,side,float(t),c)
            rs.append(r)
            all_forces[t]=f
            old.write("D_候选曲线逐点只读检查.jsonl",r)
        assert rs[0]["endpoint_match_exact"] and rs[-1]["endpoint_match_exact"]
        failed=[r for r in rs if not r["point_numerically_passes"]]
        # D tries independent DS at the worst violation, or at the thinnest practical node.
        def strength(r):
            return max(np.max(abs(r["roll_error_Nm"]))/1e-7,-r["friction_force_margin_N"]/1e-8,
                     -r["pressure_force_margin_N"]/1e-8,-r["normal_min_N"]/1e-8,-r["cop_margin_mm"]/1e-6)
        interior=[r for r in rs if 0.<r["t"]<1.]
        selected=max(interior,key=strength)
        t=selected["t"]
        f,independent=Q.new_anchor(study,i,side,t,c[1][0],c[1][-1],pack="D",method="highs-ds")
        ii=[x for x in rs if x["t"]==t][0]
        if f is not None:
            witnesses[k+"_independent_grid_N"]=f
        witnesses[k+"_candidate_grid_N"]=all_forces[t]
        faults.append(dict(i=i,side=side,t=t,candidate=ii,independent=independent,
           assessment="所选位置独立全约束配载通过" if f is not None and independent["point_numerically_passes"] else "独立求解未完成确认"))
        records+=rs
        print(k,len(rs),len(failed),"worst",t,strength(selected),flush=True)
    save("D_候选曲线逐点检查.json",records)
    save("D_独立临界同帧复核.json",faults)
    np.savez_compressed(OUT/"D_临界点原始格力.npz",**witnesses)
    writer("D_曲线有限采样矩阵.csv",[{k:v for k,v in r.items() if k not in
           ("leg_Nm","E_force_on_CPE_N","E_moment_on_CPE_Nm","yaw_reaction_CPE_Nm")} for r in records])


if __name__=="__main__":
    old.OUT=OUT
    with old.n.free_roll_model():
        main()
