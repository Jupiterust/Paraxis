"""Final read-only checks and auditable evaluation at arbitrary t."""
from collections import Counter
import argparse
from contextlib import ExitStack
import json

import numpy as np
import mpmath

import diagnose as D
import curve as Q
from frozen import OUT, PRIOR, FULL, old, read, save, writer, CASES, START, LIMITS, case_id, sha


def get_coeff(data,i,side):
    key=case_id(i,side)
    return tuple(data[key+"_"+v] for v in ("times","anchors","targets","router"))


def verify(regenerate=False):
    for f,h in read(OUT/"A_签批与冻结指纹.json")["inputs"].items():
        assert sha(f)==h,f
    calls,returns=Q.journal(),Q.journal("求解返回.jsonl")
    assert len(calls)==len(returns)==24 and all(all(v[k]==value for k,value in c.items()) for c,v in zip(calls,returns))
    counts=Counter(r["pack"] for r in calls)
    assert counts=={"B":16,"C":4,"D":4} and all(n<=LIMITS[k] for k,n in counts.items())
    assert all(r["status"]==0 for r in returns)
    a=read(OUT/"A_端点与既有内点只读回放.json")
    checks=read(OUT/"D_候选曲线逐点检查.json")
    independent=read(OUT/"D_独立临界同帧复核.json")
    envel=read(OUT/"区间包络独立计数.json")
    assert len(a)==26 and len(checks)==100 and len(independent)==4 and len(envel)==32
    proof=Counter(q["case"] for q in envel)
    assert max(proof.values())<=512 and len(envel)<=2048 and max(q["depth"] for q in envel)<=16
    assert all(q["point_numerically_passes"] and q["leg_mapping_error_Nm"]<1e-6 and q["ankle_mapping_error_Nm"]<1e-6 for q in checks)
    assert all(q["independent"]["point_numerically_passes"] for q in independent)
    with ExitStack() as es:
        points={k:es.enter_context(np.load(p,allow_pickle=False)) for k,p in dict(
             prior=PRIOR/"逐材料格坐标有效面积及三向力.npz",C=FULL/"C_063重配原始格力.npz").items()}
        data=es.enter_context(np.load(OUT/"BC_连续纠偏系数及端点原始格力.npz",allow_pickle=False))
        summary=[]
        covers=[]
        for i,side in CASES:
            k=case_id(i,side)
            c=get_coeff(data,i,side)
            src=sorted([r for r in a if (r["i"],r["side"])==(i,side) and r["t"] in (0.,1.)],key=lambda x:x["t"])
            for j,q in zip((0,-1),src):
                raw=Q.F.raw(points[q["package"]],q["key"])[0]
                assert np.array_equal(c[1][j],raw)
                assert np.array_equal(Q.evaluate_coeff(c[2][j],c,float(q["t"]))[0],raw)
            rows=sorted([r for r in checks if (i,side)==(r["i"],r["side"])],key=lambda x:x["t"])
            unload=np.array([r["computed_fz_unloading_N"] for r in rows])
            assert np.all(np.diff(unload)<0) and np.all(unload[:-1]>0)
            if i==63:
                assert unload[-1]==0 and rows[-1]["weak_cell_abs_xyz_max_N"]==[0.,0.,0.]
                assert rows[-1]["CoP_edge_mm"][int(side=="L")] is None
            bounds=[q for q in envel if q["case"]==k and q["precision_bit"]==53]
            assert len(bounds)==len(c[0])-1 and all(q["encoded_row_rank_eight"] and q["exact_zero_material_routing"] for q in bounds)
            summary.append(dict(case=k,pose_interval=[i,i+1],side=side,classification="仅有限采样通过",
                full_interval_certified=False,known_proven_subintervals=[],unresolved_strict_full_constraints_interval=[0.,1.],
                endpoint_keys=[q["key"] for q in src],endpoint_raw_force_delta_max_N=0.,
                numerical_sample_count=len(rows),sample_t=[r["t"] for r in rows],samples_passing=len(rows),
                smallest_sample_unload_drop_N=-max(np.diff(unload)),nearest_interior_time=rows[-2]["t"],
                nearest_interior_weak_force_N=rows[-2]["computed_fz_unloading_N"],
                nearest_interior_max_abs_cell_xyz_N=rows[-2]["weak_cell_abs_xyz_max_N"],
                leg_min_margin_Nm=min(r["leg_margin_Nm"] for r in rows),ankle_pitch_max_Nm=max(r["max_pitch_Nm"] for r in rows),
                cop_min_margin_mm=min(r["cop_margin_mm"] for r in rows),
                max_Roll_residual_Nm=max(np.max(abs(np.array(r["roll_error_Nm"]))) for r in rows),
                encoded_fixed_matrix_infinity_error_upper=max(r["router_inverse_error_infinity_upper"] for r in bounds),
                envelope_calls=proof[k],candidate_failure_witness=False,physical_blockage_witness=False,
                stop_reason="缺闭环与装配/锁Yaw分支、质心与回传雅可比的严谨区间扩展，以及逐格活动面零裕量的符号界"))
            for q in bounds:
                covers.append(dict(case=k,t0=q["t0"],t1=q["t1"],
                     sampled_positions=[r["t"] for r in rows if q["t0"]<=r["t"]<=q["t1"]],
                     both_knot_values_exact=True,encoded_route_rank_eight=True,zero_material_preserved=True,
                     fixed_matrix_identity_error_bound=q["router_inverse_error_infinity_upper"],
                     rigorous_full_constraints_subinterval=False,coverage="有限采样，整段几何与约束未决"))
    assert sha(Q.F.TASK)==Q.F.SEAL
    if regenerate:
        writer("四项结论矩阵.csv",summary)
        save("四项结论与未覆盖条件.json",summary)
        writer("分段覆盖与共用结点.csv",covers)
        save("专项双账与验收.json",dict(prior=START,cumulative=START+len(calls),solver_used=len(calls),solver_limit=48,
             per_solver_pack={k:counts[k] for k in LIMITS},optimization_limits=LIMITS,returned_status=Counter(str(v["status"]) for v in returns),
             enclosure_evaluations=len(envel),enclosure_limit=2048,enclosure_case_limit=512,per_case_enclosure=proof,
             used_depth_max=max(r["depth"] for r in envel),permitted_depth_max=16,
             used_precision_modes=sorted(set(r["precision_bit"] for r in envel)),archived_witnesses_replayed=len(a),
             candidate_sample_checks=len(checks),independent_point_solves=len(independent),full_interval_certificates=0,
             robot_promoted=0,stop="提交三方联合审核"))
        save("复现脚本与数值环境.json",dict(mpmath=mpmath.__version__,highs_primal_dual_tol=1e-9,
             scripts={f.name:sha(f) for f in sorted(OUT.glob("*.py"))},physical_limits_source=Q.F.SEAL,
             sampled_roundoff_checks_N=1e-8,strict_interval_rounding_modes=[53,128,256]))
    else:
        assert read(OUT/"四项结论与未覆盖条件.json")==old.norm(summary)
        assert read(OUT/"专项双账与验收.json")["solver_used"]==len(calls)
        assert read(OUT/"专项双账与验收.json")["enclosure_evaluations"]==len(envel)
    print("Verified 4 case summaries, exact eight endpoint arrays, separate 24/48 and 32/2048 ledgers. Additional optimizations: 0.")


def evaluate(i,side,t):
    study=Q.F.source.C.study_from_source()
    with (old.n.free_roll_model(),
          np.load(OUT/"BC_连续纠偏系数及端点原始格力.npz",allow_pickle=False) as data):
        if (i,side) not in CASES or not 0.<=t<=1.:
            raise ValueError("use --i 0 or 63, --side L/R and --t in [0,1]")
        c=get_coeff(data,i,side)
        record,forces=D.sample(study,i,side,t,c)
    return record,forces


if __name__=="__main__":
    arg=argparse.ArgumentParser()
    arg.add_argument("--export",action="store_true")
    arg.add_argument("--i",type=int)
    arg.add_argument("--side",choices=("L","R"))
    arg.add_argument("--t",type=float)
    a=arg.parse_args()
    old.OUT=OUT
    if a.i is None:
        verify(a.export)
    else:
        record,_=evaluate(a.i,a.side,a.t)
        print(json.dumps(old.norm(record),ensure_ascii=False,indent=2))
