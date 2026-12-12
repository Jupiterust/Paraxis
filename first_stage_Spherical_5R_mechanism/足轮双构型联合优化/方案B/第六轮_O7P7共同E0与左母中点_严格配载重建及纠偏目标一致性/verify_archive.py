"""Independent source replay, endpoint expression evaluator, and archive verifications."""
import argparse
from collections import Counter
from pathlib import Path
import json
from fractions import Fraction as Fr

import numpy as np

import setup_strict as S
import endpoint as E
import strict_model as st
from setup_strict import OUT,HIST,old,f,g,iv,ivf,js,save


def source_replay():
    """Existing floating source cross-check at the same authorized endpoint poses."""
    c=js(OUT/"冻结参数与实际材料映射.json")
    study=f.source.C.study_from_source()
    locations,areas=E.rational_grid(c)
    exact_map=E.world_operator(c,locations)
    source_records=[]
    for package,t,sides in (("E0",0.,("L","R")),("mid",.5,("L",))):
        vv=js(OUT/(package+"_关口.json"))
        rep=js(OUT/vv["manifest"])
        stage=st.model(c,ivf(Fr(t)))
        af,_=E.evaluate_repr(rep,stage,exact_map)
        q=np.asarray([[S.middle(x) for x in row] for row in af])
        for side in sides:
            actual=f.system(study,0,side,t)
            stored=next(x for x in vv["orientation_audits"] if x["orientation"]==side)
            ref=np.asarray([pt[3] for pt in actual["mat"]["points"]])
            assert np.array_equal(actual["ids"],np.arange(len(locations)))
            assert np.max(abs(ref-np.asarray(locations,dtype=float)))<1e-12
            deltaM=np.max(abs(S.previous.q.wrench_map(actual)-np.asarray(exact_map,dtype=float)))
            assert deltaM<1e-12
            mat=actual["mat"]
            x=np.r_[q.ravel(),0.]
            x[-1]=max(abs(-mat["motor"]@x-mat["gravity"]))
            stored_tau=np.asarray([[(a+b)/2 for a,b in leg["leg_torque_Nm"]] for leg in stored["per_leg"]]).ravel()
            view=old.hp.direct(actual["st"],mat,actual["ids"],x,actual["hw"],"slot_mass",True)
            strict_v=stored["per_leg"]
            pitch=[(leg["pitch_Nm"][0]+leg["pitch_Nm"][1])/2 for leg in strict_v]
            err=float(max(abs(np.asarray(view["leg_net_Nm"])-stored_tau)))
            assert err<1e-7,err
            assert max(abs(np.asarray(view["ankle_signed_Nm"])[:,1]-pitch))<1e-7
            source_records.append(dict(endpoint=package,orientation=side,source_frame=actual["key"],raw_representation_sha=S.previous.digest(OUT/vv["manifest"]),
               matrix_roundtrip_difference=deltaM,motor_map_roundtrip_distance_Nm=err,
               source_force_balance_N=view["checks"]["force_global_error_N"],
               source_moment_balance_Nm=view["checks"]["moment_global_error_Nm"],
               strict_material_grid_matches_source=True, note="辅助浮点交叉验证。严格验收依据独立区间文件"))
    save("原生数值型号交叉回放.json",source_records)
    print("Archived physical labels and wrench map cross-check passed",flush=True)


def eval_at(t):
    c=js(OUT/"冻结参数与实际材料映射.json")
    record=js(OUT/"左母首段新曲线_v1.json")
    assert S.previous.digest(record["K_original_file"])==record["K_hash"]
    positions,area=E.rational_grid(c)
    Mat=E.world_operator(c,positions)
    d0=st.model(c,ivf(Fr(0)))
    d1=st.model(c,ivf(Fr(1,2)))
    d=st.model(c,ivf(t))
    ends=[E.evaluate_repr(js(OUT/record[k]),o,Mat)[0] for k,o in (("E0",d0),("mid",d1))]
    if t in (0,Fr(1,2)):
        return ends[int(t>0)],d["H"]
    u=ivf(2*t)
    delta=[a-(1-u)*b-u*c1 for a,b,c1 in zip(d["H"],d0["H"],d1["H"])]
    with np.load(record["K_original_file"],allow_pickle=False) as archive:
        k=archive["000_L_router"][0]
    result=[]
    for i,(a,b) in enumerate(zip(*ends)):
        result.append(tuple((1-u)*a[j]+u*b[j]+sum(ivf(Fr(float(v)))*w for v,w in zip(k[3*i+j],delta) if v)
                            for j in range(3)))
    return result,d["H"]


def verify():
    fingerprint=js(OUT/"输入版本与签批指纹.json")
    for name,value in fingerprint["inputs"].items():
        assert S.previous.digest(Path(name))==value,name
    book=js(OUT/"专项验收与双账.json")
    calls=S.journal("求解调用.jsonl")
    results=S.journal("求解返回.jsonl")
    assessments=S.journal("区间评估.jsonl")
    assert len(calls)==len(results)==book["optimization_used"]==4
    assert Counter(r["pack"] for r in calls)==book["optimization_by_pack"]
    assert Counter(x["pack"] for x in assessments)==book["interval_by_pack"]
    assert len(assessments)==book["interval_used"]
    assert all(all(r[k]==v for k,v in c.items()) and r["status"]==0 for c,r in zip(calls,results))
    assert sum(Counter(r["pack"] for r in calls).values())+S.START==book["cumulative"]
    for key in ("E0","mid"):
        summary=js(OUT/(key+"_关口.json"))
        assert all(p["passed"] for p in summary["orientation_audits"])
        data=js(OUT/summary["manifest"])
        assert S.previous.digest(OUT/data["base_file"])==data["base_sha256"]
        assert summary["new_grid975_force_Z_N"][0]>0
    e0=js(OUT/"E0_关口.json")
    assert len(e0["orientation_audits"])==2 and all(x["name"]==e0["id"] for x in e0["orientation_audits"])
    cont=js(OUT/"K两端单侧极限证书.json")
    assert cont["function_left_limit_equals_E0_exact"] and cont["function_right_limit_equals_mid_exact"]
    assert not cont["cross_interval_bound_issued"]
    src=js(OUT/"原生数值型号交叉回放.json")
    assert len(src)==3 and src[0]["raw_representation_sha"]==src[1]["raw_representation_sha"]
    print(f"Verified 4 optimization returns, {len(assessments)} enclosure records, immutable inputs, shared E0, and both endpoint proofs.")


if __name__=="__main__":
    cmd=argparse.ArgumentParser()
    cmd.add_argument("--source-replay",action="store_true")
    cmd.add_argument("--t",help="exact rational t, e.g. 1/2",default=None)
    a=cmd.parse_args()
    if a.source_replay:
        with old.n.free_roll_model():
            iv.prec=128
            source_replay()
    elif a.t is not None:
        q=Fr(a.t)
        assert 0<=q<=Fr(1,2)
        iv.prec=128
        force,H=eval_at(q)
        print(json.dumps(dict(t=str(q),H=E.val_range(H),grid975_force_N=E.val_range(force[975]),
                              warning="单点向外求值，没有段内全约束证书"),ensure_ascii=False,indent=2))
    else:
        verify()
