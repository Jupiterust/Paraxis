"""Recheck the signed archived outputs from raw force arrays without calling a solver."""
from collections import Counter
import csv
import json

import numpy as np

import normal_split as ns
from normal_split import old, OUT, PRIOR, TOTAL, EPS, read, sha


def verify():
    assert sha(ns.TASK) == ns.SEAL
    frozen = read(OUT/"输入与签批指纹.json")
    for path, digest in frozen["dependencies"].items():
        assert sha(ns.Path(path)) == digest, path
    for path, digest in read(PRIOR/"专项交付_SHA256.json").items():
        assert sha(PRIOR/path) == digest, path

    calls, returns = old.journal(), old.journal("返回.jsonl")
    ledger = read(OUT/"专项验收与总账.json")
    assert len(calls) == len(returns) == ledger["used"] == 14
    assert ledger["prior"] + len(calls) == ledger["cumulative"] == 11747
    assert Counter(x["pack"] for x in calls) == {"B":4,"C":6,"D":4}
    assert all(all(v[k]==value for k,value in c.items()) and v["status"]==0 for c,v in zip(calls,returns))
    assert max(j for j,c in enumerate(calls) if c["pack"]=="D") < min(j for j,c in enumerate(calls) if c["pack"]=="C")

    base = read(OUT/"A_共同E0与双侧064独立回放.json")
    assert base["same_physical_load"]
    expected = [base["L0"],base["R0"],*base["endpoints"]]
    results = read(OUT/"完整配载与独立验收.json")
    assert len(results) == 10 and all(item["status"]=="通过" for item in results)
    expected += [item[k] for item in results for k in ("primary","independent") if item[k]]
    assert len(expected)==18 and sum(item["independent"] is not None for item in results)==4
    idx = read(OUT/"逐材料格配载索引.json")
    assert set(idx)=={r["pressure_vector_key"] for r in expected}
    analytics={(r["i"],r["side"]):r for r in read(OUT/"归档原分载回放与必要区间.json")}
    normals=np.column_stack([np.cos(np.arange(8)*np.pi/4),np.sin(np.arange(8)*np.pi/4)])

    with np.load(OUT/"逐材料格坐标有效面积及三向力.npz",allow_pickle=False) as raw:
        for record in expected:
            key=record["pressure_vector_key"]
            ids=raw[key+"_grid_global_0based"]
            force=raw[key+"_force_world_N"]
            xyz=raw[key+"_points_world_m"]
            assert len(force)==idx[key]["point_count"]==1440
            a=raw["cell_effective_area_mm2_each_foot"][ids % 720]
            assert np.max(np.abs(force[a==0]),initial=0.)<1e-7
            p=np.divide(1000*force[:,2],a,out=np.zeros(len(a)),where=a>0)
            active=force[:,2]>1e-7
            friction=max(np.max(force[active,:2]@normals.T,axis=1)/(.45*np.cos(np.pi/8)*force[active,2]))
            assert abs(p.max()-record["pressure_peak_kPa"])<1e-6
            assert abs(friction-record["friction_facet_fraction"])<1e-7
            assert np.min(force[:,2])>=-1e-7 and p.max()<=80+1e-6 and friction<=1+1e-7
            summed=np.array([force[ids//720==i].sum(axis=0) for i in range(2)])
            assert np.max(np.abs(summed-np.asarray(record["checked_world_force_N"])))<1e-5
            assert np.max(np.abs(summed.sum(axis=0)-[0,0,TOTAL]))<1e-5
            if key.startswith("064"):
                assert np.max(np.abs(force[ids//720==np.argmin(summed[:,2])]))<1e-7
            if "method" in record:
                row=analytics[record["i"],record["side"]]
                lo,hi=row["interval_L_N"]
                assert lo<=summed[0,2]<=hi and np.min(summed[:,2])>0
                assert abs(row["constant_Nm"]+row["D_m"]*summed[0,2]-row["delta_tau_Nm"])<=2*EPS
                assert np.max(np.abs(np.cross(xyz-row["CoM_world_m"],force).sum(axis=0)))<1e-6
            assert record["Roll_max_error_Nm"]<=EPS
            assert max(abs(np.asarray(record["Pitch_Nm"])))<=16+1e-7
            assert max(abs(np.asarray(record["leg_net_Nm"])))<=11.16+1e-7
            assert record["CoP_reserve_mm"] >= -1e-6
        assert np.array_equal(raw["000_L_A_replay_force_world_N"],raw["000_R_A_replay_force_world_N"])

    with (OUT/"双侧卸载样点顺序与覆盖.csv").open(encoding="utf-8-sig",newline="") as file:
        order=list(csv.DictReader(file))
    for side in "LR":
        seq=[x for x in order if x["side"]==side]
        assert [int(x["i"]) for x in seq]==[0,1,16,32,48,63,64]
        assert all(float(x["change_since_previous_checked_N"])<0 for x in seq[1:])
        assert all(x["interval_witness"]=="False" for x in seq)
    print("Passed raw contact recheck for 18 witnesses, 14 matched calls, signed inputs, and both sparse load orders. New solves: 0.")


if __name__ == "__main__":
    old.OUT=OUT
    verify()
