"""Check saved data, provenance, and three-axis contacts without new solve calls."""
from collections import Counter
import csv
from pathlib import Path

import numpy as np

import analytic_full as A
from analytic_full import OUT, PRIOR, EPS, W, old, read, sha

FACETS = np.column_stack([np.cos(np.arange(8)*np.pi/4),np.sin(np.arange(8)*np.pi/4)])


def verify_contact(data,key,side,record,center,positive):
    ids=data[key+"_grid_global_0based"]
    f=data[key+"_force_world_N"]
    xyz=data[key+"_points_world_m"]
    areas=data["cell_effective_area_mm2_each_foot"][ids%720]
    assert len(ids)==1440 and np.array_equal(np.sort(ids),np.arange(1440))
    assert np.min(f[:,2])>=-1e-7 and np.max(abs(f[areas==0]),initial=0.)<1e-7
    pressure=np.divide(1000*f[:,2],areas,out=np.zeros(len(areas)),where=areas>0)
    hf=f[f[:,2]>1e-7]
    friction=np.max(np.max(hf[:,:2]@FACETS.T,axis=1)/(.45*np.cos(np.pi/8)*hf[:,2]))
    assert np.max(pressure)<=80.+1e-6 and friction<=1.+1e-7
    assert abs(np.max(pressure)-record["pressure_peak_kPa"])<1e-6
    assert abs(friction-record["friction_facet_fraction"])<1e-7
    valid_group=np.array([f[ids//720==j].sum(0) for j in range(2)])
    assert np.max(abs(valid_group-np.asarray(record["checked_world_force_N"])))<=1e-5
    assert np.max(abs(valid_group.sum(0)-[0.,0.,W]))<=1e-5
    assert np.max(abs(np.cross(xyz-np.asarray(center),f).sum(0)))<=1e-6
    assert record["Roll_max_error_Nm"]<=EPS and record["leg_margin_Nm"]>=-1e-7 and record["Pitch_reserve_Nm"]>=-1e-7
    assert record["CoP_reserve_mm"]>=-1e-6 and record["active_reserve_deg"]>=-1e-7 and record["theta_margin_deg"]>=-1e-7
    weak=int(side=="L")
    if positive:
        assert np.min(valid_group[:,2])>0
        assert np.max(abs(f[ids//720==weak,:2]),initial=0.) <= .45*valid_group[weak,2]+1e-7
    elif key.startswith("064"):
        assert np.max(abs(f[ids//720==weak]))<1e-8 and record["CoP_edges_mm"][weak] is None


def verify():
    old.OUT=OUT
    for p,h in read(OUT/"A_冻结输入与版本指纹.json")["files"].items():
        assert sha(Path(p))==h,p
    for p,meta in read(OUT/"各包脚本版本与精度.json")["scripts"].items():
        assert sha(OUT/p)==meta["sha256"],p
    a={(r["i"],r["side"]):r for r in read(OUT/"A_逐侧全段解析与顺序原始证据.json")}
    assert len(a)==130
    for side in "LR":
        rows=[a[i,side] for i in range(65)]
        assert all(r["physical_unloading_interval_N"] is not None for r in rows)
        values=[r["nonincreasing_witness_unloading_N"] for r in rows]
        assert values[0]==73.575 and values[-1]==0. and np.all(np.diff(values)<0.)
        assert all(abs(r["equation_back_error_Nm"])<1e-10 for r in rows)

    b=read(OUT/"B_补查逐帧同解.json")
    c=read(OUT/"C_063弱载足最大CoP与独立证书.json")
    d=read(OUT/"D_区间采样逐点证据.json")
    state=read(OUT/"B_全部节点状态.json")
    assert len(state)==130 and len(b)==116 and len(c)==4
    for side in "LR":
        rows=[r for r in state if r["side"]==side]
        assert len(rows)==65 and all(r["status"]=="通过" for r in rows)
        assert np.all(np.diff([r["actual_unloading_N"] for r in rows])<0.)

    with np.load(PRIOR/"逐材料格坐标有效面积及三向力.npz",allow_pickle=False) as data:
        for w in read(OUT/"A_既有配载见证只读回放.json"):
            verify_contact(data,w["pressure_vector_key"],w["side"],w,a[w["i"],w["side"]]["CoM_world_m"],w["i"]!=64)
    with np.load(OUT/"B_新增节点原始材料格力.npz",allow_pickle=False) as data:
        for q in b:
            w=q["acceptance"]
            assert w is not None
            verify_contact(data,w["pressure_vector_key"],q["side"],w,a[q["i"],q["side"]]["CoM_world_m"],True)
    with np.load(OUT/"C_063重配原始格力.npz",allow_pickle=False) as data:
        for q in c:
            w=q["case"]
            assert abs(q["achieved_lower_mm"]-45.)<1e-8 and abs(q["dual_upper_mm"]-45.)<1e-8
            verify_contact(data,w["pressure_vector_key"],q["side"],w,a[63,q["side"]]["CoM_world_m"],True)
    with np.load(OUT/"D_区间采样原始格力.npz",allow_pickle=False) as data:
        for q in d:
            if q["status"]!="通过":
                continue
            w=q["acceptance"]
            verify_contact(data,w["pressure_vector_key"],q["side"],w,q["CoM_world_m"],True)

    with (OUT/"D_双侧128区间覆盖.csv").open(encoding="utf-8-sig",newline="") as file:
        table=list(csv.DictReader(file))
    edges={(r["side"],int(r["i_start"])):r for r in table}
    assert len(edges)==128 and all(r["full_interval_witness"]=="False" for r in edges.values())
    for side in "LR":
        assert all(edges[side,i]["end_key"]==edges[side,i+1]["start_key"] for i in range(63))
    book=read(OUT/"专项验收与总账.json")
    calls,returns=old.journal(),old.journal("返回.jsonl")
    assert book["used"]==len(calls)==len(returns) and book["cumulative"]==A.START+len(calls)
    assert Counter(e["pack"] for e in calls)==Counter({k:v for k,v in book["pack_counts"].items() if v})
    assert all(all(r[k]==v for k,v in e.items()) for e,r in zip(calls,returns))
    assert len(calls)<=160 and all(book["pack_counts"][k]<=A.LIMITS[k] for k in A.LIMITS)
    assert book["interval_evidence"]==Counter(e["evidence"] for e in edges.values())
    print(f"Verified 130 analytic frames, 130 static statuses, 4 CoP certificates and 128 interval entries. Ledger {len(calls)}. Read-only recheck solver calls 0.")


if __name__=="__main__":
    verify()
