
"""Audit stored data and report matched rows without new engineering calls."""
import collections
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np

P=Path(__file__).resolve().parent

def load(name):
    return json.loads((P/name).read_text(encoding="utf-8-sig"))

def read(name):
    with (P/name).open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))

def save(name,data):
    (P/name).write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False)+"\n",encoding="utf8")

def table(name,items):
    head=list(dict.fromkeys(k for row in items for k in row))
    with (P/name).open("w",encoding="utf-8-sig",newline="") as f:
        wr=csv.DictWriter(f,fieldnames=head)
        wr.writeheader()
        wr.writerows({k:json.dumps(v,ensure_ascii=False) if isinstance(v,(dict,list)) else v for k,v in row.items()} for row in items)

def stream(name):
    with (P/name).open(encoding="utf8") as f:
        for row in f:
            yield json.loads(row)

def key_id(row):
    return tuple(row[k] for k in ("frame","side","direction","node","version","force_key","source_call"))

def paired():
    bs=read("B_16条优先逐种子矩阵.csv")
    ds=read("D_旧G08与B05同键修正空间.csv")
    names=("G08","B05","N02","N13","N16")
    bank={n:{key_id(r):r for r in bs+ds if r["seed"]==n} for n in names}
    assert all(set(bank[n])==set(bank["B05"]) for n in names)
    out=[]
    for k,row in bank["B05"].items():
        dat=dict(zip(("frame","side","direction","node","version","force_key","source_call"),k))
        for n in names:
            x=bank[n][k]
            for m in ("call","min_wheel_mm","min_cpe_mm","min_whole_mm","max_loaded_support_N","crank_max_same_sample_Nm","EI_K1_SF1_Nm2","blocked"):
                dat[f"{n}_{m}"]=x.get(m)
        out.append(dat)
    table("05_新旧五布局16同键对照.csv",out)

def trigger_check():
    first=load("B_耦合种子触发记录.json")
    B=read("B_16条优先逐种子矩阵.csv")
    note=[]
    for raw in first:
        name=raw["seed"]
        compared=raw["triggered"]
        for parent in raw["parents"]:
            p=parent["parent"]
            misses=[r["frame"]+" / "+r["side"] for r in B if r["seed"]==p and
                    "5mm短段末" not in r["frame"] and r["stop"]]
            for m in parent["improvements"]:
                is_recover=m["metric"]=="同键合法闭环恢复"
                is_geometry=m["metric"] in ("eye","width")
                m["parent_missing_mandatory_frames"]=misses if not is_recover and not is_geometry else []
                valid=m["pass_threshold"] and (not misses or is_recover or is_geometry)
                m["audit_admissible"]=bool(valid)
            parent["gate_by_full_input"]=any(x["audit_admissible"] for x in parent["improvements"])
        permitted=all(p["gate_by_full_input"] for p in raw["parents"]) and any(p["trade"] for p in raw["parents"])
        if compared and not permitted:
            note.append(name)
        raw["next_actions"]="原运行已计，剔除本种子结论，不参与后续排序" if compared and not permitted else ("保留记录" if permitted else "跳过")
        raw["trigger_after_review"]=permitted
    save("B_耦合触发独立勘误.json",dict(affected=note,details=first,
        issue="严格按同一份必需工况证据集核对。N10在450 mm的双侧无实交，N14不能仅凭共同已闭合子集的B指标改善触发。保存实际执行记录与限额，对其他候选晋选无影响。"))

def final_stats():
    a=read("C_456标准工况及补查.csv")
    data={r["call"]:r for r in a}
    partial={n:[] for n in ("N13","N16")}
    selected={}
    for x in stream("显式中间量.jsonl"):
        k=x["data"]; seq=data.get(x["call"])
        if seq is None:continue
        n=seq["seed"]
        if not k["stop"] and k.get("ankle_support") and seq["dataset"]=="foot":
            partial[n].append((seq,k["ankle_support"]))
        elif seq["frame"].endswith("wheel/0"):
            selected.setdefault(n,[]).append(dict(call=x["call"],side=seq["side"],wrench_version=seq["version"],
                   ankle_support=k.get("ankle_support")))
    bc=read("C_严格区间盒.csv")
    bd=read("D_独立细分区间盒.csv")
    sub=[]
    for n in ("N13","N16"):
        x=[r for r in bd if r["seed"]==n]
        computed={r["label"] for r in x}
        remains=[r["label"]+k for r in x if r["rigorous_regular"]=="False" for k in "ab" if r["label"]+k not in computed]
        aperm=[r for r in bc if r["seed"]==n and r["rigorous_regular"]=="True"]
        rem=partial[n]
        assert len(rem)==260
        sub.append(dict(seed=n,C_valid_leaves=len(aperm),D_remaining=remains,
           C_bound_min_svA_mm_rad=min(float(r["sigma_minA_lower_m_rad"])*1000 for r in aperm),
           C_bound_min_B_mm_rad=min(float(r["smallest_B_lower_m_rad"])*1000 for r in aperm),
           max_E_force_residual_N=max(x[1]["E_force_balance_error_N"] for x in rem),
           max_E_moment_residual_Nm=max(x[1]["E_moment_balance_error_Nm"] for x in rem),
           max_abs_yaw_Nm=max(abs(x[1]["Yaw_lock_I_on_CPE_Nm"]) for x in rem),
           load_replay_version="15 kg AA2 冻结对照；正反扳手参考不适用于新真实部件质量"))
    save("05_证据边界与最终判断.json",dict(recommendation=["N16"],recommended_for="仅下一阶段支承和夹持接口取证",
        non_recommended_comparator="N13，较低驱动峰值但轮侧/CPE净距及速度倍率取舍",historical="G08冻结基准，旧B05/T04-R01历史方案",
        numerical_complete=["N13","N16"],component_pass=False,candidate_promoted=0,structural_issue="N16低站w=10轴向名义余量0，独立材料与支承接口及夹具防滑尚待证",
        interval_and_force_checks=sub,isolated_wheel=selected))

def speed():
    sources=load("A_输入及签批指纹.json")
    src=next(name for name in sources if "130节点260物理足侧同帧需求.csv" in name)
    with Path(src).open(encoding="utf-8-sig",newline="") as f:
        arg={(r["direction"],r["node"],r["physical_leg"]):float(r["path_parameter_s"]) for r in csv.DictReader(f)}
    a=read("C_456标准工况及补查.csv")
    output=[]
    for n in ("N13","N16"):
        for direction in "LR":
            for side in "LR":
                sub=sorted((r for r in a if r["seed"]==n and r["side"]==side and r["direction"]==direction and r["node"]),
                           key=lambda r:int(r["node"]))
                assert len(sub)==65
                vals=np.unwrap([json.loads(r["physical_theta_rad"]) for r in sub],axis=0)
                for i,(x,y) in enumerate(zip(sub,sub[1:])):
                    dt=arg[direction,y["node"],side]-arg[direction,x["node"],side]
                    output.append(dict(seed=n,direction=direction,physical_side=side,start_call=x["call"],end_call=y["call"],
                         start_frame=x["frame"],end_frame=y["frame"],delta_s=dt,reduced_axis_rad_per_sparam=((vals[i+1]-vals[i])/dt).tolist(),
                         scope="s为归档路径参数，真实转速另乘ds/dt。"))
    table("03_两轴路径差商非真实时间.csv",output)
def main():
    paired()
    trigger_check()
    final_stats()
    speed()
if __name__=="__main__":main()

