"""Create the bounded R6-2 candidate catalog without running a solver."""
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.stats import qmc

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
ROOT = HERE.parents[2]
R61 = BASE / "第六轮_R6-1基线回归"
E = BASE / "第五轮_阶段E整机工作空间"
A = BASE / "第五轮_阶段A数学复审"
TASK = BASE / "第六轮_任务书待联合审核" / "Paraxis_R6-2_正式执行任务书_v1.1_待最终签批.md"
SEED = 6201
TRACKS = (.36, .40, .44)
LIMITS = np.array([[320,460],[150,210],[490,580],[390,470],[.24,.43],
                   [82.5,125],[.20,.70],[-64.62213075,-24.62213075],
                   [50,75],[-57.95314811,-17.95314811]])

def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))

def load(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))

def dump(name, data):
    p = HERE / name
    with p.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(data, f, ensure_ascii=False, indent=2, allow_nan=False)
        f.write("\n")

def write_csv(name, data):
    with (HERE/name).open("x", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(dict.fromkeys(key for row in data for key in row)))
        writer.writeheader()
        writer.writerows(data)

def finger(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def source(path):
    return path.relative_to(BASE).as_posix()

def linked(path, index, key):
    return dict(source=source(path), source_index=index, source_index_kind=key)

def from_r61(row):
    return [float(row[k]) if k!="wheel_diameter_mm" else float(row[k])/2 for k in
            ("OC_mm","OD_mm","stand_phi1_deg","stand_phi2_deg","cp_ce","wheel_diameter_mm","wheel_ratio",
             "wheel_height_mm","endpoint_CPE_deg","body_pitch_deg","caster_long_mm","caster_radius_mm",
             "caster_normal_mm","final_phi1_deg","final_phi2_deg","original_window_deg")]

def from_r1(row):
    return [float(row[k]) for k in ("OC_mm","OD_mm","stand_phi1_deg","stand_phi2_deg","cp_ce","R_mm",
            "cw_ce","wheel_O_mm","tilt_deg","body_pitch_deg","caster_long_mm","caster_R_mm","caster_normal_mm",
            "end_phi1_deg","end_phi2_deg","window_deg")]

def historical():
    rows = []
    hist = R61/"history"/"历史候选三级索引.csv"
    r1 = A/"第一轮±40历史分支端点约束逐行.csv"
    cohort = dict(R1="R1_restored",R3_165_250="R3_variable",R3_200="R3_fixed")
    for i,x in enumerate(read_csv(hist),2):
        rows.append(dict(id=x["id"], stratum=cohort[x["source_batch"]], row=from_r61(x),
                         geometry_id=x["geometry_id"], layout_id=x["layout_id"], branch_id=x["branch_id"],
                         proxy_risk=True, prior_evidence="legacy_endpoint_only",
                         **linked(hist,i,"csv_line")))
    hist_rows = {x["id"]:x for x in rows}
    for i,x in enumerate(read_csv(r1),2):
        if x["passed"]=="True":
            rows.append(dict(id=f"R1P{i:04}",stratum="R1_pass",row=from_r1(x),
                             prior_evidence="legacy_endpoint",**linked(r1,i,"csv_line")))
    r2 = BASE/"第二轮"/"几何与快速力矩筛选.json"
    r2rows = load(r2)
    for i,x in enumerate(r2rows):
        if "row" in x:
            rows.append(dict(id=str(x.get("name",f"R2-{i:04}")),stratum="other",
                             row=x["row"],prior_evidence="legacy_candidate",**linked(r2,i,"json_array")))
    r3 = BASE/"第三轮"/"第三轮_轮径局部复筛.json"
    for i,x in enumerate(load(r3)["top"]):
        rows.append(dict(id=f"R3TOP{i:02d}",stratum="other",row=x["row"],
                         prior_evidence="legacy_candidate",**linked(r3,i,"json_top")))
    wide = BASE/"全局候选.npy"
    flagpath = BASE/"全局直连路径标记.npy"
    allrows = np.load(wide,allow_pickle=False)
    flags = np.load(flagpath,allow_pickle=False)
    assert len(allrows)==len(flags)
    for i in np.flatnonzero(flags & (allrows[:,15]<=60.)):
        x = allrows[i]
        deg = float(x[15])
        band = next(k for k in (40,45,50,60) if deg<=k)
        rows.append(dict(id=f"W{i:06d}",stratum="wide",row=x.tolist(),wide_band_deg=band,
                         wide_target_height=bool(abs(x[7]-450)<=5),
                         prior_evidence="legacy_planar_path",**linked(wide,int(i),"numpy_row")))
    ctl = [dict(next(x for x in rows if x["id"]=="N0372"),stratum="control"),
           dict(hist_rows["H4008"],stratum="control",id="H4008-control"),
           dict(hist_rows["H2624"],stratum="control",id="H2624-control")]
    return rows, ctl, (hist,r1,r2,r3,wide,flagpath)

def proposals(base):
    p = np.asarray(base["row"],dtype=float)
    n = np.asarray(load(R61/"verification"/"独立检查汇总及N0372配置.json")["fixed_N0372"]["rod_in_metres"])*1000
    baseline = np.r_[n,p[4:7],p[10:13]]
    s = qmc.Sobol(11,scramble=True,seed=SEED).random_base2(9)
    span = LIMITS[:,1]-LIMITS[:,0]
    bounded = LIMITS[:,0] + s[:,:10]*span
    local = np.clip(baseline+(s[:,:10]-.5)*span*.64,LIMITS[:,0],LIMITS[:,1])
    regular, anchors, compact = [], [], []
    for j in range(12):
        geometry = baseline if j==0 else local[j]
        anchor = "N0372" if j==0 else f"N{j:04d}"
        if j:
            anchors.append(dict(id=anchor,params=geometry.tolist(),track=.4,stratum="new",
                                compact=False,anchor_id=anchor))
        for track in ((.20,.25,.30,.35) if j<4 else (.25,.30)):
            compact.append(dict(id=f"C{len(compact)+1:03d}",params=geometry.tolist(),track=track,
                                stratum="compact",compact=True,anchor_id=anchor))
    for row in anchors:
        regular.append(row)
    for j in range(12,12+480-len(anchors)):
        track=TRACKS[min(int(s[j,10]*3),2)]
        regular.append(dict(id=f"N{j:04d}",params=(local if j%2==0 else bounded)[j].tolist(),track=track,
                            stratum="new",compact=False,anchor_id=""))
    assert len(regular)==480 and len(compact)==32
    assert len({tuple(np.round(x["params"],8))+ (x["track"],) for x in regular+compact})==512
    return regular+compact

def main():
    with TASK.open(encoding="utf-8-sig") as f:
        task=f.read()
    assert all(f"| {key}" in task for key in ("项目负责人","分析 Agent 1","分析 Agent 2"))
    assert not any("待审批" in s for s in task.splitlines() if s.startswith(("| 项目负责人","| 分析 Agent 1","| 分析 Agent 2")))
    rows, ctl, inputs = historical()
    proposed=proposals(ctl[0])
    wide_stats={str(w):sum(x.get("wide_band_deg")==w for x in rows) for w in (40,45,50,60)}
    wide450={str(w):sum(x.get("wide_band_deg")==w and x["wide_target_height"] for x in rows) for w in (40,45,50,60)}
    from collections import Counter
    groups=Counter(x["stratum"] for x in rows)
    assert [groups[x] for x in ("R1_restored","R3_variable","R3_fixed","R1_pass")]==[1358,2065,1877,595]
    assert list(wide_stats.values()) == [302,418,711,2418]
    assert list(wide450.values()) == [21,40,61,235]
    archive={source(x):finger(x) for x in (*inputs,TASK,R61/"R6-1_统一验收配置.json",
                                           R61/"verification"/"独立检查汇总及N0372配置.json")}
    dump("R6-2_候选输入.json",dict(history=rows,controls=ctl,proposals=proposed))
    write_csv("R6-2_历史入库.csv",[dict(x, row=json.dumps(x["row"],separators=(",",":"))) for x in rows])
    write_csv("R6-2_新增配置清单.csv",[dict(x,params=json.dumps(x["params"],separators=(",",":"))) for x in proposed])
    dump("R6-2_入库与预算.json",dict(seed=SEED,history_records=len(rows),strata=groups,
         wide_disjoint=wide_stats,wide_disjoint_450=wide450,controls=[x["id"] for x in ctl],
         unique_proposed=len(proposed),compact_tracks=Counter(str(x["track"]) for x in proposed if x["compact"]),
         budget=dict(light_first=2000,light=8000,detailed_first_per_configuration=256,detailed=14000,
                     review=2000,total=24000,detailed_historical=24,detailed_new=12,promotion=3),
         solver_calls=0,source_sha256=archive,notes="Catalog rows retain historical identity and branch evidence. Physical configuration deduplication occurs before numerical light screening. Generated slots listed ahead of actual attempts."))
    print("R6-2 catalog intake completed:",len(rows),"historical,",len(proposed),"new,",sum(x["compact"] for x in proposed),"compact.")

if __name__=="__main__":
    main()

