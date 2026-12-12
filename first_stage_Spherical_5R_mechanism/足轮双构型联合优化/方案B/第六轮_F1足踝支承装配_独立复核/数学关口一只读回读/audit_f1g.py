from __future__ import annotations

import csv
import hashlib
import json
import math
from collections import Counter
from pathlib import Path
from zipfile import ZipFile

OUT = Path(__file__).resolve().parent
CAD = OUT.parent
BASE = CAD.parent
FW = BASE / "第六轮_O7P7-AA2中间架与收纳_SolidWorks复核"
MATH = BASE / "第六轮_O7P7-AA2工程裕量与实体交接"
F1_DATA = CAD / "F1G_三方审核机读.json"
FW_DATA = FW / "FW_实体见证机读.json"
HANDOFF = MATH / "实体_路径变换同帧扳手和轮式定姿.json"

def load(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as inp:
        return list(csv.DictReader(inp))

def write_csv(name, data):
    with (OUT / name).open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(data[0]))
        writer.writeheader()
        writer.writerows(data)

def near(a, b, tol=1e-9):
    return math.isclose(a, b, rel_tol=0.0, abs_tol=tol)

def vnear(a, b):
    return len(a) == len(b) and all(near(x, y) for x, y in zip(a, b))

def cross(a, b):
    return [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]

def axial_faces(body, y, z, plane_values, radii):
    faces = [f for f in body["faces"] if abs(f["n"][0]) > 0.999999
             and near(f["p_mm"][1], y) and near(f["p_mm"][2], z)]
    for x in plane_values:
        assert any(f["kind"] == "plane" and near(f["p_mm"][0], x) for f in faces), (x, faces)
    for radius in radii:
        assert any(f["kind"] == "cylinder" and near(f["radius_mm"], radius) for f in faces), (radius, faces)

f1, fw, handoff = map(load, (F1_DATA, FW_DATA, HANDOFF))
g = f1["geometry"]
assert f1["schema"] == "O7P7-AA2-F1-G1-v1.0"
assert f1["math_solve_calls"] == f1["new_hardware_revisions"] == f1["new_entry_sequences"] == 0
assert f1["physical_stop"] == "G1_positive_Roll_retention_disassembly"
assert all(line["result"] == "未进入" for line in f1["checks"] if line["gate_id"].startswith("G2"))
assert next(line for line in f1["checks"] if line["gate_id"] == "G3")["result"] == "未启动"
assert g["axial_interfaces_preserved"] is True
assert all(not row["changed"] and not row["math_recompute"] for row in f1["change_ledger"])

pins = {"F1G冻结输入": f1["task_fingerprints"],
        "上游FW冻结输入": {x["path"]: x["sha256"] for x in fw["input_immutable"]}}
assert [len(values) for values in pins.values()] == [48, 68]
counts = Counter()
fingerprints = []
for group, entries in pins.items():
    for path, expected in entries.items():
        actual = sha(Path(path))
        assert actual == expected.lower(), path
        fingerprints.append(dict(evidence_group=group, path=path, expected_sha256=expected.lower(),
                                 current_sha256=actual, status="一致"))
        counts[group] += 1
task = next(Path(p) for p in pins["F1G冻结输入"] if "正式执行任务书" in Path(p).name)
approval = next(Path(p) for p in pins["F1G冻结输入"] if "三方签批记录" in Path(p).name)
assert sha(task).upper() in approval.read_text(encoding="utf-8-sig")
assert "11,184" in approval.read_text(encoding="utf-8-sig")

with ZipFile(CAD / "F1G_SolidWorks与三方审核资料.zip") as archive:
    members = [item for item in archive.infolist() if not item.is_dir()]
    for item in members:
        path = CAD / item.filename
        current = sha(path)
        expected = hashlib.sha256(archive.read(item)).hexdigest()
        assert expected == current, item.filename
        fingerprints.append(dict(evidence_group="ZIP归档与研究目录副本", path=str(path), expected_sha256=expected,
                                 current_sha256=current, status="一致"))
    counts["ZIP归档与研究目录副本"] = len(members)

assert len(f1["native"]) == 6
native_pairs = rows(CAD / "F1G_原生逐对净距与交体.csv")
boundary = rows(CAD / "F1G_关键姿态与两外壳工具边界.csv")
assert len(native_pairs) == f1["pair_counts"] == 156
assert len(boundary) == f1["gauge_and_broadphase_rows"] == 936
assert len({(x["frame_id"], x["leg"], x["concept"]) for x in boundary}) == 36
assert {x["concept"] for x in boundary} == {"light", "reduced"}
native_by_frame = {(x["frame_id"], x["leg"]): x for x in f1["native"]}
for n in f1["native"]:
    path = Path(n["file"])
    assert path.parent == CAD and sha(path) == n["sha256"]
    assert n["refs"] and all(Path(ref).parent == CAD / "Parts" and Path(ref).is_file() for ref in n["refs"])
    fingerprints.append(dict(evidence_group="定姿原生程序集", path=str(path), expected_sha256=n["sha256"],
                             current_sha256=sha(path), status="一致"))
    counts["定姿原生程序集"] += 1

a,b,h0,h1,c,d,e = (g[k] for k in ("a","b","h0","h1","c","d","ext"))
shaft, shoulder, bore, outside, ear_bore, ear_od = 10.0, g["shoulder_OD"], g["post_ID"], g["outer"], g["eye_ID"], g["eye_OD"]
e0frame = "C-L-balanced-2/L/000"
e0_math = next(fd for fd in handoff["paths"]["L"]["selected"] if fd["frame_id"] == e0frame)
axis_points = {}
for side in ("L", "R"):
    n = native_by_frame[e0frame, side]
    bds = n["bodies"]
    y = -125.0 if side == "L" else 125.0
    z = g["e0_axis_origin_world_mm"][2]
    p = [0.0, y, z]
    axis_points[side] = p
    assert vnear(e0_math["actual"][side]["footplate"]["origin_world_m"], [0.0, y/1000, .050])
    assert vnear([0.0, y/1000, z/1000-.014], e0_math["actual"][side]["footplate"]["origin_world_m"])
    axial_faces(bds["carrier"], y, z, [a,b,-a,-b], [ear_bore/2,ear_od/2])
    axial_faces(bds["post_pos"], y, z, [c,d], [bore/2,outside/2])
    axial_faces(bds["rollstub_pos"], y, z, [a,h0,h1,e], [shaft/2,shoulder/2])
    axial_faces(bds["extractor"], y, z, [e,e+18], [g["gauge_socket_diameter_mm"]/2])
    axial_faces(bds["expanded_bore"], y, z, [c,d], [6.60])
    assert near(bds["footplate"]["bounds_mm"][5] - bds["footplate"]["bounds_mm"][2], 8.0)
assert vnear(axis_points["L"], g["e0_axis_origin_world_mm"]) and g["axis_world"] == [1,0,0]
assert (a+b)/2-(-a-b)/2 == 48
ax_sources = [x for x in fw["native_axes"] if x["revision"] == 1 and x["frame_id"] == e0frame
              and x["leg"]=="L" and x["part"] in ("rollstub_pos","rollstub_neg")]
assert ax_sources and all(x["axis_line_error_mm"] < 1e-9 and x["axis_error_deg"] < 1e-9 for x in ax_sources)
assert "14 mm" in handoff["model"]["hardware"]["ankle_kinematics"]
assert handoff["model"]["geometry"]["id"] == "O7P7" and handoff["model"]["hardware"]["id"] == "AA2"

calc = {}
calc["向 +X 清耳"] = (c-h1, b-a, (b-a)-(c-h1))
calc["向 +X 清固定支座"] = (c-h1, d-a, (d-a)-(c-h1))
calc["向 −X 清耳"] = (h0-b, e-a, (e-a)-(h0-b))
calc["保持原外径的通行孔壁厚"] = ((outside-13.20)/2, (outside-bore)/2, (13.20-bore)/2)
calc["维持原名义壁厚的外径"] = (outside, 13.20+(outside-bore), 13.20-bore)
calc["内挡量规需新增的轴料"] = (0.0, a-g["clip_lo"], a-g["clip_lo"])
dim_names = ["向 +X 外抽时轴肩首个受阻位移", "向 +X 抽出完整固定支座长度",
             "向 −X 内抽时轴肩首个受阻位移", "原外径不变时可保留的径向壁厚",
             "保持原支座径向壁厚的外径", "向内夹环的轴料长度"]
dim_rows = {r["item"]: r for r in rows(CAD/"F1G_尺寸链与释放量.csv")}
dim_json = {r["item"]: r for r in f1["dimensions"]}
dimensions = []
for (label, analytical), original_name in zip(calc.items(), dim_names):
    record = dim_rows[original_name]
    fields = ["available_mm", "required_or_reference_mm", "shortfall_mm"]
    assert all(near(float(record[k]), analytical[i]) and near(dim_json[original_name][k], analytical[i]) for i,k in enumerate(fields))
    dimensions.append(dict(item=label, available_or_original_mm=round(analytical[0], 9),
                           required_or_comparison_mm=round(analytical[1], 9),
                           shortfall_or_difference_mm=round(analytical[2], 9),
                           note=record["reference_note"],
                           structural_min_wall_mm="未知" if "壁厚" in label else ""))

tools_raw = rows(CAD/"F1G_轮式外抽工具轴向可用深度.csv")
assert len(tools_raw) == len(f1["wheel_extractor_depth"]) == 136
for j,t in zip(f1["wheel_extractor_depth"], tools_raw):
    assert all(j[k] == t[k] for k in ("frame","leg","pair_a","pair_b","status"))
    assert j["mark_mm"] == float(t["mark_mm"]) and j["volume_mm3"] == float(t["volume_mm3"])
    assert j["world_centroid_mm"] == json.loads(t["world_centroid_mm"])
grouped = {}
for row in f1["wheel_extractor_depth"]:
    grouped.setdefault((row["frame"],row["leg"],row["pair_b"]),[]).append(row)
assert len(grouped) == 8
tool_input = load(CAD / "F1G_装拆量规输入.json")
assert tool_input["G_extractor"] == [["+", "cyl", 39, 0, 14, 1.0, 0.0, 0.0, 8, 18]]
first_hits = []
for (frame,side,pair), group in grouped.items():
    assert len(group) == 17 and {row["status"] for row in group} == {"positive_native_boolean"}
    first = min(group, key=lambda row:row["mark_mm"])
    assert first["mark_mm"] == .25 and first["volume_mm3"] > 0
    n = native_by_frame.get((frame,side))
    first_hits.append(dict(version="F1母型＋量规", path_id="O7P7-AA2-JM-v1.0/wheel", frame_id=frame,
        physical_leg=side, pair_a="face_tool", pair_b=pair, last_nonpositive_baseline_mm=0.0,
        first_positive_depth_mm=first["mark_mm"], volume_mm3=first["volume_mm3"],
        centroid_world_mm=json.dumps(first["world_centroid_mm"]),
        nominal_extractor_diameter_mm=16.0, nominal_extractor_length_mm=18.0,
        difference_from_first_positive_mm=17.75, evidence="17个非零深度的定姿原生布尔；0为报告所列基线，深度CSV无0记录",
        saved_fixed_pose=n["id"] if n else "", saved_fixed_pose_shell=n["concept"] if n else ""))
assert len({(z["frame_id"],z["physical_leg"]) for z in first_hits}) == 4

frame_id = "C-L-balanced-2/L/064"
n64 = native_by_frame[frame_id,"L"]
assert n64["path_id"]=="C-L-balanced-2" and n64["support"]=="L" and n64["concept"]=="reduced"
frm = next(x for x in handoff["paths"]["L"]["selected"] if x["frame_id"] == frame_id)
assert frm["support"] == "L"
interface = next(x for x in frm["interface"] if x["side"] == "L")
f = interface["foot_and_installation_on_upstream_E"]["F_world_N"]
m_e = interface["foot_and_installation_on_upstream_E"]["M_E_world_Nm"]
E = interface["point_E_world_m"]
P = interface["hinge_axis_origin_world_m"][0]
u = interface["hinge_axis_world"][0]
assert u == [1,0,0] and vnear([v*1000 for v in P],axis_points["L"])
r = [a0-b0 for a0,b0 in zip(E,P)]
m_p = [a0+b0 for a0,b0 in zip(m_e,cross(r,f))]
axial = sum(a0*b0 for a0,b0 in zip(u,f))
f_perp = [a0-axial*b0 for a0,b0 in zip(f,u)]
spread = [val/.048 for val in cross(u,m_p)]
fa = [f0/2+df for f0,df in zip(f_perp,spread)]
fb = [f0/2-df for f0,df in zip(f_perp,spread)]
freebody = load(CAD/"F1G_第64帧同帧自由体.json")
assert freebody == f1["load_same_frame"]
assert freebody["frame_id"] == frame_id and freebody["physical_leg"] == freebody["support_leg"] == "L"
assert all(vnear(a0, freebody[k]) for k,a0 in (
    ("source_E_world_m",E),("roll_mid_world_m",P),("roll_axis_world",u),("F_world_N",f),
    ("M_Roll_mid_world_Nm",m_p),("A_world_N",fa),("B_world_N",fb)))
assert freebody["span_mm"] == 48 and near(axial, freebody["axial_signed_N"])
prior = [v for v in rows(FW/"数学联合只读复核"/"2052组同帧扳手与支承跨距复核.csv")
         if (v["candidate"],v["frame_id"],v["physical_leg"],v["station"]) == ("F1",frame_id,"L","Roll")][0]
assert float(prior["span_mm"]) == 48 and near(float(prior["equivalent_radial_A_N"]), math.hypot(*fa)) and near(float(prior["equivalent_radial_B_N"]), math.hypot(*fb))
assert all(near(math.hypot(*vec),freebody[term]) for vec,term in ((fa,"A_radial_N"),(fb,"B_radial_N")))

gates = [
    dict(gate="G1",result="未通过",basis="±向轴肩移动0.250 mm即受阻；双向定位和现场装拆未闭合"),
    dict(gate="G2",result="未进入",basis="F1母型双档与临界帧仅用于关口一诊断，无同版足轮验收"),
    dict(gate="G3",result="未进入",basis="未达到关口二前置条件，收纳入口短段0条"),
]
selection = []
for n in f1["native"]:
    selection.append(dict(hardware="F1母型＋量规",path_id=n["path_id"],frame_id=n["frame_id"],physical_leg=n["leg"],
                          support_leg=n["support"],shell=n["concept"],native_file=n["file"],sha256=n["sha256"]))
write_csv("F1G_三关口只读复核矩阵.csv", gates)
write_csv("F1G_尺寸链独立核对.csv", dimensions)
write_csv("F1G_轮式工具首碰核对.csv", first_hits)
write_csv("F1G_原生定姿索引.csv", selection)
write_csv("F1G_输入与归档指纹核对.csv", fingerprints)
record = dict(schema="Paraxis-F1G-G1-math-readback-v1.0", date_local="2026-12-02",
    frozen_math_model=handoff["model"]["version"], gates=gates, counts=dict(counts),
    source_docs_sampled=len(f1["native"]), geometry_query_rows={"native_pairs":156,"critical_bounds_and_booleans":936},
    sample_key="hardware / path_id / frame_id / physical_leg / shell; support_leg tracked separately",
    e0_roll_points_world_mm=axis_points, e0_roll_axis_world=u,
    dimensions=dimensions, former_nominal_wall_mm=2.0, enlarged_bore_nominal_wall_mm=0.4,
    structural_minimum_wall_mm=None, wheel_tool_hits=first_hits,
    wrench=dict(path_id=n64["path_id"],frame_id=frame_id,physical_leg="L",support_leg="L",shell=n64["concept"],reference="foot and installation load on upstream CPE transported from E to Roll midpoint",
                E_world_m=E,roll_midpoint_world_m=P,axis_world=u,span_mm=48,F_world_N=f,M_at_E_world_Nm=m_e,
                M_at_midpoint_world_Nm=m_p,A_world_equivalent_N=fa,B_world_equivalent_N=fb,
                A_radial_equivalent_N=math.hypot(*fa),B_radial_equivalent_N=math.hypot(*fb),axial_signed_N=axial,
                rollover_couple_Nm=math.hypot(m_p[1],m_p[2]),axis_torsion_Nm=m_p[0],
                actual_bearing_reactions_N=None, bidirectional_axial_retention_verified=False),
    math_solve_calls=0, additional_hardware_revisions=0, entry_segments=0, total_calls=11184,
    total_call_limit=24000, promoted_robot_candidates=0)
(OUT/"F1G_关口一只读验收.json").write_text(json.dumps(record,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
print(json.dumps({"counts":record["counts"],"gates":gates,"math_solve_calls":0},ensure_ascii=False))


