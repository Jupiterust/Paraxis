
from pathlib import Path
import csv,json,hashlib
HERE=Path(__file__).resolve().parent
BASE=HERE.parent/"第六轮_B05长压杆杆端偏摆与高位支承适配"
ORIG=HERE.parent/"第六轮_O7P7高置同轴跨轮双杆结构对照"

def load(p): return json.loads(p.read_text(encoding="utf-8-sig"))
def digest(p): return hashlib.sha256(p.read_bytes()).hexdigest().upper()
def csvrows(p):
    with p.open(encoding="utf-8-sig",newline="") as stream:
        return list(csv.DictReader(stream))

frozen=load(BASE/"专项交付_SHA256.json")
assert len(frozen)==34 and all(digest(BASE/k)==v["sha256"] for k,v in frozen.items())
source_pin=load(BASE/"执行后输入指纹核对.json")
assert len(source_pin)==25 and all(digest(Path(k))==v["sha256"] for k,v in source_pin.items())
geometry=load(ORIG/"A_全精度种子和坐标字典.json")
cfg=load(BASE/"冻结试算配置.json")
prior=load(BASE/"A_两组合冻结尺寸.json")
cards=[("064左母","G2-explicit_B-0065"),("064右严格镜像","G2-explicit_B-0068"),
       ("左足I盒最紧","G2-explicit_B-0443"),("右足最大偏摆","G2-explicit_B-0525")]
raw=[r for r in csvrows(ORIG/"B_456条同口径完整对比.csv") if r["seed"]=="B05"]
by={r["local_eval"]:r for r in raw}
for side in ("L","R"):
    row=next(r for r in raw if r["side"]==side and r["direction"]=="L" and r["node"]=="0")
    cards.append(("共同E0"+side,row["local_eval"]))
pin_source=[r for r in csvrows(ORIG/"C_四端绕销自由转动与受限偏摆.csv") if r["seed"]=="B05"]
bsource=[r for r in csvrows(BASE/"B_两站扳手移矩及力流.csv") if r["combo"]=="T04"]
cases=[]
for label,eid in cards:
    raw=by[eid]
    frame={k:raw[k] for k in ("seed","side","direction","frame","node","version","force_key","source_call","local_eval")}
    frame["label"]=label
    for k in ("q_rad","theta_rad","p_m","c_m","rod_direction_at_crank","rod_direction_at_plate","f_N","tau_Nm","min_all_proxy","min_rod_mainwheel"):
        frame[k]=json.loads(raw[k]) if raw[k] else None
    p=[x for x in pin_source if x["old_eval"]==eid]
    assert len(p)==4 and all(x["physical_side"]==frame["side"] for x in p)
    frame["fixed_pin_rows"]=[{k:(json.loads(x[k]) if k in ("fixed_pin_local","direction_local","neutral_direction_E0")
                                 else float(x[k]) if k.endswith("_deg") else x[k])
                              for k in ("end","rod","fixed_pin_local","direction_local","neutral_direction_E0",
                                        "free_pin_rotation_from_E0_deg","limited_tilt_signed_deg")} for x in p]
    support=[x for x in bsource if x["local_eval"]==eid]
    for x in support:
        assert all(x[k]==frame[k] for k in ("side","frame","force_key","version"))
    vec="P_crank_eye_world_m O_archived_shaft_world_m radial_station_A_world_m radial_station_B_world_m archive_axis_world outward_world F_rod_on_crank_world_N M_P_Nm M_original_shaft_world_Nm A_radial_world_N B_radial_world_N A_axial_world_N".split()
    scal="channel A_radial_N B_radial_N A_combined_N axial_signed_N drive_holding_torque_Nm".split()
    frame["reference_support"]=[{k:json.loads(x[k]) for k in vec+scal} for x in support] or None
    cases.append(frame)
assert len(cases)==6 and cases[2]["f_N"] is None and cases[3]["f_N"] is None
for k in ("064左母","064右严格镜像"):
    assert len(next(x["reference_support"] for x in cases if x["label"]==k))==2
sources=[
 ORIG/"A_全精度种子和坐标字典.json",ORIG/"B_456条同口径完整对比.csv",
 ORIG/"C_四端绕销自由转动与受限偏摆.csv",BASE/"A_两组合冻结尺寸.json",
 BASE/"B_两站扳手移矩及力流.csv",BASE/"B_分段外廓与装拆代理.csv",
 BASE/"B_L089最紧点与接头分段.csv",BASE/"D_实际调用与停点.json",
 *(Path(k) for k in source_pin if any(tag in k for tag in ("研究外形","实体_路径变换","differential.py","B_THK_PHS"))),
]
index={"version":"B05取证送审输入v1.0","status":"待三方批准执行","suggested_seed":"T04，仅一套概念夹持/支承输入，T05归档对照",
       "unit_conventions":"归档点位 m、旋转 rad，销角字段 deg，力 N、矩 N·m；装配尺寸字段 mm。原样保留源符号。",
       "transform_conventions":"c_m,p_m 位于 CPE 计算系，I 相对 CPE 姿态 Ry(-q[0])，足板 Roll 按物理侧号，左+1、右-1，Rx(-侧号*q[1])；有向 [0,0,+0.014] m 参考偏移属于原踝链。world 字段仅用于原同帧扳手；应先与原CAD坐标回读对齐。",
       "inspection_limit":{"new_package_concept_combinations":1,"fixed_poses":6,"new_math_load_solves":0},
       "source_collection":{str(p):{"bytes":p.stat().st_size,"sha256":digest(p)} for p in sources},
       "frozen_B05_geometry":{s:geometry["B05/"+s] for s in ("L","R")},
       "A_B_frozen_nominal_sections":prior,"reference_stations_and_tool":cfg["stack"],
       "cases":cases}
(HERE/"B05同帧输入与来源指纹.json").write_text(json.dumps(index,ensure_ascii=False,indent=2,allow_nan=False)+"\n",encoding="utf8")
print("六个指定输入，原34份交付和25份依赖已验")

