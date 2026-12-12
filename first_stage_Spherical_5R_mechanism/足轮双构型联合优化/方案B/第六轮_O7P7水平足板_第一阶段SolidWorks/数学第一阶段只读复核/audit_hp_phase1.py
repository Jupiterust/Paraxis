import csv
import hashlib
import json
import math
from collections import Counter
from pathlib import Path
from zipfile import ZipFile

OUT = Path(__file__).resolve().parent
SRC = OUT.parent
BASE = SRC.parent
FW = BASE / "第六轮_O7P7-AA2中间架与收纳_SolidWorks复核" / "数学联合只读复核"
MATH = BASE / "第六轮_O7P7-AA2工程裕量与实体交接" / "实体_路径变换同帧扳手和轮式定姿.json"
WHEEL_PATH = "O7P7-AA2-JM-v1.0/wheel"
WHEEL = WHEEL_PATH + "/0"
NAMES = ["sole_frozen", "HPT_slot32", "HPT_slot36R2"]

def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))

def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))

def write_csv(name, data):
    with (OUT / name).open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(data[0]))
        writer.writeheader()
        writer.writerows(data)

def near(a,b,tol=1e-8):
    return math.isclose(float(a),float(b),rel_tol=0,abs_tol=tol)

def vectors(a,b,tol=1e-8):
    return len(a)==len(b) and all(near(x,y,tol) for x,y in zip(a,b))

def ring(geo):
    assert geo["type"]=="Polygon" and len(geo["coordinates"])==1
    r=geo["coordinates"][0]
    assert r[0]==r[-1]
    return r

def area(geo):
    r=ring(geo)
    return abs(math.fsum(a[0]*b[1]-a[1]*b[0] for a,b in zip(r,r[1:])))/2

def bounds(geo):
    x,y=zip(*ring(geo))
    return min(x),min(y),max(x),max(y)

def vertical_sections(geo, x):
    cuts=[]
    r=ring(geo)
    for (x1,y1),(x2,y2) in zip(r,r[1:]):
        if min(x1,x2) <= x < max(x1,x2):
            cuts.append(y1+(x-x1)/(x2-x1)*(y2-y1))
    cuts.sort()
    assert len(cuts)%2==0
    return list(zip(cuts[::2],cuts[1::2]))

def sha(data):
    return hashlib.sha256(data).hexdigest()

main=read(SRC/"HP_第一阶段三方审核机读.json")
poses=read(SRC/"HP_同帧姿态与投影原始数据.json")
materials=read(SRC/"HP_轮廓与连续材料.json")
features=read(SRC/"HP_材料边界与镜像扫掠投影.geojson")["features"]
math_model=read(MATH)
assert main["math_solve_count"]==0 and main["new_outlines"]==2
assert poses["first_aux_transition"] is None and main["no_new_branch_motion"]
assert len(main["source_hashes"])==74
fingerprints=[]
def verify(group,path,digest):
    actual=sha(path.read_bytes())
    assert actual==digest.lower(),path
    fingerprints.append(dict(group=group,path=str(path),expected=digest.lower(),actual=actual,status="一致"))

for path,digest in main["source_hashes"].items():
    verify("第一阶段冻结输入",Path(path),digest)
task=next(Path(p) for p in main["source_hashes"] if "水平足板专项" in Path(p).name and "正式执行任务书" in Path(p).name)
signed=next((BASE/"第六轮_任务书待联合审核").glob("*水平足板专项*三方签批记录.md"))
assert sha(task.read_bytes()).upper() in signed.read_text(encoding="utf-8-sig")
assert "11,184" in signed.read_text(encoding="utf-8-sig")
with ZipFile(SRC/"HP_SolidWorks原生与三方审核资料.zip") as z:
    for item in z.infolist():
        if not item.is_dir():
            verify("ZIP归档对研究目录",SRC/item.filename,sha(z.read(item)))

native=main["native_cases"]
assert len(native)==15
all_native=native+[main["two_leg_20mm_A_snapshot"]]
for n in all_native:
    verify("原生定姿",Path(n["file"]),n["assembly_sha256"])
    assert n["refs"] and all(Path(p).parent==SRC/"Parts" and Path(p).is_file() for p in n["refs"])
source_coverage=Counter(v["source_scope"] for v in poses["poses"])
assert source_coverage=={"selected":324,"archive_midpoint":18,"archived_path_reference":324,"wheel_horizontal_isolated":2}
assert len(poses["per_wheel"])==6680
assert all(near(v["level_error_deg"],0,1e-5) for v in poses["poses"])
seen=Counter((v["source_scope"],v["body"],"same" if v["side"]==v["wheel_side"] else "opposite")
             for v in poses["per_wheel"])
positive=[v for v in poses["per_wheel"] if v["area_lower_mm2"]>0]
assert {(v["frame_id"],v["side"],v["wheel_side"],v["body"]) for v in positive}=={
    (WHEEL,"L","L","main_tire"),(WHEEL,"R","R","main_tire")}
projection={f["properties"]["side"]:f["geometry"] for f in features if f["properties"].get("role")=="wheel_sweep_projection_inside_original_slab"}
exact=next(f["geometry"] for f in features if f["properties"].get("role")=="exact_projected_mirror_cut_lower_bound_at_verified_samples")
assert all(near(area(projection[s]),main["original_projection_union"][s]["area_sampled_inscribed_mm2"]) for s in projection)
for item in positive:
    side=item["side"]
    assert near(area(item["projected_foot_polygon"]),item["area_lower_mm2"])
    bb=bounds(item["projected_foot_polygon"])
    # The projected polygons are coextensive rectangles after reflecting R to L.
    if side=="R":
        bb=(bb[0],-bb[3],bb[2],-bb[1])
    assert near(area(item["projected_foot_polygon"]),(bb[2]-bb[0])*(bb[3]-bb[1]))
    assert vectors(bb, bounds(projection["L"]))
assert vectors(bounds(projection["L"]),bounds(projection["mirror_union"]))
assert near(area(projection["mirror_union"]),area(projection["L"]))
xlo,ylo,xhi,yhi=bounds(exact)
assert (xlo,round(ylo,8),round(yhi,8))==(-150.0,-14.0,14.0)
assert near(area(exact),(xhi-xlo)*(yhi-ylo))
assert near(area(exact),main["true_projection_observed_geometry"]["area_mm2"])
assert poses["endpoint_exact"]["plate_z_mm"]==[-50,-42]
assert poses["endpoint_exact"]["right_to_left"]=={"x":"same","y":"negate","z":"same"}
assert poses["endpoint_exact"]["root"]==WHEEL
samewheel=[n for n in native if n["frame_id"]==WHEEL]
assert len(samewheel)==8
source_wheel=next(w for w in math_model["wheel"] if w["frame_id"]==WHEEL)
geom_area={}
vol_check={}
for v in positive:
    s=v["side"]
    orig=next(n for n in samewheel if n["leg"]==s and n["profile"]==NAMES[0])
    wheel=orig["bodies"]["wheel"]
    cylinders=[f["radius_mm"] for f in wheel["faces"] if f["kind"]=="cylinder"]
    radius,inner=max(cylinders),min(cylinders)
    x,y,z=v["local_wheel_center_mm"]
    width=v["axial_range_mm"][1]-v["axial_range_mm"][0]
    assert abs(v["local_axis"][1])>1-1e-12 and near(y,0)
    wp=source_wheel["actual"][s]
    assert vectors([1000*(a-b) for a,b in zip(wp["joints_world_m"]["W"],wp["footplate"]["origin_world_m"])],[x,y,z])
    assert z-(-42)>inner and max(z-(-42),z-(-50))<radius
    x_cap=x+math.sqrt(radius**2-(-42-z)**2)
    assert near(x_cap,xhi)
    geom_area[s]=width*(x_cap-xlo)
    def primitive(t):
        return (t*math.sqrt(radius**2-t**2)+radius**2*math.asin(t/radius))/2
    vol_check[s]=width*((x-xlo)*8+primitive(-42-z)-primitive(-50-z))
    assert near(geom_area[s],area(exact))
    assert near(vol_check[s],next(v["volume_mm3"] for v in orig["pairs"] if v["pair"]==["footplate","wheel"]),1e-6)

footprints={f["properties"]["profile"]:{} for f in features if "profile" in f["properties"]}
for f in features:
    a=f["properties"]
    if "profile" in a:
        assert a["units"]=="mm" and a["z_contact_mm"]==-50
        assert a["sole_reflect_local_Y"]==(a["physical_leg"]=="R")
        footprints[a["profile"]][a["physical_leg"]]=f["geometry"]

materials_out=[]
for profile, depth, notch, exact_cut in zip(NAMES,[0,20,22],[0,32,36],[0,32*20,36*22-2*(4-math.pi)]):
    left,right=(footprints[profile][s] for s in ("L","R"))
    assert vectors(bounds(left),bounds(right)) and near(area(left),area(right))
    assert len(ring(left))==len(ring(right)) and all(vectors((x,-y),p) for (x,y),p in zip(ring(left),ring(right)))
    assert all(-150<=x<=30 and -50<=y<=50 for x,y in ring(left))
    assert left==poses["footprint"][profile]
    model=materials[profile]
    assert model["connectivity_components"]==1 and not model["holes"]
    assert near(area(left),model["area_mm2"])
    # Every rear slice is connected to the solid full-width section toward E.
    # Inspect vertex partition to check the outer rails, cutter containment and minimum section.
    partition=sorted(set(p[0] for p in ring(left))|{xlo,xhi,0.0,-29.0,29.0})
    intervals=[((a+b)/2,vertical_sections(left,(a+b)/2)) for a,b in zip(partition,partition[1:])]
    for x,slices in intervals:
        if notch and x< -150+depth:
            assert len(slices)==2 and near(slices[0][0],-50) and near(slices[-1][-1],50)
            assert slices[0][1] <= -16 and slices[1][0] >= 16
            if x<xhi:
                assert slices[0][1] < ylo and slices[1][0] > yhi
        else:
            assert slices==[(-50.0,50.0)]
    # x=-149 stays in the straight, maximum width portion of either notch.
    expected_section=8*(50-notch/2)
    if notch:
        lobe=vertical_sections(left,-149)
        assert all(near(z[1]-z[0],expected_section/8) for z in lobe)
    assert model["rear_rail_min_section_each_mm2"]==expected_section and model["section_toward_install_at_E_mm2"]==800
    assert near(model["area_removed_mm2"],18000-area(left),1e-7)
    for k,pad in model["installed_pads"].items():
        a,b,c,d=pad["extent_mm"]
        assert a>-150+depth and c<30 and -50<b<d<50
        assert near((c-a)*(d-b),pad["retained_area_mm2"])
    for n in samewheel:
        if n["profile"]==profile:
            native_volume=n["bodies"]["footplate"]["properties"]["volume_m3"]*1e9
            assert near(144000-native_volume,exact_cut*8,1e-6)
    materials_out.append(dict(profile=profile,retained_GeoJSON_mm2=area(left),cut_GeoJSON_mm2=18000-area(left),
                cut_native_analytic_mm2=exact_cut,cut_native_analytic_mm3=exact_cut*8,
                extra_vs_verified_cut_mm2=exact_cut-area(exact) if notch else "",
                remaining_projected_wheel_mm2=0 if notch else area(exact),material_components=1,
                rear_each_min_width_mm=50-notch/2,rear_each_min_section_mm2=expected_section,
                E_section_mm2=800,F1_positive_pad_mm2=216,F1_negative_pad_mm2=216,
                actual_manufacturing_holes_verified=False))

native_csv=read_csv(SRC/"HP_原生定姿净距及交体.csv")
assert len(native_csv)==267
assert len(read_csv(SRC/"HP_板体与近邻件全样点边界.csv"))==15570
def getpair(n,aa,bb):
    pair=next(p for p in n["pairs"] if p["pair"]==[aa,bb])
    csv_pair=next(p for p in native_csv if p["id"]==n["id"] and p["a"]==aa and p["b"]==bb)
    assert near(pair["distance_mm"],csv_pair["gap_mm"]) and near(pair["volume_mm3"],csv_pair["volume_mm3"])
    return pair

endpoint=[]
blocks=[]
for n in samewheel:
    assert n["path_id"]==WHEEL_PATH and n["contact"]=="four_wheel_geometric_endpoint"
    s=n["leg"]; name=n["profile"]
    floor=n["bodies"]["footplate"]["bounds_mm"][2]
    assert near(floor,1000*source_wheel["actual"][s]["footplate"]["origin_world_m"][2]-50)
    assert near(n["bodies"]["footplate"]["bounds_mm"][5]-floor,8)
    assert near(floor,n["ground_Z_mm"]["footplate"])
    for key,center in (("wheel","W"),("aux_wheel","A")):
        outline=n["bodies"][key]["bounds_mm"]
        assert near(outline[2],0) and vectors([(outline[i]+outline[i+3])/2 for i in range(3)],
                  [1000*v for v in source_wheel["actual"][s]["joints_world_m"][center]])
    assert near(n["ground_Z_mm"]["wheel"],0) and near(n["ground_Z_mm"]["aux_wheel"],0)
    mainwheel=getpair(n,"footplate","wheel")
    aux=getpair(n,"footplate","aux_wheel")
    assert near(aux["distance_mm"],354.8833716678266) and aux["volume_mm3"]==0
    nominal= [0,0.534524985663713,2.0819851003808347][NAMES.index(name)]
    assert near(mainwheel["distance_mm"],nominal)
    assert near(mainwheel["volume_mm3"],vol_check[s] if name==NAMES[0] else 0,1e-6)
    for pair in n["pairs"]:
        if "footplate" not in pair["pair"] and pair["volume_mm3"]>0:
            a,b=pair["pair"]
            m=getpair(n,a,b)
            blocks.append(dict(path_id=WHEEL_PATH,frame_id=WHEEL,physical_leg=s,profile=name,hardware_shell=n["hardware_shell"],
                               a=a,b=b,volume_mm3=m["volume_mm3"],native_id=n["id"]))
    assert all(getpair(n,a,b)["volume_mm3"]>0 for a,b in
               [("carrier","CPE"),("post_neg","CPE"),("post_neg","CPE_seat"),("roll_case","CPE")])
    endpoint.append(dict(path_id=WHEEL_PATH,frame_id=WHEEL,physical_leg=s,profile=name,hardware_shell=n["hardware_shell"],
               mainwheel_gap_mm=mainwheel["distance_mm"],mainwheel_volume_mm3=mainwheel["volume_mm3"],
               auxwheel_gap_mm=aux["distance_mm"],complete_plate_floor_mm=floor,margin_to_20_mm=floor-20,
               shortage_to_39_mm=39-floor,four_wheels_geometry="同帧L/R均接地",
               board_wheel_20="板轮避让孤立定姿通过" if name!=NAMES[0] else "板轮交体",
               full_AA2_20="F1板外干涉，未通过",grade39="高度不足",
               load_scope="本阶段无新配载",native_id=n["id"]))
assert {n["physical_leg"] for n in endpoint if n["hardware_shell"]=="reduced" and n["profile"]==NAMES[0]}=={"L","R"}
two=main["two_leg_20mm_A_snapshot"]
for side in "LR":
    assert near(two["bodies"][side+"_footplate"]["bounds_mm"][2],endpoint[0]["complete_plate_floor_mm"])
    assert all(near(two["bodies"][side+"_"+key]["bounds_mm"][2],0) for key in ("wheel","aux_wheel"))

dsrc=read_csv(SRC/"HP_正逆切换证据与缺失.csv")
arch=read_csv(FW/"受影响数学帧与派生姿态清单.csv")
coverage=read_csv(SRC/"HP_水平姿态和接地覆盖.csv")
steps=read_csv(SRC/"HP_邻接样点间距和区间限制.csv")
assert len(coverage)==668 and len(steps)==640
assert len(dsrc)==4 and {v["evidence"] for v in steps}=={"samples only; no positions interpolated"}
path_rows=[]
for case in dsrc:
    path=case["path_id"]; f=case["first_known_solid_block_frame"]
    if case["direction"]=="forward":
        side=case["blocking_physical_leg"]
        strong=[r for r in arch if r["candidate"]=="F1" and r["path_id"]==path and r["frame_id"]==f
                and r["physical_leg"]==side and r["pair_status"].startswith("positive_native_boolean")]
        assert {r["body_concept"] for r in strong}=={"light","reduced"}
        assert all(float(r["carrier_cpe_residual_mm3"])==float(case["volume_mm3"]) for r in strong)
        assert f.endswith("/028")
        before=[r for r in arch if r["candidate"]=="F1" and r["path_id"]==path and r["frame_id"]<f
                and r["pair_status"].startswith("positive_native_boolean")]
        assert not before
        last={r["physical_leg"]:r for r in coverage if r["path_id"]==path and r["frame_id"]==case["last_sampled"]}
        assert near(last[side]["plate_bottom_Z_mm"],5) and near(last[strong[0]["support_side"]]["plate_bottom_Z_mm"],0)
        assert all(float(r[k])>0 for r in coverage if r["path_id"]==path for k in ("own_W_bottom_Z_mm","own_A_bottom_Z_mm"))
        path_rows.append(dict(direction="forward",reference_path_id=path,observed_path_id=path,
                 first_known_frame=f,last_sampled_frame=case["last_sampled"],physical_leg=side,support_leg=strong[0]["support_side"],
                 blocker="中间架／CPE",volume_mm3=float(case["volume_mm3"]),archive_evidence="前项F1同姿态内核布尔，正体积；两种外壳共用件",
                 open_interval="5 mm离地末帧 → 首辅轮几何首触 → 450 mm四轮端点",
                 result="未建立连续证据，028为首个已知阳性样点"))
    else:
        assert f==WHEEL
        for side in "LR":
            ref=[b for b in blocks if b["physical_leg"]==side and b["hardware_shell"]=="reduced" and b["profile"]==NAMES[1]]
            assert ref
            path_rows.append(dict(direction="reverse",reference_path_id=path,observed_path_id=WHEEL_PATH,
                  first_known_frame=f,last_sampled_frame=f,physical_leg=side,support_leg="四轮几何接地",
                  blocker="Roll外壳／CPE；负侧支座／CPE；中间架／CPE（详见件对表）",volume_mm3=max(x["volume_mm3"] for x in ref),
                  archive_evidence="共用轮式起点原生定姿；未定义反向运动",
                  open_interval="四轮起点 → 首次离轮 → 首足落地 → 5 mm单脚离地姿态；足式080→000仅可引用几何",
                  result="起始定姿已阻断；无连续证据"))

for side,name in (("L","C-L-balanced-2/L/064"),("R","C-R-balanced-2/R/064")):
    f=next(x for x in math_model["paths"][side]["selected"] if x["frame_id"]==name)
    normal=f["contact_R_and_CoP"]["loads_world_N"]
    assert near(normal[0 if side=="L" else 1][2],147.15)
assert all(near(v[0][2],0) for v in source_wheel["ref"]["wheel_leg_data"]["forces_N"])

write_csv("HP_只读复核矩阵.csv", endpoint)
write_csv("HP_差异项_轮廓与材料.csv", materials_out)
write_csv("HP_差异项_板外禁碰件对.csv", blocks)
write_csv("HP_正逆覆盖与阻断.csv", path_rows)
write_csv("HP_输入与归档指纹核对.csv", fingerprints)
result=dict(date_local="2026-12-02",math_solve_calls=0,cumulative=11184,budget=24000,promoted=0,
    reviewed_hash_counts=Counter(v["group"] for v in fingerprints),
    coverage_pose_side_counts=source_coverage,
    wheel_projection_checks_grouped=[dict(source_scope=s,body=b,relative_side=r,rows=n) for (s,b,r),n in seen.items()],
    wheel_projection_bounds_mm={"inscribed":bounds(projection["mirror_union"]),"analytic":bounds(exact)},
    sampled_inscribed_union_mm2=area(projection["mirror_union"]),analytic_union_mm2=area(exact),
    contributing_samples=[dict(path_id=v["path_id"],frame_id=v["frame_id"],physical_leg=v["side"],wheel_side=v["wheel_side"],
            wheel=v["body"],analytic_area_mm2=geom_area[v["side"]],inscribed_area_mm2=v["area_lower_mm2"],
            original_plate_volume_analytic_mm3=vol_check[v["side"]]) for v in positive],
    disposition="第一阶段停在三方审核",phase2_candidates=["sole_frozen","HPT_slot32"],geometry_only_control="HPT_slot36R2")
(OUT/"HP_只读核验机读.json").write_text(json.dumps(result,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
print(json.dumps({k:result[k] for k in ("reviewed_hash_counts","coverage_pose_side_counts","analytic_union_mm2","sampled_inscribed_union_mm2","contributing_samples")},ensure_ascii=False))
print("matrix",len(endpoint),"part collisions",len(blocks),"direction rows",len(path_rows))

