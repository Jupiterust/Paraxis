"""Signed B05 structural readback. No pose/force solver is imported for execution."""
from collections import Counter
from pathlib import Path
import csv
import hashlib
import json
import math
import re
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OLD = ROOT / "第六轮_O7P7高置同轴跨轮双杆结构对照"
PRE = ROOT / "第六轮_O7P7双电机并联差动主动足踝候选"
G08 = ROOT / "第六轮_O7P7_G08同规格双驱动与支承球铰适配"
sys.path[:0] = [str(OLD), str(PRE)]
from cross_geometry import box_sdf, extrude_sdf, stock_cylinders
from differential import coordinates, cylinder_sdf, pair_distance
import run as archived

def load(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))

def read(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as file:
        return list(csv.DictReader(file))

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest().upper()

def scalar(value):
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError(type(value).__name__)

def encode(value):
    return json.dumps(value, ensure_ascii=False, default=scalar, allow_nan=False)

def save(name, value):
    (HERE / name).write_text(json.dumps(value, ensure_ascii=False, indent=2,
                                          default=scalar, allow_nan=False) + "\n", encoding="utf-8")

def table(name, rows):
    if not rows:
        return
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with (HERE / name).open("w", encoding="utf-8-sig", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=fields)
        writer.writeheader()
        writer.writerows({k: encode(v) if isinstance(v, (dict, list, tuple, np.ndarray)) else v
                          for k, v in row.items()} for row in rows)

def arr(row, key):
    return np.array(json.loads(row[key]), dtype=float)

def key(row):
    return {k: row[k] for k in ("side", "frame", "direction", "node", "version", "force_key", "source_call", "local_eval")}

CONFIG = HERE / "冻结试算配置.json"
CFG = load(CONFIG)
ST = CFG["stack"]
REF = CFG["assumption"]
SF = CFG["sf"]
MAIN = "B_456条同口径完整对比.csv"
PRIORITY = "B_16工况逐种子闸门.csv"
TILT = "C_四端绕销自由转动与受限偏摆.csv"
CLEAR = "C_逐态压杆可用半径保守下界.csv"
SUPPORT = "C_两站支承反力系数及扳手.csv"
MOUNT = "C_两驱动轴内外占位有限截面.csv"
COORD = "A_全精度种子和坐标字典.json"
HIST_PIN = "A_签批与初始输入指纹.json"
HIST_FILES = [MAIN, PRIORITY, TILT, CLEAR, SUPPORT, MOUNT, COORD, HIST_PIN,
              "cross_geometry.py", "C_三本预算总账与停点.json", "Paraxis_高置同轴跨轮双杆_三方审核报告.md"]
CAT = G08 / "原厂资料" / "B_THK_PHS手册515-1E.pdf"

def prepare():
    path = Path(CFG["task"])
    assert path.stat().st_size == CFG["bytes"] and sha(path) == CFG["sha256"]
    refs = [(path.parent / name).resolve() for name in
            re.findall(r"\[[^]]+\]\(([^)]+)\)", path.read_text(encoding="utf-8-sig"))]
    assert len(refs) == 8 and all(p.is_file() for p in refs)
    assert refs[0].stat().st_size == 10951
    assert sha(refs[0]) == "3C26FF7E1E5D0D6117AA90126CFE90BD2F570CECC5AD8B933D4847C9563F444D"
    upstream = load(OLD / "专项交付_SHA256.json")
    for name in HIST_FILES:
        assert sha(OLD / name) == upstream[name].upper(), name
    assert sha(CAT) == load(G08 / "专项交付_SHA256.json")[str(CAT.relative_to(G08)).replace("\\", "/")].upper()
    historical = {Path(name): value.upper() for name, value in load(OLD / HIST_PIN).items()}
    pick = ("130节点260", "实体_路径变换", "研究外形", "BC_完整回放执行指纹", "differential.py", "run.py",
            "01_450mm水平", "03_AA2原比较质量")
    pins = [p for p in historical if any(s in p.name for s in pick) and p.is_file()]
    for p in pins:
        assert sha(p) == historical[p], str(p)
    def resolve(needle):
        return next(p for p in pins if needle in p.name)
    manifest = {str(p): dict(bytes=p.stat().st_size, sha256=sha(p)) for p in
                dict.fromkeys([path, *refs, CAT, CONFIG, Path(__file__), OLD / "专项交付_SHA256.json",
                               G08 / "专项交付_SHA256.json", *pins, *(OLD / f for f in HIST_FILES)])}
    rows = [row for row in read(OLD / MAIN) if row["seed"] == "B05"]
    raw = load(OLD / COORD)
    spec = {s: {k: np.array(v) if isinstance(v, list) else v for k, v in raw["B05/" + s].items()}
            for s in "LR"}
    stock = load(resolve("研究外形"))["stock_mm"]
    for geometry in spec.values():
        geometry["stock"] = stock
        geometry["neutral_joints"] = {k: np.array(v) for k, v in geometry["neutral_joints"].items()}
        geometry["obstacles"] = stock_cylinders(geometry)
    position_db = load(resolve("实体_路径变换"))
    setup=load(resolve("BC_完整回放执行指纹"))
    archived.neutral_hand={k:{s:np.array(v) for s,v in setup[name].items()}
                           for k,name in (("rest","rest_rotation"),("e0_q","e0_q_rad"))}
    all_foot = {}
    for raw_foot in read(resolve("130节点260")):
        item = archived.frame(raw_foot, position_db)
        all_foot[(item["group"], item["index"], item["side"])] = item
    return manifest, {r["local_eval"]: r for r in rows}, spec, all_foot, historical

def outwards(geometry, i):
    a = geometry["a"][i]
    return a * np.sign((geometry["o"][i] - geometry["o"].mean(axis=0)) @ a)

def section(diameter, wall):
    internal = diameter - 2 * wall
    area = math.pi * (diameter ** 2 - internal ** 2) / 4
    inertia = math.pi * (diameter ** 4 - internal ** 4) / 64
    return internal, area, inertia

def beam(pressure, length_m, d_mm, a_mm2, i_mm4, sf, available=None):
    e = REF["E_eff_GPa"] * 1e9
    I = i_mm4 * 1e-12
    elastic = e * I
    EI_min = sf * pressure * length_m**2 / math.pi**2
    pcrit = math.pi**2 * elastic / length_m**2
    demand = sf * pressure
    moment_order1 = demand * REF["load_eccentricity_reference_mm"] * 0.001
    sigma = demand / a_mm2
    out = dict(EI_req_Nm2=EI_min, E_eff_req_GPa=EI_min / I / 1e9, EI_ref_Nm2=elastic,
               Euler_Pcr_ref_N=pcrit, Lu_max_ref_mm=1000 * math.pi * math.sqrt(elastic / demand),
               sigma_uniform_MPa=sigma, P_e_Nm=moment_order1)
    if demand >= pcrit:
        return out | dict(ref_result="理想均匀管在此试算点达屈曲限；真实材料未定")
    gain_e = 1 / math.cos(math.pi / 2 * math.sqrt(demand / pcrit))
    gain_b = 1 / (1 - demand / pcrit)
    e0 = REF["load_eccentricity_reference_mm"]
    bow = REF["initial_bow_reference_mm"]
    deflection = e0 * (gain_e - 1) + bow * gain_b
    total_moment = demand * (deflection + e0) * 0.001
    out.update(secondary_e_gain=gain_e, bow_gain=gain_b, total_mid_offset_ref_mm=deflection,
               max_bending_ref_Nm=total_moment, compress_max_ref_MPa=sigma + total_moment * 1000 * (d_mm / 2) / i_mm4)
    if available is not None:
        # Limits under the given bow/eccentricity respectively. Negative = no remainder.
        out.update(remaining_after_ref_deflection_mm=available - deflection,
                   e_max_with_ref_bow_mm=(available - bow * gain_b) / (gain_e - 1),
                   bow_max_with_ref_e_mm=(available - e0 * (gain_e - 1)) / gain_b)
    return out

def package_a(rows, geom):
    loaded = rows["G2-explicit_B-0065"]
    loads = arr(loaded, "f_N")
    lens = geom["L"]
    assumptions = []
    for sid, diam, thick in CFG["sections"]:
        inner, area, inertia = section(diam, thick)
        for i, (load_n, le) in enumerate(zip(loads, lens), 1):
            for sf in SF:
                result = beam(load_n, le, diam, area, inertia, sf)
                assumptions.append(dict(section=sid, rod=i, sf=sf, source=loaded["local_eval"], P_N=load_n,
                                        D_mm=diam, t_mm=thick, d_mm=inner, A_mm2=area, I_mm4=inertia,
                                        L_eye_mm=le*1000, L_u_reference_mm=le*1000, Ke=1, Lcr_reference_mm=le*1000,
                                        length_m_multiplication_g=area * 1e-3 * REF["density_kg_m3"],
                                        eye_span_only_mass_ref_g=area * 1e-3 * REF["density_kg_m3"] * le,
                                        tube_only_mass_ref_g=area * 1e-3 * REF["density_kg_m3"] *
                                        (le - 2 * ST["body_from_end_mm"] * 0.001),
                                        tube_D_to_t=diam/thick, **result,
                                        local_shell_and_end_joints="铺层及实装许用缺项；需求分表"))
    table("A_六截面刚度质量与弯压.csv", assumptions)
    take = {s[0]:s[1:] for s in CFG["sections"] if s[0] in CFG["candidates"]}
    basis = {}
    for sid,(diam, thick) in take.items():
        inner, area, inertia = section(diam, thick)
        basis[sid] = dict(section=sid, diameter_mm=diam, wall_mm=thick, inside_d_mm=inner,
                          area_mm2=area, inertia_mm4=inertia,
                          insertion_d_mm=inner - 2 * ST["bond_radial_gap_mm"], stack=ST,
                          fixed_axes="曲柄销沿冻结曲柄轴，足板销沿S+Y；绕销基准为E0杆向投影", assumption=REF,
                          thickened_intervals_from_eye_mm=[[36.5,43,16],[43,48,18]],
                          neck_proxy_from_eye_mm=[11,36.5,12.5],
                          intratube_bond_from_eye_mm=[48,73], eye_span_mm=lens*1000,
                          housing="两站外置名义圆柱。到 CPE 的实体承力桥、轴肩、卡环和工具待图。")
    save("A_两组合冻结尺寸.json", basis)
    return basis

def audit(rows):
    records = sorted(rows.values(), key=lambda r:r["local_eval"])
    priorities = [r for r in read(OLD / PRIORITY) if r["seed"] == "B05"]
    comp_fields = ("side", "frame", "direction", "node", "version", "force_key")
    categories = Counter()
    for r in records:
        category = "260足式" if r["node"] else ("162复合角" if "9x9" in r["frame"] else "34内部收纳")
        categories[category, bool(r["f_N"])] += 1
    assert len(records) == 456 and len(priorities) == 16
    radius = {r["local_eval"]: r for r in read(OLD / CLEAR) if r["seed"] == "B05"}
    assert len(radius) == 456 and all(all(r[k] == radius[r["local_eval"]][k] for k in comp_fields[:-1]) for r in records)
    main_by_key = {tuple(r[k] for k in comp_fields): r for r in records}
    assert len(main_by_key) == 456
    order = []
    for r in priorities:
        cache = main_by_key.get(tuple(r[k] for k in comp_fields))
        order.append(key(r) | dict(same_key_standard=cache["local_eval"] if cache else "",
                                   category="同版足式" if cache else ("旧版离地" if "离地" in r["frame"] or "5mm" in r["frame"] else "孤立轮式端点"),
                                   merge_rule="只作索引；结构评估按包与同版外载"))
    table("C_16优先记录版本索引.csv", order)
    table("C_456条归档身份与未执行标记.csv",
          [key(r) | dict(archived_external_load=bool(r["f_N"]), spatial_scope=r["world_context"],
                         B_evidence=r["local_eval"] in {c[1] for c in CFG["control"]},
                         C_T04="未进入", C_T05="未进入") for r in records])
    return radius, categories, order

def obstacles(g, r, world, peer):
    objs = list(g["obstacles"])
    pitch, roll, _ = coordinates(arr(r, "q_rad"), r["side"])
    z = np.array([0., 0., .014])
    if world:
        R,E = world[0]["R"],world[0]["Ep"]
        Rp,Ep = world[1]["R"],world[1]["Ep"]
        objs.extend((f"邻腿 {tag}", R.T@(Rp@v+Ep-E), R.T@Rp@a, lo, hi, d, inside)
                    for tag,v,a,lo,hi,d,inside in peer["obstacles"] if tag.startswith("CPE"))
    def evaluate(points):
        ds = {tag:cylinder_sdf(points, v, a, lo, hi, d, inside) for tag,v,a,lo,hi,d,inside in objs}
        for i, entry in enumerate(g["stock"]["carrier"], 1):
            v = entry[2:]
            ctr = np.array([v[0],v[1],v[2]+v[-1]/2])*.001
            ds[f"I研究盒{i}"] = box_sdf(points @ pitch, ctr, np.array(v[-3:])*.0005)
        ds["A板"] = extrude_sdf((points @ pitch - z) @ roll + z, g["board_poly_m"], -.05, -.042)
        if world:
            ds["地面"] = (points @ R.T + E)[:,2]
        return ds
    return evaluate, pitch, roll

def bound(evaluate, start, end, radius_mm, label):
    """A capsule bound on a cylindrical segment. Negative lower bound does not prove solid collision."""
    points = np.linspace(start, end, 257)
    step = float(np.linalg.norm(end - start)) * 1000 / 512
    candidates = []
    for tag,v in evaluate(points).items():
        idx = int(np.argmin(v))
        val = float(v[idx] * 1000)
        use_step = 0 if tag == "地面" else step
        candidates.append(dict(piece=label, pair=tag, sample_index=idx, signed_center_sample_mm=val,
                               sampling_already_deducted_mm=use_step, center_lower_mm=val-use_step,
                               radius_mm=radius_mm, after_outer_envelope_mm=val-use_step-radius_mm))
    return min(candidates, key=lambda x: x["after_outer_envelope_mm"])

def space(geom, row, basis, world, peer):
    diam = basis["diameter_mm"]
    c, p = arr(row,"c_m"), arr(row,"p_m")
    axis = (p-c) / geom["L"][:,None]
    evaluate, pitch, roll = obstacles(geom, row, world, peer)
    length = geom["L"][0]*1000
    results = []
    pieces = {}
    for i in range(2):
        def x(mm):
            return p[i] - axis[i]*mm*0.001
        profile = [(48,length-48,diam/2,"均匀管")]
        for s in (0,1):
            for lo,hi,rad,label in [(0,0,math.hypot(11,4.5),"眼圈包围球"),(11,36.5,6.25,"颈"),
                                     (36.5,43,8,"原厂尾段"),(43,48,9,"转接加粗段")]:
                vals = (lo,hi) if s == 0 else (length-hi,length-lo)
                end = "足板端" if s == 0 else "曲柄端"
                profile.append((*vals,rad,end+label))
        pieces[i] = [(x(lo),x(hi),rad,label) for lo,hi,rad,label in profile]
        for lo,hi,rad,label in profile:
            res = bound(evaluate,x(lo),x(hi),rad,label)
            # Board feet are attached on their own designed parent. External board collision
            # for the moving rod/envelope is still screened here.
            results.append(dict(rod=i+1,s_eye_from_plate_mm=[lo,hi], **res))
        for end,center in (("sole",p[i]),("crank",c[i])):
            fixed = pitch @ roll @ np.array([0.,1.,0.]) if end == "sole" else geom["a"][i]
            for sign in (-1,1):
                def at(d):
                    return center + sign * d * .001 * fixed
                for lo,hi,rad,part in [(6,10,5,"隔套"),(10,14,7,"耳环"),(14,17,6,"销头/尾端外廓"),
                                       (17,29,8,"工具入口12mm")]:
                    res = bound(evaluate,at(lo),at(hi),rad,f"{end}:{sign}:{part}")
                    results.append(dict(rod=i+1,s_along_pin_mm=[sign*lo,sign*hi], **res))
        for lo,hi,rad,part in [(19,25,12,"定位站所在圆柱"),(39,45,12,"浮动站所在圆柱")]:
            outward=outwards(geom,i)
            res = bound(evaluate,geom["o"][i]+lo*.001*outward,geom["o"][i]+hi*.001*outward,rad,part)
            results.append(dict(rod=i+1,s_outward_from_shaft_mm=[lo,hi], **res))
    # The pair-distance helper requires nonzero segments. Repeat as a 1 nm
    # segment for spherical bounds, preserving conservative expanded envelopes.
    def seg(x,y):
        return y if np.linalg.norm(y-x)>1e-12 else y + np.array([1e-9,0.,0.])
    same = []
    for start,end,ra,label in pieces[0]:
        for v,w,rb,tag in pieces[1]:
            dst = float(pair_distance(start,seg(start,end),v,seg(v,w))*1000)
            same.append(dict(piece=f"杆1 {label}",pair=f"杆2 {tag}",after_outer_envelope_mm=dst-ra-rb))
    for i in range(2):
        other=1-i
        for start,end,ra,label in pieces[i]:
            dst = float(pair_distance(start,seg(start,end),geom["o"][other],c[other])*1000)
            same.append(dict(piece=f"杆{i+1} {label}",pair=f"异侧曲柄{other+1}",
                             after_outer_envelope_mm=dst-ra-ST["other_crank_body_proxy_r_mm"]))
    tight = json.loads(row["min_all_proxy"])
    special = []
    if row["frame"] == "L/9x9/8/0":
        sx = (1-tight["t_sample"]) * length
        for start,end,rad,label in [(11,36.5,6.25,"颈"),(36.5,43,8,"原厂尾段"),
                                    (43,48,9,"转接加粗段"),(48,length-48,diam/2,"均匀管")]:
            ps = p[1] - axis[1]*start*.001
            pe = p[1] - axis[1]*end*.001
            def only_I(pts):
                return {"I研究盒1":evaluate(pts)["I研究盒1"]}
            special.append(bound(only_I,ps,pe,rad,label) |
                           dict(from_plate_eye_mm=[start,end], includes_old_sample=start <= sx <= end,
                                min_point_from_plate_eye_mm=sx, from_archived_signed_sample_mm=tight["signed_sample_mm"],
                                archived_lower_mm=tight["lower_bound_mm"]))
    delta=REF["run_allowance_mm"]+REF["assembly_offset_reference_mm"]
    for rec in [*results,*same,*special]:
        rec["after_run_only_mm"]=rec["after_outer_envelope_mm"]-REF["run_allowance_mm"]
        rec["available_after_run_and_ref_assembly_mm"]=rec["after_outer_envelope_mm"]-delta
    return results, same, special

def axis_forces(g, row, fr, from_support):
    p,c = arr(row,"p_m"),arr(row,"c_m")
    le = np.linalg.norm(p-c, axis=1)
    n = (p-c)/le[:,None]
    loads = arr(row,"f_N")
    R,E = fr["R"],fr["Ep"]
    torque=arr(row,"tau_Nm")
    for i in range(2):
        evidence=from_support[i+1]
        assert all(evidence[k] == row[k] for k in ("side","frame","version","force_key"))
        P=E+R@c[i]
        prior=E+R@g["o"][i]
        a=R@g["a"][i]
        b=R@outwards(g,i)
        force=-loads[i]*(R@n[i])
        m0=np.cross(P-prior, force)
        assert np.max(np.abs(force-arr(evidence,"F_O_N")))<1e-9
        assert np.max(np.abs(m0-arr(evidence,"M_O_Nm")))<1e-10
        axial=float(a@force)
        perpendicular=force-axial*a
        torque_ext=m0@a
        assert abs(torque_ext + torque[i])<1e-10
        x_a,x_b=np.array(ST["stations_outward_mm"])*.001
        O=prior+(x_a+x_b)/2*b
        m=np.cross(P-O,force)
        translated=m0+np.cross(prior-O,force)
        transverse=m-(m@b)*b
        assert np.linalg.norm(m-translated)<1e-11
        support2=-perpendicular/2 + np.cross(b,transverse)/(x_b-x_a)
        support1=-perpendicular-support2
        hold=-axial*a
        oppose=-torque_ext*a
        P1,P2=prior+x_a*b,prior+x_b*b
        residual_f=force+support1+support2+hold
        residual_m=m+np.cross(P1-O,support1+hold)+np.cross(P2-O,support2)+oppose
        assert np.linalg.norm(residual_f)<1e-9 and np.linalg.norm(residual_m)<1e-10
        m_near=m0+np.cross(prior-P1,force)
        m_near_perp=m_near-(a@m_near)*a
        shaft_d=ST["shaft_d_mm"]
        bstress=32*np.linalg.norm(m_near_perp)*1000/(math.pi*shaft_d**3)
        tstress=16*abs(torque_ext)*1000/(math.pi*shaft_d**3)
        sig_n=abs(axial)/(math.pi*shaft_d**2/4)
        yield dict(channel=i+1,P_crank_eye_world_m=P,O_archived_shaft_world_m=prior,O_between_stations_world_m=O,
                   radial_station_A_world_m=P1,radial_station_B_world_m=P2,archive_axis_world=a,outward_world=b,
                   F_rod_on_crank_world_N=force,M_P_Nm=[0,0,0],M_original_shaft_world_Nm=m0,
                   M_shifted_world_Nm=m,axial_signed_N=axial,radial_load_N=np.linalg.norm(perpendicular),
                   overturn_old_Nm=np.linalg.norm(m0-torque_ext*a),overturn_between_Nm=np.linalg.norm(transverse),
                   drive_holding_torque_Nm=-torque_ext,A_radial_world_N=support1,B_radial_world_N=support2,
                   A_radial_N=np.linalg.norm(support1),B_radial_N=np.linalg.norm(support2),
                   A_axial_world_N=hold,B_axial_N=0,A_combined_N=np.linalg.norm(support1+hold),
                   force_balance_error_N=np.linalg.norm(residual_f),moment_balance_error_Nm=np.linalg.norm(residual_m),
                   shaft_near_station_continuum_bend_Nm=np.linalg.norm(m_near_perp),
                   section_nominal_vm_MPa=math.hypot(bstress+sig_n,math.sqrt(3)*tstress),
                   transmission="杆→曲柄→轴→定位/浮动站→拟议支承桥→CPE；定子驱动力矩另回传CPE。实装支承桥、额定、轴向留置未知")

def joints(row, basis, tilts):
    loads=arr(row,"f_N") if row["f_N"] else None
    for f in tilts:
        assert f["physical_side"]==row["side"] and f["version"]==row["version"] and f["frame"]==row["frame"]
        v, a, u = [arr(f,k) for k in ("direction_local","fixed_pin_local","neutral_direction_E0")]
        theta=math.degrees(math.atan2(v@a,np.linalg.norm(np.cross(a,v))))
        free=math.degrees(math.atan2(a@np.cross(u,v),u@v-(u@a)*(v@a)))
        assert abs(theta-float(f["limited_tilt_signed_deg"]))<1e-10
        assert abs(free-float(f["free_pin_rotation_from_E0_deg"]))<1e-10
        i=int(f["rod"])-1
        data=dict(rod=i+1,end=f["end"],fixed_pin_host=a,rod_host_direction=v,free_rotation_deg=free,
                  tilt_signed_deg=theta,alpha1_catalog_gap_deg=8-abs(theta),
                  alpha2_catalog_comparator_gap_deg=14-abs(theta),
                  local_outer_ring_pin_projection_half_mm=4.5*abs(math.cos(math.radians(theta)))+
                  11*abs(math.sin(math.radians(theta))),flat_ear_inner_face_distance_mm=ST["stack_width_mm"]/2,
                  governing_pair="α1平耳基准：眼壳／销轴安装件；α2假设：内圈肩／垫套及眼壳扫掠待图",
                  installed_ang_capacity="未知；14°目录图示能力仅作比较")
        if loads is not None:
            n=float(loads[i])
            da=ST["pin_d_mm"]
            arm=ST["stack_width_mm"]+ST["ear_thickness_mm"] # midplane to midplane
            shear=abs(n)*math.cos(math.radians(theta))
            axial=n*math.sin(math.radians(theta))
            for sf in SF:
                V=sf*abs(shear)
                root_d=ST["thread_nominal_mm"]-1.226869*ST["thread_pitch_mm"]
                # 2 mm hole-edge ligament in the frozen 14 mm pad is conservative
                # vs 3 mm radial ligament. Directional edge margin awaits part drawing.
                width=ST["ear_rim_d_mm"]
                t=ST["ear_thickness_mm"]
                leg=(width-da)/2
                yield data | dict(sf=sf,rod_signed_N=n,pin_axial_rod_force_N=axial,
                                  pin_transverse_force_N=shear,need_axial_retention_N=sf*abs(axial),
                                  pin_2shear_mean_MPa=V/(2*math.pi*da*da/4),
                                  pin_center_bending_MPa=32*(V*arm/4)/(math.pi*da**3),
                                  ear_bearing_symmetric_MPa=V/(2*da*t),
                                  ear_net_section_symmetric_MPa=V/(2*(width-da)*t),
                                  ear_shearout_symmetric_MPa=V/(4*leg*t),
                                  thread_min_nominal_area_mm2=math.pi*root_d**2/4,
                                  thread_axial_demand_MPa=sf*abs(n)/(math.pi*root_d**2/4),
                                  thread_pullout_and_peel="根径为理想牙形几何代理，配合金属、应力集中、有效啮合和层间许用待证",
                                  bond_mean_axial_shear_MPa=sf*abs(n)/(math.pi*basis["insertion_d_mm"]*ST["bond_overlap_mm"]))
        else:
            yield data | dict(sf="",scope="角度与名义空间。无同版外载，不计算接头承载")

def load_case(parameter, row, geometry, all_geo, all_foot, pin_rows, axis_rows, old_radius, mount):
    g=geometry[row["side"]]
    peer=all_geo["R" if row["side"]=="L" else "L"]
    partner="R" if row["side"]=="L" else "L"
    world=None
    if row["node"]:
        d,n=row["direction"],int(row["node"])
        world=(all_foot[d,n,row["side"]],all_foot[d,n,partner])
        assert world[0]["key"]==row["force_key"] and world[0]["version"]==row["version"]
    assert len(pin_rows) == 4
    lenses=np.linalg.norm(arr(row,"p_m")-arr(row,"c_m"),axis=1)
    assert np.max(abs(lenses-g["L"]))<1e-10
    shapes,pairs,local=space(g,row,parameter,world,peer)
    bearing=list(joints(row,parameter,pin_rows))
    axis_reaction=list(axis_forces(g,row,world[0],axis_rows)) if world and axis_rows else []
    beam_rows=[]
    if world:
        for i,x in enumerate(arr(row,"f_N")):
            cover = min(r["available_after_run_and_ref_assembly_mm"] for r in shapes
                        if r["rod"]==i+1 and r["piece"]=="均匀管")
            sv=beam(x,g["L"][i],parameter["diameter_mm"],parameter["area_mm2"],parameter["inertia_mm4"],1,cover)
            archive_EI=arr(row,"EI_req_SF1_Ke1_Lu_eye_Nm2")[i]
            assert abs(sv["EI_req_Nm2"]-archive_EI)<1e-10
            for sf in SF:
                design=beam(x,g["L"][i],parameter["diameter_mm"],parameter["area_mm2"],parameter["inertia_mm4"],sf)
                beam_rows.append(dict(rod=i+1,P_N=x,sf=sf,geometry_clearance_for_ref_actual_deformation_mm=cover,
                                      same_row_actual_P_noSF_deflection_ref_mm=sv["total_mid_offset_ref_mm"],
                                      remnant_actual_ref_mm=sv["remaining_after_ref_deflection_mm"],
                                      actual_e_max_given_ref_bow_mm=sv["e_max_with_ref_bow_mm"],
                                      actual_bow_max_given_ref_e_mm=sv["bow_max_with_ref_e_mm"],
                                      EI_archive_delta_Nm2=sv["EI_req_Nm2"]-archive_EI,
                                      **design))
    clearance=json.loads(row["min_all_proxy"])
    first=min((r for r in bearing if r["sf"] in ("",1)),key=lambda r:r["alpha2_catalog_comparator_gap_deg"])
    envelope_min=min(shapes+pairs,key=lambda r:r["available_after_run_and_ref_assembly_mm"])
    min_tube=min((r for r in shapes if r["piece"]=="均匀管"),key=lambda r:r["available_after_run_and_ref_assembly_mm"])
    tool_min=min((r for r in shapes if "工具" in r["piece"]),key=lambda r:r["available_after_run_and_ref_assembly_mm"])
    return dict(rod_and_other_shapes=shapes,rod_pairs=pairs,local_I=local,pins=bearing,axes=axis_reaction,beams=beam_rows,
                old_min=clearance,archive_source_radius_mm=float(old_radius["nominal_same_rod_radius_mm"]),
                first_pin=first,minimum_proxy=envelope_min,min_tube=min_tube,minimum_tool=tool_min,
                historical_axis_sections=mount,
                evidence_limits="远离已建代理之外的接口、眼圈倒角与注油嘴、端部扭钟、工具装拆、座/CPE承力桥与材料许用未证；外包络负下界属于待定")

def tally(records, path):
    if path.exists():
        raise RuntimeError("已有本次调用账。复现请用独立同级目录，以免覆盖实际执行账。")
    assert len(records)==8 and Counter(s for s,_,_ in records)==dict(T04=4,T05=4)

def log(path,data):
    with path.open("a",encoding="utf-8") as f:
        f.write(encode(data)+"\n")

def main():
    manifest, rows, geom, foot, historical=prepare()
    calls_path=HERE/"B_实际调用账.jsonl"
    expected=[(sid, case, eid) for sid in CFG["candidates"] for case,eid in CFG["control"]]
    tally(expected,calls_path)
    assert load(OLD/"C_三本预算总账与停点.json")["global_after"]==11979
    save("输入版本与执行前指纹.json",manifest)
    basis=package_a(rows,geom["L"])
    rise, scope, priority=audit(rows)
    config_fp=sha(HERE/"A_两组合冻结尺寸.json")
    endtable=[]
    for s,g in geom.items():
        e0=next(r for r in rows.values() if r["side"]==s and r["direction"]=="L" and r["node"]=="0")
        for sid,p in basis.items():
            for i in range(2):
                for end in ("sole","crank"):
                    outward=outwards(g,i)
                    mid=g["sole_points"][i] if end=="sole" else arr(e0,"c_m")[i]
                    endtable.append(dict(combo=sid,side=s,rod=i+1,end=end,axis_host=[0,1,0] if end=="sole" else g["a"][i],
                                         eye_center_m=mid,coordinate_frame="S: E换算坐标沿冻结轴" if end=="sole" else "CPE计算系",
                                         neutral_source=e0["local_eval"],plate_s_intervals_mm=[[0,0],[11,36.5],[36.5,43],[43,48],[48,73]],
                                         d_eye_ring_mm=22,d_neck_mm=12.5,d_tail_mm=16,d_adapter_mm=18,
                                         tube_mm=[p["diameter_mm"],p["wall_mm"]],adhesive_overlap_mm=25,d_insert_mm=p["insertion_d_mm"],
                                         adhesive_gap_radial_mm=.1,pin_d_mm=8,clamp_stack_mm="12+4+4",
                                         lugs_inner_mm=20,each_lug_t_mm=4,pin_head_d_mm=12,d_tool_proxy_mm=16,
                                         two_stations_CPE_m=g["o"][i]+np.array(ST["stations_outward_mm"])[:,None]*.001*outward if end=="crank" else "",
                                         station_role=ST["location"] if end=="crank" else "",
                                         shaft_outer_frame="沿共轴输出的局部外向，第一站22 mm，第二站42 mm",
                                         version="具名名义试算，目录眼圈＋假设夹持与支承；未冻结制造参数"))
    table("A_两组合四端与支承尺寸.csv",endtable)
    tilts=[t for t in read(OLD/TILT) if t["seed"]=="B05"]
    axis=[t for t in read(OLD/SUPPORT) if t["seed"]=="B05"]
    mount=[t for t in read(OLD/MOUNT) if t["seed"]=="B05"]
    snapshots=[]
    for idx,(sid,case,eid) in enumerate(expected,1):
        row=rows[eid]
        callback=f"B-{idx:02d}"
        log(calls_path,dict(call=callback,phase="start",combo=sid,case=case,config_sha256=config_fp,**key(row)))
        try:
            z=load_case(basis[sid],row,geom,geom,foot,[p for p in tilts if p["old_eval"]==eid],
                        {int(p["channel"]):p for p in axis if p["source"]==eid},rise[eid],
                        [p for p in mount if p["local_eval"]==eid])
        except BaseException as error:
            log(calls_path,dict(call=callback,phase="failed",error_type=type(error).__name__,error=str(error)))
            raise
        save(f"B_{callback}_{sid}逐件中间量.json",z)
        log(calls_path,dict(call=callback,phase="returned",combo=sid))
        snapshots.append((dict(combo=sid,case=case,call=callback,**key(row)),z))
    sb,aa,pp,bb,ll,ss,cp=[],[],[],[],[],[],[]
    for k,z in snapshots:
        sb.extend(k|p for p in z["rod_and_other_shapes"])
        aa.extend(k|p for p in z["axes"])
        pp.extend(k|p for p in z["pins"])
        bb.extend(k|p for p in z["beams"])
        ll.extend(k|p for p in z["local_I"])
        cp.extend(k|p for p in z["rod_pairs"])
        missing=("同版外载无；实装角域与局部包络待图" if not z["axes"] else
                 "铺层/连接许用、支承额定、CPE传力桥与定位留置缺证")
        for sf in SF:
            ss.append(k|dict(sf=sf,record_load="有同帧" if z["axes"] else "无同版外载",
                             result="未决",reason=missing,conditional_sf1_witness=False,
                             tight_pin_rod=z["first_pin"]["rod"],tight_pin_end=z["first_pin"]["end"],
                             tight_pin_signed_deg=z["first_pin"]["tilt_signed_deg"],
                             alpha2_angle_reference_remaining_deg=z["first_pin"]["alpha2_catalog_comparator_gap_deg"],
                             minimum_piece=z["minimum_proxy"]["piece"],minimum_pair=z["minimum_proxy"]["pair"],
                             minimum_proxy_after_reference_mm=z["minimum_proxy"]["available_after_run_and_ref_assembly_mm"],
                             tube_min_after_reference_mm=z["min_tube"]["available_after_run_and_ref_assembly_mm"],
                             tool_min_after_reference_mm=z["minimum_tool"]["available_after_run_and_ref_assembly_mm"],
                             raw_proxy_nominal_start_mm=z["old_min"]["signed_sample_mm"],
                             raw_proxy_lower_already_deducted_mm=z["old_min"]["lower_bound_mm"],
                             ordinary_alpha1_alternative="有控制点超8°；非本冻结夹持"))
    for title,data in [("B_三工况逐SF放行矩阵",ss),("B_有载弯压与允许偏移",bb),
                       ("B_四端角度与连接需求",pp),("B_两站扳手移矩及力流",aa),
                       ("B_分段外廓与装拆代理",sb),("B_双杆与异侧曲柄净距下界",cp),
                       ("B_L089最紧点与接头分段",ll)]:
        table(title+".csv",data)
    save("C_覆盖和独立复核停点.json",
         dict(standard_records=len(rows), archive_categories=[dict(category=k[0],external_load=k[1],n=v) for k,v in scope.items()],
              priority_records=len(priority), priority_same_standard=sum(bool(p["same_key_standard"]) for p in priority),
              per_combo={s:dict(B="四个物理足侧控制样点",C="未进入",C_standard_checks=0,C_extra_checks=0,
                               C_independent_checks=0) for s in CFG["candidates"]},
              B_checks="同次用原方向重建偏摆，自由转角用消投影式；分别以眼心力与平移公式重建扳手，再对两站合力、合矩闭合。",
              unmet="任何档均缺共同可比较的材料/混载杆端/支承组件能力与实装局部外形。"))
    save("执行后输入指纹核对.json",{n:dict(**d,protected=(sha(n)==d["sha256"])) for n,d in manifest.items()})
    assert all(p["protected"] for p in load(HERE/"执行后输入指纹核对.json").values())
    calls=[json.loads(l) for l in calls_path.read_text(encoding="utf8").splitlines()]
    starts=Counter(a["combo"] for a in calls if a["phase"]=="start")
    assert len(calls)==16 and starts=={"T04":4,"T05":4}
    save("D_实际调用与停点.json",dict(A={"截面":6,"SF":3,"组合算术":18,"每项杆号":2},
         B=dict(cap=24,calls=sum(starts.values()),by_combination=starts,failed_or_interrupted=0),
         C=dict(cap=976,standard=0,supplement=0,independent=0,entry=False),
         root=0,contact_force=0,new_pose=0,interval=0,actual_mass_recompute=0,CAD=0,physical_test=0,
         global_before=11979,global_after=11979,global_cap=24000,certificate=1,promotion=0,recommended_B05=0,
         end_by_combination=dict(T04="未决，关闭C",T05="未决，关闭C"),
         stop="提交三方审核，G08保留冻结基准"))
    print(encode(dict(B_calls=starts,reference_counts=scope and dict((str(k),v) for k,v in scope.items()),
                      sources_verified=len(manifest),C_calls=0)))

if __name__=="__main__":
    main()

