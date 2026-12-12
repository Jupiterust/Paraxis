"""Read frozen files and recompute signs, contact states and energy by direct algebra."""
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import numpy as np

OUT = Path(__file__).resolve().parent
BASE = OUT.parent
TASKS = BASE / "第六轮_任务书待联合审核"
NAME = "Paraxis_O7P7三工况Roll力矩与恢复需求及触地零载转换判据"
TASK = TASKS / (NAME + "_正式执行任务书_v1.0_待三方签批.md")
PROPOSAL = TASKS / (NAME + "_正式研究提案_v1.0_待联合审核.md")
GATE = BASE / "第六轮_O7P7水平A板_真实足踝与执行器适配_第一关"
PRIOR = BASE / "第六轮_O7P7_Roll负刚度与被动机构_独立解析"
TRIAL = BASE / "第六轮_O7P7水平A板_主动Pitch被动Roll与轻量化AA2"
EXACT = BASE / "第六轮_O7P7共同E0与左母中点_严格配载重建及纠偏目标一致性"
TAIL = BASE / "第六轮_O7P7水平A板_起步与触地零载典型区间连续配载验证"
CERT = BASE / "第六轮_O7P7左母起步首分段_全约束区间验证_CD补证"
RAW = BASE / "第六轮_O7P7水平A板_双足法向分载反求" / "逐材料格坐标有效面积及三向力.npz"
BODY = BASE / "第六轮_O7P7-AA2工程裕量与实体交接" / "实体_路径变换同帧扳手和轮式定姿.json"
POSE = BASE / "第六轮_C021中心化质量与五杆有限几何" / "center_wheel.py"


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def readj(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def readc(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def writej(path, values):
    with (OUT / path).open("w", encoding="utf-8") as stream:
        print(json.dumps(values, indent=2, ensure_ascii=False), file=stream)


def writec(path, values):
    with (OUT / path).open("w", encoding="utf-8-sig", newline="") as stream:
        keys = list(dict.fromkeys(k for r in values for k in r))
        w = csv.DictWriter(stream, fieldnames=keys)
        w.writeheader()
        w.writerows(values)


def pin():
    assert TASK.stat().st_size == 7780
    assert digest(TASK) == "87afd855af05185e7441fa836df47ead7f8abcaaf90b87e01c3eb7ec782522b4"
    assert PROPOSAL.stat().st_size == 6048
    assert digest(PROPOSAL) == "9b6cc2cf98b3a15525e876136523f10727a943bbd01eb5dca3e4dba92ca04f99"
    refs = [(TASK.parent / v).resolve() for v in re.findall(r"\[[^\]]+\]\(([^)]+)\)", TASK.read_text(encoding="utf-8-sig"))]
    assert all(p.is_file() for p in refs)
    checks = {
        GATE: ["01_同帧需求说明.md","01_130节点260物理足侧同帧需求.csv",
               "01_450mm水平四轮孤立证据.csv","01_严格E0_R1双向与左母首段证书范围.json"],
        PRIOR: ["01_作用端与同帧能量.csv","02_逐足归档路径能量.csv","04_两条传动原理与能量账.md","05_分工况验收矩阵.md"],
        TRIAL: ["A_三帧AA2基线与轴反作用.csv","B_三帧双脚Roll联合支持界.csv",
                "B_自由Roll与共用弹性三帧筛查.json","B_双侧064固定扳手与各自参数.json","roll_gate.py"],
        TAIL: ["四项结论矩阵.csv","D_曲线有限采样矩阵.csv","Paraxis_O7P7起步与触地零载连续配载验证_v1.0_三方审核报告.md"]
    }
    used = [TASK, PROPOSAL, *refs, POSE]
    for folder, names in checks.items():
        manifest = folder / "专项交付_SHA256.json"
        old = readj(manifest)
        used.append(manifest)
        for name in names:
            path = folder / name
            assert digest(path) == old[name], path
            used.append(path)
    frozen = readj(GATE/"签批与归档指纹.json")["inputs"]
    for file in [RAW, BODY, EXACT/"冻结参数与实际材料映射.json", EXACT/"strict_model.py",
                 EXACT/"endpoint.py", CERT/"补证验收与双账.json"]:
        assert digest(file) == frozen[str(file)], file
        used.append(file)
    return {str(p):digest(p) for p in used}


def role_sigma(side):
    return 1 if side == "L" else -1


def raw_roll(row, raw, mass, zoff):
    key = row["force_key"]
    idx = 0 if row["physical_leg"] == "L" else 1
    j = raw[key+"_grid_global_0based"]//720 == idx
    force = raw[key+"_force_world_N"][j]
    pts = raw[key+"_points_world_m"][j]
    pivot = np.array(json.loads(row["Roll_Pitch_Yaw_pivots_world_m"])[0])
    axis = np.array(json.loads(row["Roll_Pitch_Yaw_axes_world"])[0])
    moment = np.cross(pts-pivot, force).sum(axis=0)
    fg = sum(np.cross([0.,0.,z], [0.,0.,-9.81*m]) for m,z in zip(mass,zoff))
    return dict(raw_file=RAW.as_posix(), N_raw_N=float(force[:,2].sum()), max_cell_component_N=float(abs(force).max()),
                contact_M_about_roll_world_Nm=moment.tolist(), sole_host_gravity_M_about_roll_world_Nm=fg.tolist(),
                recalculated_T_S_Nm=float(-axis@(moment+fg)), axis=axis.tolist())


def main():
    sources = pin()
    hist = readj(EXACT / "冻结参数与实际材料映射.json")
    b,k=hist["bp"],hist["kp"]
    q_star=b/k
    h=hist["offset_m"]
    sole = [r for r in hist["spec"]["parts"] if r["host"] == "sole"]
    assert all(r["offset_mm"][1] == hist["foot_cg"][1] == 0 for r in sole)
    mass = [hist["sole_mass_kg"],*[r["kg"] for r in sole]]
    zoff = [hist["foot_cg"][2]-h,*[r["offset_mm"][2]/1000-h for r in sole]]
    kg = -9.81*sum(m*z for m,z in zip(mass,zoff))
    inputs = readc(GATE/"01_130节点260物理足侧同帧需求.csv")
    numeric = {(a["direction"],int(a["node"]),a["physical_leg"]):a for a in inputs}
    assert len(numeric)==260
    signed=[]
    with np.load(RAW,allow_pickle=False) as raw:
        for direction in "LR":
            for side in "LR":
                r=numeric[direction,64,side]
                sig=role_sigma(side)
                phys=math.radians(float(r["local_Roll_axis_deg"]))
                q=float(r["mirror_Roll_rad"])
                foot=float(r["physical_Roll_net_Nm"])
                sim=raw_roll(r,raw,mass,zoff)
                raw_s=sim.pop("recalculated_T_S_Nm")
                assert abs(raw_s-foot)<1e-12 and abs(q-sig*phys)<1e-15
                if side!=direction:
                    assert sim["max_cell_component_N"]==0.
                signed.append(dict(frame=r["frame_id"],direction=direction,physical_side=side,force_key=r["force_key"],
                                   sigma=sig,r_rad=phys,q_rad=q,raw_T_S_Nm=raw_s,raw_T_I_Nm=-raw_s,
                                   archive_T_S_Nm=foot,archive_sigma_TS_Nm=sig*foot,raw_Q_R_Nm=-sig*raw_s,
                                   Q_law_Nm=-b+k*q,residual_raw_minus_Q_law_Nm=-sig*raw_s+b-k*q,
                                   dQ_dq_Nm_per_rad=k,recovery_stiffness_Nm_per_rad=-k,**sim))
    writec("A_064同帧原始格力与符号回算.csv",signed)

    support_table = readc(TRIAL/"B_三帧双脚Roll联合支持界.csv")
    e0 = [r for r in support_table if r["frame_id"]=="C-L-balanced-2/L/000"]
    value = max(float(r["support_outer_Nm"]) for r in e0 if json.loads(r["direction_mirror_L_R"])==[1.0,0.0])
    free_e0 = readj(TRIAL/"B_自由Roll与共用弹性三帧筛查.json")["free"][0]
    free = free_e0["witness"]["tau_shared_Nm"]
    assert free_e0["status"]==0 and abs(free[0])<=1e-7 and abs(free[2])<=1e-7
    wheel = readc(GATE/"01_450mm水平四轮孤立证据.csv")
    hand = readj(BODY)["wheel"][0]
    assert hand["grade_mm"]==0 and hand["frame_id"]==wheel[0]["frame_id"]
    for r in wheel:
        assert max(abs(json.loads(r["shaft_gravity_hold_RPY_Nm"])[0]),abs(json.loads(r["physical_RPY_deg"])[0])) < 1e-12
        assert float(r["local_foot_clearance_mm"])>0.
    matrix=[]
    for direction in "LR":
        for node in (0,63,64):
            for side in "LR":
                s=numeric[direction,node,side]; sig=role_sigma(side)
                N=float(s["normal_Fz_N"]); Q=-float(s["mirror_Roll_demand_Nm"])
                bound=(.045+.064*.45*math.cos(math.pi/8))*N
                cls=("联合静力平衡唯一点（固定单足接触）" if node==64 else "可行见证，非唯一")
                interval=([Q,Q] if node==64 else ([-value,value] if node==0 else [-bound,bound]))
                matrix.append(dict(frame=s["frame_id"], physical_side=side, force_key=s["force_key"],
                                   mode=s["role"], g_mm=0., N_N=N, r_rad=math.radians(float(s["local_Roll_axis_deg"])),
                                   q_rad=float(s["mirror_Roll_rad"]), demonstrated_Q_Nm=Q,
                                   T_S_Nm=-sig*Q,T_I_Nm=sig*Q, evidence=cls, Q_outer_or_exact_Nm=interval,
                                   pure_roll_with_I_fixed="无非零一阶可行方向；地面两侧材料"))
    for s in wheel:
        side=s["physical_leg"]; sig=role_sigma(side)
        phys=math.radians(json.loads(s["physical_RPY_deg"])[0])
        matrix.append(dict(frame=s["frame_id"],physical_side=side,force_key="slot_mass",
                           mode="四轮接地，足板离地",g_mm=float(s["local_foot_clearance_mm"]),N_N=0.,
                           r_rad=phys,q_rad=sig*phys,demonstrated_Q_Nm=0.,T_S_Nm=0.,T_I_Nm=0.,
                           evidence="固定I时腰/轮载不做局部Roll虚功，平衡唯一需要0",
                           Q_outer_or_exact_Nm=[0.,0.],pure_roll_with_I_fixed="±小扰动（数学孤立姿态）"))
    writec("B_三工况逐侧需求.csv",matrix)

    tail = readc(TAIL/"D_曲线有限采样矩阵.csv")
    count_tail = {}
    energies=[]
    e = lambda x: -.5*k*(x-q_star)**2
    for direction in "LR":
        chosen=[r for r in tail if r["i"]=="63" and r["side"]==direction]
        assert len(chosen)==41 and all(r["point_numerically_passes"]=="True" for r in chosen)
        end=max(chosen,key=lambda r:float(r["t"]))
        assert float(end["computed_fz_unloading_N"])==0
        assert json.loads(end["weak_cell_abs_xyz_max_N"])==[0.,0.,0.]
        assert json.loads(end["sole_gap_mm"])==[0.,0.]
        pre=max((r for r in chosen if float(r["t"])<1),key=lambda r:float(r["t"]))
        count_tail[direction]={"samples":len(chosen),"nearest_t":float(pre["t"]),
                               "nearest_N_N":float(pre["computed_fz_unloading_N"]),
                               "nearest_sole_gap_mm":json.loads(pre["sole_gap_mm"])}
        for side in "LR":
            q1,q2=(float(numeric[direction,n,side]["mirror_Roll_rad"]) for n in (63,64))
            energies.append(dict(direction=direction,physical_side=side,q063_rad=q1,q064_rad=q2,
                                 q064_minus_q063_rad=q2-q1,element_output_063_to_064_J=e(q1)-e(q2),
                                 element_output_064_to_063_ideal_algebra_only_J=e(q2)-e(q1)))
    writec("C_末段正向归档与逆读能量.csv",energies)
    assert readj(CERT/"补证验收与双账.json")["cumulative_optimization"]==11931
    writej("验收总账与指纹.json",dict(task_sha256=digest(TASK),frozen_sources_sha256=sources,
              q_star_rad=q_star,element_stiffness_Nm_per_rad=-k,gravity_stiffness_Nm_per_rad=kg,
              local_release_curvature_Nm_per_rad=kg-k,wheel_residual_each_Nm=-b,
              supported_E0_Q_max_abs_Nm=value,E0_relaxed_zero_witness_pitch_Nm=np.array(free_e0["witness"]["tau_physical_RPY_Nm"])[:,1].tolist(),
              E0_relaxed_zero_witness_leg_margin_Nm=free_e0["witness"]["leg_margin_Nm"],tail=count_tail,
              handover_at_064="静态界面条件相容，缺触发输入与双态反力接口、实证接管未决",
              reverse="无同版本离地至首触及复载转换见证",
              new_solve_calls=0,new_entity_candidates=0,cumulative_solve_calls=11931,
              frozen_interval_certificates=1,robot_promotions=0))
    print("A/B/C archive checks passed without optimization.")


if __name__ == "__main__":
    main()

