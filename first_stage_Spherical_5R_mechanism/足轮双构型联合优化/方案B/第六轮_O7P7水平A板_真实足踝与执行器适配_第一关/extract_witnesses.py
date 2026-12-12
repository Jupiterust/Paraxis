"""Read-only extraction of the approved fixed witnesses. No optimizer dispatch."""
from collections import Counter
from contextlib import ExitStack
import csv
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

OUT=Path(__file__).resolve().parent
BASE=OUT.parent
FULL=BASE/"第六轮_O7P7水平A板_全段解析分载与双侧卸载接续"
SPLIT=BASE/"第六轮_O7P7水平A板_双足法向分载反求"
EXACT=BASE/"第六轮_O7P7共同E0与左母中点_严格配载重建及纠偏目标一致性"
CORR=BASE/"第六轮_O7P7左母起步首分段_全约束区间验证_CD补证"
F1=BASE/"第六轮_F1足踝支承装配_独立复核"
WHEEL=BASE/"第六轮_O7P7水平足板_第二阶段配载诊断"
HEEL=BASE/"第六轮_O7P7水平足板_第一阶段SolidWorks"
TASKS=BASE/"第六轮_任务书待联合审核"
TASK=TASKS/"Paraxis_O7P7水平A板真实足踝与执行器适配_第一关正式执行任务书_v1.0_待三方签批.md"
SIGN=TASKS/"Paraxis_O7P7水平A板真实足踝与执行器适配_第一关_v1.0_三方签批记录.md"
FINAL=TASKS/"Paraxis_O7P7左母起步首分段全约束区间验证_v1.0_三方最终结项记录.md"
SEAL="28075845ce8acaafba3449201701142ed4a90d376b40aa828c6d7d90bfe09856"
SIGN_SEAL="9c2787881f3b31b476e89c80b6e64bc7801b3a134c3be38af6f4f6c0edb7eee4"
HAND=BASE/"第六轮_O7P7-AA2工程裕量与实体交接"/"实体_路径变换同帧扳手和轮式定姿.json"
sys.path.insert(0,str(FULL))
import static_and_cop as load
old=load.old
read=old.read
MOTORS=[f"{s}_M{i}" for s in "LR" for i in range(1,5)]


def sha(x):
    return hashlib.sha256(x.read_bytes()).hexdigest()


def save(name,value):
    (OUT/name).write_text(json.dumps(old.norm(value),ensure_ascii=False,indent=2)+"\n",encoding="utf-8")


def read_csv(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))


def export(name,array):
    a=old.norm(array)
    if not a:
        return
    fields=list(dict.fromkeys(k for row in a for k in row))
    with (OUT/name).open("w",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fields)
        w.writeheader()
        for r in a:
            w.writerow({k:json.dumps(v,ensure_ascii=False) if isinstance(v,(list,dict)) else v for k,v in r.items()})


def pin():
    assert TASK.stat().st_size==8355 and sha(TASK)==SEAL and sha(SIGN)==SIGN_SEAL
    assert SEAL.upper() in SIGN.read_text(encoding="utf-8-sig")
    assert read(CORR/"补证验收与双账.json")["cumulative_optimization"]==11931
    src=[TASK,SIGN,FINAL,HAND,F1/"F1G_三方审核报告.md",HEEL/"HP_第一阶段三方审核报告.md",
         WHEEL/"轮式孤立端点载荷矩阵.csv",BASE/"第六轮_O7P7水平足板_第三阶段足踝力矩需求与被动可行性"/"D_零载重力与所需保持矩.csv"]
    hashes={str(p):sha(p) for p in src}
    for folder in (FULL,SPLIT,EXACT,CORR):
        m=folder/"专项交付_SHA256.json"
        hashes[str(m)]=sha(m)
        for filename,v in read(m).items():
            path=folder/filename
            assert sha(path)==v,(folder,filename)
            hashes[str(path)]=v
    for name,h in read(FULL/"A_冻结输入与版本指纹.json")["files"].items():
        assert sha(Path(name))==h,name
        hashes[name]=h
    save("签批与归档指纹.json",dict(inputs=hashes,task_bytes=8355,task_sha256=SEAL,signature_sha256=SIGN_SEAL,
         optimization_calls=0,prior_cumulative=11931,direction_order=["L_mother","R_strict_reflect"],
         coordinates="world X forward Y transverse Z up. NumPy archived base in metres, force N, torque N m"))


def shape_record(s,record,info,points,forces,ids):
    assert np.array_equal(ids,s["ids"]) and np.max(abs(points-np.asarray([v[3] for v in s["mat"]["points"]])))<1e-8
    st=s["st"]
    xyz=st["E"]
    pivot=st["base"]
    axes=st["axes"]
    leg=np.asarray(record["leg_net_Nm"])
    main=int(info["direction"]=="R")
    out=[]
    for j,side in enumerate("LR"):
        cells=ids//720==j
        f=forces[cells].sum(axis=0)
        assert np.max(abs(f-np.asarray(record["checked_world_force_N"][j])))<1e-8
        eroll=record["Roll_shared_needed_Nm"][j]
        sgn=1-2*j
        assert abs(record["Roll_local_shared_q_rad"][j]-sgn*st["angles"][j,0])<1e-9
        assert abs(old.BP-old.KP*record["Roll_local_shared_q_rad"][j]-record["elastic_Roll_Nm"][j])<1e-9
        E_F=np.array(record["E_force_on_CPE_N"][j]); E_M=np.array(record["E_moment_on_CPE_Nm"][j])
        p=axes[j,1]; R=axes[j,0]
        mp=E_M+np.cross(xyz[j]-pivot[j,1],E_F)
        mr=E_M+np.cross(xyz[j]-pivot[j,0],E_F)
        roll_f=E_F-(E_F@R)*R
        rot_m=mr-(mr@R)*R
        # Idealized two support stations along Roll, 48 mm apart. Loads on CPE-side
        # only. Results are an equivalent load split, never a bearing rating.
        pp=np.cross(rot_m,R)/.048
        rA,rB=np.linalg.norm(roll_f/2+pp),np.linalg.norm(roll_f/2-pp)
        footrole="单足承载" if info["node"]==64 and j==main else "触地零载" if info["node"]==64 else (
                 "共同双足承载" if info["node"]==0 else "主承载足" if j==main else "卸载足")
        if footrole=="触地零载":
            assert np.max(abs(forces[cells]))<1e-8 and record["CoP_edges_mm"][j] is None
        pitch=record["Pitch_Nm"][j]
        out.append(dict(**info,physical_leg=side,role=footrole,world_ground_F_N=f,normal_Fz_N=f[2],
             local_Roll_axis_deg=np.degrees(st["angles"][j,0]),local_Pitch_axis_deg=np.degrees(st["angles"][j,1]),
             local_Yaw_axis_deg=np.degrees(st["angles"][j,2]),mirror_Roll_deg=np.degrees(record["Roll_local_shared_q_rad"][j]),
             mirror_Roll_rad=record["Roll_local_shared_q_rad"][j],mirror_Roll_demand_Nm=eroll,
             physical_Roll_net_Nm=sgn*eroll,mirror_Roll_elastic_Nm=record["elastic_Roll_Nm"][j],
             Roll_elastic_minus_demand_Nm=record["Roll_elastic_minus_required_Nm"][j],
             Pitch_net_actuator_output_Nm=pitch,Yaw_reaction_on_CPE_Nm=record["yaw_reaction_CPE_Nm"][j],
             E_force_on_CPE_world_N=E_F,E_moment_on_CPE_about_E_world_Nm=E_M,
             E_world_m=xyz[j],Roll_Pitch_Yaw_pivots_world_m=pivot[j],Roll_Pitch_Yaw_axes_world=axes[j],
             all_eight_leg_torque_Nm=leg,leg_axis_order=MOTORS,leg_margin_Nm=record["leg_margin_Nm"],
             limiting_axis=record["leg_worst_axis"],local_CoP_edge_mm=record["CoP_edges_mm"][j],
             CoP_min_margin_mm=record["CoP_reserve_mm"],node_min_Pitch_reserve_Nm=record["Pitch_reserve_Nm"],
             global_pressure_peak_kPa=record["pressure_peak_kPa"],global_friction_facet=record["friction_facet_fraction"],
             angular_active_margin_deg=record["active_reserve_deg"],theta_margin_deg=record["theta_margin_deg"],
             wrench_force_residual_N=record["force_residual_N"],wrench_moment_residual_Nm=record["moment_residual_Nm"],
             Pitch_at_pivot_E_resultant_axial_N=float(E_F@p),Pitch_at_pivot_E_resultant_radial_N=np.linalg.norm(E_F-(E_F@p)*p),
             Pitch_at_pivot_E_resultant_overturn_Nm=np.linalg.norm(mp-(mp@p)*p),
             Roll_E_resultant_axial_N=float(E_F@R),Roll_E_resultant_radial_N=np.linalg.norm(roll_f),
             Roll_E_resultant_overturn_Nm=np.linalg.norm(rot_m),Roll_equivalent_48mm_station_1_2_N=[rA,rB],
             sole_contact_moment_world_at_E_Nm=np.cross(points[cells]-xyz[j],forces[cells]).sum(axis=0)))
    return out


def vectors(s,accept,raw):
    k=accept["pressure_vector_key"]
    return raw[k+"_points_world_m"],raw[k+"_force_world_N"],raw[k+"_grid_global_0based"]


def node_rows():
    by_table={(int(r["i"]),r["side"]):r for r in read_csv(FULL/"B_双侧65帧验收矩阵.csv")}
    a=read(FULL/"A_既有配载见证只读回放.json")
    b=read(FULL/"B_补查逐帧同解.json")
    accepted={row["pressure_vector_key"]:(row,"A_既有配载见证只读回放.json") for row in a}
    accepted.update({row["acceptance"]["pressure_vector_key"]:(row["acceptance"],"B_补查逐帧同解.json") for row in b})
    c=[x for x in read(FULL/"C_063弱载足最大CoP与独立证书.json") if x["tag"]=="CI"]
    d=load.study_from_source()
    bas=[]; others=[]
    with ExitStack() as m:
        arrays={k:m.enter_context(np.load(p,allow_pickle=False)) for k,p in dict(
            history=SPLIT/"逐材料格坐标有效面积及三向力.npz",nodes=FULL/"B_新增节点原始材料格力.npz",
            opt=FULL/"C_063重配原始格力.npz").items()}
        vectors_src=dict(history=SPLIT/"逐材料格坐标有效面积及三向力.npz",nodes=FULL/"B_新增节点原始材料格力.npz",
            opt=FULL/"C_063重配原始格力.npz")
        assert np.array_equal(arrays["history"]["000_L_A_replay_force_world_N"],arrays["history"]["000_R_A_replay_force_world_N"])
        indices=[(64,"L"),(64,"R")]+[(i,j) for i in range(64) for j in "LR"]
        for i,dr in indices:
            row=by_table[i,dr]
            assert row["status"]=="通过"
            acc,name=accepted[row["key"]]
            assert acc["side"]==dr and acc["i"]==i and acc["frame_id"]==row["frame_id"]
            s=d.frame(i,dr)
            assert s["key"]==row["frame_id"] and not s["stop"]
            k="history" if name.startswith("A_") else "nodes"
            info=dict(frame_id=row["frame_id"],node=i,direction=dr,version="归档起步节点_v1.0",path_parameter_s=d.raw[i]["s"],
                 allocation_file=str(FULL/name),force_file=str(vectors_src[k]),force_key=row["key"],geometry_key=s["key"],
                 geometry_file=str(old.PATH))
            bas+=shape_record(s,acc,info,*vectors(s,acc,arrays[k]))
        for r in c:
            dr=r["side"]; w=r["case"]; s=d.frame(63,dr)
            info=dict(frame_id=s["key"],node=63,direction=dr,version="063固定分载最大CoP_CI",
                   path_parameter_s=d.raw[63]["s"],allocation_file=str(FULL/"C_063弱载足最大CoP与独立证书.json"),
                   force_file=str(vectors_src["opt"]),force_key=w["pressure_vector_key"],geometry_key=s["key"],geometry_file=str(old.PATH))
            others+=shape_record(s,w,info,*vectors(s,w,arrays["opt"]))
    assert len(bas)==260 and len({(r["direction"],r["node"],r["physical_leg"]) for r in bas})==260
    assert len(others)==4
    return bas,others,d.spec


def summarized(bas):
    channels=("local_Roll_axis_deg","mirror_Roll_deg","local_Pitch_axis_deg","physical_Roll_net_Nm","mirror_Roll_demand_Nm",
               "Pitch_net_actuator_output_Nm","Yaw_reaction_on_CPE_Nm","Pitch_at_pivot_E_resultant_radial_N",
               "Pitch_at_pivot_E_resultant_axial_N","Pitch_at_pivot_E_resultant_overturn_Nm",
               "Roll_E_resultant_axial_N","Roll_E_resultant_overturn_Nm")
    out=[]
    for dr in "LR":
        for leg in "LR":
            rows=[x for x in bas if x["direction"]==dr and x["physical_leg"]==leg]
            for k in channels:
                for how,fn in (("最小",min),("最大",max)):
                    hit=fn(rows,key=lambda r:r[k])
                    out.append(dict(quantity=k,extremum=how,value=hit[k],**hit))
    out2=[]
    for dr in "LR":
        for leg in "LR":
            rs=sorted([x for x in bas if x["direction"]==dr and x["physical_leg"]==leg],key=lambda x:x["node"])
            for a,b in zip(rs,rs[1:]):
                ds=b["path_parameter_s"]-a["path_parameter_s"]
                assert ds>0
                record=dict(direction=dr,physical_leg=leg,from_id=a["frame_id"],to_id=b["frame_id"],delta_s=ds)
                for field in ("local_Roll_axis_deg","mirror_Roll_deg","local_Pitch_axis_deg"):
                    record[field+"_per_s"]=(b[field]-a[field])/ds
                out2.append(record)
    return out,out2


def wheel():
    rows=read_csv(WHEEL/"轮式孤立端点载荷矩阵.csv")
    pose=read(HAND)["wheel"]
    gravity=read_csv(BASE/"第六轮_O7P7水平足板_第三阶段足踝力矩需求与被动可行性"/"D_零载重力与所需保持矩.csv")
    o=[]
    for j,key in enumerate("LR"):
        r=next(r for r in rows if r["group"]=="slot_mass" and r["physical_leg"]==key)
        g=next(v for v in gravity if v["frame_id"]==r["frame_id"] and v["physical_leg"]==key)
        o.append(dict(frame_id=r["frame_id"],physical_leg=key,scope="450 mm孤立水平四轮定姿；足底离地、CoP不适用",
              physical_RPY_deg=json.loads(g["physical_RPY_deg"]),shaft_gravity_hold_RPY_Nm=json.loads(r["ankle_Roll_Pitch_Yaw_hold_Nm"]),
              E_force_on_CPE_N=json.loads(r["E_force_on_CPE_N"]),E_moment_on_CPE_Nm=json.loads(r["E_moment_on_CPE_Nm"]),
              W_force_N=json.loads(r["main_xyz_N"]),A_force_N=json.loads(r["aux_xyz_N"]),
              A_margin_above_10_N=float(r["aux_margin_to_10_N"]),A_band_Fz_N=json.loads(r["aux_band_normal_N"]),
              local_foot_clearance_mm=float(g["ground_clearance_mm"]),A_plate_main_wheel_gap_mm=.535,
              clearance_deficit_39_mm=39-float(g["ground_clearance_mm"]),F1_condition=r["F1_condition"],
              nominal_shared_Roll_elastic_Nm=old.BP-old.KP*np.deg2rad(json.loads(g["mirror_RP_deg"])[0]),
              load_provenance=str(WHEEL/"轮式孤立端点载荷矩阵.csv"),pose_provenance=str(HAND),
              note="冻结共用Roll弹簧的平衡待另验，归档扳手按孤立定姿算。接续与原占位干涉保留。"))
    return o


def main():
    pin()
    with old.n.free_roll_model():
        x,extras,parts=node_rows()
    export("01_130节点260物理足侧同帧需求.csv",x)
    extreme,inc=summarized(x)
    export("01_工作角域及极值同帧组合.csv",extreme)
    export("01_逐相邻节点_每单位路径参数角位移.csv",inc)
    export("01_优先与边界工况.csv",[a for a in x if a["node"] in (0,28,38,62,63,64)]+extras)
    export("01_450mm水平四轮孤立证据.csv",wheel())
    e=read(EXACT/"E0_关口.json")
    save("01_严格E0_R1双向与左母首段证书范围.json",dict(
        point_enclosures=e["orientation_audits"],exact_representation=str(EXACT/e["manifest"]),
        scope="严格区间证书仅覆盖左母000→001 t∈[0,1/2]；E0点配载的双向证书单列",
        certificate=str(FINAL),historic_nodes_retained=True))
    export("03_AA2原比较质量逐件账.csv",parts["parts"])
    assert abs(sum(r["kg"] for r in parts["parts"])-.870)<1e-9
    a=next(r for r in x if (r["direction"],r["node"],r["physical_leg"])==("L",64,"L"))
    for k,v in dict(Pitch_net_actuator_output_Nm=-15.841211,mirror_Roll_demand_Nm=-3.098891,
                    mirror_Roll_deg=10.484945,leg_margin_Nm=.167733).items():
        assert abs(a[k]-v)<1e-6,(k,a[k])
    save("需求验收与账.json",dict(direction_nodes=130,physical_rows=260,phases={"L":65,"R":65},
         special_CoP_rows=len(extras),new_optimizations=0,cumulative=11931,continuous_certificate_count=1,
         robot_promotions=0,critical_064=[r for r in x if r["node"]==64],
         by_side_role={str(k):v for k,v in Counter((r["direction"],r["role"]) for r in x).items()}))
    print("130 directions/nodes, 260 matching physical feet, 4 CoP witnesses; no solver invocation.",flush=True)


if __name__=="__main__":
    main()
