"""Recompute the two archived 064 pairs and the active Roll design loads."""
import hashlib
import csv
import json
import math
from pathlib import Path
import re

OUT = Path(__file__).resolve().parent
BASE = OUT.parent
TASKS = BASE/"第六轮_任务书待联合审核"
STEM = "Paraxis_O7P7水平A板足踝总体方案三路线工程决策"
TASK = TASKS/(STEM+"_正式执行任务书_v1.0_待三方签批.md")
PROPOSAL = TASKS/(STEM+"_研究提案_v1.0_待联合审核.md")
GATE = BASE/"第六轮_O7P7水平A板_真实足踝与执行器适配_第一关"
PAIR = BASE/"第六轮_O7P7水平A板_左右064镜像差异归因与共用Roll弹性复核"
RELAY = BASE/"第六轮_O7P7_弱载足Roll接管触发窗口"
STATE = BASE/"第六轮_O7P7_Roll三工况与触地零载转换"
OLD = BASE/"第六轮_O7P7带足踝质量单足端点与驱动布置"
CERT = BASE/"第六轮_O7P7左母起步首分段_全约束区间验证_CD补证"
F1 = BASE/"第六轮_F1足踝支承装配_独立复核"
MANUAL = OUT/"C_达妙DM-J4310-2EC_V1.2原厂手册V1.4.pdf"
DEMAND = GATE/"01_130节点260物理足侧同帧需求.csv"
PAIR_FEET = PAIR/"B_镜像三帧精确见证逐侧.csv"
PAIR_FORCE = PAIR/"E_两派生组原始接触与摩擦独立核验.csv"


def sha(f):
    with f.open("rb") as file:
        return hashlib.file_digest(file,"sha256").hexdigest()


def jj(p):
    return json.loads(p.read_text(encoding="utf-8-sig"))


def cc(p):
    with p.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))


def write_csv(name, rows):
    with (OUT/name).open("w",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def pin():
    assert TASK.stat().st_size==10715 and sha(TASK)=="3da2b6be3815ba34e7f734652ecf019080d9935c2160ccb44959d8b0d55141b4"
    assert PROPOSAL.stat().st_size==8304 and sha(PROPOSAL)=="87bde41d7926739df8e4da1004b836cb26dc55bd92ec017b52964be1b9081d97"
    refs=[(TASK.parent/x).resolve() for x in re.findall(r"\[[^\]]+\]\(([^)]+)\)",TASK.read_text(encoding="utf-8-sig"))]
    assert len(refs)==5 and all(x.is_file() for x in refs)
    src={TASK,PROPOSAL,*refs}
    selections={
        GATE:[DEMAND.name,"01_450mm水平四轮孤立证据.csv","01_逐相邻节点_每单位路径参数角位移.csv","03_AA2原比较质量逐件账.csv"],
        PAIR:[PAIR_FEET.name,PAIR_FORCE.name,"B_R_mother_派生输入.json","B_L_mother_派生输入.json"],
        STATE:["B_三工况需求与单值力律.md","验收总账与指纹.json"],
        RELAY:["B_两时机与承力界面.md","A_样窗端点与输入指纹.json"]
    }
    for folder,names in selections.items():
        manifest=folder/"专项交付_SHA256.json"; data=jj(manifest)
        for n in names:
            f=folder/n
            assert sha(f)==data[n],f
            src.add(f)
        src.add(manifest)
    p=jj(PAIR/"B_R_mother_派生输入.json")
    source=Path(p["mother_source_path"])
    assert sha(source)==p["mother_source_sha256"]
    src.add(source)
    f=OLD/"五事件验收矩阵.csv"
    cm=OLD/"结项输出_SHA256.json"
    assert sha(f)==jj(cm)[f.name]
    src.update([f,cm,CERT/"补证验收与双账.json",F1/"F1G_三方审核报告.md"])
    assert jj(CERT/"补证验收与双账.json")["cumulative_optimization"]==11931
    assert sha(MANUAL)=="4d4646b7b56538d323e846c510d547b95ca9e59b2f656fc0752911993f30b245"
    return {str(f):sha(f) for f in sorted(src)}


def compute_alternates():
    foot=cc(PAIR_FEET)
    fl=cc(PAIR_FORCE)
    output=[]
    for group in ("L_mother","R_mother"):
        frames=sorted({r["frame_id"] for r in foot if r["group"]==group and "/064" in r["frame_id"]})
        assert len(frames)==2
        for frame in frames:
            a=next(r for r in fl if r["group"]==group and r["proof"]=="independent" and r["frame_id"]==frame)
            ns=jjfield(a,"physical_L_R_normal_N")
            net=jjfield(a,"contact_force_world_N")
            mm=jjfield(a,"contact_moment_world_origin_Nm")
            assert max(abs(net[0]),abs(net[1]),abs(net[2]-147.15))<1e-10
            need=[]
            for j,s in enumerate("LR"):
                r=next(r for r in foot if r["group"]==group and r["proof"]=="independent" and r["frame_id"]==frame and r["physical_leg"]==s)
                sigma=1-2*j
                y0=.125*(2*j-1)
                # Feet remain horizontal, Roll axis +X at local y=0 and z=64mm.
                # Distal gravity has zero x-moment. All contact load is on one side.
                q=math.radians(float(r["Roll_deg"]))
                Q=sigma*(mm[0]-y0*net[2]+.064*net[1]) if ns[j]>1e-8 else 0.
                assert abs(Q+float(r["Roll_demand_Nm"]))<1e-10
                p=float(r["Pitch_net_Nm"])
                need.append((q,Q))
                output.append(dict(pair=group,frame=frame,physical_side=s,N_N=ns[j],q_rad=q,Q_R_Nm=Q,T_S_Nm=-sigma*Q,T_I_Nm=sigma*Q,
                                   Pitch_output_Nm=p,leg_margin_Nm=float(r["leg_margin_Nm"]),
                                   gravity_x_at_Roll_Nm=0.,contact_wrench_F_around_world_origin_N=net,
                                   contact_wrench_M_around_world_origin_Nm=mm,source=PAIR_FEET.name+" / "+PAIR_FORCE.name))
            (q0,Q0),(q1,Q1)=sorted(need)
            slope=(Q1-Q0)/(q1-q0)
            assert slope>8 and (Q1-Q0)>2e-7
            for row in output[-2:]:
                row.update(required_K_Nm_rad=-slope,required_c_Nm=Q0-slope*q0,roll_tolerance_Nm=1e-7,
                           positive_K_entry="未通过，原同帧单足净扳手固定")
    return output


def jjfield(row,k):
    return json.loads(row[k])


def project_roll(rows):
    out=[]
    for r in rows:
        sig=1 if r["physical_leg"]=="L" else -1
        T=float(r["physical_Roll_net_Nm"])
        q=float(r["mirror_Roll_rad"])
        base_angle=float(r["local_Roll_axis_deg"])
        assert abs(math.radians(base_angle)*sig-q)<1e-13
        out.append(dict(direction=r["direction"],node=int(r["node"]),frame=r["frame_id"],force_key=r["force_key"],
            physical_side=r["physical_leg"],role=r["role"],s=float(r["path_parameter_s"]),
            actual_Roll_output_relative_to_I_deg=-base_angle,physical_Roll_output_into_S_Nm=T,
            physical_Roll_reaction_into_I_Nm=-T,mirrored_q_rad=q,conjugate_Q_R_Nm=-sig*T,
            Pitch_output_into_I_Nm=float(r["Pitch_net_actuator_output_Nm"]),
            Yaw_reaction_into_CPE_Nm=float(r["Yaw_reaction_on_CPE_Nm"]),N_foot=float(r["normal_Fz_N"]),
            leg_margin_Nm=float(r["leg_margin_Nm"]),legs_Nm=r["all_eight_leg_torque_Nm"],
            CoP_to_edge_mm=r["local_CoP_edge_mm"],pressure_peak_kPa=r["global_pressure_peak_kPa"],
            friction_facet_fraction=r["global_friction_facet"],E_force_world_N=r["E_force_on_CPE_world_N"],
            E_moment_world_Nm=r["E_moment_on_CPE_about_E_world_Nm"],data_version=r["version"]))
    return out


def main():
    pins=pin()
    rows=project_roll(cc(DEMAND))
    assert len(rows)==len({(r["direction"],r["node"],r["physical_side"]) for r in rows})==260
    write_csv("C_260条物理足侧主动Roll轴端需求.csv",rows)
    a=compute_alternates()
    write_csv("A_原064与归档右母替代对_解析复算.csv",a)
    write_csv("A_三份独立额度调用账.csv",[
        dict(package="替代姿态第1组",attempts=0,hard_cap=4,status="未开包",reason="R_mother 单调性矛盾"),
        dict(package="替代姿态第2组",attempts=0,hard_cap=4,status="未开包",reason="其余较早证据使用未修正足板或不同路径层，未确认第二组同版完整证据"),
        dict(package="独立复核",attempts=0,hard_cap=4,status="未开包",reason="仅用归档独立数据和刚体移点进行代数复核")])
    extrema={}
    fields=("physical_Roll_output_into_S_Nm","actual_Roll_output_relative_to_I_deg","conjugate_Q_R_Nm")
    for field in fields:
        extrema[field]=[op(rows,key=lambda r:r[field]) for op in (min,max)]
    N=sum(1 for r in rows if r["node"]==64)
    assert N==4
    j=jj(OUT/"C_CubeMars原厂网页温升数据.json")
    thermal=[]
    for c in j["curves"]:
        z=c["points"]; tag=c["condition"]
        thermal.append(dict(torque_Nm=tag["torque"],speed_rpm=tag["speed"],bus_current_A=tag["current"],
                            samples=len(z),end_min=z[-1][0],initial_degC=z[0][1],final_degC=z[-1][1],maximum_degC=max(y for x,y in z)))
    with (OUT/"验收总账与指纹.json").open("w",encoding="utf-8") as f:
        print(json.dumps(dict(input_sha256=pins,manufacturer_pdf_sha256=sha(MANUAL),
            observations=260,extrema=extrema,CubeMars_motion_thermal=thermal,new_calls={"A1":0,"A2":0,"independent":0,"B":0,"C":0},
            per_group_cap=[4,4,4],new_poses=0,new_entity_designs=0,previous_cumulative=11931,new_cumulative=11931,
            frozen_interval_certificates=1,robot_promotions=0,priority_for_next_evidence="C，资料及供电/热取证",formal_backup_route=None),
            ensure_ascii=False,indent=2), file=f)
    print("260 feet, eight archived endpoint rows, zero new solves or poses.")


if __name__=="__main__":
    main()

