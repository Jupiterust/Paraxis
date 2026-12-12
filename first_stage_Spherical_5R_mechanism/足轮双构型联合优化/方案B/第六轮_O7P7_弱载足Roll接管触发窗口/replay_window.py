"""Read-only replay of the 82 signed archived poses and saved load coefficients."""
from pathlib import Path
from unittest.mock import patch
import csv
import hashlib
import json
import re
import sys
from collections import defaultdict
from contextlib import ExitStack

import numpy as np
import scipy.optimize

OUT = Path(__file__).resolve().parent
BASE = OUT.parent
TASKS = BASE / "第六轮_任务书待联合审核"
STEM = "Paraxis_O7P7弱载足Roll接管触发窗口与双向复位必要条件"
TASK = TASKS / (STEM+"_正式执行任务书_v1.0_待三方签批.md")
PROPOSAL = TASKS / (STEM+"_研究提案_v1.0_待联合审核.md")
TAIL = BASE / "第六轮_O7P7水平A板_起步与触地零载典型区间连续配载验证"
LAST = BASE / "第六轮_O7P7_Roll三工况与触地零载转换"
EXACT = BASE / "第六轮_O7P7共同E0与左母中点_严格配载重建及纠偏目标一致性"
CERT = BASE / "第六轮_O7P7左母起步首分段_全约束区间验证_CD补证"
COEFF = TAIL / "BC_连续纠偏系数及端点原始格力.npz"
SAMPLES = TAIL / "D_曲线有限采样矩阵.csv"
DETAILS = TAIL / "D_候选曲线逐点检查.json"
ORIGIN = BASE / "第六轮_O7P7水平A板_双足法向分载反求" / "逐材料格坐标有效面积及三向力.npz"
CI = BASE / "第六轮_O7P7水平A板_全段解析分载与双侧卸载接续" / "C_063重配原始格力.npz"
PARAMS = EXACT / "冻结参数与实际材料映射.json"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def dump(name, x):
    with (OUT/name).open("w",encoding="utf-8") as f:
        print(json.dumps(x,indent=2,ensure_ascii=False),file=f)


def tab(name, rows):
    with (OUT/name).open("w",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def pin():
    assert TASK.stat().st_size == 8360
    assert sha(TASK)=="ce39d819f782bbac237f340c427379fd1fe1f211d11cac2728d80d6af8e78189"
    assert PROPOSAL.stat().st_size == 6636
    assert sha(PROPOSAL)=="37583aeb2ca4ba4f7803db45befff2f11000529670fffc5d2c60c2e75c513258"
    refs=[(TASKS/x).resolve() for x in re.findall(r"\[[^\]]+\]\(([^)]+)\)",TASK.read_text(encoding="utf-8-sig"))]
    assert len(refs)==6 and all(p.is_file() for p in refs)
    pins=[TASK,PROPOSAL,*refs]
    for folder,names in ((TAIL,[COEFF.name,SAMPLES.name,DETAILS.name,"frozen.py","curve.py","diagnose.py","求解调用.jsonl","求解返回.jsonl"]),
                         (LAST,["B_三工况逐侧需求.csv","B_三工况需求与单值力律.md","C_正向离地与逆向落足事件及能量账.md","验收总账与指纹.json"])):
        m=folder/"专项交付_SHA256.json"
        old=read(m)
        for n in names:
            p=folder/n
            assert sha(p)==old[n],p
            pins.append(p)
        pins.append(m)
    prior=read(LAST/"验收总账与指纹.json")["frozen_sources_sha256"]
    for p in (PARAMS,ORIGIN,CERT/"补证验收与双账.json"):
        assert sha(p)==prior[str(p)],p
        pins.append(p)
    assert sha(CI)==read(CI.parent/"专项交付_SHA256.json")[CI.name]
    pins.append(CI)
    return {str(p):sha(p) for p in pins}


def stop_optimization(*args,**kwargs):
    raise AssertionError("Optimization is outside this archived replay.")


def compact(x):
    return json.dumps(np.asarray(x).tolist(),separators=(",",":"))


def sample(F,Q,study,coeff,entry,old,b,k,endpoint_force):
    direction=entry["side"]; t=float(entry["t"])
    weak=int(direction=="L"); strong=1-weak
    weak_side="LR"[weak]; strong_side="LR"[strong]
    sigma=1-2*weak
    s=F.system(study,63,direction,t)
    rhs,_,_=Q.rhs(study,s)
    forces,_=Q.evaluate_coeff(rhs,coeff,t)
    if endpoint_force is not None:
        assert np.array_equal(forces,endpoint_force)
    n=s["ids"]//720
    totals=np.asarray([forces[n==j].sum(axis=0) for j in range(2)])
    assert np.max(abs(totals-np.array(old["per_foot_force_N"])))<1e-10
    assert abs(float(entry["computed_fz_unloading_N"])-totals[weak,2])<1e-10
    if t==1.:
        assert np.max(abs(forces[n==weak]))==0.0
    checked=Q.checks(s,forces)
    assert checked["point_numerically_passes"]
    for field in ("E_force_on_CPE_N","E_moment_on_CPE_Nm","leg_Nm","yaw_reaction_CPE_Nm"):
        assert np.max(abs(np.asarray(checked[field])-np.asarray(old[field])))<1e-9,(direction,t,field)
    st=s["st"]
    q=np.asarray(s["spring_q_rad"])
    phys=np.asarray(st["angles"])
    assert np.max(abs(q-phys[:,0]*[1,-1]))<1e-13
    assert np.max(abs(st["orientation"][:,:,2]-[0.,0.,1.]))<1e-12
    points=np.array([r[3] for r in s["mat"]["points"]])
    axis=st["axes"][:,0]; pivot=st["base"][:,0]
    qr=[]
    for j in range(2):
        # Foot-side frozen gravity has zero Roll moment: the sole frame is level
        # and each distal component listed in PARAMS has its CG on the axis y.
        moment=np.cross(points[n==j]-pivot[j],forces[n==j]).sum(axis=0)
        qr.append(float((1-2*j)*(axis[j]@moment)))
    qr=np.array(qr)
    assert np.max(abs(qr-(-b+k*q)))<1e-7
    assert np.max(abs(qr-(-s["spring_Roll_Nm"]+old["roll_error_Nm"])))<1e-10
    g=np.asarray(st["pressure_lowest_m"])*1000.
    assert np.max(abs(g-np.array(old["sole_gap_mm"])))<1e-10
    key=f"063_{direction}"
    v=dict(direction=direction,t=t,position_id=s["key"],weak_leg=weak_side,strong_leg=strong_side,
           version="左母末段受控姿态／严格右镜像，归档纠偏格力 v1.0",
           archived_case_key=key, archived_force_key=(f"063_{direction}_CI" if t==0 else
               f"064_{direction}_A_replay" if t==1 else key+"_times/anchors/targets/router replay"),
           g_weak_mm=float(g[weak]),F_weak_world_N=compact(totals[weak]),N_weak_N=float(totals[weak,2]),
           N_strong_N=float(totals[strong,2]),F_strong_world_N=compact(totals[strong]),
           r_weak_rad=float(phys[weak,0]),q_weak_rad=float(q[weak]),q_strong_rad=float(q[strong]),
           pitch_weak_model_rad=float(phys[weak,1]),roll_world_axis_weak=compact(axis[weak]),
           roll_world_pivot_weak_m=compact(pivot[weak]),roll_world_pivot_strong_m=compact(pivot[strong]),
           I_origin_pitch_pivot_weak_m=compact(st["base"][weak,1]),Q_weak_required_Nm=float(qr[weak]),
           Q_strong_required_Nm=float(qr[strong]),Q_weak_old_Nm=float(-b+k*q[weak]),
           T_S_weak_Nm=float(-sigma*qr[weak]),T_I_weak_Nm=float(sigma*qr[weak]),
           weak_contact_cell_abs_xyz_max_N=compact(np.max(abs(forces[n==weak]),axis=0)),
           E_weak_force_on_CPE_world_N=compact(old["E_force_on_CPE_N"][weak]),
           E_weak_moment_about_E_on_CPE_world_Nm=compact(old["E_moment_on_CPE_Nm"][weak]),
           E_weak_ref_world_m=compact(st["E"][weak]),
           contact_input_interface="地面对足板S的合力，未定义接管输入取力端",
           angular_input_interface="I 相对 S 绕 Roll 局部+X；S平置，老路径由机构改变I",
           displacement_interface="Pitch轴点为I参考原点；CPE→I输出角减去安装零位后为−p；无接管行程证据",
           gap_source="原采样矩阵／归档平齐材料几何复核",
           angle_source="冻结几何函数在同一归档位置回放；未增加姿态",
           force_source=COEFF.name, wrench_source=DETAILS.name,
           solver_calls=0)
    return v


def summary(rows):
    results={}
    for side in "LR":
        rs=[r for r in rows if r["direction"]==side]
        a,z,e=rs[0],rs[-2],rs[-1]
        Qweak=[r["Q_weak_required_Nm"] for r in rs[:-1]]
        force=np.array([r["N_weak_N"] for r in rs])
        angle=np.array([r["q_weak_rad"] for r in rs])
        assert len(rs)==41 and np.all(np.diff(force)<0) and np.all(np.diff(angle)<0)
        p=np.array([r["pitch_weak_model_rad"] for r in rs])
        I=np.array([json.loads(r["I_origin_pitch_pivot_weak_m"]) for r in rs])
        results[side]=dict(first=a,last_positive=z,endpoint=e,positive_samples=len(rs)-1,
            Q_weak_positive_min_Nm=min(Qweak),Q_weak_positive_max_Nm=max(Qweak),
            q_weak_range_rad=[float(angle.min()),float(angle.max())],
            q_last_positive_to_zero_rad=e["q_weak_rad"]-z["q_weak_rad"],
            q_total_delta_rad=float(angle[-1]-angle[0]),
            q_smallest_adjacent_delta_rad=float(min(abs(np.diff(angle)))),
            N_smallest_adjacent_delta_N=float(min(abs(np.diff(force)))),
            pitch_total_delta_rad=float(p[-1]-p[0]),pitch_range_rad=[float(p.min()),float(p.max())],
            I_origin_delta_mm=((I[-1]-I[0])*1000.).tolist(),
            I_last_two_delta_mm=((I[-1]-I[-2])*1000.).tolist())
    return results


def main():
    pins=pin()
    # Attach fail-fast guards before importing the historical replay modules.
    for method in ("linprog","minimize","least_squares","root","root_scalar","differential_evolution","milp",
                   "fsolve","brentq","bisect","minimize_scalar"):
        setattr(scipy.optimize,method,stop_optimization)
    sys.dont_write_bytecode=True
    sys.path.insert(0,str(TAIL))
    import frozen as F
    import curve as Q
    Q.solve=stop_optimization
    # Original setup initializes an unrelated historical C2 remote profile
    # with a scalar root search. The contact replay runs in local_CPE mode,
    # where that profile is unused in the load/Jacobian equations.
    archived_model=F.old.u.c.d
    unused_reference=archived_model.m.foot.Elastic(0.,0.,0.,0.)
    with patch.object(archived_model,"setup",return_value=((unused_reference,unused_reference),np.zeros(2))):
        state=F.source.C.study_from_source()
    par=read(PARAMS); b,k=par["bp"],par["kp"]
    assert all(a["offset_mm"][1]==par["foot_cg"][1]==0. for a in par["spec"]["parts"] if a["host"]=="sole")
    full={(x["side"],float(x["t"])):x for x in read(DETAILS) if x["i"]==63}
    entries=sorted((r for r in table(SAMPLES) if r["i"]=="63"),key=lambda x:(x["side"],float(x["t"])))
    assert len(entries)==len(full)==82 and all(r["point_numerically_passes"]=="True" for r in entries)
    result=[]
    with ExitStack() as st:
        st.enter_context(F.old.n.free_roll_model())
        data,first,last=(st.enter_context(np.load(p,allow_pickle=False)) for p in (COEFF,CI,ORIGIN))
        for r in entries:
            side=r["side"]; t=float(r["t"]); key=f"063_{side}"
            c=tuple(data[key+"_"+v] for v in ("times","anchors","targets","router"))
            end=first[key+"_CI_force_world_N"] if t==0 else (
                last[f"064_{side}_A_replay_force_world_N"] if t==1 else None)
            result.append(sample(F,Q,state,c,r,full[side,t],b,k,end))
    ends=summary(result)
    left,right=[sorted((r for r in result if r["direction"]==s),key=lambda r:r["t"]) for s in "LR"]
    mir={}
    for trait in ("N_weak_N","N_strong_N","q_weak_rad","Q_weak_required_Nm","pitch_weak_model_rad"):
        mir[trait]=max(abs(a[trait]-b[trait]) for a,b in zip(left,right))
    assert max(mir.values())<1e-10
    assert read(CERT/"补证验收与双账.json")["cumulative_optimization"]==11931
    tab("A_双侧82个归档位置与输入端.csv",result)
    dump("A_样窗端点与输入指纹.json",dict(input_sha256=pins, archived_positions=82, windows=ends,
             mirror_max_abs=mir,calls={"A":0,"B":0,"C":0},new_poses=0,new_CAD=0,previous_budget=11931,
             full_archived_interval_certificates=1,robot_promotions=0,mechanical_timing_recommendations=0))
    print("82 archived positions replayed. No new positions, optimization or designs.")


if __name__=="__main__":
    main()



