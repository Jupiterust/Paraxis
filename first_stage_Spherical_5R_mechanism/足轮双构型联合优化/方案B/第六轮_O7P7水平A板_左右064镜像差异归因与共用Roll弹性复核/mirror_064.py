"""O7P7 archived mirror attribution and authorized fixed-pose pair diagnostic."""
import csv
import hashlib
import json
import os
import sys
from collections import Counter
from datetime import datetime
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
from scipy import sparse
from scipy.optimize import linprog

OUT=Path(__file__).resolve().parent
BASE=OUT.parent
R=BASE/"第六轮_O7P7水平A板_主动Pitch被动Roll与轻量化AA2"
H3=BASE/"第六轮_O7P7水平足板_第三阶段足踝力矩需求与被动可行性"
P2=BASE/"第六轮_O7P7水平足板_第二阶段配载诊断"
JM=BASE/"第六轮_O7P7-AA2工程裕量与实体交接"
AA=BASE/"第六轮_O7P7原布置AA2双侧连续接续"
TASKS=BASE/"第六轮_任务书待联合审核"
TASK=TASKS/"Paraxis_O7P7水平A板左右064镜像差异归因与共用Roll弹性复核_正式执行任务书_v1.0_待三方签批.md"
sys.path.insert(0,str(R))
import roll_gate as gate
prior,hp,u,n,jm=gate.prior,gate.hp,gate.u,gate.n,gate.prior.jm
ORIGIN=np.zeros(3)
S=np.diag([1.,-1.,1.])
P=-S
LOCAL=np.diag([-1.,1.,-1.])
BODY=np.asarray(u.MIRROR)
MOT=np.array([5,4,7,6,1,0,3,2])
KEYS=gate.KEYS
TOL=1e-7
START=11696
LIMIT={"对侧":8,"联立":16,"独立":8}

read=gate.read
sha=gate.sha
norm=gate.norm

def now():
    return datetime.now().astimezone().isoformat(timespec="milliseconds")

def save(name,obj):
    (OUT/name).write_text(json.dumps(norm(obj),ensure_ascii=False,indent=2)+"\n",encoding="utf-8")

def tab(name,rows):
    data=norm(rows)
    with (OUT/name).open("w",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]))
        w.writeheader()
        for row in data:
            w.writerow({k:json.dumps(v,ensure_ascii=False) if isinstance(v,(list,dict)) else v for k,v in row.items()})

def jslog(file,record):
    with (OUT/file).open("a",encoding="utf-8") as f:
        f.write(json.dumps(norm(record),ensure_ascii=False)+"\n")
        f.flush()
        os.fsync(f.fileno())

def journals(file):
    p=OUT/file
    return [json.loads(s) for s in p.read_text(encoding="utf-8").splitlines()] if p.is_file() else []

def dmax(x):
    return float(np.max(abs(np.asarray(x))))

def refl(points):
    return ORIGIN+(np.asarray(points)-ORIGIN)@S

def footswap(v):
    return np.asarray(v)[::-1]

def canonical(q):
    return np.asarray(q)*np.array([[1.,1.,1.],[-1.,1.,-1.]])

def axis_reflect(lhs):
    return footswap(lhs)@P * np.diag(LOCAL)[None,:,None]

def register():
    key=sha(TASK)
    assert key=="464b3297012741c77baa146d58ba58e9aa8493c0499f7ad69eadf8196c610d83"
    assert read(R/"专项验收与调用总账.json")["cumulative"]==START
    manifests=[R/"专项交付_SHA256.json",H3/"阶段交付_SHA256.json",P2/"阶段交付_SHA256.json",
                  JM/"结项文件_SHA256.json",AA/"结项文件_SHA256.json"]
    totals={}
    for p in manifests:
        registered=read(p)
        diff=[k for k,v in registered.items() if not (p.parent/k).is_file() or sha(p.parent/k)!=v]
        assert not diff,(p,diff)
        totals[str(p)]=len(registered)
    paths=[TASK,Path(__file__),*manifests,Path(gate.__file__),Path(prior.__file__),Path(hp.__file__),Path(jm.__file__),
           Path(jm.p.__file__),Path(u.__file__),hp.GEO,hp.HANDOFF,R/"三方联合结项归档记录.md",
           R/"B_自由Roll与共用弹性三帧筛查.json",R/"E_独立复配与解析下界.json",
           *[JM/f"B_{s}_全程定姿重配.json" for s in "LR"],*[JM/f"C_{s}_各权衡端点与主节点搜索.json" for s in "LR"],
           *[JM/f"D_C-{s}-balanced-2_路径与节点.json" for s in "LR"]]
    save("执行登记与输入指纹.json",dict(timestamp=now(),task_sha256=key,approval="项目负责人在当前对话明确确认三方签齐",
                task_version="v1.0",immutable_sources={str(p):sha(p) for p in paths},manifests_verified=totals,
                start=START,limits=LIMIT,original_frames=KEYS,S=S,reflection_point_world_m=ORIGIN,axial=P,
                body_and_local_roll_signs=dict(body=BODY,left_RPY=[1,1,1],right_RPY=[-1,1,-1]),motor_permutation_zero_based=MOT,
                eps_Nm=TOL,max_force_error_N=1e-5,max_net_moment_error_Nm=1e-6,
                max_primal_and_dual_solver_tolerance=1e-9,max_solver_time_s=16,
                planned_runs="2个对侧接触可行性；2个三帧精确联立；2个独立对偶单纯形固定参数复配；如精确未过再按包内额度求下界",
                source_provenance="按旧 AA2、工程 B/C/D、实体交接、A 板接触/重量和上一轮 Roll 归档顺序",
                rounding_historical_display_only_deg=1e-6))

def load():
    H,src=prior.load_source()
    cfg,bd=u.setup()
    spec=jm.e.spec()
    systems=[gate.candidate(prior.build(k,src,H,cfg,bd,spec)) for k in KEYS]
    return H,src,cfg,bd,spec,systems

def old_track():
    old=jm.prev()
    assert [old[s][64]["stage"] for s in "LR"]==["C33","C33"]
    B={s:read(JM/f"B_{s}_全程定姿重配.json")[64] for s in "LR"}
    C={}
    for s in "LR":
        seq=read(JM/f"C_{s}_各权衡端点与主节点搜索.json")["anchors"]["balanced"]
        C[s]=next(x["witness"] for x in seq if x["witness"]["zero"] and not x["witness"]["lift_m"])
    D={s:read(JM/f"D_C-{s}-balanced-2_路径与节点.json")["proof"]["rows"][64] for s in "LR"}
    return [({s:old[s][64] for s in "LR"},
              "01_原AA2齐平触地零载",AA,"{s}_archive_warp_33及65点独立重建.json",
              "左右路径分别生成，此层只有微小数值差异"),
             (B,"02_工程B固定姿态重配",JM,"B_{s}_全程定姿重配.json","对应侧冻结原姿态并重配接触"),
             (C,"03_工程C单侧局部优化锚点",JM,"C_{s}_各权衡端点与主节点搜索.json","左右分开优化；对侧反射只是种子"),
             (D,"04_工程D选定路径",JM,"D_C-{s}-balanced-2_路径与节点.json","左右分别选用 balanced-2，保持各自 C 地面锚点")]

def audit_stage_raw(raw,stage,directory,template,origin):
    L,R=raw["L"],raw["R"]; sl,sr=L["state"],R["state"]
    d=np.asarray(R["pose"])-np.asarray(L["pose"])*BODY
    moment=footswap(L["installed_total_moment_about_E_Nm"])@P
    force=footswap(L["installed_total_force_about_E_N"])@S
    xo=np.asarray(sl["centers_C_D_P_E_W_A_m"]);xr=np.asarray(sr["centers_C_D_P_E_W_A_m"])
    deltaRPY=np.asarray(sr["ankle_intrinsic_deg"])-footswap(sl["ankle_intrinsic_deg"])@LOCAL
    needed=np.asarray(R["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])-footswap(L["ideal_on_foot_axis_Roll_Pitch_Yaw_Nm"])@LOCAL
    grid=u.mirrored_grid(np.asarray(L["ground_grid_N"]))
    lfile=directory/template.format(s="L");rfile=directory/template.format(s="R")
    return dict(stage=stage,provenance=origin,source_L=str(lfile),source_R=str(rfile),SHA_L=sha(lfile),SHA_R=sha(rfile),
                pose_delta_R_minus_mirror_xyzrpyh_m_rad=d,
                body_translation_max_mm=1000*dmax(d[[0,1,5]]),body_rotation_max_rad=dmax(d[2:5]),
                E_max_mm=1000*dmax(xr[:,3]-refl(footswap(xo)[:,3])),
                C_D_P_W_A_max_mm=1000*dmax(xr[:,[0,1,2,4,5]]-refl(footswap(xo)[:,[0,1,2,4,5]])),
                feet_reference_error_mm=1000*dmax(np.asarray(sr["stance_reference_m"])-refl(footswap(sl["stance_reference_m"]))),
                CoM_delta_mm=1000*(np.asarray(sr["COM_m"])-refl(sl["COM_m"])),ankle_local_delta_RPY_deg=deltaRPY,
                Roll_mirror_required_loaded_R_minus_L_Nm=-needed[1,0],
                motor_angle_diff_deg=dmax(np.asarray(sr["motor_angles_deg"])-np.asarray(sl["motor_angles_deg"])[MOT]),
                E_total_force_error_N=dmax(np.asarray(R["installed_total_force_about_E_N"])-force),
                E_total_moment_error_Nm=dmax(np.asarray(R["installed_total_moment_about_E_Nm"])-moment),
                ankle_axes_error=dmax(np.asarray(sr["ankle_axes_world"])-axis_reflect(sl["ankle_axes_world"])),
                grid_force_delta_max_N=dmax(np.asarray(R["ground_grid_N"])-grid))

def decompose(LS,RS,FIXED):
    # Express both feet of R/064 back in the physical-L mother's handed chart.
    ls=[prior.check(z,z["x"]) for z in (LS,RS)]
    b=FIXED[0]["b_Nm"];k=FIXED[0]["k_Nm_per_rad"]
    rows=[]
    for j in (0,1):
        r=1-j
        apexL=LS["st"]["base"][j,0];apexR=refl(RS["st"]["base"][r,0])
        EL=LS["st"]["E"][j];ER=refl(RS["st"]["E"][r])
        UL=LS["st"]["axes"][j,0];UR=-(P@RS["st"]["axes"][r,0])
        FL=np.array([0.,0.,147.15 if j==0 else 0.])
        FR=FL.copy()
        cL=np.asarray(LS["hw"]["CoM_world_m"])
        cR=refl(RS["hw"]["CoM_world_m"])
        # Numerical center-of-pressure/force is also reconstructed from actual archived cells.
        xL,xR=ls[0]["CoP_world_m"][j],ls[1]["CoP_world_m"][r]
        if j==0:
            assert dmax(cL[:2]-np.asarray(xL)[:2])<1e-8
            assert dmax(cR[:2]-refl(xR)[:2])<1e-8
        else:
            assert xL is xR is None
        ML=np.cross(cL-EL,FL); MR=np.cross(cR-ER,FR)
        rL=EL-apexL;rR=ER-apexR
        vL=ML+np.cross(rL,FL);vR=MR+np.cross(rR,FR)
        # Use exact staged expansion with explicitly named interactions.
        dU=UR-UL;dM=MR-ML;dr=rR-rL;dF=FR-FL
        gravL=prior.zero_static(LS,j)["positive_retaining_needed_Nm"][0]
        gravR=-prior.zero_static(RS,r)["positive_retaining_needed_Nm"][0]
        pieces=dict(contact_moment_at_E_Nm=float(-UL@dM),
            E_to_roll_pivot_arm_Nm=float(-UL@np.cross(dr,FL)),
            contact_force_change_Nm=float(-UL@np.cross(rL,dF)),
            arm_and_force_interaction_Nm=float(-UL@np.cross(dr,dF)),
            axis_projection_on_old_wrench_Nm=float(-dU@vL),
            axis_and_wrench_interaction_Nm=float(-dU@(vR-vL)),
            roll_distal_gravity_Nm=gravR-gravL)
        delta_req=sum(pieces.values())
        tauL=ls[0]["tau_shared_Nm"][j*2];tauR=ls[1]["tau_shared_Nm"][r*2]
        assert abs(delta_req-(tauR-tauL))<1e-9
        qL=np.deg2rad(LS["st"]["angles"][j,0]*180/np.pi)*[1,-1][j]
        qR=RS["st"]["angles"][r,0]*[1,-1][r]
        springL=b-k*qL; springR=b-k*qR
        res=(springR-tauR)-(springL-tauL)
        roundbound=abs(k)*np.deg2rad(1e-6)+1e-9
        rows.append(dict(role="承载" if j==0 else "触地零载",physical_L_frame_leg="LR"[j],physical_R_frame_leg="LR"[r],
            qL_rad=qL,qR_rad=qR,qR_minus_qL_rad=qR-qL,demand_L_Nm=tauL,demand_R_Nm=tauR,
            spring_L_Nm=springL,spring_R_Nm=springR,signed_residual_L_Nm=springL-tauL,
            signed_residual_R_Nm=springR-tauR,preload_Nm=b,k_Nm_per_rad=k,angle_change_Nm=-k*(qR-qL),
            demand_delta_direct_Nm=tauR-tauL,expanded_demand_delta_Nm=delta_req,**pieces,
            signed_residual_delta_Nm=res,unexplained_demand_Nm=(tauR-tauL)-delta_req,
            unexplained_residual_Nm=res-(-k*(qR-qL)-delta_req),rounding_display_bound_Nm=roundbound,
            contact_force_L_R_into_foot_N=[FL,FR],contact_moments_at_E_same_reference_Nm=[ML,MR],
            E_to_pivot_L_R_m=[rL,rR],axis_L_and_pulled_back_R=[UL,UR],reference="世界Y=0反射，R/064拉回L/064图册；接触地面作用足，保持矩取反"))
    return rows


def expand_data(mat,se):
    return mat.reshape(2,720,3)

def stage_inputs(atom,key,phase):
    b=atom["frame"]; w=atom["cert"]
    if phase=="stage2":
        return np.asarray([y[5] for y in w["points"]])

def replay_original(systems):
    B=read(R/"B_自由Roll与共用弹性三帧筛查.json")
    E=read(R/"E_独立复配与解析下界.json")
    fixed=[gate.forced(s) for s in systems[1:]]
    q=np.concatenate([d["q_rad"] for d in fixed]);t=np.concatenate([d["tau_Nm"] for d in fixed])
    signs=np.array([1.,-1.,-1.,-1.])
    M=np.column_stack([np.ones(4),-q,-signs])
    x=np.linalg.solve(M[[0,1,3]],t[[0,1,3]])
    d=x[0]-x[1]*q-t
    assert max(abs(d))<=x[-1]+1e-10
    look=E["forced_lower_and_dual"]
    weights=np.asarray(look["dual_multipliers"])
    m=np.column_stack([np.ones(4),-q])
    D=np.column_stack([np.r_[m,-m],-np.ones(8)])
    assert dmax(weights@D-[0,0,1])<1e-10 and max(weights)<=0
    lower=weights@np.r_[t,-t]
    assert abs(x[2]-lower)<1e-10
    lines=[]
    p=B["minimax"]
    for s in systems:
        a0=p["witnesses"][s["key"]]
        z=prior.check(s,np.asarray(a0["contacts"]))
        alpha=np.asarray(s["st"]["angles"])[:,0]*gate.S
        delta=p["preload_Nm"]-p["stiffness_Nm_per_rad"]*alpha-z["tau_shared_Nm"][gate.ROLL]
        lines.append(dict(frame_id=s["key"],model_residuals=z["residuals"],signed_required_Roll_Nm=z["tau_shared_Nm"][gate.ROLL],
                         signed_law_minus_required_Nm=delta,max_gap_Nm=dmax(delta),min_leg_margin_Nm=z["leg_margin_Nm"]))
    upper=max(l["max_gap_Nm"] for l in lines)
    assert abs(upper-lower)<1e-10 and abs(lower-0.000163636831408917)<1e-10
    assert B["with_frozen_tolerance"]["status"]==2
    save("A_原三帧配载及缺矩上下界回放.json",dict(fixed=fixed,witness=lines,
         lower_bound_Nm=lower,upper_bound_Nm=upper,roundoff_planar_scalar_Nm=upper-lower,
         direct_params_b_k_slack=x,within_roll_tolerance=False,tol_Nm=TOL,solver_calls=0))
    return fixed

def handoff_check(raw,H):
    # Confirm separable layer changes: state/pose transport, same E wrench, no optimization in export.
    out=[]
    for side in "LR":
        a=raw[side]; d=H["paths"][side]["selected"][64]
        assert a["path_id"]==d["path_id"] and d["global_sample"]==64 and d["support"]==side
        values=[]
        for j,k in enumerate("LR"):
            w=next(w for w in d["interface"] if w["side"]==k)
            f=w["foot_and_installation_on_upstream_E"]
            values.append(dict(physical_leg=k,E_world_m=w["point_E_world_m"],
                              E_point_error_mm=1e3*dmax(np.asarray(w["point_E_world_m"])-a["state"]["centers_C_D_P_E_W_A_m"][j][3]),
                              E_force_error_N=dmax(np.asarray(f["F_world_N"])-a["installed_total_force_about_E_N"][j]),
                              E_moment_error_Nm=dmax(np.asarray(f["M_E_world_Nm"])-a["installed_total_moment_about_E_Nm"][j]),
                              shifted_moment_error_Nm=dmax(np.asarray(w["E_wrench_transported_to_pivots_Nm"])-(
                                np.array(f["M_E_world_Nm"])+np.cross(np.asarray(w["point_E_world_m"])-w["hinge_axis_origin_world_m"],f["F_world_N"])))))
        assert not dmax(np.asarray(d["body_pose_original_m_rad"])-a["pose"])
        assert all(max(v["E_point_error_mm"],v["E_force_error_N"],v["E_moment_error_Nm"],v["shifted_moment_error_Nm"])<1e-9 for v in values)
        out.append(dict(frame_id=d["frame_id"],side=side,values=values,
                      branch="旋转、轴线、扳手和帧索引按同侧继承"))
    return out

def phase2_check(systems,src,H,last_track):
    LS,RS=systems[1:]
    result=[]
    for group in ("original","slot_only","slot_mass"):
        ob=[src[k]["arc"]["groups"][group] for k in KEYS[1:]]
        v=[src[k]["arc"] for k in KEYS[1:]]
        df=-ob[1]["ankle_signed_Nm"][1][0]-ob[0]["ankle_signed_Nm"][0][0]
        pos=np.asarray(ob[1]["CoM_m"])-refl(ob[0]["CoM_m"])
        grid=[np.asarray([p[5] for p in x["points"]]) for x in ob]
        match=u.mirrored_grid(grid[0]); err=dmax(grid[1]-match)
        c1=np.asarray(ob[0]["CoP_world_m"][0]); c2=np.asarray(ob[1]["CoP_world_m"][1])
        result.append(dict(group=group,left_frame_id=v[0]["frame_id"],right_frame_id=v[1]["frame_id"],
                           mirror_roll_required_difference_Nm=df,total_CoM_R_minus_mirror_L_mm=1000*pos,
                           CoP_R_minus_mirror_L_mm=1000*(c2-refl(c1)),max_grid_force_R_minus_mirror_L_N=err,
                           fixed_case_math="负载支承给定、另一侧逐格零，压力方案可变而净扳手固定",
                           F_at_E_max_error_N=dmax(np.asarray(ob[1]["E_force_on_CPE_N"])-footswap(ob[0]["E_force_on_CPE_N"])@S),
                           M_at_E_max_error_Nm=dmax(np.asarray(ob[1]["E_moment_on_CPE_Nm"])-footswap(ob[0]["E_moment_on_CPE_Nm"])@P)))
    # Reflect original contact-cell centers and correctly identify partially retained areas.
    a0,areas=hp.CELLDATA["HPT_slot32"];x=a0.reshape(36,20,3);am=areas.reshape(36,20)
    area_delta=dmax(am-am[:,::-1])
    cen_err=dmax(x-x[:,::-1]@S)
    assert max(area_delta,cen_err)<1e-12
    e=[i["CoM_world_m"] for i in (LS["hw"],RS["hw"])]
    assert abs(sum(areas)*1e6-17360)<1e-8
    return result,dict(area_each_mm2=sum(areas)*1e6,cut_cell_count=int(np.count_nonzero(areas<hp.AREA0-1.e-12)),
          material_reflect_center_error_mm=1e3*cen_err,material_reflect_area_error_mm2=area_delta*1e6,
       foot_print_R_minus_L_reflection_mm=1e3*dmax(RS["st"]["stance"]-refl(footswap(LS["st"]["stance"]))),
       CoM_R_minus_reflection_L_mm=1e3*(e[1]-refl(e[0])))

def verify_mapping(s,reflected):
    m=reflected
    q=np.asarray(s["st"]["angles"])
    axes=s["st"]["axes"]
    rigid=jm.rigid(s["st"])
    mirrored=jm.rigid(m["st"])
    data={}
    max_axes=dmax(m["st"]["axes"]-axis_reflect(axes))
    max_angles=dmax(np.rad2deg(m["st"]["angles"]-footswap(q)@LOCAL))
    mx=0; rr=0
    for i,side in enumerate("LR"):
        L=rigid["RL"[i]];R=mirrored[side]
        for k in ("C","D","P","E","W","A"):
            mx=max(mx,dmax(R["joints_world_m"][k]-refl(L["joints_world_m"][k])))
        for k in ("footplate","CPE","OC","OD","DP","Roll_Pitch_carrier"):
            R0=L[k]["R_world_from_local"];R1=R[k]["R_world_from_local"]
            rr=max(rr,dmax(R1-S@R0@S))
    assert dmax(S@S-np.eye(3))==0 and dmax(P@P-np.eye(3))==0
    testF=np.array([2.4,-1.0,3.]); testM=np.array([.4,.21,-.72])
    testR=np.array([.2,-.5,.1]); dp=np.array([.2,.03,-.033]);dw=np.array([.001,-.002,-.08])
    original=(testM+np.cross(testR,testF))
    shifted=P@testM+np.cross(S@testR,S@testF)
    shift_error=dmax(shifted-P@original)
    vp_error=abs((testF@dp+original@dw)-((S@testF)@(S@dp)+shifted@(P@dw)))
    assert shift_error<1e-10 and vp_error<1e-10
    return dict(q_local_error_deg=max_angles,axes_world_error=max_axes,
           geometry_max_mm=1000*mx,rigid_max_reflect_error=rr,
           motor_angle_error_deg=dmax(m["st"]["motor_deg"]-s["st"]["motor_deg"][MOT]),
           CoM_max_mm=1000*dmax(m["hw"]["CoM_world_m"]-refl(s["hw"]["CoM_world_m"])),
           reflection_roundtrip_error=0.0,shift_error_Nm=shift_error,virtual_work_error=vp_error)

def first_gate(H,src,systems):
    old=old_track()
    table=[audit_stage_raw(*a) for a in old]
    assert table[0]["body_translation_max_mm"]<1e-5
    assert table[1]["body_translation_max_mm"]==table[0]["body_translation_max_mm"]
    assert table[2]["body_translation_max_mm"]>1e-3
    assert table[3]["body_translation_max_mm"]==table[2]["body_translation_max_mm"]
    tab("A_原双路径逐层镜像差异.csv",table)
    handoff=handoff_check(old[-1][0],H)
    copy,mass=phase2_check(systems,src,H,old[-1][0])
    assert abs(copy[0]["mirror_roll_required_difference_Nm"]-table[3]["Roll_mirror_required_loaded_R_minus_L_Nm"])<1e-8
    assert abs(copy[0]["mirror_roll_required_difference_Nm"]-copy[1]["mirror_roll_required_difference_Nm"])<1e-8
    tab("A_质量及接触重建差异.csv",copy)
    save("A_交接与板材镜像核验.json",dict(transfer=handoff,materials=mass,preceding_stage=table))
    fixed=replay_original(systems)
    attribution=decompose(*systems[1:],fixed)
    tab("A_有符号Roll缺矩逐项归因.csv",attribution)
    assert not journals("求解调用账.jsonl")
    save("A_书面停点与条件启动.json",dict(gate1_calls=0,status="关口一通过；原始组缺矩复现",
        first_material_difference="工程裕量 C 包独立局部锚点；该层开始出现足以改变共同 Roll 方程的位姿差异",
        model_conflict=False,critical_missing_sources=False,remaining_question="同一母帧镜像后，真实对侧分支、质量及独立接触复配能否在冻结条件下同时通过",
        activate_gate2=True,reason="已测的是分别优化的原端点；仅镜像旧逐格力不能验证真实对侧模型的平衡和净 Pitch 容量",
        timestamp=now(),gate2_budgets=LIMIT))
    return fixed



def solve(pack,group,side,label,p,method="highs-ipm",retried=False):
    starts=journals("求解调用账.jsonl")
    count=sum(x["package"]==pack for x in starts)
    assert count<LIMIT[pack] and len(starts)<32 and START+len(starts)<24000
    g=read(OUT/"A_书面停点与条件启动.json")
    assert g["activate_gate2"]
    rec=dict(id=len(starts)+1,package=pack,package_call=count+1,group=group,physical_leg=side,
             label=label,method=method,input_sha256=DERIVED_PIN.get(group),retry=retried,time=now())
    jslog("求解调用账.jsonl",rec)
    status="exception"
    try:
        r=linprog(p["obj"],A_eq=p["eq"],b_eq=p["b"],A_ub=p["ub"],b_ub=p["u"],bounds=p["bounds"],
                  method=method,options=dict(time_limit=16,primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9))
        status=int(r.status)
    finally:
        jslog("求解返回账.jsonl",dict(rec,end=now(),status=status))
    if r.status not in (0,2) and not retried:
        return solve(pack,group,side,label+"/retry",p,"highs-ds" if method=="highs-ipm" else "highs-ipm",True)
    return r

DERIVED_PIN={}
STAND="E0"
def derive(mother,original,src,cfg,bd,spec):
    src_frame=src[mother["key"]]["frame"]
    spec_id=mother["key"]+"/strict_reflect"
    side="R" if src_frame["side"]=="L" else "L"
    body=BODY*np.asarray(src_frame["pose"])
    proto=dict(src_frame,pose=body,side=side,index=64,foot_load_N=np.asarray(src_frame["foot_load_N"])[::-1]@S)
    source=JM/f"D_C-{src_frame['side']}-balanced-2_路径与节点.json"
    meta=dict(new_frame_id=spec_id,group=src_frame["side"]+"_mother",mother_frame_id=mother["key"],mother_source_path=str(source),
              mother_source_sha256=sha(source),mother_pose_sha256=hashlib.sha256(json.dumps(norm(src_frame["pose"]),separators=(",",":")).encode()).hexdigest(),
              target_support_leg=side,body_pose_m_rad=body,reflection_origin_m=ORIGIN,S=S,axial_detS_S=P,
              theta_target="same branch, independently reconstructed in the opposite-side model",
              contact_force_prediction="母帧镜像逐格，仅用于预测；独立 LP 另存")
    st=u.state(cfg,bd,side,body,0.)
    front=u.geom(st,side,0.)
    if front:
        meta.update(block=front)
        return meta,None
    exacttheta=np.asarray(st["theta_deg"])
    if dmax(exacttheta-90.)>10+TOL:
        meta.update(block="theta",theta_deg=exacttheta)
        return meta,None
    assert np.allclose(st["pressure_lowest_m"],0.,atol=1e-7) and min(np.ravel(st["wheel_gaps"]))>u.VOLUMES["position_m"]
    mat,ids,hw,law,st1,desired=hp.pressure_model(st,proto,"slot_mass",bd,spec)
    d0=np.asarray([x[5] for x in src[mother["key"]]["cert"]["points"]])
    trial=u.mirrored_grid(d0)
    assert dmax(u.mirrored_grid(trial)-d0)<1e-10
    sys=dict(key=spec_id,st=st,mat=mat,ids=ids,hw=hw,x=np.r_[trial[ids].ravel(),hp.CAP],
       a=-mat["q"][prior.INDEX]*prior.SIGNS,T=-mat["qF"][prior.INDEX]*prior.SIGNS[:,None])
    sys=gate.candidate(sys)
    mapping=verify_mapping(mother,sys)
    assert mapping["motor_angle_error_deg"]<1e-6 and mapping["q_local_error_deg"]<1e-6
    assert mapping["rigid_max_reflect_error"]<1e-8 and mapping["axes_world_error"]<1e-8 and mapping["geometry_max_mm"]<1e-6
    assert mapping["CoM_max_mm"]<1e-6
    massdiff=0.
    # Existing measured/calibrated masses are carried into the actual right-side model.
    # For host-level added parts compare same part after physical side swap.
    older=mother["hw"]["parts"]
    fresh=sys["hw"]["parts"]
    for a,b in zip(older,fresh):
        assert a["part"]==b["part"] and a["used_kg_per_side"]==b["used_kg_per_side"] and a["mass_host_index"]==b["mass_host_index"]
        massdiff=max(massdiff,dmax(np.asarray(b["world_CG_m"])-refl(footswap(a["world_CG_m"]))))
    mass_map={p["part"]:p for p in st["mass_definition"]["parts"]}
    base_diff=0.;weights_diff=0.
    for p in mother["st"]["mass_definition"]["parts"]:
        name=p["part"]
        twin=("R"+name[1:] if name.startswith("L_") else "L"+name[1:] if name.startswith("R_") else name)
        if twin not in mass_map:
            continue
        v=mass_map[twin]
        weights_diff=max(weights_diff,abs(v["mass_kg"]-p["mass_kg"]))
        base_diff=max(base_diff,dmax(np.asarray(v["CoM_world_m"])-refl(p["CoM_world_m"])))
    old=prior.check(mother,mother["x"])
    derived=prior.check(sys,sys["x"])
    out=dict(expected_target_support_Fz_N=desired,predicted_grid_residuals=derived["residuals"],
             foot_floor_mm=1000*st["pressure_lowest_m"],wheel_gap_mm=1000*st["wheel_gaps"],
             stance_error_world_m=dmax(st["stance"]-refl(footswap(mother["st"]["stance"]))),
             closed_chain_mm=1000*st["closure_m"],theta_deg=exacttheta,max_active_deg=dmax(st["motor_deg"]),
             transfer_consistency=mapping,roll_prediction_error_Nm=dmax(footswap(old["tau_shared_Nm"][gate.ROLL])-derived["tau_shared_Nm"][gate.ROLL]),
             E_F_predict_N=dmax(np.asarray(derived["E_force_on_CPE_N"])-footswap(old["E_force_on_CPE_N"])@S),
             E_M_predict_Nm=dmax(np.asarray(derived["E_moment_on_CPE_Nm"])-footswap(old["E_moment_on_CPE_Nm"])@P),
             output_leg_torque_diff_Nm=dmax(derived["legs_Nm"]-old["legs_Nm"][MOT]),
             installed_item_centroid_mirror_error_mm=1000*massdiff,baseline_item_centroid_mirror_error_mm=1000*base_diff,
             baseline_mass_change_kg=weights_diff,shaft_or_source_CAD_asym="数学源保留所有输入；实际两侧硬件装配、公差和F1板外仍待实证")
    assert max(out["E_F_predict_N"],out["E_M_predict_Nm"],out["output_leg_torque_diff_Nm"])<1e-7
    meta.update(out)
    return meta,sys

def physical_audit(s,x):
    # Individual certified witness audited against requirements independent of torque-map epigraph.
    z=prior.check(s,x)
    p=hp.direct(s["st"],s["mat"],s["ids"],x,s["hw"],"slot_mass",True)
    check=p["checks"]
    assert check["force_global_error_N"]<=1e-5 and check["moment_global_error_Nm"]<=1e-6
    assert max(check["leg_map_error_Nm"],check["ankle_map_error_Nm"])<=1e-6
    assert z["peak_pressure_kPa"]<=80+1e-6 and z["friction_facet_fraction"]<=1+TOL
    assert all(v is None or v>=5-1e-6 for v in z["CoP_edge_mm"])
    assert dmax(z["tau_physical_RPY_Nm"][:,1])<=16+TOL
    assert dmax(s["st"]["motor_deg"])<=49+TOL and dmax(s["st"]["theta_deg"]-90)<=10+TOL
    return dict(z,checks=check)

def fit(group,side,multi,bk=None,independent=False):
    # Exact equality against an independently obtained single-frame elastic law.
    # Joint LP uses a single b,k across all contact blocks.
    label="独立" if independent else "联立"
    if bk is None:
        p,offs=gate.build_joint(multi,0.)
        r=solve(label,group,side,"joint_exact",p)
        if not r.success:
            if r.status!=2:
                return dict(status=int(r.status),message=r.message)
            p,offs=gate.build_joint(multi,None)
            r=solve(label,group,side,"joint_minimax_after_exact",p)
            if not r.success:
                return dict(status=int(r.status),message=r.message)
        b,k,slack=r.x[-3:]
        xs=[r.x[a:c] for a,c in zip(offs,offs[1:])]
    else:
        # Block diagonal solver with individually constructed equality rows and zero free torque.
        bb,kk=bk
        plans=[]
        for s in multi:
            m=s["mat"]
            angle=s["st"]["angles"][:,0]*gate.S
            a,T=gate.roll_map(s)
            plans.append(gate.with_eq(dict(m,obj=np.asarray(m["obj"])),T,bb-kk*angle-a))
        r=solve(label,group,side,"dual_simplex_same_law_fixed_exact",
                dict(eq=sparse.block_diag([s["eq"] for s in plans],format="csr"),
                     b=np.concatenate([s["b"] for s in plans]),
                     ub=sparse.block_diag([s["ub"] for s in plans],format="csr"),
                     u=np.concatenate([s["u"] for s in plans]),
                     bounds=[a for s in plans for a in s["bounds"]],
                     obj=np.concatenate([s["obj"] for s in plans])),method="highs-ds")
        if not r.success:
            return dict(status=int(r.status),message=r.message)
        b,k=bb,kk
        slack=0.
        offsets=np.cumsum([0]+[len(m["obj"]) for m in plans])
        xs=[r.x[a:c] for a,c in zip(offsets,offsets[1:])]
    out={}
    for s,x in zip(multi,xs):
        p=physical_audit(s,x)
        angle=s["st"]["angles"][:,0]*gate.S
        demand=p["tau_shared_Nm"][gate.ROLL]
        gap=b-k*angle-demand
        out[s["key"]]=dict(angles_rad_shared=angle,required_Nm=demand,elastic_supplied_Nm=b-k*angle,
                  signed_missing_Nm=gap,max_error_Nm=dmax(gap),witness=p,active_relative_deg=s["st"]["motor_deg"],
                  theta_deg=s["st"]["theta_deg"],ankle_RPY_physical_deg=np.rad2deg(s["st"]["angles"]),
                  world_contact_points_m=np.asarray([q[3] for q in s["mat"]["points"]]),
                  grid_indices=s["ids"],physical_side_role_band=np.asarray([q[:3] for q in s["mat"]["points"]]),
                  nodal_force_and_epigraph=x)
    maxg=max(o["max_error_Nm"] for o in out.values())
    return dict(status=int(r.status),passes_roll_tol=maxg<=TOL,solve_relaxation_Nm=slack,
                minmax_residual_Nm=maxg,preload_Nm=b,stiffness_Nm_per_rad=k,frames=out)

def summary_table(cert):
    rows=[]
    for group,g in cert.items():
        for proof in ("joint","independent"):
            P=g.get(proof,{})
            for f,q in P.get("frames",{}).items():
                w=q["witness"]
                for j,s in enumerate("LR"):
                    rows.append(dict(group=group,proof=proof,frame_id=f,physical_leg=s,foot_F_N=w["foot_force_world_N"][j],
                        Roll_deg=np.rad2deg(q["angles_rad_shared"][j]),Roll_demand_Nm=q["required_Nm"][j],
                        Roll_elastic_Nm=q["elastic_supplied_Nm"][j],Roll_signed_residual_Nm=q["signed_missing_Nm"][j],
                        Pitch_net_Nm=w["tau_physical_RPY_Nm"][j,1],Yaw_reaction_on_CPE_Nm=-w["tau_physical_RPY_Nm"][j,2],
                        E_force_on_CPE_N=w["E_force_on_CPE_N"][j],E_couple_on_CPE_Nm=w["E_moment_on_CPE_Nm"][j],
                        four_legs_Nm=w["legs_Nm"][4*j:4*j+4],four_active_deg=q["active_relative_deg"][4*j:4*j+4],
                        theta_deg=q["theta_deg"][j],leg_margin_Nm=w["leg_margin_Nm"],CoP_edge_mm=w["CoP_edge_mm"][j],
                        friction_facet_fraction=w["friction_facet_fraction"],peak_pressure_kPa=w["peak_pressure_kPa"],
                        net_force_error_N=w["checks"]["force_global_error_N"],net_moment_error_Nm=w["checks"]["moment_global_error_Nm"]))
    if rows:
        tab("B_镜像三帧精确见证逐侧.csv",rows)

def stage2(H,source,cfg,bd,spec,systems,fixed):
    out={}
    derived_rows=[]
    e0=systems[0]
    for j,side in enumerate("LR"):
        mother=systems[j+1]; target="RL"[j]
        k=side+"_mother"
        meta,s=derive(mother,systems[2-j],source,cfg,bd,spec)
        dfile="B_"+k+"_派生输入.json"
        save(dfile,meta)
        DERIVED_PIN[k]=sha(OUT/dfile)
        out[k]=dict(group=k,provenance=meta,derived_frame_ready=s is not None)
        box=out[k]
        if s is None:
            continue
        a=gate.forced(s)
        box["fixed_derived_reconstructed"]=a
        fa=fixed[j]
        diff=dmax(np.asarray(a["tau_Nm"])-np.asarray(fa["tau_Nm"])[::-1])
        assert diff<1e-7
        box["crossmirror_fixed_Nm"]=diff
        v=solve("对侧",k,target,"opposite_real_model_contact_feasibility",s["mat"])
        if not v.success:
            box["derived_contact_status"]=int(v.status)
            continue
        box["derived_contact_status"]=0
        box["derived_contact_proof"]=dict(witness=physical_audit(s,v.x),contact_x=v.x)
        seq=[e0,mother,s]
        box["joint"]=fit(k,target,seq)
        if box["joint"].get("passes_roll_tol"):
            box["independent"]=fit(k,target,seq,bk=[fa["b_Nm"],fa["k_Nm_per_rad"]],independent=True)
        derived_rows.append(dict(group=k,mother=mother["key"],derived=s["key"],target_support=target,
              independent_fixed_roll_delta_Nm=diff,base_force_orient=meta["transfer_consistency"],
              contact_status=box["derived_contact_status"],joint_pass=box["joint"].get("passes_roll_tol",False),
              independent_pass=box.get("independent",{}).get("passes_roll_tol",False),
              max_joint_gap_Nm=box["joint"].get("minmax_residual_Nm"),preload_Nm=box["joint"].get("preload_Nm"),
              stiffness_Nm_per_rad=box["joint"].get("stiffness_Nm_per_rad"),
              max_independent_gap_Nm=box.get("independent",{}).get("minmax_residual_Nm"),
              derived_closed_chain_mm=meta.get("closed_chain_mm"),
              frozen_minmax_Nm=read(OUT/"A_原三帧配载及缺矩上下界回放.json")["lower_bound_Nm"]))
        print("strict",k,derived_rows[-1],flush=True)
    save("B_两组严格镜像独立接触与弹性证书.json",out)
    if derived_rows:
        tab("B_原始与镜像组验收矩阵.csv", [dict(
            group="原始三帧",mother="C-L-balanced-2/L/064",derived="C-R-balanced-2/R/064",target_support="L/R",
            independent_fixed_roll_delta_Nm=None,base_force_orient=None,contact_status=0,joint_pass=False,
            independent_pass=False,max_joint_gap_Nm=read(OUT/"A_原三帧配载及缺矩上下界回放.json")["lower_bound_Nm"],
            preload_Nm=None,stiffness_Nm_per_rad=None,max_independent_gap_Nm=None,derived_closed_chain_mm=None,
            frozen_minmax_Nm=read(OUT/"A_原三帧配载及缺矩上下界回放.json")["lower_bound_Nm"]),*derived_rows])
    summary_table(out)
    return out

def main():
    register()
    assert not journals("求解调用账.jsonl")
    H,src,cfg,bd,spec,systems=load()
    fixed=first_gate(H,src,systems)
    group=stage2(H,src,cfg,bd,spec,systems,fixed)
    history=journals("求解调用账.jsonl")
    ret=journals("求解返回账.jsonl")
    assert [q["id"] for q in history]==[q["id"] for q in ret]
    cnt=Counter(j["package"] for j in history)
    replay=read(OUT/"A_原三帧配载及缺矩上下界回放.json")
    save("专项验收与调用总账.json",dict(used=len(ret),budget=32,prior=START,cumulative=START+len(ret),limit=24000,
       by_pack={k:cnt[k] for k in LIMIT},original_pass=False,original_gap_Nm=replay["lower_bound_Nm"],
       mirror_group_pass={k:bool(v.get("joint",{}).get("passes_roll_tol") and v.get("independent",{}).get("passes_roll_tol")) for k,v in group.items()},
       cross_group_required_fit_infeasible=True,cross_group_reason="两个严格镜像组同时包含各自原始母帧，先前两原064固定扳手解析下界仍适用",
       promoted=0,no_pose_search=True,no_CAD_changes=True,stop="提交三方审核"))
    print("Done",len(ret),cnt,flush=True)

if __name__=="__main__":
    with n.free_roll_model():
        main()

