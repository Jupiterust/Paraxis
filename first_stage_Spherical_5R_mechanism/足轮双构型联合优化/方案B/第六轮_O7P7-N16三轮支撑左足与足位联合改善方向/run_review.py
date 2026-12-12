"""Signed A -> B -> C work, using only JSON/CSV archive states and analytic linear algebra."""
import io
import csv
import sys
from pathlib import Path
import numpy as np
import scipy
from audit_inputs import *
from direction import *

WHEEL=("WM-L","WA-L","WM-R","WA-R")
NAMES=[f"{s}_M{i}" for s in "LR" for i in range(1,5)]+[f"{s}_N16_{i}" for s in "LR" for i in (1,2)]
CAP=np.r_[[11.16]*8,[10.]*4]
WINDOW=np.r_[[.020]*3,[np.deg2rad(3)]*3,[.020]*6]
WINDOW_UNITS=np.r_[[1000.]*3,[180/np.pi]*3,[1000.]*6]
WINDOW_KEYS=["body_world_"+s for s in ("X","Y","Z","rotX","rotY","rotZ")]+[i+"_world_"+j for i in "LR" for j in "XYZ"]

def values(row,at):
    ref,rf=at(row)
    rf=np.array(rf)
    delta=np.array(row["sole_xyz"])-rf
    rr=rot(row["body"])*rot(ref).inv()
    win=np.r_[origin(row["body"])-origin(ref),rr.as_rotvec(),delta.ravel()]
    if "body_offset" in row:
        assert maxabs(win*WINDOW_UNITS-np.r_[row["body_offset"],np.asarray(row["sole_offset_mm"]).ravel()])<1e-9
    difference=delta[1,0]-delta[0,0]
    assert abs(maxabs(delta[:,0])-(abs(delta[:,0].mean())+abs(difference)/2.))<1e-13
    return win,delta,rr,difference,ref,rf

def use_direction(row,T,wr,at,body_slope,ref_omega,foot_slope):
    rownum=row["row"]
    win,delta,rr,difference,ref,rf=values(row,at)
    active=np.abs(win)>=WINDOW-1e-10
    compliance=bool(np.all(np.abs(win)<=WINDOW+1e-10))
    out=[]
    for advance in (False,True):
        step=.1 if advance else 0.
        dz=0. if rownum<=2 else -.100
        bend=[.02,.02,.02,.03,.04,.04,.04,0.][rownum-1]
        if rownum==8:dz=-.050
        provisional=planar(T,0.,dz,bend)
        trial=np.array(T["feet"])@provisional
        dx=-trial[:,0].mean()+step*foot_slope[:,0].mean() if rownum!=8 else -trial[0,0]
        v=planar(T,dx,dz,bend)
        rates=np.array(T["feet"])@v
        ex_ac=rates-foot_slope*step
        eig=angular_log(rr,v[3:6]-rr.apply(ref_omega)*step)
        wrate=np.r_[v[:3]-step*body_slope,eig,ex_ac.ravel()]
        res=T["raw"]@v
        r1=np.abs(T["raw"])@np.abs(v)
        tol=1e-10+(T["geometry_error_m"]*max(x["leg_amplification"] for x in T["points"])+maxabs(res))*20+128*EPS*maxabs(r1)
        normals=T["release_rows"]@v
        low=[x["point_velocity"]@v for x in T["sole"]]
        legrate=T["leg"]@v
        nrate=T["foot"]@v
        body_down=float(rates[0,2])
        drel=float(ex_ac[1,0]-ex_ac[0,0])
        dr=abs(drel) if abs(difference)<1e-12 else np.sign(difference)*drel
        assert maxabs(res)<1e-9 and maxabs(low[0][:,2]-body_down)<1e-12
        assert not np.any(active & (np.abs(win)<=WINDOW+1e-10) & (np.sign(win)*wrate>tol))
        if rownum<=2:assert min(normals)>tol
        first=[]
        for j,r in enumerate(wrate):
            if abs(r)>tol and np.abs(win[j])<=WINDOW[j]+1e-10:
                hit=(np.sign(r)*WINDOW[j]-win[j])/r
                if hit>=0:first.append((hit,WINDOW_KEYS[j]))
        first.sort()
        if rownum==8:
            assert maxabs(low[0])<1e-10 and abs(v[16])<1e-12
            status="超窗｜全板保持接触回窗诊断"
        elif rownum==7:status="超窗｜降足回窗诊断"
        elif body_down<-tol and dr<-tol:status="严格联合改善"
        elif body_down<-tol and dr>tol:status="原窗内折衷"
        else:status="未决"
        # A 1 m/s rigid X shift with no shape change only changes common mean.
        common=planar(T,1.,0.,0.)
        eval_common=np.array(T["feet"])@common
        assert maxabs(eval_common[:,0]-1.)<1e-12 and maxabs(T["raw"]@common)<1e-10
        weighted=v/T["col_scale"]
        project=[]
        _,_,vh=np.linalg.svd(T["scaled"],full_matrices=True)
        for rank in T["ranks"]:
            basis=vh[rank:].T
            project.append(maxabs(weighted-basis@(basis.T@weighted)))
        angles_leg=unpack(row,wr)[0].ravel()
        leg_block=49-np.abs(np.rad2deg(angles_leg))
        theta_block=10-np.abs(np.array(row["theta"])-90)
        assert min(leg_block)>0 and np.min(theta_block)>0
        rates_signed=np.rad2deg(np.r_[legrate,nrate])
        active_row=[dict(key=WINDOW_KEYS[j],outside=bool(abs(win[j])>WINDOW[j]+1e-10),rate=wrate[j]*WINDOW_UNITS[j],
                         signed_outward=np.sign(win[j])*wrate[j]*WINDOW_UNITS[j]) for j in np.flatnonzero(active)]
        out.append(dict(mode="原 C1 参照推进" if advance else "固定 s",sdot=step,status=status,base_compliant=compliance,
            velocity=v,scaled_max=maxabs(weighted),body_linear_world_mps=v[:3],body_angular_world_radps=v[3:6],
            reference_foot_xyz_mps=foot_slope*step,foot_actual_xyz_mps=rates,foot_error_xyz_mps=ex_ac,
            m_dot_mps=ex_ac[:,0].mean(),delta_dot_mps=drel,d_dot_mps=dr,g_dot_mps=body_down,
            reference_body_velocity_mps=body_slope*step,reference_rotation_world_radps=ref_omega*step,
            rotation_vector_error_rate_radps=eig,computed_window_rates_mm_deg=wrate*WINDOW_UNITS,
            active_window=active_row,first_linear_boundary=first[:5],residual=res,global_raw_residual=maxabs(res),
            scaled_residual=maxabs(res/T["row_scale"]),rank_projection_residuals=project,
            WA_L_band_low_rate_mps=normals,WA_L_mode="触地开隙" if rownum<=2 else "已正隙",
            floor_vertices_velocity_mps=low,sole_full_contact_retained=rownum==8,
            signed_axis_deg_s=rates_signed,signed_N16_rpm_per_unit_rate=rates_signed[8:]/6.,
            upper_leg_angle_margin_deg=leg_block,theta_margin_deg=theta_block,
            common_X_translation=dict(vector=common,left_right_mps=eval_common[:,0],delta_mps=eval_common[1,0]-eval_common[0,0],
                                      residual=maxabs(T["raw"]@common)),
            diagnostic_rounding_guard_mps=tol,
            geometry_activation_note="N16既有实体止挡角仍待证，数学同支杆长一阶保持；横桥包络未分离"))
    return dict(row=rownum,key=row["key"],s=row["s"],gap_left_mm=row["g_foot"][0]*1000,
        gap_right_mm=row["g_foot"][1]*1000,mean_X_mm=1000*delta[:,0].mean(),delta_X_mm=1000*difference,
        abs_delta_X_mm=1000*abs(difference),baseline_body_and_foot=win*WINDOW_UNITS,
        margins_mm_deg=(WINDOW-np.abs(win))*WINDOW_UNITS,types=WINDOW_KEYS,
        ref_pose=ref,ref_foot=rf,archive_matrix_max_difference=None if row["raw_matrix"] is None else
        maxabs(np.asarray(row["raw_matrix"]["raw"])-T["raw"]),tangent=T,directions=out)

def adapt_load(r,row,records,source_ports):
    out=[]
    for sol in records:
        w=sol["witness"]
        met=w["metrics"]
        key=sol["key"]
        raw=r.jsonl(SOURCE/"返回.jsonl")[sol["call"]-1]
        v=np.load(io.BytesIO(r.read(SOURCE/raw["vector"])))["x"]
        assert raw["key"]==key
        assert maxabs(np.array(w["body"])-row["body"])<1e-12 and maxabs(np.array(met["foot_gaps_m"])-row["g_foot"])<1e-12
        assert np.asarray(met["slot_contact_force"]).shape==(1440,3)
        assert not np.any(met["slot_contact_force"]) and not np.any(w["full_contact"]["grid"])
        constraints=met["checks"]
        assert sol["pass_"] and w["pass_"] and all(val<=met["limits"][c] for c,val in constraints.items())
        arm=[]
        sums=[]
        for i,(q,src) in enumerate(zip(w["all_wheels"],row["wheels"])):
            assert q["wheel"]==src["wheel"]==WHEEL[i]
            for f in ("center","axis","contact_xyz_m"):
                assert maxabs(np.array(q[f])-src[f])<1e-12
            F=np.asarray(q["forces_N"]).reshape(-1,3)
            P=np.asarray(q["force_points_m"]).reshape(-1,3)
            center=np.asarray(q["center"])
            result=F.sum(axis=0)
            moment=np.cross(P-center,F).sum(axis=0)
            sums.append(float(result[2]))
            assert maxabs(result-q["resultant_N"])<1e-12 and maxabs(F[:,0:2])==0.
            assert abs(moment@q["axis"]+q["axis_torque_Nm"])<1e-12
            arm.append(dict(wheel=q["wheel"],force_rows_N=F,force_points_world_m=P,force_N=result,moment_at_wheel_center_Nm=moment,
                            mode=q["modes"],axis_torque_Nm=q["axis_torque_Nm"]))
        raw_forces=np.vstack([q["force_rows_N"] for q in arm])
        assert len(v)==raw_forces.size+2 and maxabs(v[:-2]-raw_forces.ravel())<1e-12
        lower=[sums[i]-sol["guard_N"] for i in KEEP]
        assert min(lower)>0. and not np.any(arm[1]["force_N"])
        assert sum(sums)-147.15<1e-10 and abs(sum(sums)-147.15)<1e-10
        tau=np.array(met["torque"])
        margin=CAP-abs(tau)
        assert maxabs(margin-sol["margins"])<1e-9
        have=[]
        for s,b in zip("LR",w["corrected_interfaces"]):
            R=np.array(b["R_comp_to_world"]);E=np.array(b["E_world_m"])
            assert maxabs(R.T@R-np.eye(3))<1e-12 and abs(np.linalg.det(R)-1.)<1e-12
            assert maxabs(E-row["sole_xyz"][int(s=="R")])<1e-10
            for tag,P,six in (("O1",b["O_comp_m"][0],b["O_on_support"][0]),("O2",b["O_comp_m"][1],b["O_on_support"][1]),
                            ("F",b["F_comp_m"],b["F_on_CPE"]),("E",[0,0,0],b["E_on_CPE"])):
                entry=source_ports[(key,s,tag)]
                fv,mv=np.asarray(six).reshape(2,3)
                for col,vector in (("point_W_m",E+R@P),("force_W_N",R@fv),("moment_W_Nm",R@mv)):
                    assert maxabs(vector-json.loads(entry[col]))<1e-12,(key,s,tag,col)
                have.append(dict(row=row["row"],key=key,foot=s,port=tag,point_W_m=E+R@P,
                                 force_W_N=R@fv,moment_W_Nm=R@mv,action=entry["action"]))
        a,b=int(np.argmin(margin[:8])),8+int(np.argmin(margin[8:]))
        out.append(dict(row=row["row"],key=key,raw_vector_sha256=r.actual[(SOURCE/raw["vector"]).resolve()]["sha256"],
                        raw_vector_archive=raw["vector"],raw_vector_length=len(v),
                        method=raw["kind"],wheel_normal_N=sums,retained_wheel_lower_N=lower,
                        WA_L_N=arm[1]["force_N"],foot_grid_count=1440,foot_grid_exact_zero=True,
                        foot_grid_encoding=dict(shape=[2,720,3],unit="N",ordered=["L","R"],uniform_value=0.0),
                        raw_supported_wheels=arm,floating_residual=met["floating"],subassembly=dict(constraints),
                        ankle_internal=[{k:x[k] for k in ("U","V","rod_force_on_rod_U","rod_force_on_rod_V","rod_force_res_N","rod_moment_res_Nm","E_map_res","passive_Roll_Nm","passive_Pitch_Nm","yaw_on_CPE_Nm")}
                                        for x in w["corrected_interfaces"]],
                        tau_Nm=tau,angle_deg=np.r_[w["angle_deg"],w["curve_deg"]],margin_Nm=margin,
                        leg_control=NAMES[a],leg_min_margin_Nm=margin[a],leg_control_tau_Nm=tau[a],ankle_control=NAMES[b],
                        ankle_min_margin_Nm=margin[b],ankle_control_tau_Nm=tau[b],ports=have,
                        derivative_status="未证。同点归档未保存沿新分析向量的重力与反力选择算子及闭链自应力变化"))
    return out

def study():
    reader,account=preflight()
    rows,loads,anchors,ep,frame80,profiles,params=sources(reader)
    at,body_slope,ref_omega,foot_slope=ref_model(rows,ep,frame80)
    cal_data=cal(anchors)
    cal_data["chart_neutral_pitch_rad"]=chart_neutral(rows[5],cal_data)
    state=[]
    for row in rows:
        ref,rf=at(row)
        i=row["row"]
        lst=loads.get(i,[])
        act,curve=unpack(row,lst)
        state.append(dict(row=i,s=row["s"],seed=row["seed"],key=row["key"],source=row["source"],body=row["body"],
                          foot_xyz=row["sole_xyz"],reference_body=ref,reference_foot=rf,
                          leg_axes_deg=np.rad2deg(act),N16_crank_deg=np.rad2deg(curve),theta=row["theta"],
                          branch=row.get("baseline_branch","原450 wheel_root_1同平面装配支"),
                          wheels=[dict(key=w["wheel"],axis=w["axis"],point_xyz_m=w["contact_xyz_m"],center_m=w["center"],
                                  gap_m=w["contact_gap_m"],host="同侧 CPE",contact="不承载" if j==1 else ("归档正载" if lst else "名义接地"),
                                  rotor_mode="自由轴、正载节点零切向，双带共转")
                                  for j,w in enumerate(row["wheels"])],
                          g_m=row["g_foot"],source_geometry_constraints=(row.get("full_geometry") or {}).get("clearance"),
                          original_issues=row.get("issues",[]),phase=row["phase"],phase_missing="粗站相位未归档" if i>=7 else
                          ("离地WA-L自由相位未指定" if i>=3 else None),
                          source_matrix="两锚点原矩阵＋同点解析" if i<=2 else "本状态解析恢复，禁止邻点替代",
                          load_records=[v["key"] for v in lst],load_absent=i>=7))
    table("A_八行状态与配载版本.csv",state)
    output("A_状态与指纹.json",dict(frozen_geometry=cal_data,source_hashes=list(reader.actual.values()),
           states=state,reference_derivative=dict(linear_m_per_s=body_slope,world_omega_rad_per_s=ref_omega,foot_m_per_s=foot_slope),
           runtime=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__),ledger=account))
    directions=[]
    for row in rows:
        i=row["row"]
        T=tangent(row,loads.get(i),cal_data,profiles,params)
        directions.append(use_direction(row,T,loads.get(i),at,body_slope,ref_omega,foot_slope))
    output("B_原量纲矩阵与速度回代.json",directions)
    flat=[]
    for row in directions:
        for d in row["directions"]:
            flat.append({**{k:row[k] for k in ("row","s","key","gap_left_mm","gap_right_mm","mean_X_mm","delta_X_mm",
                                             "abs_delta_X_mm","baseline_body_and_foot","margins_mm_deg","ref_foot","ref_pose")},
            **{k:d[k] for k in ("mode","sdot","status","body_linear_world_mps","foot_actual_xyz_mps","reference_foot_xyz_mps",
               "foot_error_xyz_mps","g_dot_mps","d_dot_mps","m_dot_mps","delta_dot_mps","computed_window_rates_mm_deg","active_window",
               "global_raw_residual","first_linear_boundary","diagnostic_rounding_guard_mps","WA_L_band_low_rate_mps","signed_axis_deg_s")},
               "column_order":WINDOW_KEYS,"svd_ranks":row["tangent"]["ranks"]})
    table("B_方向及窗口逐行表.csv",flat)
    sr={(t["key"],t["foot"],t["port"]):t for t in csv.DictReader(reader.text(SOURCE/"同帧四接口与十二轴.csv").splitlines())}
    load_db=[adapt_load(reader,row,loads.get(row["row"],[]),sr) for row in rows]
    for idx in (0,5):
        a,b=load_db[idx]
        assert a["method"]!=b["method"]
        assert maxabs(a["tau_Nm"]-b["tau_Nm"])<1e-10
        assert maxabs(np.array(a["wheel_normal_N"])-b["wheel_normal_N"])<1e-10
    output("C_同帧格力与传力回读.json",load_db)
    table("C_十二轴与轮载同帧表.csv",[{k:v for k,v in a.items() if k not in ("raw_supported_wheels","ports","ankle_internal")}
                                            for group in load_db for a in group])
    table("C_四接口世界系扳手.csv",[p for group in load_db for a in group for p in a["ports"]])
    coverage=[]
    for row,a,group in zip(rows,directions,load_db):
        i=row["row"]
        finite= ("450 同姿凸组合卸载通过。既有三轮节点 3～6，未证明本方向的有限步。" if i==1 else
                  "原 C1 四轮有限滚动终点；同姿 WA-L 零载，未接本方向三轮段。" if i==2 else
                  "原450种子四个正式三轮有限样点之一；现方向不同，未试步。" if i<=6 else
                  "历史正式孤立超窗粗站；无合规接续及足底取载。")
        coverage.append(dict(row=i,key=row["key"],direction_fixed=a["directions"][0]["status"],
            direction_advancing=a["directions"][1]["status"],same_state_load=[v["key"] for v in group] or
            "无同姿完整配载，不能认定三轮正载或足底取载",prior_finite_evidence=finite))
    table("C_三类证据矩阵.csv",coverage)
    reader.finish()
    output("输入终检与调用账.json",dict(**account,checked_source_records=len(reader.actual),source_unchanged=True,
               same_point_analytic_states=8,diagnostic_profiles_constructed=0,actual_inputs=list(reader.actual.values())))
    for d in flat:
        print(d["row"],d["mode"],d["status"],f'g={d["g_dot_mps"]*1000:+.8f} d={d["d_dot_mps"]*1000:+.8f}',
              f'err={d["global_raw_residual"]:.2e}',d["first_linear_boundary"][:1])
    return state,directions,load_db,coverage,account

if __name__=="__main__":
    study()

