"""Publish only archived fixed-pose diagnostics, without numerical solves."""
from pathlib import Path
import csv
import json
import hashlib
from collections import Counter

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

from hp_load import OUT, HP, JM, GROUPS, WHEEL, LIMIT, PRIOR, CELLS, GRID, journal, csv_out, read, digest
LABEL={"original":"原板原质量","slot_only":"A板仅切槽","slot_mass":"A板切槽与质量修正"}
KEYS=["C-L-balanced-2/L/000","C-L-balanced-2/L/064","C-R-balanced-2/R/064"]
FOLDER=OUT/"逐帧见证"
PLAN=read(OUT/"执行前登记与输入指纹.json")
A=read(OUT/"A_原板及冻结构型回归.json")

def get(stage,key):
    return read(FOLDER/(stage+"_"+key.replace("/","_")+".json"))

def fmt_number(x,n=6):
    return f"{x:.{n}f}" if x is not None else "—"

def norms(q):
    vals=q["ankle_signed_Nm"]
    return [max(abs(r[i]) for r in vals) for i in range(3)]

def evidence(case):
    return "同帧F1已见干涉，条件性配载" if case["F1_observed_blocks"] else "同帧几何未完整验收，条件性配载"

def csv_points(cases):
    header=["path_id","frame_id","group","physical_leg","cell_id","centroid_X_E_mm","centroid_Y_E_mm",
            "actual_material_mm2","contact_mode","enabled_cell","force_X_world_N","force_Y_world_N","normal_N","pressure_kPa"]
    with (OUT/"逐格有效面积与接触力.csv").open("w",encoding="utf-8-sig",newline="") as f:
        w=csv.writer(f);w.writerow(header)
        for row in cases:
            for key,g in row["groups"].items():
                for side,i,area,x,y,force,pressure,enabled in g.get("points",[]):
                    w.writerow([row["path_id"],row["frame_id"],key,side,i,x,y,area,row["contact_mode"],enabled,*force,pressure])

def draw(cases):
    fig,axes=plt.subplots(3,3,figsize=(11.3,7.8),sharex=True,sharey=True,layout="constrained")
    row_titles=("E0 · L foot","L/064 · L foot","R/064 · R foot")
    col_titles=("Original sole", "A sole · contact only", "A sole · with mass update")
    for i,case in enumerate(cases[:3]):
        target="R" if i==2 else "L"
        for j,(col,key) in enumerate(zip(axes[i],GROUPS)):
            g=case["groups"][key]
            pq=np.full(CELLS,np.nan)
            for side,k,area,x,y,force,pressure,enabled in g["points"]:
                if side==target and area:
                    pq[k]=pressure
            im=col.pcolormesh(np.arange(-150,31,5),np.arange(-50,51,5),pq.reshape(36,20).T,vmin=0,vmax=35,
                             cmap="viridis",shading="flat")
            if key!="original":
                col.add_patch(Rectangle((-150,-16),20,32,facecolor="white",edgecolor="#888888",lw=.7,hatch="////"))
            col.set_aspect("equal")
            col.text(.97,.94,f'{g["trace"]["minimum_peak_kPa"]:.2f} kPa',ha="right",va="top",transform=col.transAxes,
                     color="white",fontsize=9)
            if i==0:
                col.set_title(col_titles[j])
            if j==0:
                col.set_ylabel(row_titles[i]+"\nY at E (mm)")
            if i==2:
                col.set_xlabel("X at E (mm)")
    fig.colorbar(im,ax=axes.ravel(),label="Uniform cell pressure on retained area (kPa)",shrink=.76)
    fig.suptitle("O7P7 horizontal sole · fixed-posture load diagnostics")
    fig.savefig(OUT/"优先承载帧压力图.png",dpi=180)
    plt.close(fig)

def load_exports():
    cases=[get("B",k) for k in KEYS]+[get("C",k) for k in PLAN["C_order"] if k!=WHEEL]
    wheel=get("C",WHEEL)
    independent=[get("D",k) for k in KEYS[1:]]
    all_calls=journal()
    returns=[json.loads(v) for v in (OUT/"求解返回账.jsonl").read_text(encoding="utf-8").splitlines()]
    assert all(v["id"]==i+1 for i,v in enumerate(all_calls))
    assert [v["id"] for v in all_calls]==[v["id"] for v in returns]
    calls=Counter(v["package"] for v in all_calls)
    assert all(c<=LIMIT[k] for k,c in calls.items()) and sum(calls.values())<=400
    pins=PLAN["inputs"]
    assert all(digest(Path(p))==v for p,v in pins.items() if Path(p).name!="hp_load.py")
    current_script=Path(__file__).with_name("hp_load.py")
    assert sha_before_from_final(current_script)==pins[str(current_script)]
    return cases,wheel,independent,calls,returns

def sha_before_from_final(path):
    # v1 ran package A before the appended B/C/D driver was written.
    data=path.read_bytes()
    match=data.index(b"def case_directory():")
    start=data[:match]
    for candidate in (start,start.rstrip()+b"\r\n",start.rstrip()+b"\n",start.rstrip()+b"\n\r\n"):
        key=hashlib.sha256(candidate).hexdigest()
        if key==PLAN["inputs"][str(path)]:
            return key
    raise AssertionError("package A version could not be reconstructed")

def main():
    cases,wheel,independent,calls,returns=load_exports()
    rs=[]; regions=[]; wrenches=[]; mass=[]; physical=[]; mreg=[]
    for f in cases:
        physical.append(dict(path_id=f["path_id"],frame_id=f["frame_id"],phase=f["contact_mode"],lift_mm=f["lift_m"]*1000,
                  support=f["support_leg"],geometry_issue=f["geometry_issue"],F1_status=evidence(f),
                  inherited_pairs=f["F1_observed_blocks"],result="同帧数值配载" if f["groups"] else "工况停点"))
        for key in GROUPS:
            q=f["groups"].get(key)
            if q is None:
                continue
            passing=q["accepted"]
            has_x="CoP_edge_mm" in q
            loss=f["locked_loss"]["lost_force_world_N"]
            row=dict(path_id=f["path_id"],frame_id=f["frame_id"],group=key,accepted=passing,
                support_leg=f["support_leg"],contact_mode=f["contact_mode"],
                lift_mm=f["lift_m"]*1000,minimum_peak_kPa=q["trace"].get("minimum_peak_kPa"),
                pressure_witness_kPa=q["checks"]["actual_pressure_peak_kPa"] if has_x else None,
                normal_targets_N=q["Fz_target_N"],
                loads_world_N=q.get("foot_ground"),minimum_CoP_edge_mm=min(x for x in q["CoP_edge_mm"] if x is not None) if has_x else None,
                CoP_margin_above_5_mm=min(x for x in q["CoP_edge_mm"] if x is not None)-5 if has_x else None,
                facet_usage=q.get("traction_facet_fraction"),combined_capacity_usage=q.get("combined_facet_fraction"),
                leg_peak_Nm=q.get("leg_peak_Nm"),leg_margin_Nm=11.16-q["leg_peak_Nm"] if has_x else None,
                peak_Roll_Pitch_Yaw_Nm=norms(q) if has_x else None,ankle_travel_min_deg=q.get("ankle_travel_min_deg"),
                active_margin_deg=q.get("active_margin_deg"),theta_margin_deg=q.get("theta_margin_deg"),
                lost_frozen_normal_L_R_N=[v[2] for v in loss],max_residuals=q.get("checks"),F1_status=evidence(f),
                solver=q["trace"]["status"],message=q["trace"].get("message"))
            rs.append(row)
            if not has_x:
                continue
            for v in q["region"]:
                regions.append(dict(path_id=f["path_id"],frame_id=f["frame_id"],group=key,**v))
            for i,s in enumerate("LR"):
                wrenches.append(dict(path_id=f["path_id"],frame_id=f["frame_id"],group=key,physical_leg=s,
                    leg_axis_order=q["leg_axis_order"][4*i:4*i+4],
                    net_leg_axes_Nm=q["leg_net_Nm"][4*i:4*i+4],ankle_local_deg=f["frozen_local_ankle_deg"][i],
                    ankle_Roll_Pitch_Yaw_required_Nm=q["ankle_signed_Nm"][i],opposite_reaction_on_CPE_Nm=q["ankle_CPE_reaction_Nm"][i],
                    ankle_motor_static_proxy_Nm=q["ankles_motor_static_proxy_Nm"][i],ankle_balance_residual_Nm=q["balance_residual_Nm"][i],
                    E_force_on_CPE_N=q["E_force_on_CPE_N"][i],E_moment_on_CPE_Nm=q["E_moment_on_CPE_Nm"][i],
                    ground_force_N=q["foot_ground"][i],CoP_world_m=q["CoP_world_m"][i],CoP_edge_mm=q["CoP_edge_mm"][i]))
            mass.append(dict(frame_id=f["frame_id"],group=key,total_kg=15.,remaining_chassis_kg=q["remaining_chassis_kg"],
               CoM_world_m=q["CoM_m"],first_moment_world_kgm=q["first_moment_kgm"],delta=q["mass_delta"]))
    for f in cases:
        q=f["groups"]
        if set(q)==set(GROUPS) and all(q[k].get("trace",{}).get("status")==0 for k in GROUPS):
            r0,r1,r2=(q[k] for k in GROUPS)
            mreg.append(dict(frame_id=f["frame_id"],path_id=f["path_id"],
              cut_only_peak_kPa=r1["trace"]["minimum_peak_kPa"]-r0["trace"]["minimum_peak_kPa"],
              mass_increment_peak_kPa=r2["trace"]["minimum_peak_kPa"]-r1["trace"]["minimum_peak_kPa"],
              cut_only_leg_peak_Nm=r1["leg_peak_Nm"]-r0["leg_peak_Nm"],
              mass_increment_leg_peak_Nm=r2["leg_peak_Nm"]-r1["leg_peak_Nm"],
              locked_original_normal_removed_N=[v[2] for v in f["locked_loss"]["lost_force_world_N"]],
              locked_original_E_moment_removed_Nm=f["locked_loss"]["lost_ground_moment_about_E_Nm"]))
    wheels=[]
    for group,g in wheel["groups"].items():
        assert g["accepted"]
        mass.append(dict(frame_id=WHEEL,group=group,total_kg=15.,remaining_chassis_kg=g["remaining_chassis_kg"],
                    CoM_world_m=g["CoM_m"],first_moment_world_kgm=g["first_moment_kgm"],delta=g["mass_delta"]))
        for j,side in enumerate("LR"):
            wheels.append(dict(frame_id=WHEEL,group=group,physical_leg=side,main_xyz_N=g["wheel_loads_N"][j][0],
                aux_xyz_N=g["wheel_loads_N"][j][1],aux_band_normal_N=g["wheel_bands_normal_N"][j],
                aux_margin_to_10_N=g["wheel_loads_N"][j][1][2]-10,drive_Nm=g["wheel_drive_Nm"][j],
                leg_net_Nm=g["leg_net_Nm"][4*j:4*j+4],leg_margin_Nm=11.16-g["leg_peak_Nm"],
                ankle_Roll_Pitch_Yaw_hold_Nm=g["ankle_signed_Nm"][j],opposite_yaw_on_CPE_Nm=g["yaw_on_CPE_Nm"][j],
                E_force_on_CPE_N=g["E_force_on_CPE_N"][j],E_moment_on_CPE_Nm=g["E_moment_on_CPE_Nm"][j],
                pressure_CoP=g["pressure_CoP"],F1_condition=g["F1"]))
    indep=[]
    for paired in independent:
        from_b=next(q for q in cases if q["frame_id"]==paired["frame_id"])
        for group,q in paired["groups"].items():
            expected=from_b["groups"][group]
            assert q["accepted"] and expected["accepted"]
            error=abs(q["trace"]["minimum_peak_kPa"]-expected["trace"]["minimum_peak_kPa"])
            assert error<1.e-6
            indep.append(dict(frame_id=paired["frame_id"],group=group,method=q["trace"]["method"],
                 minimum_pressure_difference_kPa=error,leg_vector_difference_Nm=max(abs(np.array(q["leg_net_Nm"])-expected["leg_net_Nm"])),
                 max_CoP_world_difference_m=max(abs(np.array(q["CoP_world_m"][0 if paired["support_leg"]=="L" else 1])-
                         expected["CoP_world_m"][0 if paired["support_leg"]=="L" else 1])),
                 IPM_checks=expected["checks"],dual_simplex_checks=q["checks"]))
    for path in ("C-L-balanced-2","C-R-balanced-2"):
        for phase in ("第一辅轮首触","第一辅轮由首触至5 N","5 mm离地至450 mm正向接续","450 mm离轮至落足逆向接续"):
            physical.append(dict(path_id=path,frame_id="",phase=phase,lift_mm="",support="",geometry_issue="缺归档同构型姿态或区间",
                                     F1_status="第一阶段板外阻断须保留",inherited_pairs=[],result="未覆盖"))
    physical.append(dict(path_id=WHEEL.rsplit("/",1)[0],frame_id=WHEEL,phase="四轮水平端点",lift_mm="",support="L/R四轮几何",
             geometry_issue="39mm欠17.221mm；板外干涉",F1_status=evidence(wheel),inherited_pairs=wheel["F1_observed_blocks"],
             result="孤立条件性轮载诊断"))
    csv_out("同帧三组配载矩阵.csv",rs)
    csv_out("压力分区与后跟分载.csv",regions)
    csv_out("载荷及力矩_八腿轴双踝和E接口.csv",wrenches)
    csv_out("质量与质心一阶矩账.csv",mass)
    csv_out("板形与质量差分.csv",mreg)
    csv_out("轮式孤立端点载荷矩阵.csv",wheels)
    csv_out("同帧实体证据与未覆盖事件.csv",physical)
    csv_out("独立配载与残差对照.csv",indep)
    csv_points(cases)
    draw(cases)
    summary=dict(calls=dict(calls),used=sum(calls.values()),cumulative=PRIOR+sum(calls.values()),prior=PRIOR,budget=24000,
         result_status=dict(Counter(v["status"] for v in returns)), promoted=0,
         feet_distinct_frames=len(cases),valid_geometry=len([f for f in cases if not f["geometry_issue"]]),
         feasible_pairs=sum(r["accepted"] for r in rs),foot_pairs=len(rs),
         failures=[r for r in rs if not r["accepted"]],
         independent=max(v["minimum_pressure_difference_kPa"] for v in indep),
         independent_records=len(indep), version_trace={str(OUT/"hp_load.py"):{"A_section_sha256":sha_before_from_final(OUT/"hp_load.py"),
             "complete_replay_sha256":digest(OUT/"hp_load.py")}})
    (OUT/"阶段验收与调用总账.json").write_text(json.dumps(summary,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(summary,ensure_ascii=False))

if __name__=="__main__":
    main()


