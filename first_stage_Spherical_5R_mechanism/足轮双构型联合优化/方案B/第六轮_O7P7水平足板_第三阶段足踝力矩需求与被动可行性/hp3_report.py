"""Export the 4D support witness projections and independently audit archived artifacts."""
import csv
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.spatial import ConvexHull

import hp3 as h
from hp3_resume import registered_runtime

OUT=h.OUT

def csvrows(name):
    return h.hp.csv_in(OUT/name)

def bounds_summary(archive):
    tab=[]
    for key,raw in archive.items():
        values=[r for r in raw["supports"] if r["status"]==0]
        def support(name):
            return next((r["support_Nm"] for r in values if r["direction_id"]==name),None)
        for j,side in enumerate("LR"):
            lo=[support(f"{side}_{axis}_-1") for axis in ("Roll","Pitch")]
            hi=[support(f"{side}_{axis}_+1") for axis in ("Roll","Pitch")]
            for i,x in enumerate(lo):
                if x is not None:
                    lo[i]=-x
            arm=[r for r in values if np.linalg.norm(np.asarray(r["direction"])[2*(1-j):2*(2-j)])<1.e-10]
            tab.append(dict(frame_id=key,physical_leg=side,roll_min_Nm=lo[0],roll_max_Nm=hi[0],
                            pitch_min_Nm=lo[1],pitch_max_Nm=hi[1],direct_2D_direction_count=len(arm),
                            other_two_components_from_same_LP=True,
                            bound_tolerance="见双对偶支撑残差；各轴极值可由不同配载得到",
                            possible_boundary_points_in_full_RP_projection=len(values)))
    return tab

def plot_projections(archive,reg):
    # For each plotted projection, project all valid 4D witnesses. The polygon is inner.
    shortlist=list(dict.fromkeys([h.E0,reg["B_critical_selection"]["friction_L"],
                                  reg["B_critical_selection"]["friction_R"],*h.GROUNDS,*h.LIFTS,h.WHEEL]))
    fig,aa=plt.subplots(len(shortlist),2,figsize=(8.8,2.25*len(shortlist)),layout="constrained")
    colors=["#075985","#9a3412"]
    for i,key in enumerate(shortlist):
        raw=archive[key]
        w=[r["witness"]["tau_shared_Nm"] for r in raw["supports"] if r["status"]==0]
        base=raw["base_witness"]["tau_shared_Nm"]
        for j,axis in enumerate(aa[i]):
            x=np.asarray(w)[:,2*j:2*j+2]
            b=np.asarray(base)[2*j:2*j+2]
            u=np.unique(np.round(x,9),axis=0)
            if len(u)>2 and np.linalg.matrix_rank(u-u.mean(axis=0),tol=1.e-8)>1:
                ids=ConvexHull(u).vertices
                axis.fill(*u[ids].T,color=colors[j],alpha=.20)
                axis.plot(*u[np.r_[ids,ids[0]]].T,color=colors[j],lw=1.1)
            axis.scatter(*u.T,color=colors[j],s=12,zorder=3,label="4D feasible witness")
            axis.scatter(*b,marker="x",s=32,color="#111827",zorder=4,label="P2 archived witness")
            if max(np.ptp(x,axis=0))<1.e-7:
                axis.set_xlim(b[0]-.2,b[0]+.2)
                axis.set_ylim(b[1]-.2,b[1]+.2)
                axis.text(.99,.06,f"Single point  ({b[0]:+.4f}, {b[1]:+.4f})",ha="right",transform=axis.transAxes,fontsize=8)
            text="wheel / 0" if key==h.WHEEL else key.split('/',1)[1]
            axis.set_title(f"{text}   physical {'LR'[j]}",loc="left",fontsize=9)
            axis.set_xlabel("Mirrored Roll (N m)",fontsize=8)
            axis.set_ylabel("Mirrored Pitch (N m)",fontsize=8)
            axis.grid(alpha=.2)
    fig.suptitle("O7P7 · single-foot projections of shared four-axis feasibility",fontsize=13)
    fig.savefig(OUT/"B_单脚二维投影内界.png",dpi=160)
    plt.close(fig)

def plot_gap(reg,C,proof):
    fig,ax=plt.subplots(figsize=(8.2,4.75),layout="constrained")
    upper=C["upper"]; data=C["forced_rows"]
    j=1;ref=C["ref_rad"][j]
    b=upper["params"][j];k=upper["params"][j+2]
    eps=upper["min_gap_Nm"]
    angles=np.asarray([t["angles_deg"][1] for t in data])
    x=np.linspace(angles.min(),angles.max(),250)
    y=b-k*(np.deg2rad(x)-ref)
    ax.fill_between(x,y-eps,y+eps,color="#dbeafe",alpha=.7,label="Diagnostic minimax residual band")
    ax.plot(x,y,lw=1.5,color="#1e40af",label="Shared linear law (relaxed only)")
    grounded=[a for a in data if a["Fz"]>=100]
    unloaded=[a for a in data if a["Fz"]<1.e-7]
    ax.scatter([a["angles_deg"][j] for a in unloaded],[a["tau"][j] for a in unloaded],
               c="#0f766e",s=16,label="Forced by no-foot-load condition")
    ax.scatter([a["angles_deg"][j] for a in grounded],[a["tau"][j] for a in grounded],
               c="#be123c",s=16,label="Forced by single support")
    from mpl_toolkits.axes_grid1.inset_locator import inset_axes
    small=inset_axes(ax,width="41%",height="43%",loc="lower left",bbox_to_anchor=(.13,.065,.82,.83),bbox_transform=ax.transAxes,borderpad=0)
    seg=np.linspace(-1.24,-.34,120)
    val=b-k*(np.deg2rad(seg)-ref)
    small.plot(seg,val,lw=.8,color="#1e40af")
    small.scatter([a["angles_deg"][j] for a in unloaded if a["frame_id"]!=h.WHEEL],
                  [a["tau"][j] for a in unloaded if a["frame_id"]!=h.WHEEL],c="#0f766e",s=10)
    small.scatter([a["angles_deg"][j] for a in grounded],[a["tau"][j] for a in grounded],c="#be123c",s=10)
    small.set_xlim(-1.24,-.34)
    small.set_title("Foot poses, detail",fontsize=8,loc="left")
    small.tick_params(labelsize=7)
    ax.set_xlabel("Mirrored relative Pitch (deg)")
    ax.set_ylabel("Required Pitch on distal foot (N m)")
    ax.set_title("Shared nonnegative Pitch stiffness cannot satisfy the fixed-load holds",loc="left",fontsize=11)
    ax.legend(loc="upper center",ncols=2,fontsize=8)
    ax.grid(alpha=.21)
    fig.savefig(OUT/"C_Pitch共用规律冲突.png",dpi=170)
    plt.close(fig)

def main():
    reg=h.read(OUT/"执行登记与输入指纹.json")
    A=h.read(OUT/"A_回归与覆盖.json")
    B=h.read(OUT/"B_联合可行集概要.json")
    C=h.read(OUT/"C_共用规律冲突与缺口证书.json")
    D=h.read(OUT/"D_独立冲突复核.json")
    book=h.journal()
    returns=h.journal("求解返回账.jsonl")
    assert len(book)==len(returns) and all(q["id"]==i+1 and returns[i]["id"]==i+1 for i,q in enumerate(book))
    call=Counter(q["package"] for q in book)
    outcomes=Counter((v["package"],str(v["status"])) for v in returns)
    assert len(book)<=800 and all(call[k]<=v for k,v in h.LIMIT.items())
    assert all(h.sha(Path(p))==v for p,v in registered_runtime(None)["source_hashes"].items())
    assert len(csvrows("A_逐帧踝角载荷与力矩.csv"))==72 and A["poses"]==36
    checked=csvrows("C_自由与松弛规律逐帧检验.csv")
    assert len(checked)==36 and all(float(x["max_abs_residual_Nm"])<=C["upper"]["min_gap_Nm"]+1.e-7 for x in checked)
    path=OUT/"B_边界接触力见证"
    archive={}
    for k,w in B["frames_directions"]:
        j=path/(k.replace("/","_")+".json")
        item=h.read(j)
        assert w==sum(q["status"]==0 for q in item["supports"])
        with np.load(j.with_suffix(".npz")) as vv:
            for d in item["supports"]:
                if d["status"]!=0:
                    continue
                raw=vv[d["force_vector_key"]]
                Q=vv["joint_moment_offset_shared_Nm"]+vv["joint_moment_map_shared"]@raw
                assert np.max(np.abs(Q-d["witness"]["tau_shared_Nm"]))<1.e-7
                assert abs(np.dot(d["direction"],Q)-d["support_Nm"])<1.e-7
                assert abs(d["support_dual_Nm"]-d["support_Nm"])<1.e-6
        archive[k]=item
    h.tab("B_单脚投影范围摘要.csv",bounds_summary(archive))
    plot_projections(archive,reg)
    plot_gap(reg,C,D)
    support_rows=csvrows("B_四维联合边界与支持面.csv")
    q=dict(used=len(book),by_package={k:call[k] for k in h.LIMIT},
           status_by_package={k:{s:v for (kk,s),v in outcomes.items() if kk==k} for k in h.LIMIT},
           cumulative=h.START+len(book),global_budget=24000,project_promoted=0,
           A_checked_poses=A["poses"],B_solved_directions=B["total_supports"],
           B_checked_poses=len(archive),minimum_independent_gap_Nm=D["dual_simplex_gap_Nm"],
           C_min_gap_raw_lower_upper_Nm=C["min_gap_interval_Nm"],C_min_gap_interval_Nm=[C["lower"]["min_gap_Nm"]-1.e-9,C["upper"]["min_gap_Nm"]+1.e-9],C_free_exact_pass_count=C["free_number_feasible"],
           C_same_angles=C["same_count"],C_near_with_large_load_change=C["near_count"],
           checked_zero_states=len(csvrows("D_零载重力与所需保持矩.csv")),


           AA2_touching_support_rows=sum(t["AA2_assumed_combo_at_limit"]=="True" for t in support_rows),
           no_new_pose_or_CAD=True,stop="提交三方联合审核")
    q["max_B_certificate_residuals"]={
        f:max(abs(d[f]) for v in archive.values() for d in v["supports"] if d["status"]==0)
        for f in ("dual_primal_difference_Nm","dual_stationarity")}
    (OUT/"阶段验收与总账.json").write_text(json.dumps(q,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(q,ensure_ascii=False),flush=True)

if __name__=="__main__":
    main()




