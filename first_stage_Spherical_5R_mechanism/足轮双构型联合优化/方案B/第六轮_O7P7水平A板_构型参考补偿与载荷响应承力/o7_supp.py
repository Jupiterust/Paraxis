"""Fixed-pose preregistered O7P7 compensation and load-path screening."""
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
H3=BASE/"第六轮_O7P7水平足板_第三阶段足踝力矩需求与被动可行性"
G1=BASE/"第六轮_F1足踝支承装配_独立复核"/"F1G_三方审核机读.json"
SOLID=BASE/"第六轮_O7P7-AA2工程裕量与实体交接"/"SolidWorks_AA2实体边界"
OC=SOLID/"Parts"/"AA2_OC.SLDPRT"
TASKS=BASE/"第六轮_任务书待联合审核"
STEM="Paraxis_O7P7水平A板足踝构型参考补偿与载荷响应承力"
TASK=TASKS/(STEM+"_正式执行任务书_v1.0_待三方签批.md")
SIGN=TASKS/(STEM+"_v1.0_三方签批记录.md")
sys.path.insert(0,str(H3))
import hp3 as stage
hp,u,rm,n,jm=stage.hp,stage.u,stage.rm,stage.n,stage.jm
WHEEL=stage.WHEEL
PRIMARY=[stage.E0,*stage.GROUNDS]
KEYS=[*PRIMARY,*stage.LIFTS,WHEEL]
PIVOT_SITES=np.array([.023,.006,-.042])  # inside positive F1 pad, top of the plate
OC_FRACTION=.75
GRAV=9.81
LIMIT=dict(A=40,B=100,C=100,D=240,E=120)
START=11644
TOL=1.e-7
AX=stage.INDEX

def read(p):
    return hp.read(p)

def save(name,data):
    (OUT/name).write_text(json.dumps(norm(data),ensure_ascii=False,indent=2)+"\n",encoding="utf-8")

def norm(obj):
    if isinstance(obj,np.ndarray):
        return obj.tolist()
    if isinstance(obj,np.generic):
        return obj.item()
    if isinstance(obj,(list,tuple)):
        return [norm(v) for v in obj]
    if isinstance(obj,dict):
        return {k:norm(v) for k,v in obj.items()}
    return obj

def tab(name,data):
    data=norm(data)
    with (OUT/name).open("w",encoding="utf-8-sig",newline="") as f:
        W=csv.DictWriter(f,fieldnames=list(data[0]))
        W.writeheader()
        for obj in data:
            W.writerow({k:json.dumps(v,ensure_ascii=False) if isinstance(v,(list,dict)) else v for k,v in obj.items()})

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def register():
    x=read(H3/"阶段验收与总账.json")
    assert x["cumulative"]==START
    seal=sha(TASK)
    assert seal=="9e71414e0efbb9d531b119eff27d459ba378338a553dbea5788372585f6db897"
    assert seal.upper() in SIGN.read_text(encoding="utf-8-sig")
    m=read(H3/"阶段交付_SHA256.json")
    assert len(m)==52 and all(sha(H3/f)==v for f,v in m.items())
    shapes=read(hp.HP/"HP_轮廓与连续材料.json")["HPT_slot32"]
    pads=shapes["installed_pads"]
    x,y,z=PIVOT_SITES*1000
    lo1,lo2,hi1,hi2=pads["positive_F1_post_pad"]["extent_mm"]
    assert lo1<x<hi1 and lo2<y<hi2 and z==-42
    record=dict(preflight=datetime.now().astimezone().isoformat(),phase3_manifest_verified=len(m),
        inputs={str(p):sha(p) for p in (TASK,SIGN,H3/"阶段交付_SHA256.json",H3/"第三阶段三方联合结项归档记录.md",
                   G1,OC,hp.HANDOFF,hp.HP/"HP_轮廓与连续材料.json",Path(hp.__file__),Path(stage.__file__),
                   Path(hp.D.m.__file__),Path(hp.D.geo.__file__),Path(__file__))},
        tasks=LIMIT,initial=START,hard_budget=600,stage_A_frames=KEYS,screen_frames=PRIMARY,
        numerical_seed="deterministic LP; no random starts",
        B={"OC_reference_fraction":OC_FRACTION,"left_sole_pad_anchor_local_m":PIVOT_SITES,
           "mirror_polar_y":True,"travel_domain":"unbounded in deliberately relaxed analytic/LP screen; actual min-max lengths reported, no manufactured capacity assumed",
           "parameters":"one guided bidirectional spring shared, preload signed, stiffness nonnegative, no arbitrary numerical bound; relaxed signed force per foot only for exclusion comparison",
           "neutral_length":"left/ right mean E0 length","diagnostic_rule":"exact joint LP and relaxed min max four-axis gap with unchanged contact and up to 11.16 Nm; minimum force per frame at 064 analytically",
           "mass":"no adequate design/mass witness; two-layer assessment via necessary required pivot torques and target mass allowances; optional engineering estimate clearly separate"},
        C={"site":"two footprint seats with a single shared 1D axial guided carriage along local sole normal; positive F1 seat x=23 mm used for trigger envelope; evaluate at height-fixed reserve",
           "parameters":"finite positive k, strictly positive initial take-up (at h=0 no contact on holding stop), no pre-latched states, preloads identical; explicit lock free while gap positive",
           "stroke_probes":"0.05, 0.25, 1 mm, sensitivity only, not frozen tolerances or recommended geometry",
           "diagnostic_rule":"series load via sole/pad; solve contact, trigger and stroke compatibility algebraically, test any hypothetical closed Pitch face separately and state limits"},
        E="central differences at 1e-5 and 3e-6 rad plus end virtual-work audit; independent dual simplex / analytic forced-wrench certificates",
        retry="LP time limit 18s, one alternate method only on a status outside optimal or infeasible")
    save("执行前登记与输入指纹.json",record)
    return record

def ledger():
    p=OUT/"求解调用账.jsonl"
    return [json.loads(v) for v in p.read_text(encoding="utf-8").splitlines()] if p.exists() else []

def stream(name,record):
    with (OUT/name).open("a",encoding="utf-8") as f:
        f.write(json.dumps(record,ensure_ascii=False)+"\n")
        f.flush()
        os.fsync(f.fileno())

def run(pack,name,p,method="highs-ipm",retry=False):
    rows=ledger()
    local=sum(a["pack"]==pack for a in rows)
    assert local<LIMIT[pack] and len(rows)<600 and START+len(rows)<24000
    rec=dict(id=len(rows)+1,pack=pack,seq=local+1,label=name,method=method,retry=retry,
             time=datetime.now().astimezone().isoformat())
    stream("求解调用账.jsonl",rec)
    status="exception"
    try:
        r=linprog(p["c"],A_eq=p["eq"],b_eq=p["b"],A_ub=p["ub"],b_ub=p["u"],bounds=p["bounds"],
                  method=method,options=dict(time_limit=18,primal_feasibility_tolerance=1e-9,
                                             dual_feasibility_tolerance=1e-9))
        status=int(r.status)
    finally:
        stream("求解返回账.jsonl",dict(rec,status=status,end=datetime.now().astimezone().isoformat()))
    if r.status not in (0,2) and not retry:
        return run(pack,name+"/retry",p,"highs-ds" if method=="highs-ipm" else "highs-ipm",True)
    return r

def input_cases():
    H,source=stage.load_source()
    cfg,bd=u.setup()
    spec=jm.e.spec()
    assert spec["id"]=="AA2"
    return {k:stage.build(k,source,H,cfg,bd,spec) for k in KEYS},source,spec

def attach(s,j):
    st=s["st"]; v=st["st"]
    E=st["E"][j]; C=v["xyz"][j,0]; hip=v["hip"][j]
    loc=PIVOT_SITES*np.array([1,1 if j==0 else -1,1])
    A=hip+OC_FRACTION*(C-hip)
    B=st["stance"][j]+st["orientation"][j]@loc
    L=np.linalg.norm(B-A); vec=(B-A)/L
    J=np.asarray(v["J"])[j]; AA=np.asarray(v["AA"])[j]; dec=np.asarray(v["dec"])[j]
    dA=OC_FRACTION*J[0]@dec.T
    dB=(J[3]+np.cross(AA.T,B-E).T)@dec.T
    dX=dB-dA
    # Positive axial tension. Spatial force on B = -t*u, on A = +t*u.
    tau=np.einsum("ij,ij->i",st["axes"][j],np.cross(B-st["base"][j],-vec))
    Q_A=vec@dA
    Q_B=-vec@dB
    Q=Q_A+Q_B
    assert max(abs(Q+vec@dX))<1e-12
    assert abs(np.linalg.norm(A-hip)-OC_FRACTION*.38129542519976195)<1e-8
    return dict(A=A,B=B,E=E,local_sole_anchor=loc,L=L,vec=vec,Q_A=Q_A,Q_B=Q_B,Q=Q,tau=tau,
                J_A=dA,J_B=dB,roll_pitch_axes=st["axes"][j,:2],roll_pitch_pivots=st["base"][j,:2],
                forceA_per_N=vec,forceB_per_N=-vec)

def independent(s,j,row):
    st=s["st"]; v=st["st"]
    q0=np.asarray(v["q"]); body=v["gg"]["world_R"][0]; hip=v["hip"][j]
    des=st["design"]; d=v["dec"][j]
    CPE=n.chart_of(st)["rot"][j]
    local=CPE.T@(row["B"]-row["E"])
    from scipy.spatial.transform import Rotation
    def endpoints(q):
        pt,nn,ok=hp.D.m.leg_geometry(des,q)
        assert all(ok)
        xyz=pt[j]@body.T+hip
        x=xyz[3]-xyz[0];x/=np.linalg.norm(x)
        y=-nn[j]@body.T
        R=np.column_stack([x,y,np.cross(x,y)])
        return hip+OC_FRACTION*(xyz[0]-hip),xyz[3]+R@local
    aa,bb=endpoints(q0)
    assert max(abs(aa-row["A"]))<1e-9 and max(abs(bb-row["B"]))<1e-9
    tests=[]
    for h in (1.e-5,3.e-6):
        Q=np.zeros(4);u0=row["vec"];tau=[]
        for i in range(4):
            dq=np.zeros_like(q0)
            dq[j]=(d.T[:,i]*h).reshape(2,2)
            a1,b1=endpoints(q0+dq);a2,b2=endpoints(q0-dq)
            Q[i]=-(np.linalg.norm(b1-a1)-np.linalg.norm(b2-a2))/(2*h)
        for a,p in zip(st["axes"][j],st["base"][j]):
            arm=row["B"]-p
            b1=p+Rotation.from_rotvec(h*a).apply(arm)
            b2=p+Rotation.from_rotvec(-h*a).apply(arm)
            tau.append(-(np.linalg.norm(b1-row["A"])-np.linalg.norm(b2-row["A"]))/(2*h))
        e=max(abs(Q-row["Q"]));f=max(abs(np.asarray(tau)-row["tau"]))
        assert max(e,f)<2.e-7,(s["key"],j,e,f,Q,row["Q"])
        tests.append(dict(step_rad=h,error_motor_per_N=e,error_local_per_N=f,No_Numerical_Solver=True))
    return tests

def frames(systems,src,spec):
    history=read(H3/"C_共用规律冲突与缺口证书.json")
    assert abs(history["lower"]["min_gap_Nm"]-7.939074135720788)<1e-9
    rows=[];fits={};zero=[]
    for key in KEYS:
        s=systems[key];q=stage.check(s,s["x"]); cert=src[key]["cert"]
        assert max(abs(q["tau_physical_RPY_Nm"]-cert["ankle_signed_Nm"]).ravel())<1e-7
        assert max(abs(q["legs_Nm"]-cert["leg_net_Nm"]))<1e-7
        fits[key]=[]
        for j,side in enumerate("LR"):
            z=attach(s,j); s0=s["st"]; fits[key].append(z)
            fz=q["foot_force_world_N"][j,2]
            if abs(fz)<TOL:
                static=stage.zero_static(s,j)
                zero.append(dict(frame_id=key,side=side,
                   required_RPY_Nm=static["positive_retaining_needed_Nm"],foot_ground_gap_mm=1000*s0["pressure_lowest_m"][j]))
            rows.append(dict(frame_id=key,physical_leg=side,foot_ground_Fz_N=fz,
                local_RPY_deg=np.rad2deg(s0["angles"])[j],required_physical_RPY_Nm=q["tau_physical_RPY_Nm"][j],
                baseline_leg_torques_Nm=q["legs_Nm"][j*4:j*4+4],baseline_leg_margin_Nm=q["leg_margin_Nm"],
                A_OC_world_mm=z["A"]*1000, B_sole_world_mm=z["B"]*1000,L_mm=z["L"]*1000,
                RP_eff_arm_mm=z["tau"][:2]*1000, yaw_arm_mm=z["tau"][2]*1000,
                forceA_per_t_N=z["forceA_per_N"],forceB_per_t_N=z["forceB_per_N"],
                OC_Q_Nm_per_N=z["Q_A"],foot_Q_Nm_per_N=z["Q_B"],sum_Q_Nm_per_N=z["Q"],
                pivot_world_mm=z["roll_pitch_pivots"]*1000,axis=z["roll_pitch_axes"],
                serial_support_normal_axis=s0["orientation"][j][:,2],
                series_fixture_undeformed_same_frozen_position_mm=0.0,
                F1_known_block=any(k["physical_leg"]==side for k in src[key]["arc"]["F1_observed_blocks"]),
                numerical_closure_mm=1000*s0["closure_m"],base_residuals=q["residuals"]))
    tab("A_两路线同帧机械输入与基线.csv",rows)
    save("A_归档零载重力需求.json",zero)
    return fits


def spring_lp(systems,fits,pack,exact,method="highs-ipm",relax_each=False):
    # Optimization variables per frame are the archived contact grid plus the
    # original leg-torque epigraph. Add preload and slope, or independent t_i for a lower bound.
    names=PRIMARY
    models=[systems[k]["mat"] for k in names]
    counts=[len(p["obj"]) for p in models]
    offsets=np.cumsum([0]+counts)
    tail=7 if relax_each else 3
    full=offsets[-1]+tail
    nn=offsets[-1]
    offset_e=full-1
    m0=np.mean([v["L"] for v in fits[stage.E0]])
    ub=[]; eq=[]; bs=[];us=[]; bs_only=[]
    for i,k in enumerate(names):
        s=systems[k];m=s["mat"];row=m["point_count"]*8;dim=counts[i]
        ix=slice(offsets[i],offsets[i+1])
        Q=np.zeros((8,tail)); R=np.zeros((4,tail))
        for j,a in enumerate(fits[k]):
            factor=np.zeros(tail)
            if relax_each:
                factor[2*i+j]=1.
            else:
                factor[:2]=[1.,(a["L"]-m0)*1000.]
            Q[4*j:4*j+4]=a["Q"][:,None]*factor
            R[2*j:2*j+2]=a["tau"][:2,None]*factor
        # The last 16 rows of the original block immediately follow the friction rows.
        # Insert the two moving endpoints' virtual work once. All other rows retained.
        Vu=np.zeros((len(m["u"]),tail))
        Vu[row:row+8]=Q
        Vu[row+8:row+16]=-Q
        ub.append(sparse.hstack([sparse.csr_matrix((len(m["u"]),offsets[i])),m["ub"],
              sparse.csr_matrix((len(m["u"]),nn-offsets[i+1])),sparse.csr_matrix(Vu)],format="csr"))
        us.extend(m["u"])
        c=sparse.hstack([sparse.csr_matrix((len(m["b"]),offsets[i])),sparse.csr_matrix(m["eq"]),
                sparse.csr_matrix((len(m["b"]),full-offsets[i+1]))],format="csr")
        eq.append(c);bs.extend(m["b"])
        T=-m["qF"][AX]
        a=-m["q"][AX]
        # local axis equilibrium: required minus spring torque = a+T x-R p.
        bases=sparse.hstack([sparse.csr_matrix((4,offsets[i])),sparse.csr_matrix(T),
              sparse.csr_matrix((4,nn-offsets[i+1]))],format="csr")
        for sign in (1.,-1.):
            vr=-sign*R.copy();vr[:,-1]=-1.
            ub.append(sparse.hstack([sign*bases,sparse.csr_matrix(vr)],format="csr"))
            us.extend(-sign*a)
    obj=np.zeros(full); obj[-1]=1.
    bounds=[b for m in models for b in m["bounds"]]
    bounds+= ([(None,None)]*6 if relax_each else [(None,None),(0.,None)])+[(0.,0. if exact else None)]
    prob=dict(c=obj,ub=sparse.vstack(ub,format="csr"),u=np.array(us),
              eq=sparse.vstack(eq,format="csr"),b=np.array(bs),bounds=bounds)
    r=run(pack,"B_OC_"+("per_side_signed" if relax_each else "shared")+("_exact" if exact else "_minimax"),prob,method)
    if not r.success:
        return dict(status=int(r.status),message=r.message,exact=exact,relaxed_individual_forces=relax_each)
    value=[]; vectors={}
    for i,k in enumerate(names):
        s=systems[k]; m=s["mat"];x=r.x[offsets[i]:offsets[i+1]]
        q=stage.fast(s,x)
        leg=np.asarray(q["legs_Nm"]).copy();base=leg.copy()
        tau=np.asarray(q["tau_physical_RPY_Nm"])
        for j,f in enumerate(fits[k]):
            v=r.x[nn+2*i+j] if relax_each else r.x[nn]+r.x[nn+1]*(f["L"]-m0)*1000
            sup=v*f["tau"]
            leg[4*j:4*j+4]-=v*f["Q"]
            value.append(dict(frame_id=k,physical_leg="LR"[j],length_mm=f["L"]*1000,
              tensile_force_signed_N=v,spring_physical_RPY_Nm=sup,required_physical_RPY_Nm=tau[j],
              difference_RP_sup_minus_required_Nm=(sup-tau[j])[:2],
              required_original_Yaw_lock_on_distal_Nm=tau[j,2],
              new_Yaw_lock_on_distal_Nm=(tau[j]-sup)[2],
              OC_mount_force_world_N=v*f["forceA_per_N"],sole_mount_force_world_N=v*f["forceB_per_N"],
              OC_virtual_joint_Nm=-v*f["Q_A"],sole_virtual_joint_Nm=-v*f["Q_B"],
              legs_original_same_grid_Nm=base,legs_after_remote_Nm=leg.copy(),
              total_reaction_E_if_OC_attachment_excluded_N=q["E_force_on_CPE_N"][j]+v*f["forceB_per_N"],
              total_reaction_E_moment_if_OC_attachment_excluded_Nm=q["E_moment_on_CPE_Nm"][j]+np.cross(f["B"]-f["E"],v*f["forceB_per_N"]),
              force_error_bound=q["residuals"]["eq"],local_demand_pressure_kPa=q["peak_pressure_kPa"],
              normal_left_right_N=q["foot_force_world_N"][:,2],CoP_edges_mm=q["CoP_edge_mm"],friction=q["friction_facet_fraction"]))
        assert max(abs(leg))<=11.16+1e-7
        residual=11.16-max(abs(leg))
        for z in value[-2:]:
            z["legs_after_remote_Nm"]=leg.copy()
            z["leg_margin_Nm"]=residual
        vectors[str(i)]=x
    eq_error=max(abs(prob["eq"]@r.x-prob["b"]))
    ub_error=max(0.,max(prob["ub"]@r.x-prob["u"]))
    e=r.x[-1]
    assert max(eq_error,ub_error)<TOL
    assert abs(max(abs(v) for t in value for v in t["difference_RP_sup_minus_required_Nm"])-e)<TOL
    return dict(status=0,exact=exact,relaxed_individual_forces=relax_each,spring_E0_reference_length_mm=1000*m0,
                parameter=r.x[nn:-1],parameter_order="per frame/leg signed N" if relax_each else "preload [N], stiffness [N/mm]",
                min_max_demand_gap_Nm=e,eq_residual=eq_error,ub_residual=ub_error,rows=value,force_vectors=vectors,
                interpretation="joint-moment balance relaxed solely to bound the missing torque; no hidden supplementary torque")

def max_direct_lower(systems,fits):
    out=[]
    for k in stage.GROUNDS:
        s=systems[k];q=stage.fast(s,s["x"])
        for j,b in enumerate(fits[k]):
            v=b["tau"][:2]
            need=q["tau_physical_RPY_Nm"][j,:2]
            # Distance to the line generated by any freely signed scalar force in l-infinity.
            er=abs(v[0]*need[1]-v[1]*need[0])/sum(abs(v))
            choose=need[1]/v[1] if abs(v[1])>1e-12 else None
            out.append(dict(frame_id=k,physical_leg="LR"[j],forced_RP_Nm=need,arm_mm=v*1000.,
                         minimum_signed_force_independent_gap_Nm=er,
                         hypothetical_pitch_exact_axial_force_N=choose,
                         actual_Roll_if_matching_Pitch_Nm=None if choose is None else v[0]*choose,
                         leg_delta_if_matching_pitch_Nm=None if choose is None else -b["Q"]*choose,
                         magnitude_of_pitch_Nm=abs(need[1])))
    return out

def load_path(systems,fits,src):
    # Direct serial axial guided support. Holding is a unilateral locally mounted
    # Pitch stop, enabled only by positive take-up; its force capacity is not set by trigger force.
    rows=[]; forces=[]; f1=read(G1)
    assert f1["geometry"]["axial_interfaces_preserved"]
    for key in KEYS:
        s=systems[key];q=stage.fast(s,s["x"]);st=s["st"]
        for j,char in enumerate("LR"):
            # From the distal leaf and its rigidly installed sole-side attachments, not full interface wrench.
            zero=stage.zero_static(s,j)
            weight=zero["distal_mass_kg_by_axis"][0]*GRAV
            Fz=q["foot_force_world_N"][j,2]
            # The series spring with zero stroke has a shared pretension f0. 0 at
            # unloaded states is the most permissive point if tension bypass allowed.
            compress=Fz-weight
            signed=q["tau_physical_RPY_Nm"][j]
            limb=abs(st["axes"][j,1]@np.cross(fits[key][j]["B"]-st["base"][j,1],
                                              st["orientation"][j][:,2]))
            closure_norm=max(abs(st["orientation"][j][:,2]-[0,0,1]))
            w=q["wheel_world_N"] if key==WHEEL else None
            forces.append(dict(frame_id=key,physical_leg=char,seat_basis="positive and negative F1 seat footprints, shared normal guide",
                ground_Fz_N=Fz,foot_side_gravity_N=weight,signed_force_into_series_guided_pad_N=compress,
                compression_domain_fixed_mm=[0.,0.],gap_initial="strictly positive (symbolic h>0)",
                unilateral_gap_remainder="h (>0), congruence unchanged",locked_Pitch_contact_force_N=0.,
                return_mechanism="compression spring releases stop at h>0; tension restraint carries distal weight",
                required_RP_Nm=signed[:2],uncovered_RP_Nm=signed[:2],
                yaw_reaction_on_CPE_Nm=-signed[2],
                hypothetical_vertical_hold_effective_Pitch_arm_mm=limb*1000,
                hypothetical_normal_stop_force_N=abs(signed[1])/limb if limb>1e-12 else None,
                normal_axis_horizontal_error=closure_norm,
                zero_contact_confirmed=abs(Fz)<1e-7,
                body_foot_clearance_mm=st["pressure_lowest_m"][j]*1000,
                wheels_reaction_N_if_any=w,
                rule_status="blocked: positive mechanical gap cannot close in frozen interface"))
            for dz in (.05,.25,1.):
                forces[-1].setdefault("stroke_sensitivity",[]).append(dict(needed_stroke_mm=dz,relative_E_to_sole_change_mm=dz,
                          nominal_ground_plane_change_mm_if_ankle_reference_fixed=dz,
                          stiffness_kN_per_mm_if_full_load_delta_at_that_stroke=Fz/(1000*dz) if Fz>0 else None))
    # Disjoint E0 half-load and single-support force, same zero-stroke and a common preload.
    more=[]
    for key in stage.GROUNDS:
        p=[r for r in forces if r["frame_id"]==key];a,b=sorted(p,key=lambda x:x["ground_Fz_N"])
        dt=b["signed_force_into_series_guided_pad_N"]-a["signed_force_into_series_guided_pad_N"]
        assert abs(dt-147.15)<TOL,dt
        more.append(dict(frame_id=key,two_feet_are_on_ground=True,normal_share_gap_N=dt,
            load_side=b["physical_leg"],zero_side=a["physical_leg"],
            geometric_input_each_mm=0.,permitted_state="both open at δ=0 with h>0",
            loaded_pitch_missing_Nm=b["uncovered_RP_Nm"][1],
            unloaded_pitch_missing_Nm=a["uncovered_RP_Nm"][1],
            deltaV_source="external contact does no extra work under zero virtual trigger displacement; stored spring cannot be engaged by force label"))
    tab("C_真实支承触发与承力缺口.csv",forces)
    tab("C_左右064相容性反证.csv",more)
    return dict(qualified=False,stop="相容性使增量压缩为零，正间隙单边挡止力归零",
                rows=forces,independent=more,
                mass_layer="局部质量不会把零行程变为闭合；有效候选及硬件容量尚无依据")


def mass_layer(systems,fits,probe_mass_per_end=.01):
    # Reallocate an explicitly hypothetical symmetric addition at the two
    # defined attachment ports. It bounds mass sensitivity without assuming a stock item.
    out={};summary=[]
    for k in PRIMARY:
        s=systems[k]; st=s["st"]; old=s["hw"]; mat=s["mat"]
        npt=mat["point_count"]; dG=np.zeros(8); dq=np.zeros(6)
        dE_f=np.zeros((2,3));dE_m=np.zeros((2,3))
        dFirst=np.zeros(3); assigned=[]
        fg=np.array([0,0,-GRAV*probe_mass_per_end])
        chassis=old["reduced_fixed_body_world_com_m"]
        for j,a in enumerate(fits[k]):
            dG[j*4:(j+1)*4]=a["J_A"].T@fg+a["J_B"].T@fg
            dq[j*3:(j+1)*3]=np.einsum("ij,ij->i",st["axes"][j],np.cross(a["B"]-st["base"][j],fg))
            dE_f[j]=fg
            dE_m[j]=np.cross(a["B"]-a["E"],fg)
            dFirst+=probe_mass_per_end*(a["A"]+a["B"]-2*chassis)
            assigned.append(dict(physical_leg="LR"[j],OC_mount_assumed_kg=probe_mass_per_end,
                sole_mount_assumed_kg=probe_mass_per_end,OC_CoM_world_m=a["A"],sole_CoM_world_m=a["B"],
                local_OC_CoM_m=[OC_FRACTION*.38129542519976195,0,0],local_sole_CoM_m=a["local_sole_anchor"]))
        dCg=dFirst/15
        new_cm=old["CoM_world_m"]+dCg
        # Base eq takes moments about the model CoM, so the shift propagates
        # as subtraction of cross(dCg, F) in each contact column.
        eq=mat["eq"].copy()
        for i,p in enumerate(mat["points"]):
            eq[3:6,3*i:3*i+3]-=hp.D.cross_matrix(dCg)
        gains=mat["u"].copy()
        cut=8*npt
        gains[cut:cut+8]-=dG;gains[cut+8:cut+16]+=dG
        # Frozen rc adds exactly eight actuator rows then two 32-row envelopes.
        layout_pitch=len(gains)-72-4
        assert layout_pitch>cut+16
        gains[layout_pitch:layout_pitch+4]=mat["u"][layout_pitch:layout_pitch+4]+np.r_[-dq[[1,4]],dq[[1,4]]]
        first=layout_pitch+4
        for h,j in enumerate((0,1,3,4)):
            gains[first+2*h]+=dq[j];gains[first+2*h+1]-=dq[j]
        ang=(np.arange(32)+.5)*2*np.pi/32
        W=np.column_stack([np.cos(ang),np.sin(ang)])/np.array([5,21])
        for j in range(2):
            gains[first+8+32*j:first+8+32*(j+1)]+=W@dq[3*j:3*j+2]
        mat2=dict(mat,eq=eq,u=gains,gravity=mat["gravity"]+dG,q=mat["q"]+dq,cm=new_cm)
        hw=dict(old,CoM_world_m=new_cm,first_moment_kgm=old["first_moment_kgm"]+dFirst,
                remaining_after_kg=old["remaining_after_kg"]-4*probe_mass_per_end,
                extra_at_E_force_N=old["extra_at_E_force_N"]+dE_f,extra_at_E_couple_Nm=old["extra_at_E_couple_Nm"]+dE_m)
        out[k]=dict(s,mat=mat2,hw=hw,a=-mat2["q"][AX]*stage.SIGNS)
        summary.append(dict(frame_id=k,mass_case="only monopoint mount load sensitivity, no released hardware",
                            disposition="AA2 parts retained, no manufactured guide mass estimate",
                            assumed_mount_masses=assigned,delta_body_budget_kg=-4*probe_mass_per_end,
                            body_compensation_centroid_m=chassis,new_mass_kg=15.0,first_moment_delta_kg_m=dFirst,
                            max_joint_gravity_delta_Nm=max(abs(dG)),new_reserve_kg=hw["remaining_after_kg"],
                            gravity_delta_eight_Nm=dG,gravity_delta_local_RPY_Nm=dq.reshape(2,3)))
    return out,summary

def main():
    reg_file=OUT/"执行前登记与输入指纹.json"
    reg=read(reg_file) if reg_file.exists() else register()
    assert len(ledger())==0,"run in new output directory to preserve the call ledger"
    assert all(sha(Path(p))==v for p,v in reg["inputs"].items())
    systems,src,spec=input_cases()
    fit=frames(systems,src,spec)
    aud=[]
    for k in KEYS:
        for j,b in enumerate(fit[k]):
            aud.extend(dict(frame_id=k,physical_leg="LR"[j],**v) for v in independent(systems[k],j,b))
    tab("E_两端虚功独立差分.csv",aud)
    low=max_direct_lower(systems,fit)
    tab("B_单个支链双轴必要条件.csv",low)
    ex=spring_lp(systems,fit,"B",True)
    mm=spring_lp(systems,fit,"B",False)
    free=spring_lp(systems,fit,"B",False,relax_each=True)
    assert ex["status"]==2 and mm["status"]==0 and free["status"]==0
    probe,mass=mass_layer(systems,fit)
    tab("B_假设增件质量与一阶矩账.csv",mass)
    ex2=spring_lp(probe,fit,"B",True)
    mm2=spring_lp(probe,fit,"B",False)
    assert ex2["status"]==2 and mm2["status"]==0
    c=load_path(systems,fit,src)
    alt=spring_lp(systems,fit,"E",True,"highs-ds")
    altGap=spring_lp(systems,fit,"E",False,"highs-ds")
    assert alt["status"]==2 and altGap["status"]==0 and abs(altGap["min_max_demand_gap_Nm"]-mm["min_max_demand_gap_Nm"])<1e-7
    legs=[]
    for a in (("冻结AA2质量",mm),("假设增件质量",mm2),("允许六个独立力",free)):
        for r in a[1]["rows"]:
            legs.append(dict(case=a[0],**r))
    tab("B_E0双侧064配对力矩内力及八轴.csv",legs)
    save("B_两层质量构型补偿见证.json",dict(frozen_exact=ex,frozen_minimax=mm,independent_force_relaxation=free,
          sensitivity_exact=ex2,sensitivity_minimax=mm2,hold_analytic=low))
    save("C_载荷响应相容性账.json",c)
    save("E_独立复核证书.json",dict(alternate_exact=alt,alternate_minimax=altGap,
          analytic_individual_gaps=low,load_path_analytic=c["independent"],virtual_work_max_m_per_N=max(max(r["error_motor_per_N"],r["error_local_per_N"]) for r in aud)))
    count=Counter(a["pack"] for a in ledger())
    ret=[json.loads(z) for z in (OUT/"求解返回账.jsonl").read_text(encoding="utf-8").splitlines()]
    assert len(ret)==len(ledger()) and [r["id"] for r in ret]==[r["id"] for r in ledger()]
    save("专项验收与调用总账.json",dict(used=len(ret),budget=600,per_pack={k:count[k] for k in LIMIT},
        starts=START,cumulative=START+len(ret),full_r6_budget=24000,robot_candidates_promoted=0,route_promoted=0,
        route_OC_exact=False,route_load_qualified=False,B_min_gap_Nm=mm["min_max_demand_gap_Nm"],
        B_sensitivity_min_gap_Nm=mm2["min_max_demand_gap_Nm"],B_individual_force_relaxed_gap_Nm=free["min_max_demand_gap_Nm"],
        D_started=False,E_recovery_accepted=False,by_status=Counter(r["status"] for r in ret),stop="两条路线受阻，提交三方审核"))
    print("results",mm["min_max_demand_gap_Nm"],mm2["min_max_demand_gap_Nm"],free["min_max_demand_gap_Nm"],count,flush=True)

if __name__=="__main__":
    with n.free_roll_model():
        main()


