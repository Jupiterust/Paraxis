"""Signed three-frame O7P7 active Pitch / passive Roll gate."""
import csv
import hashlib
import itertools
import json
import os
import sys
from collections import Counter
from datetime import datetime
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
import scipy
from scipy import sparse
from scipy.optimize import linprog

OUT=Path(__file__).resolve().parent
ROOT=OUT.parent
H3=ROOT/"第六轮_O7P7水平足板_第三阶段足踝力矩需求与被动可行性"
PRE=ROOT/"第六轮_O7P7水平A板_构型参考补偿与载荷响应承力"
TASKDIR=ROOT/"第六轮_任务书待联合审核"
TASK=TASKDIR/"Paraxis_O7P7水平A板主动Pitch与被动Roll及轻量化AA2对照_正式执行任务书_v1.0_待三方签批.md"
sys.path.insert(0,str(H3))
import hp3 as prior

hp,u,n,rm,rc=prior.hp,prior.u,prior.n,prior.rm,prior.rc
KEYS=[prior.E0,*prior.GROUNDS]
LIMIT=dict(A=40,B=140,C=120,D=80,E=100)
START=11651
EQ_TOL=1e-7
WORK_TOL=1e-6
ROLL=[0,2]
S=np.array([1.,-1.])
DIRECTIONS=[(a,b) for a,b in itertools.product((-1,0,1),repeat=2) if a or b]

def norm(x):
    if isinstance(x,np.ndarray):
        return x.tolist()
    if isinstance(x,np.generic):
        return x.item()
    if isinstance(x,(tuple,list)):
        return [norm(y) for y in x]
    if isinstance(x,dict):
        return {k:norm(v) for k,v in x.items()}
    return x

def read(p):
    return json.loads(p.read_text(encoding="utf-8-sig"))

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def save(name,obj):
    (OUT/name).write_text(json.dumps(norm(obj),ensure_ascii=False,indent=2)+"\n",encoding="utf-8")

def tab(name,rows):
    rows=norm(rows)
    with (OUT/name).open("w",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        for r in rows:
            w.writerow({k:json.dumps(v,ensure_ascii=False) if isinstance(v,(list,dict)) else v for k,v in r.items()})

def now():
    return datetime.now().astimezone().isoformat(timespec="milliseconds")

def journal(file):
    p=OUT/file
    return [json.loads(s) for s in p.read_text(encoding="utf-8").splitlines()] if p.exists() else []

def append(file,rec):
    with (OUT/file).open("a",encoding="utf-8") as f:
        f.write(json.dumps(norm(rec),ensure_ascii=False)+"\n")
        f.flush()
        os.fsync(f.fileno())

def register():
    original=sha(TASK)
    assert original=="c4694188f0cdfd92aaf644c14e6d3efc9d98f167e8a2edcef1d8cd3189210a00"
    assert "三方同意正式归档" in (PRE/"三方联合结项归档记录.md").read_text(encoding="utf-8-sig")
    assert read(PRE/"专项验收与调用总账.json")["cumulative"]==START
    manifests=[hp.OUT/"阶段交付_SHA256.json",H3/"阶段交付_SHA256.json",PRE/"专项交付_SHA256.json"]
    if not manifests[0].exists():
        manifests[0]=ROOT/"第六轮_O7P7水平足板_第二阶段配载诊断"/"阶段交付_SHA256.json"
    counts=[]
    for manifest in manifests:
        files=read(manifest)
        assert all(sha(manifest.parent/file)==digest for file,digest in files.items())
        counts.append(len(files))
    assert counts==[61,52,21]
    paths=[TASK,*manifests,PRE/"三方联合结项归档记录.md",PRE/"专项验收与调用总账.json",
        H3/"A_逐帧踝角载荷与力矩.csv",Path(prior.__file__),Path(hp.__file__),Path(rc.__file__),
        Path(rm.__file__),hp.HANDOFF,hp.GEO,Path(__file__)]
    rec=dict(model="O7P7-AA2-JM-v1.0, slot_mass, 15 kg, locked local CPE reference",preregistered=now(),
        authorization=dict(source="本对话项目负责人确认：忘记更新了，三方都已签订同意",
            version="v1.0",signing_record_file_checked=False,task_sha256=original),
        calls_start=START,local_budget=LIMIT,overall_budget=480,verified_dependency_counts=counts,
        sources={str(p):sha(p) for p in paths},frames=KEYS,roll_directions=DIRECTIONS,roll_q_reference_rad=0.,
        eq_gap_tolerance_Nm=EQ_TOL,archive_force_tolerance_N=1e-5,archive_moment_tolerance_Nm=WORK_TOL,
        LP_tolerances={"primal":1.e-9,"dual":1.e-9,"timeout_s":16},
        seeds="L/064 全精度两点只作诊断；无随机初值；确定性线性规划",
        primary_model="共同法向载荷、80 kPa、μ0.45、凸包CoP留边、紧行程、腿轴11.16与净Pitch16不变；原双轴AA2个体/组合容量在主路线移除",
        B_plan="24次二维支持；3次自由轴；全帧精确和 L∞；L/R064固定扳手解析校核",
        E_plan="对偶单纯形重新计算全局精确判定和缺口、双侧零Roll与左右064四方向，核对原始角灵敏度",
        retry="单次非最优且非不可行才用另一求解器重试；所有调用计账",
        numpy=np.__version__,scipy=scipy.__version__,python=sys.version)
    save("执行登记与输入指纹.json",rec)
    return rec

def solve(pack,label,pr,method="highs-ipm",retry=False):
    log=journal("求解调用账.jsonl")
    count=sum(v["package"]==pack for v in log)
    assert count<LIMIT[pack] and len(log)<480 and START+len(log)<24000
    key=dict(id=len(log)+1,package=pack,call=count+1,label=label,method=method,retry=retry,time=now())
    append("求解调用账.jsonl",key)
    status="exception"
    try:
        v=linprog(pr["obj"],A_eq=pr["eq"],b_eq=pr["b"],A_ub=pr["ub"],b_ub=pr["u"],
                  bounds=pr["bounds"],method=method,options=dict(time_limit=16,
                      primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9))
        status=int(v.status)
    finally:
        append("求解返回账.jsonl",dict(key,status=status,end_time=now()))
    if status not in (0,2) and not retry:
        return solve(pack,label+"/retry",pr,"highs-ds" if method=="highs-ipm" else "highs-ipm",True)
    return v

def verify_a(s,source,spec):
    arch=source["cert"]
    base=prior.check(s,s["x"])
    for a,b in (("tau_physical_RPY_Nm","ankle_signed_Nm"),("legs_Nm","leg_net_Nm"),("E_force_on_CPE_N","E_force_on_CPE_N"),
            ("E_moment_on_CPE_Nm","E_moment_on_CPE_Nm"),("foot_force_world_N","foot_ground")):
        assert max(abs(np.ravel(np.asarray(base[a])-arch[b])))<1.e-7,(a,b,s["key"])
    independent=hp.direct(s["st"],s["mat"],s["ids"],s["x"],s["hw"],"slot_mass",True)
    fd=rc.independent_added_power(s["st"],s["hw"],None,spec)
    assert fd["motor_error_Nm"]<WORK_TOL and fd["ankle_axis_error_Nm"]<WORK_TOL
    assert independent["checks"]["leg_map_error_Nm"]<WORK_TOL
    assert independent["checks"]["ankle_map_error_Nm"]<WORK_TOL
    assert max(abs(np.ravel(independent["E_moment_on_CPE_Nm"]-base["E_moment_on_CPE_Nm"])))<WORK_TOL
    assert max(abs(np.ravel(independent["E_force_on_CPE_N"]-base["E_force_on_CPE_N"])))<WORK_TOL
    q=np.rad2deg(s["st"]["angles"])
    m=s["mat"]
    cut=8*m["point_count"]
    assert len(m["u"])==cut+16+4+8+4+8+64
    rows=[]
    for j,side in enumerate("LR"):
        role="双足均载" if s["key"]==prior.E0 else "物理承载腿" if base["foot_force_world_N"][j,2]>100 else "触地零载"
        cp=s["st"]["base"][j]
        ax=s["st"]["axes"][j]
        rows.append(dict(path_id=source["arc"]["path_id"],frame_id=s["key"],physical_leg=side,role=role,
            full_pose_m_rad=source["frame"]["pose"],physical_RPY_deg=q[j],mirror_Roll_deg=S[j]*q[j,0],
            required_RPY_Nm=base["tau_physical_RPY_Nm"][j],mirror_roll_Nm=base["tau_shared_Nm"][2*j],
            foot_force_world_N=base["foot_force_world_N"][j],CoP_world_m=base["CoP_world_m"][j],
            E_world_m=s["st"]["E"][j],E_force_on_CPE_N=base["E_force_on_CPE_N"][j],
            E_moment_on_CPE_Nm=base["E_moment_on_CPE_Nm"][j],actual_ankle_pivots_world_m=cp,actual_ankle_axis_world=ax,
            leg_axes_Nm=base["legs_Nm"][4*j:4*j+4],leg_margin_Nm=base["leg_margin_Nm"],
            gravity_FD_axis_max_Nm=fd["ankle_axis_error_Nm"],gravity_FD_motor_max_Nm=fd["motor_error_Nm"],
            independent_virt_leg_Nm=independent["checks"]["leg_map_error_Nm"],
            independent_virt_ankle_Nm=independent["checks"]["ankle_map_error_Nm"],
            force_balance_N=independent["checks"]["force_global_error_N"],moment_balance_Nm=independent["checks"]["moment_global_error_Nm"],
            same_frame_F1_blocks=source["arc"]["F1_observed_blocks"]))
    return rows,base

def candidate(s):
    # Last 72 rows are AA2's per-axis capacities and paired-active polygon.
    # The preceding 4 rows are the required task-wide ±16 N m net Pitch limit.
    m=s["mat"]
    assert len(m["u"])==8*m["point_count"]+104
    return dict(s,mat=dict(m,ub=m["ub"][:-72],u=m["u"][:-72]))

def roll_map(s):
    return s["a"][ROLL],s["T"][ROLL]

def with_eq(p,M,b):
    return dict(p,eq=sparse.vstack([p["eq"],M],format="csr"),b=np.r_[p["b"],b])

def free(s,pack,method):
    m=s["mat"];a,T=roll_map(s)
    p=with_eq(dict(m,obj=np.zeros(len(m["obj"]))),T,-a)
    r=solve(pack,s["key"]+"/free_roll",p,method)
    box=dict(frame_id=s["key"],status=int(r.status),message=r.message)
    if r.success:
        q=prior.check(s,r.x)
        assert max(abs(q["tau_shared_Nm"][ROLL]))<EQ_TOL
        box.update(witness=q,force=r.x)
    return box

def support(s,d,pack,method):
    m=s["mat"];a,T=roll_map(s)
    p=dict(m,obj=-d@T)
    r=solve(pack,s["key"]+"/support/"+str(d),p,method)
    assert r.success,r.message
    q=prior.check(s,r.x)
    h=d@q["tau_shared_Nm"][ROLL]
    dual=r.eqlin.marginals@p["b"]+r.ineqlin.marginals@p["u"]
    dual+=sum(v*a for v,(a,b) in zip(r.lower.marginals,p["bounds"]) if a is not None)
    dual+=sum(v*b for v,(a,b) in zip(r.upper.marginals,p["bounds"]) if b is not None)
    assert abs(h-(d@a-dual))<1.e-7
    return dict(frame_id=s["key"],direction=d,support_Nm=h,outer_bound_Nm=d@a-dual,
        primal_dual_gap_Nm=abs(r.fun-dual),witness=q),r.x

def build_joint(systems,ceiling):
    models=[s["mat"] for s in systems]
    off=np.cumsum([0]+[len(m["obj"]) for m in models])
    N=off[-1]
    ub=sparse.hstack([sparse.block_diag([m["ub"] for m in models],format="csr"),
        sparse.csr_matrix((sum(len(m["u"]) for m in models),3))],format="csr")
    eq=sparse.hstack([sparse.block_diag([m["eq"] for m in models],format="csr"),
        sparse.csr_matrix((sum(len(m["b"]) for m in models),3))],format="csr")
    rows=[]; rhs=[]
    for i,s in enumerate(systems):
        a,T=roll_map(s)
        q=np.asarray(s["st"]["angles"])[:,0]*S
        f=np.column_stack([-np.ones(2),q,-np.ones(2)])
        for sign in (1,-1):
            f2=f.copy();f2[:,:2]*=sign
            rows.append(sparse.hstack([sparse.csr_matrix((2,off[i])),sparse.csr_matrix(sign*T),
                                  sparse.csr_matrix((2,N-off[i+1])),sparse.csr_matrix(f2)],format="csr"))
            rhs.extend(-sign*a)
    new=dict(ub=sparse.vstack([ub,*rows],format="csr"),u=np.r_[np.concatenate([m["u"] for m in models]),rhs],
        eq=eq,b=np.concatenate([m["b"] for m in models]),
        bounds=[v for m in models for v in m["bounds"]]+[(None,None),(0.,None),(0.,ceiling)],
        obj=np.r_[np.zeros(N+2),1.])
    return new,off

def joint(systems,pack,method,ceiling,label):
    p,o=build_joint(systems,ceiling)
    sol=solve(pack,label,p,method)
    data=dict(status=int(sol.status),message=sol.message,max_slack_allowed_Nm=ceiling)
    if not sol.success:
        return data
    b,k,e=sol.x[-3:]
    data.update(preload_Nm=b,stiffness_Nm_per_rad=k,maximum_abs_missing_Nm=e,rows=[],witnesses={})
    for i,s in enumerate(systems):
        x=sol.x[o[i]:o[i+1]]
        q=prior.check(s,x)
        mir=s["st"]["angles"][:,0]*S
        required=q["tau_shared_Nm"][ROLL]
        residual=b-k*mir-required
        assert np.max(abs(residual))<=e+EQ_TOL
        for j,side in enumerate("LR"):
            data["rows"].append(dict(frame_id=s["key"],physical_leg=side,Roll_mirror_rad=mir[j],
              Roll_required_Nm=required[j],Roll_candidate_Nm=(b-k*mir)[j],signed_residual_Nm=residual[j],
              Pitch_required_physical_Nm=q["tau_physical_RPY_Nm"][j,1],Yaw_reaction_on_CPE_Nm=-q["tau_physical_RPY_Nm"][j,2],
              E_force_N=q["E_force_on_CPE_N"][j],E_moment_Nm=q["E_moment_on_CPE_Nm"][j],
              leg_4_Nm=q["legs_Nm"][4*j:4*j+4],leg_margin_Nm=q["leg_margin_Nm"],LP_residuals=q["residuals"]))
        data["witnesses"][s["key"]]=dict(details=q,contacts=x)
    return data

def forced(s):
    q=prior.check(s,s["x"])
    fz=q["foot_force_world_N"][:,2]
    j=int(np.argmax(fz))
    assert abs(fz[j]-147.15)<1.e-7 and abs(fz[1-j])<1.e-7
    st=s["st"]; cm=s["hw"]["CoM_world_m"]
    m=np.cross(cm-st["base"][j,0],[0.,0.,147.15])
    zero=-s["mat"]["q"].reshape(2,3)[:,0]*S
    rr=zero.copy()
    rr[j]-=S[j]*(st["axes"][j,0]@m)
    assert np.max(abs(rr-q["tau_shared_Nm"][ROLL]))<1.e-7
    theta=np.asarray(st["angles"])[:,0]*S
    k=(rr[0]-rr[1])/(theta[1]-theta[0])
    b=rr[0]+k*theta[0]
    assert k>0 and np.max(abs(b-k*theta-rr))<1.e-12
    return dict(frame_id=s["key"],bearing_physical_leg="LR"[j],q_rad=theta,theta_deg=np.rad2deg(theta),tau_Nm=rr,b_Nm=b,k_Nm_per_rad=k,
           closure_mm=1000*st["closure_m"],support_Fz_N=fz,contact_roll_transfer_Nm=rr-zero)

def forced_lp(alg,pack,method,ceiling=None):
    q=np.concatenate([d["q_rad"] for d in alg])
    f=np.concatenate([d["tau_Nm"] for d in alg])
    M=np.column_stack([np.ones(len(q)),-q])
    a=np.column_stack([np.r_[M,-M],-np.ones(len(q)*2)])
    b=np.r_[f,-f]
    r=solve(pack,"two_064_fixed_wrench_minimax" if ceiling is None else "two_064_fixed_wrench_tolerance",
        dict(eq=None,b=None,ub=a,u=b,bounds=[(None,None),(0.,None),(0.,ceiling)],obj=[0.,0.,1.]),method)
    data=dict(status=int(r.status),message=r.message,max_slack_allowed_Nm=ceiling,
              order=[d["frame_id"]+" physical "+s for d in alg for s in "LR"])
    if r.success:
        dual=r.ineqlin.marginals@b
        assert abs(r.fun-dual)<1.e-9
        data.update(params=r.x[:2],gap_Nm=r.x[-1],dual_bound_Nm=dual,
           signed_gaps_Nm=M@r.x[:2]-f,dual_multipliers=r.ineqlin.marginals,
           maximum_angle_roundoff_deg=1e-6,
           max_law_output_error_if_rounded_1e_6_deg_Nm=abs(r.x[1])*np.deg2rad(1e-6))
    return data


def calc():
    registration=OUT/"执行登记与输入指纹.json"
    reg=read(registration) if registration.exists() else register()
    assert all(sha(Path(k))==v for k,v in reg["sources"].items())
    assert not journal("求解调用账.jsonl"),"archive first run; do not silently reset spent calls"
    H,source=prior.load_source()
    cfg,bd=u.setup()
    spec=prior.jm.e.spec()
    assert spec["id"]=="AA2"
    systems=[]
    r0=[]
    contact={}
    for key in KEYS:
        s=prior.build(key,source,H,cfg,bd,spec)
        rows,base=verify_a(s,source[key],spec)
        r0.extend(rows)
        r=candidate(s)
        systems.append(r)
        contact[key]=dict(force_and_leg_epigraph=s["x"],world_contact_m=[p[3] for p in s["mat"]["points"]],
            physical_side_role_band=[p[:3] for p in s["mat"]["points"]],contact_grid_indices=s["ids"],
            roll_a=s["a"][ROLL],roll_T=s["T"][ROLL],baseline=base)
    tab("A_三帧AA2基线与轴反作用.csv",r0)
    for key,row in contact.items():
        np.savez_compressed(OUT/("A_"+key.replace("/","_")+"_逐格.npz"),
             **{k:v for k,v in row.items() if k!="baseline"})
    forces=np.asarray([x["foot_force_world_N"][2] for x in r0]).reshape(3,2)
    assert np.max(abs(forces-[[73.575,73.575],[147.15,0],[0,147.15]]))<1.e-7
    app=[]
    result={}
    for s in systems:
        key=s["key"]
        vectors={}
        result[key]=[]
        for i,d in enumerate(DIRECTIONS):
            d=np.asarray(d,dtype=float);d/=np.linalg.norm(d)
            z,x=support(s,d,"B","highs-ipm")
            v=f"witness_{i:02d}"
            vectors[v]=x
            z["NPZ_key"]=v
            result[key].append(z)
            q=z["witness"]
            app.append(dict(frame_id=key,direction_mirror_L_R=d,inner_witness_Nm=q["tau_shared_Nm"][ROLL],
                 support_outer_Nm=z["outer_bound_Nm"],Pitch_physical_Nm=q["tau_physical_RPY_Nm"][:,1],
                 Yaw_reaction_on_CPE_Nm=-q["tau_physical_RPY_Nm"][:,2],E_force_N=q["E_force_on_CPE_N"],
                 E_moment_Nm=q["E_moment_on_CPE_Nm"],eight_legs_Nm=q["legs_Nm"],leg_margin_Nm=q["leg_margin_Nm"],
                 CoP_edges_mm=q["CoP_edge_mm"],friction_fraction=q["friction_facet_fraction"],
                 solver_residual_Nm=z["primal_dual_gap_Nm"],NPZ_key=v))
        np.savez_compressed(OUT/("B_"+key.replace("/","_")+"_支持向量.npz"),**vectors)
        print("support",key,flush=True)
    tab("B_三帧双脚Roll联合支持界.csv",app)
    save("B_三帧完整边界与扳手.json",result)
    st=[forced(s) for s in systems[1:]]
    l_ref=st[0]
    assert abs(l_ref["k_Nm_per_rad"]-8.476757)<1.e-6 and abs(l_ref["b_Nm"]+1.547671)<1.e-6
    after=st[1]["q_rad"]
    mismatch=l_ref["b_Nm"]-l_ref["k_Nm_per_rad"]*after-st[1]["tau_Nm"]
    independent=np.column_stack([np.ones(4),-np.concatenate([x["q_rad"] for x in st])])
    t=np.concatenate([x["tau_Nm"] for x in st])
    crossfit=[]
    for i,l in enumerate(st):
        for j,r in enumerate(st):
            signed=l["b_Nm"]-l["k_Nm_per_rad"]*r["q_rad"]-r["tau_Nm"]
            crossfit.append(dict(parameter_from=l["frame_id"],test_frame=r["frame_id"],signed_residual_L_R_Nm=signed))
    save("B_双侧064固定扳手与各自参数.json",dict(frames=st,crossfit=crossfit,
       stiffness_difference_Nm_per_rad=st[1]["k_Nm_per_rad"]-st[0]["k_Nm_per_rad"],
       preload_difference_Nm=st[1]["b_Nm"]-st[0]["b_Nm"],
       min_input_move_angle_deg_if_only_one_variable=np.rad2deg(abs(mismatch)/l_ref["k_Nm_per_rad"]),
       unchanged_global_geometry=True))
    free_runs=[free(s,"B","highs-ipm") for s in systems]
    exact=joint(systems,"B","highs-ipm",0.,"shared_exact")
    tol=joint(systems,"B","highs-ipm",EQ_TOL,"shared_with_frozen_tol")
    relax=joint(systems,"B","highs-ipm",None,"shared_minimax")
    save("B_自由Roll与共用弹性三帧筛查.json",dict(free=free_runs,exact=exact,with_frozen_tolerance=tol,minimax=relax))
    assert relax["status"]==0
    tab("B_共用预紧弹性最小缺口逐侧.csv",relax["rows"])
    assert [x["status"] for x in free_runs]==[2,2,2] or [x["status"] for x in free_runs]==[0,2,2]
    assert exact["status"]==2 and tol["status"]==2
    alt=[free(s,"E","highs-ds") for s in systems]
    assert [x["status"] for x in alt]==[x["status"] for x in free_runs]
    ext=joint(systems,"E","highs-ds",0.,"shared_exact_recheck")
    mm=joint(systems,"E","highs-ds",None,"shared_minimax_recheck")
    assert ext["status"]==2 and mm["status"]==0
    dual=forced_lp(st,"E","highs-ds")
    dtol=forced_lp(st,"E","highs-ds",EQ_TOL)
    assert dual["status"]==0 and dtol["status"]==2
    assert abs(dual["gap_Nm"]-mm["maximum_abs_missing_Nm"])<1e-8
    assert abs(dual["gap_Nm"]-relax["maximum_abs_missing_Nm"])<1e-8
    err=[]
    for s,a in zip(systems[1:],st):
        for raw in ((-1,0),(1,0),(0,-1),(0,1)):
            d=np.asarray(raw)
            z,_=support(s,d,"E","highs-ds")
            direct=float(d@a["tau_Nm"])
            assert abs(z["support_Nm"]-direct)<1e-8
            err.append(dict(frame_id=s["key"],direction=d,algebraic_support_Nm=direct,recomputed_support_Nm=z["support_Nm"],
                       difference_Nm=z["support_Nm"]-direct))
    save("E_独立复配与解析下界.json",dict(only_failed_gate_review=True,
         free_status=[x["status"] for x in alt],rechecked_exact=ext,rechecked_minimax=mm,
         forced_lower_and_dual=dual,forced_with_frozen_tolerance=dtol,no_candidate_promotion=True,support_checks=err))
    W=journal("求解调用账.jsonl");V=journal("求解返回账.jsonl")
    assert [x["id"] for x in W]==[x["id"] for x in V]
    n0=Counter(row["package"] for row in W)
    assert not n0["C"] and not n0["D"]
    save("专项验收与调用总账.json",dict(prior=START,used=len(W),total_budget=480,cumulative=START+len(W),R6_limit=24000,
        per_pack={k:n0[k] for k in LIMIT},status=Counter(str(x["status"]) for x in V),
        free_by_frame={x["frame_id"]:x["status"] for x in free_runs},
        roll_exact_status=exact["status"],roll_in_tolerance_status=tol["status"],
        minimum_max_gap_Nm=relax["maximum_abs_missing_Nm"],fixed_wrench_lower_bound_Nm=dual["gap_Nm"],
        C_started=False,D_started=False,E_only_independent_failed_gates=True,promoted_robot=0,
        stop="两种共用Roll均未通过，停在首道三帧筛查"))
    print("decision",len(W),n0,relax["maximum_abs_missing_Nm"],dual["gap_Nm"],mismatch,flush=True)

if __name__=="__main__":
    with n.free_roll_model():
        calc()

