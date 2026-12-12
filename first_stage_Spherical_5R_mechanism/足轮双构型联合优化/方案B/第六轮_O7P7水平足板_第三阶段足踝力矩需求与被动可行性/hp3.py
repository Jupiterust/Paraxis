"""O7P7-A sole signed ankle torque and finite passive law diagnostics."""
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
BASE=OUT.parent
P2=BASE/"第六轮_O7P7水平足板_第二阶段配载诊断"
TASKS=BASE/"第六轮_任务书待联合审核"
STEM="Paraxis_O7P7水平足板专项_第三阶段足踝力矩需求与被动可行性"
TASK=TASKS/(STEM+"正式执行任务书_v1.0_待三方签批.md")
SIGN=TASKS/(STEM+"_v1.0_三方签批记录.md")
sys.path.insert(0,str(P2))
import hp_load as hp
u,rc,rm,n,jm=hp.u,hp.rc,hp.rm,hp.n,hp.jm
WHEEL=hp.WHEEL
GROUP="slot_mass"
E0="C-L-balanced-2/L/000"
GROUNDS=["C-L-balanced-2/L/064","C-R-balanced-2/R/064"]
LIFTS=["C-L-balanced-2/L/080","C-R-balanced-2/R/080"]
LIMIT=dict(A=60,B=320,C=240,D=180)
START=11307
EXACT_DEG=1.e-6
NEAR_DEG=.5
DELTA_FZ=10.
TAU_TOL=1.e-7
SUPPORT_FILTER=1.e-7
SIGNS=np.array([1.,1.,-1.,1.])
INDEX=[0,1,3,4]
LABEL=["L_Roll","L_Pitch","R_Roll","R_Pitch"]
C_SHAPE="AA2 mass, fixed CPE attachment; two independent diagonal restoring slopes"

def read(p):
    return hp.read(p)

def save(name,d):
    n.dump(OUT/name,d)

def tab(name,d):
    hp.OUT=OUT
    hp.csv_out(name,d)
    hp.OUT=P2

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def clock():
    return datetime.now().astimezone().isoformat(timespec="milliseconds")

def log(name,row):
    with (OUT/name).open("a",encoding="utf-8") as f:
        f.write(json.dumps(row,ensure_ascii=False)+"\n")
        f.flush()
        os.fsync(f.fileno())

def journal(name="求解调用账.jsonl"):
    p=OUT/name
    return [json.loads(s) for s in p.read_text(encoding="utf-8").splitlines()] if p.exists() else []

def lp(pack,key,p,method="highs-ipm",retry=False):
    seq=journal()
    local=sum(row["package"]==pack for row in seq)
    if local>=LIMIT[pack] or len(seq)>=800:
        raise ValueError("signed solver ceiling")
    rec=dict(id=len(seq)+1,package=pack,local_id=local+1,label=key,method=method,
             variables=len(p["obj"]),retry=retry,start=clock())
    log("求解调用账.jsonl",rec)
    status="exception"
    try:
        r=linprog(p["obj"],A_ub=p["ub"],b_ub=p["u"],A_eq=p["eq"],b_eq=p["b"],bounds=p["bounds"],method=method,
              options=dict(time_limit=15.,primal_feasibility_tolerance=1.e-9,dual_feasibility_tolerance=1.e-9))
        status=int(r.status)
        return r
    finally:
        log("求解返回账.jsonl",dict(rec,status=status,end=clock()))

def solve(pack,key,p,method="highs-ipm"):
    r=lp(pack,key,p,method)
    if r.status not in (0,2):
        r=lp(pack,key+"/retry",p,"highs-ds" if method=="highs-ipm" else "highs-ipm",True)
    return r

def modes(key):
    return WHEEL==key

def load_source():
    H,pri,tail=hp.preflight()
    src={}
    for f in pri+tail:
        key=f["key"]
        arc="B" if key in {g["key"] for g in pri} else "C"
        side=f["key"].split("/")[-2]
        # Case records use the fixed P2 archive identity.
        q=read(P2/"逐帧见证"/(arc+"_"+key.replace("/","_")+".json"))
        assert q["geometry_issue"] is None and q["groups"][GROUP]["accepted"]
        src[key]=dict(frame=f,arc=q,cert=q["groups"][GROUP])
    w=read(P2/"逐帧见证"/("C_"+WHEEL.replace("/","_")+".json"))
    src[WHEEL]=dict(frame=None,arc=w,cert=w["groups"][GROUP])
    assert len(src)==36
    return H,src

def unit(i):
    return np.eye(4)[i]

def directions():
    dd=[]
    for i in range(4):
        for s in (1,-1):
            dd.append((f"{LABEL[i]}_{s:+}",s*unit(i)))
    for first,second,title in ((0,1,"L_oblique"),(2,3,"R_oblique"),(0,2,"cross_Roll"),(1,3,"cross_Pitch")):
        for a,b in itertools.product((1,-1),repeat=2):
            dd.append((f"{title}_{a:+}_{b:+}",(a*unit(first)+b*unit(second))/np.sqrt(2)))
    return dd

def registration(src):
    if (OUT/"执行登记与输入指纹.json").exists():
        return read(OUT/"执行登记与输入指纹.json")
    assert not journal()
    seal=sha(TASK)
    assert seal=="1526597519982d342c1ff6466f1eb6108db3494f89ab4292c90e353cbcf697ac"
    assert seal.upper() in SIGN.read_text(encoding="utf-8-sig")
    close=P2/"第二阶段三方联合结项归档记录.md"
    hp_hash=P2/"阶段交付_SHA256.json"
    assert sha(hp_hash).upper() in close.read_text(encoding="utf-8-sig")
    ver=read(hp_hash)
    assert len(ver)==61 and all(sha(P2/k)==v for k,v in ver.items())
    assert read(P2/"阶段验收与调用总账.json")["cumulative"]==START
    feet=[(k,v["cert"]) for k,v in src.items() if k!=WHEEL]
    critical={}
    for s in "LR":
        seq=[(k,q) for k,q in feet if k.split('/')[1]==s]
        critical["CoP_"+s]=min(seq,key=lambda x:min(p for p in x[1]["CoP_edge_mm"] if p is not None))[0]
        critical["friction_"+s]=max(seq,key=lambda x:x[1]["traction_facet_fraction"])[0]
    keys=list(dict.fromkeys([E0,*GROUNDS,*LIFTS,*critical.values(),WHEEL]))
    assert len(keys)*24<=LIMIT["B"]
    reg=dict(date_local=clock(),task_sha256=seal,prior=START,limits=LIMIT,
      source_hashes={str(p):sha(p) for p in (TASK,SIGN,close,hp_hash,Path(hp.__file__),hp.HANDOFF,hp.GEO,hp.MASS_FILE,
                    P2/"阶段验收与调用总账.json",Path(jm.__file__),Path(u.__file__),Path(rc.__file__),Path(rm.__file__),
                    Path(__file__))},P2_manifest_verified_count=len(ver),
      B_selected_frames=keys,B_critical_selection=critical,B_directions=[dict(name=k,normal=d) for k,d in directions()],
      B_first_round=len(keys)*24,B_max_one_retry_per_nonterminal_failure=True,
      C_plan="two-axis same-angle joint LP; all-frame free-axis feasibility; mirror shared linear law with q_ref fixed at E0, unbounded preload and nonnegative slopes; compare algebraic forced subset with upper witness; independently reallocate with residual bounded if a gap is present",
      C_relaxation_norm="maximum absolute missing joint torque, N m, on each of four Roll/Pitch axes; hard constraints unchanged",
      D_plan="dual simplex crosscheck of decisive exact conflicts and joint support axes at L/R 064; independently sum zero-foot weights at 080 and wheel end. Recovery diagnosis only if C has exact shared parameters.",
      frames=list(src),mirror={"L":[1,1,1],"R":[-1,1,-1]},
      exact_both_axis_deg=EXACT_DEG,exact_basis="deg; exported and reconstructed to 1e-6 deg, full raw angle preserved",
      near_both_axis_deg=NEAR_DEG,near_min_fz_difference_N=DELTA_FZ,
      torque_eq_tol_Nm=TAU_TOL,time_limit_s=15.,alternate="at most 1 for timeout or numerical failure",
      q_reference="common mirrored E0 (relative to existing Roll-first CPE stack); q in rad; torque on distal foot; signed axes compete with gravity/contact; positive stiffness slope is restorative",
      scope=C_SHAPE,numpy=np.__version__,scipy=scipy.__version__,python=sys.version)
    save("执行登记与输入指纹.json",reg)
    return read(OUT/"执行登记与输入指纹.json")

def wheel_system(H,cfg,bd,spec):
    st,ref=hp.wheel_state(cfg,bd,H)
    s0,hw=hp.augmented(st,spec)
    mat=n.build(s0,bd[0],("WA","WA"),bd[3],reference="local_CPE",mass=15.,method="body_only",cap=hp.CAP,
         targets=[(0,2,10.),(1,2,10.),(0,1,.001),(1,1,.001)])
    grav=mat["gravity"]+hw["extra_power_Jacobian_Nm"]
    a=8*mat["point_count"]
    b=mat["u"].copy()
    b[a:a+16]=np.r_[-grav,grav]
    mat.update(gravity=grav,u=b,q=(n.gravity_axis(s0,.18)+hw["extra_ankle_gravity_projection_Nm"]).ravel(),
               qF=np.zeros((6,len(mat["obj"]))))
    h=rm.law(s0,spec)
    assert min(h["foot_mode_travel_deg"].ravel())>=-1.e-7
    # Ankle-local gravity is independent of wheel load. Enforce the same ceiling.
    zero_ank=-mat["q"].reshape(2,3)
    W=np.column_stack([np.cos((np.arange(32)+.5)*2*np.pi/32),np.sin((np.arange(32)+.5)*2*np.pi/32)])
    assert np.max(abs(zero_ank[:,1]))<=16.+TAU_TOL
    assert max((W@(zero_ank[:,:2]/[5,21]).T).ravel())<=np.cos(np.pi/32)+TAU_TOL
    return st,mat,None,hw

def build(key,src,H,cfg,bd,spec):
    if modes(key):
        st,mat,ids,hw=wheel_system(H,cfg,bd,spec)
        x=np.r_[np.asarray(src[key]["cert"]["point_forces_N"]).ravel(),hp.CAP]
    else:
        f=src[key]["frame"]
        st=u.state(cfg,bd,f["side"],f["pose"],f["lift_m"])
        assert hp.geometry_check(st,f) is None
        mat,ids,hw,h,s0,F=hp.pressure_model(st,f,GROUP,bd,spec)
        dense=np.array([x[5] for x in src[key]["cert"]["points"]])
        assert len(dense)==1440
        x=np.r_[dense[ids].ravel(),hp.CAP]
    return dict(key=key,st=st,mat=mat,ids=ids,hw=hw,x=x,
             a=-mat["q"][INDEX]*SIGNS,T=-mat["qF"][INDEX]*SIGNS[:,None])

def clean(s,x):
    m=s["mat"]
    return dict(eq=float(abs(m["eq"]@x-m["b"]).max()),ub=float(max(0.,max(m["ub"]@x-m["u"]))),
      bounds=max([0.]+[max((a-v if a is not None else 0),(v-b if b is not None else 0)) for (a,b),v in zip(m["bounds"],x)]))

def fast(s,x):
    mat=s["mat"]
    tau=s["a"]+s["T"]@x
    feet=np.array([(mat["force"][j,0]@x) for j in (0,1)])
    wheels=np.array([(mat["force"][j,1:]@x) for j in (0,1)])
    tor=-(mat["motor"]@x+mat["gravity"])
    f=np.asarray(x[:-1]).reshape(-1,3)
    chosen=[np.array([i for i,p in enumerate(mat["points"]) if (p[0],p[1])==(j,0)],dtype=int) for j in (0,1)]
    points=np.array([v[3] for v in mat["points"]])
    lim=np.array([v[4] or 0 for v in mat["points"]])
    cop=[];edges=[]
    for j,i in enumerate(chosen):
        if feet[j,2]<=1.e-7:
            cop.append(None);edges.append(None)
        else:
            p=f[i,2]@points[i]/feet[j,2]
            xy=(p-s["st"]["stance"][j])@s["st"]["orientation"][j]
            cop.append(p)
            edges.append(1000.*min(xy[0]+.15,.03-xy[0],xy[1]+.05,.05-xy[1]))
    on=f[:,2]>1.e-7
    mu=(f[on]@hp.D.FACE.T)/(f[on,2,None]*(-hp.D.FACE[0,2]))
    fcat=max(mu.ravel(),default=0.)
    pressure=max(np.divide(f[:,2],lim,out=np.zeros(len(f)),where=lim>0))*100
    W=np.column_stack([np.cos((np.arange(32)+.5)*2*np.pi/32),np.sin((np.arange(32)+.5)*2*np.pi/32)])
    ac=max((W@(tau.reshape(2,2)/[5,21]).T).ravel())/np.cos(np.pi/32)
    a6=-mat["q"]-mat["qF"]@x
    eforce=[];emom=[]
    for j,i in enumerate(chosen):
        m=np.cross(points[i]-s["st"]["E"][j],f[i]).sum(axis=0)
        f0=s["st"]["stance"][j]+s["st"]["orientation"][j]@n.FOOT_CG
        fg=[0,0,-.18*hp.G]
        eforce.append(feet[j]+fg+s["hw"]["extra_at_E_force_N"][j])
        emom.append(m+np.cross(f0-s["st"]["E"][j],fg)+s["hw"]["extra_at_E_couple_Nm"][j])
    return dict(tau_shared_Nm=tau,tau_physical_RPY_Nm=a6.reshape(2,3),E_force_on_CPE_N=eforce,E_moment_on_CPE_Nm=emom,
                foot_force_world_N=feet,wheel_world_N=wheels,legs_Nm=tor,CoP_world_m=cop,CoP_edge_mm=edges,
                leg_margin_Nm=hp.CAP-max(abs(tor)),AA2_combo_facet_fraction=ac,friction_facet_fraction=fcat,
                peak_pressure_kPa=None if modes(s["key"]) else pressure,residuals=clean(s,x))

def check(s,x,epsilon=TAU_TOL):
    q=fast(s,x)
    assert max(q["residuals"].values())<=epsilon, (s["key"],q["residuals"])
    assert q["leg_margin_Nm"]>=-epsilon
    return q

def canonical_angle(s):
    return np.rad2deg(s["st"]["angles"])[:,:2].ravel()*SIGNS

def stage_a(H,src,reg,cfg,bd,spec):
    out=[];alarms=[]
    for key,item in src.items():
        s=build(key,src,H,cfg,bd,spec)
        assert np.max(np.abs(s["st"]["motor_deg"]))<=49+TAU_TOL
        assert np.max(np.abs(s["st"]["theta_deg"]-90))<=10+TAU_TOL
        q=check(s,s["x"]); cert=item["cert"]
        e=dict(leg_Nm=(abs(np.asarray(q["legs_Nm"])-cert["leg_net_Nm"])).max(),
             ankle_Nm=(abs(np.asarray(q["tau_physical_RPY_Nm"])-cert["ankle_signed_Nm"])).max(),
             foot_N=(abs(np.asarray(q["foot_force_world_N"])-cert["foot_ground"])).max(),
             E_force_N=(abs(np.asarray(q["E_force_on_CPE_N"])-cert["E_force_on_CPE_N"])).max(),
             E_moment_Nm=(abs(np.asarray(q["E_moment_on_CPE_Nm"])-cert["E_moment_on_CPE_Nm"])).max())
        w=np.abs(np.asarray(q["wheel_world_N"])-cert["wheel_loads_N"]).max()
        assert max(e.values())<1.e-6 and w<1.e-6
        z=s["st"]["pressure_lowest_m"]*1000
        aa=np.rad2deg(s["st"]["angles"]);can=canonical_angle(s).reshape(2,2)
        assert hp.u.VOLUMES["position_m"]>=abs(s["st"]["closure_m"])
        if key in GROUNDS+LIFTS:
            j=int(key.split("/")[1]=="L")
            assert max(abs(q["foot_force_world_N"][j]))<=1.e-7
        if modes(key):
            assert min(z)>20.0 and max(abs(s["st"]["wheel_gaps"]).ravel())<hp.u.VOLUMES["position_m"]
        hit=q["AA2_combo_facet_fraction"]>=1.-1.e-7
        if hit:
            alarms.append(key)
        for j,side in enumerate("LR"):
            delta=item["arc"]["F1_observed_blocks"]
            out.append(dict(path_id=key.rsplit("/",1)[0] if modes(key) else item["frame"]["exchange"]["path_id"],
              frame_id=key,physical_leg=side,contact_state=("轮式双足离地" if modes(key) else item["arc"]["contact_mode"]),
              floor_gap_mm=z[j],body_pose_m_rad=s["st"]["body"],relative_active_deg=s["st"]["motor_deg"],
              local_original_RPY_deg=aa[j],local_mirror_RP_deg=can[j],ground_reaction_N=q["foot_force_world_N"][j],
              CoP_world_m=q["CoP_world_m"][j],required_original_RPY_Nm=q["tau_physical_RPY_Nm"][j],
              required_mirror_RP_Nm=q["tau_shared_Nm"][2*j:2*j+2],net_4_leg_Nm=q["legs_Nm"][4*j:4*j+4],
              E_force_on_CPE_N=q["E_force_on_CPE_N"][j],E_moment_on_CPE_Nm=q["E_moment_on_CPE_Nm"][j],
              AA2_combo_facet_fraction=q["AA2_combo_facet_fraction"],AA2_assumed_capacity_touches=hit,
              F1_status=("同帧板外干涉已见" if any(t["physical_leg"]==side for t in delta) else "同帧几何未完整验收"),
              old_vs_new_max=e,LP_base_residual=q["residuals"]))
    tab("A_逐帧踝角载荷与力矩.csv",out)
    save("A_回归与覆盖.json",dict(feet_records=len(out),poses=len(src),AA2_known_base_capacity_touches=alarms,frames=[item for item in src]))


def use_solution(s,x):
    shape=check(s,x)
    return shape

def equality(m,R,t):
    return dict(m,eq=sparse.vstack([sparse.csr_matrix(m["eq"]),sparse.csr_matrix(R)],format="csr"),
                  b=np.r_[m["b"],t])

def inequality(m,R,t):
    return dict(m,ub=sparse.vstack([sparse.csr_matrix(m["ub"]),sparse.csr_matrix(R)],format="csr"),
                  u=np.r_[m["u"],t])

def support_one(s,d,pack,key,method):
    p=dict(s["mat"],obj=-d@s["T"])
    r=solve(pack,key,p,method)
    if not r.success:
        return dict(status=int(r.status),message=r.message,frame_id=s["key"],direction=d),None
    q=use_solution(s,r.x)
    actual=float(np.dot(d,q["tau_shared_Nm"]))
    ub=float(d@s["a"]-r.fun)
    # Independent from the objective gradient, retain solver dual support residual.
    A=sparse.csr_matrix(p["eq"])
    B=sparse.csr_matrix(p["ub"])
    l=np.asarray(r.lower.marginals);u0=np.asarray(r.upper.marginals)
    dual=r.eqlin.marginals@p["b"]+r.ineqlin.marginals@p["u"]
    dual+=sum(l[i]*a for i,(a,b) in enumerate(p["bounds"]) if a is not None)
    dual+=sum(u0[i]*b for i,(a,b) in enumerate(p["bounds"]) if b is not None)
    stationarity=max(abs(A.T@r.eqlin.marginals+B.T@r.ineqlin.marginals+l+u0-p["obj"]))
    assert abs(ub-actual)<1.e-7 and abs(dual-r.fun)<1.e-6 and stationarity<1.e-6, (s["key"],key,dual,r.fun,stationarity)
    return dict(status=0,frame_id=s["key"],direction=d,support_Nm=actual,support_dual_Nm=float(d@s["a"]-dual),
                dual_primal_difference_Nm=float(r.fun-dual),dual_stationarity=float(stationarity),witness=q),r.x

def stage_b(H,src,reg,cfg,bd,spec):
    directory=OUT/"B_边界接触力见证"
    directory.mkdir(exist_ok=True)
    all_data=[]; table=[]; count=[]
    for key in reg["B_selected_frames"]:
        s=build(key,src,H,cfg,bd,spec)
        tag=key.replace("/","_"); out=directory/(tag+".json")
        if out.exists():
            entries=read(out)["supports"]
        else:
            entries=[]; vectors={}
            for i,(name,d) in enumerate(directions()):
                rec,x=support_one(s,d,"B",key+"/"+name,"highs-ipm")
                rec["direction_id"]=name
                if x is not None:
                    ident=f"support_{i:02d}"
                    vectors[ident]=x
                    rec["force_vector_key"]=ident
                entries.append(rec)
            vectors["archive_base"]=s["x"]
            vectors["joint_moment_offset_shared_Nm"]=s["a"]
            vectors["joint_moment_map_shared"]=s["T"]
            vectors["grid_indices"]=np.array([]) if s["ids"] is None else s["ids"]
            vectors["contact_point_world_m"]=np.asarray([p[3] for p in s["mat"]["points"]])
            vectors["physical_side_role_band"]=np.asarray([p[:3] for p in s["mat"]["points"]])
            vectors["pressure_capacity_basis_100kPa_N"]=np.array([0 if v[4] is None else v[4] for v in s["mat"]["points"]])
            vectors["effective_point_bound_Fz_N"]=np.array([np.inf if b[1] is None else b[1] for b in s["mat"]["bounds"][2:-1:3]])
            np.savez_compressed(directory/(tag+".npz"),**vectors)
            n.dump(out,dict(frame_id=key,source_group=GROUP,base_witness=check(s,s["x"]),supports=entries))
        finite=[e for e in entries if e["status"]==0]
        print("B",key,len(finite),flush=True)
        count.append((key,len(finite)))
        for w in entries:
            q=w.get("witness",{})
            table.append(dict(frame_id=key,direction=w["direction_id"],normal_L_RP_R_RP=list(w["direction"]),
                status=w["status"],inner_witness_support_Nm=w.get("support_Nm"),outer_plane_support_Nm=w.get("support_dual_Nm"),
                tau_four_Nm=q.get("tau_shared_Nm"),legs_eight_Nm=q.get("legs_Nm"),
                duty_combo_AA2=q.get("AA2_combo_facet_fraction"),AA2_assumed_combo_at_limit=bool(q and q["AA2_combo_facet_fraction"]>=1.-1.e-7),
                leg_margin_Nm=q.get("leg_margin_Nm"),CoP_edges_mm=q.get("CoP_edge_mm"),friction_facet_fraction=q.get("friction_facet_fraction"),
                peak_pressure_kPa=q.get("peak_pressure_kPa"),E_force_N=q.get("E_force_on_CPE_N"),E_moment_Nm=q.get("E_moment_on_CPE_Nm"),
                witness_path=out.relative_to(OUT).as_posix(),force_vector_key=w.get("force_vector_key")))
        all_data.extend(entries)
    tab("B_四维联合边界与支持面.csv",table)
    picked=set(reg["B_selected_frames"])
    tab("B_样点边界覆盖索引.csv",[
        dict(frame_id=key,base_witness="第二阶段质量修正A板",
             dirs_solved=sum(x["frame_id"]==key and x["status"]==0 for x in all_data),
             coverage="四维24方向及各脚二维投影；其余方向未采样" if key in picked else "仅基集非空见证；方向未采样")
        for key in src])
    save("B_联合可行集概要.json",dict(frames_directions=count,total_supports=sum(x[1] for x in count),
          inner="各可行力矩向量的凸包",outer="每个求得的支持平面之交；完整四维问题为同一配载 x 下 Q=a+T x",
          exact="单侧二维图仅是关于该脚的投影；另一脚分量来自同一LP",
          AA2_support_sample_combo_bound=[x for x in count if any(r["frame_id"]==x[0] and r["AA2_assumed_combo_at_limit"] for r in table)]))

def tar_lp(s,target,pack,key,method="highs-ipm",band=0.):
    base=dict(s["mat"],obj=np.zeros(len(s["mat"]["obj"])))
    z=target-s["a"]
    if not band:
        p=equality(base,s["T"],z)
    else:
        p=inequality(base,np.r_[s["T"],-s["T"]],np.r_[z+band,-z+band])
    return solve(pack,key,p,method)

def entries_and_pairs(H,src,cfg,bd,spec):
    entries=[]; force_rows=[]; all_rows=[]
    for key,v in src.items():
        s=build(key,src,H,cfg,bd,spec)
        a=canonical_angle(s)
        q0=check(s,s["x"])
        fn=np.asarray(q0["foot_force_world_N"])[:,2]
        shared=q0["tau_shared_Nm"]
        req=np.asarray(v["cert"]["ankle_signed_Nm"])
        for leg,side in enumerate("LR"):
            obj=dict(frame_id=key,physical_leg=side,angles_deg=a[2*leg:2*leg+2],Fz=float(fn[leg]),
                body=s["st"]["body"],active=s["st"]["motor_deg"],tau=shared[2*leg:2*leg+2])
            entries.append(obj)
            all_rows.append(obj)
        # With either foot completely unloaded or with both feet hovering at the wheel
        # endpoint, the material contacts cannot vary either ankle moment.  The single
        # grounded foot carries a resultant vertical force through horizontal CoM.
        if modes(key) or any(abs(fn)<1.e-7):
            new=s["a"].copy()
            if not modes(key):
                j=int(np.argmax(fn))
                arm=s["hw"]["CoM_world_m"]-s["st"]["base"][j,:2]
                raw=-np.einsum("ij,ij->i",s["st"]["axes"][j,:2],np.cross(arm,[0.,0.,15*hp.G]))
                new[2*j:2*j+2]+=SIGNS[2*j:2*j+2]*raw
            assert max(abs(new-shared))<1.e-6,(key,new,shared)
            force_rows.extend([dict(entries[-2+j],tau=new[2*j:2*j+2],basis="自由足逐格三向力为零；若单脚着地，整机合力合矩固定其净扳手",
                                   frame_original_yaw_Nm=req[j,2]) for j in (0,1)])
    same=[]; near=[]
    for a,b in itertools.combinations(entries,2):
        dis=abs(a["angles_deg"]-b["angles_deg"])
        load=abs(a["Fz"]-b["Fz"])
        if max(dis)<=EXACT_DEG:
            same.append((a,b,dis,load))
        elif max(dis)<=NEAR_DEG and load>=DELTA_FZ:
            near.append((a,b,dis,load))
    return force_rows,all_rows,same,near

def fit_shared(rows,ref,pack,ident,method="highs-ipm",exact=False):
    # Unknowns b_R,b_P,k_R,k_P,epsilon. No arbitrary parameter box.
    design=[]; t=[]
    for row in rows:
        for i,v in enumerate(np.deg2rad(row["angles_deg"])-ref):
            a=np.zeros(5)
            a[i]=1
            a[2+i]=-v
            design.append(a)
            t.append(row["tau"][i])
    A=np.array(design)
    t=np.array(t)
    P=np.r_[A.copy(),-A.copy()]
    P[:,-1]=-1
    prob=dict(ub=P,u=np.r_[t,-t],eq=None,b=None,obj=np.array([0.,0.,0.,0.,1.]),
              bounds=[(None,None)]*2+[(0.,None)]*2+[(0.,0. if exact else None)])
    r=solve(pack,ident,prob,method)
    if not r.success:
        return dict(status=int(r.status),message=r.message),None
    x=r.x
    coeff_error=(A@x-t).reshape(-1,2)
    recovered=[]
    for i,item in enumerate(rows):
        diff=coeff_error[i]
        recovered.append(dict(frame_id=item["frame_id"],physical_leg=item["physical_leg"],target= list(item["tau"]),
                       q_deg=list(item["angles_deg"]),law_minus_required_Nm=list(diff),maximum_abs_gap_Nm=float(max(abs(diff)))))
    a0=r.ineqlin.marginals@prob["u"]
    assert abs(a0-r.fun)<1.e-7
    inds=np.flatnonzero(abs(r.ineqlin.marginals)>1.e-8)
    cert=[]
    for i in inds:
        j=i%len(t)
        cert.append(dict(frame_id=rows[j//2]["frame_id"],physical_leg=rows[j//2]["physical_leg"],
                   axis=("Roll","Pitch")[j%2],inequality_sign=1 if i<len(t) else -1,dual=r.ineqlin.marginals[i],
                   rhs=prob["u"][i],row=list(P[i])))
    return dict(status=0,params=x[:4],min_gap_Nm=x[-1],dual_primal_gap_Nm=float(r.fun-a0),
                dual_certificate=cert,axis_residuals=recovered),x

def law_output(theta,ref,x):
    q=np.deg2rad(theta.reshape(2,2))-ref
    return (x[:2]-q*x[2:4]).ravel()

def equal_pair(a,b,s1,s2):
    aidx=0 if a["physical_leg"]=="L" else 2
    bidx=0 if b["physical_leg"]=="L" else 2
    t=s1["a"][aidx:aidx+2]-s2["a"][bidx:bidx+2]
    if s1["key"]==s2["key"]:
        m=s1["mat"]
        ca=s1["T"][aidx:aidx+2]-s2["T"][bidx:bidx+2]
        return equality(dict(m,obj=np.zeros(len(m["obj"]))),ca,-t)
    m1,m2=s1["mat"],s2["mat"]
    m=dict(obj=np.zeros(len(m1["obj"])+len(m2["obj"])),
           eq=sparse.block_diag([m1["eq"],m2["eq"]]),b=np.r_[m1["b"],m2["b"]],
           ub=sparse.block_diag([m1["ub"],m2["ub"]]),u=np.r_[m1["u"],m2["u"]],
           bounds=m1["bounds"]+m2["bounds"])
    ca=np.column_stack([s1["T"][aidx:aidx+2],-s2["T"][bidx:bidx+2]])
    return equality(m,ca,-t)

def stage_c(H,src,reg,cfg,bd,spec):
    forced,all_rows,same,near=entries_and_pairs(H,src,cfg,bd,spec)
    build_at=lambda k:build(k,src,H,cfg,bd,spec)
    pairs=[]; pair_json=[]
    assert same
    for a,b,dis,load in same+near:
        v1,v2=build_at(a["frame_id"]),build_at(b["frame_id"])
        exact=max(dis)<=EXACT_DEG
        pair=dict(kind="双轴同角" if exact else "双轴近邻、载荷差≥10N",frame_A=a["frame_id"],leg_A=a["physical_leg"],
             q_A_deg=list(a["angles_deg"]), Fz_A_N=a["Fz"], frame_B=b["frame_id"],leg_B=b["physical_leg"],
             q_B_deg=list(b["angles_deg"]), Fz_B_N=b["Fz"],angle_abs_diff_deg=list(dis),Fz_abs_diff_N=load,
             active_A_deg=list(a["active"]),active_B_deg=list(b["active"]),body_pose_A=list(a["body"]),body_pose_B=list(b["body"]))
        if exact:
            r=solve("C",f"same/{a['frame_id']}/{a['physical_leg']}/{b['frame_id']}/{b['physical_leg']}",equal_pair(a,b,v1,v2))
            pair["physical_joint_intersection_status"]=int(r.status)
            pair["matched_tau_Nm"]=None
            if r.success:
                p=check(v1,r.x[:len(v1["mat"]["obj"])])
                j=0 if a["physical_leg"]=="L" else 2
                pair["matched_tau_Nm"]=list(p["tau_shared_Nm"][j:j+2])
                pair_json.append(dict(pair=pair,witness=p,force_and_epigraph=list(r.x)))
        else:
            pair["physical_joint_intersection_status"]="实际q代入共用规律，不强设同输出"
            pair["matched_tau_Nm"]=None
        pairs.append(pair)
    tab("C_同角与异载近邻检查.csv",pairs)
    save("C_双轴同角直接配载见证.json",pair_json)
    q_ref=np.deg2rad(next(x["angles_deg"] for x in all_rows if x["frame_id"]==E0))
    exact,_=fit_shared(forced,q_ref,"C","mandatory_foot_wrench/exact",exact=True)
    lower,x_lo=fit_shared(forced,q_ref,"C","mandatory_foot_wrench/minimax")
    upper,x_hi=fit_shared(all_rows,q_ref,"C","all_36_archived_valid_reactions/minimax_upper")
    assert len(forced)>4 and exact["status"]==2 and lower["status"]==upper["status"]==0
    result=[]; witness={}; vectors={}
    for key in src:
        s=build_at(key)
        zero=np.zeros(4)
        r=tar_lp(s,zero,"C",key+"/free_both_axes")
        adopted=law_output(canonical_angle(s),q_ref,x_hi)
        rz=tar_lp(s,adopted,"C",key+"/balanced_minimax_fixed_law_witness",band=upper["min_gap_Nm"]+1.e-8)
        assert rz.success, (key,rz.message)
        q=check(s,rz.x)
        gap=adopted-q["tau_shared_Nm"]
        assert max(abs(gap))<=upper["min_gap_Nm"]+TAU_TOL
        name=f"case_{len(result):02d}"
        vectors[name]=rz.x
        row=dict(frame_id=key,free_status=int(r.status),free_exact_accepted=bool(r.success),
           free_archive_required_RP_Nm=list(check(s,s["x"])["tau_shared_Nm"]),
           linear_candidate_tau_Nm=list(adopted),witness_required_tau_Nm=list(q["tau_shared_Nm"]),
           residual_linear_minus_required_Nm=list(gap),max_abs_residual_Nm=float(max(abs(gap))),
           trial_region="最小缺口上界的复配；净力矩误差仅供诊断",
           witness_key=name)
        if r.success:
            vectors[name+"_free"]=r.x
            witness[name+"_free"]=check(s,r.x)
        witness[name]=q
        result.append(row)
        print("C",key,r.status,rz.status,flush=True)
    np.savez_compressed(OUT/"C_逐帧精确自由与松弛规律接触力.npz",**vectors)
    save("C_逐帧力矩与上游复配.json",witness)
    tab("C_自由与松弛规律逐帧检验.csv",result)
    min_positive_pair=None
    examined=[]
    for a,b in itertools.combinations(all_rows,2):
        diff=max(abs(a["angles_deg"]-b["angles_deg"]))
        df=abs(a["Fz"]-b["Fz"])
        if df>=DELTA_FZ:
            examined.append((diff,a,b,df))
    if examined:
        d,a,b,df=min(examined,key=lambda q:q[0])
        min_positive_pair=dict(min_max_axis_difference_deg=d,actual_axis_difference_deg=abs(a["angles_deg"]-b["angles_deg"]),
             A=a,B=b,Fz_difference_N=df)
    p=dict(ref_rad=q_ref,forced_rows=forced,full_frame_count=len(src),exact=exact,lower=lower,upper=upper,
           min_gap_interval_Nm=[lower["min_gap_Nm"],upper["min_gap_Nm"]],
           same_count=len(same),near_count=len(near),smallest_different_load_pair=min_positive_pair,
           all_pairs_examined=len(all_rows)*(len(all_rows)-1)//2,
           free_number_feasible=sum(q["free_exact_accepted"] for q in result),free_number_tested=len(result),
           passive_shared_exact_pass=False,
           statement="严格平衡被固定扳手子集排除；下界适用于联合可行集，所有帧可复配支持上界。")
    save("C_共用规律冲突与缺口证书.json",p)
    print("C gap",p["min_gap_interval_Nm"],flush=True)


def zero_static(s,j):
    pivots=s["st"]["base"][j]
    axes=s["st"]["axes"][j]
    baseline=s["st"]["stance"][j]+s["st"]["orientation"][j]@n.FOOT_CG
    terms=[("archived sole before signed replacement",.18,baseline,0)]
    terms.extend((p["part"],p["used_kg_per_side"],p["world_CG_m"][j],p["mass_host_index"]) for p in s["hw"]["parts"])
    moments=np.zeros((3,3)); axle_mass=np.zeros(3); names=[]
    for name,kg,point,host in terms:
        if host>1:
            continue
        active=list(range(host,3))
        for k in active:
            moments[k]+=np.cross(point-pivots[k],[0.,0.,-hp.G*kg])
            axle_mass[k]+=kg
        names.append(dict(component=name,signed_mass_kg=kg,world_CoM_m=point,downstream_of_axes=active))
    mg=(axes*moments).sum(axis=-1)
    assert max(abs(mg-s["mat"]["q"].reshape(2,3)[j]))<=1.e-7
    return dict(gravity_axis_Nm=mg,positive_retaining_needed_Nm=-mg,components=names,
                distal_mass_kg_by_axis=axle_mass,axes_world=axes,actual_pivots_world_m=pivots,world_moments_at_pivots_Nm=moments)

def stage_d(H,src,reg,cfg,bd,spec):
    C=read(OUT/"C_共用规律冲突与缺口证书.json")
    assert not C["passive_shared_exact_pass"]
    forces=C["forced_rows"]
    q_ref=np.asarray(C["ref_rad"])
    c2,_=fit_shared(forces,q_ref,"D","all_forced/dual_simplex_gap","highs-ds")
    ce,_=fit_shared(forces,q_ref,"D","all_forced/dual_simplex_exact","highs-ds",exact=True)
    assert c2["status"]==0 and ce["status"]==2 and abs(c2["min_gap_Nm"]-C["lower"]["min_gap_Nm"])<1.e-7
    gaps=[];positive=[];
    for key in GROUNDS:
        st=build(key,src,H,cfg,bd,spec)
        rs=tar_lp(st,np.zeros(4),"D",key+"/free_dual_simplex_and_4D",method="highs-ds")
        assert rs.status==2
        support_file=OUT/"B_边界接触力见证"/(key.replace("/","_")+".json")
        supports=read(support_file)["supports"]
        fixed=check(st,st["x"])["tau_shared_Nm"]
        for i,(name,d) in enumerate(directions()[:8]):
            r,x=support_one(st,d,"D",key+"/support_repeat/"+name,"highs-ds")
            assert r["status"]==0
            delta=abs(r["support_Nm"]-supports[i]["support_Nm"])
            assert delta<1.e-7 and abs(r["support_Nm"]-d@fixed)<1.e-7
            gaps.append(dict(frame_id=key,direction_id=name,delta_variable_basis_Nm=delta,
                             difference_from_uniquely_forced_Nm=r["support_Nm"]-d@fixed,LP_residual=r["witness"]["residuals"]))
        l=next(t for t in forces if t["frame_id"]==key and t["Fz"]>100)
        a=next(t for t in forces if t["frame_id"]==key and t["Fz"]<1.e-7)
        assert l["angles_deg"][1]<a["angles_deg"][1] and l["tau"][1]<a["tau"][1]
        signed=a["tau"][1]-l["tau"][1]
        positive.append(dict(frame_id=key,load_leg=l["physical_leg"],free_leg=a["physical_leg"],
                     loaded_Pitch_angle_deg=l["angles_deg"][1],unloaded_Pitch_angle_deg=a["angles_deg"][1],
                     loaded_Pitch_Nm=l["tau"][1],unloaded_Pitch_Nm=a["tau"][1],
                     conflicting_signed_order_Nm=signed,minimax_lower_from_pair_Nm=signed/2,
                     forced_slope_from_pair_Nm_per_rad=-(l["tau"][1]-a["tau"][1])/np.deg2rad(l["angles_deg"][1]-a["angles_deg"][1])))
    save("D_独立冲突复核.json",dict(dual_simplex_exact_status=ce["status"],dual_simplex_gap_Nm=c2["min_gap_Nm"],
                    independent_certificate=c2["dual_certificate"],simple_orientation_order_proof=positive,
                    free_status_GROUNDS=[2,2],support_collapsed_dimensions=gaps))
    tab("D_同帧Pitch单调性冲突.csv",positive)
    zeros=[];all_loads=[]
    for key,j in [(LIFTS[0],1),(LIFTS[1],0),(WHEEL,0),(WHEEL,1)]:
        s=build(key,src,H,cfg,bd,spec)
        q=check(s,s["x"])
        assert max(abs(q["foot_force_world_N"][j]))<=1.e-7 and q["CoP_world_m"][j] is None
        g=zero_static(s,j)
        p=s["st"]["pressure_lowest_m"][j]*1000
        a=np.rad2deg(s["st"]["angles"])[j]
        q_mirror=canonical_angle(s).reshape(2,2)[j]
        hold=q["tau_physical_RPY_Nm"][j]
        assert max(abs(hold-g["positive_retaining_needed_Nm"]))<=1.e-7
        label=dict(frame_id=key,physical_leg=("L","R")[j],ground_clearance_mm=p,
              physical_RPY_deg=a,mirror_RP_deg=q_mirror,ground_force_N=q["foot_force_world_N"][j],
              gravity_RPY_Nm=g["gravity_axis_Nm"],neutral_torque_required_RPY_Nm=hold,
              yaw_lock_reaction_on_CPE_Nm=-hold[2], distal_mass_kg_by_axis=g["distal_mass_kg_by_axis"],
              opposite_foot_ground_N=q["foot_force_world_N"][1-j],wheel_loads_N=q["wheel_world_N"],
              reference="fixed installed CPE transform; frozen AA2 parts/ mass and 14mm offset",
              exact_linear_static_balance="无共用参数；零载重力需求独立登记",
              local_recovery="无共用平衡，刚度矩阵、最弱方向和扰动验证不适用")
        zeros.append(label)
        all_loads.append(dict(label,**g))
    tab("D_零载重力与所需保持矩.csv",zeros)
    save("D_零载逐件重力投影.json",all_loads)
    print("D",c2["min_gap_Nm"],flush=True)

def main():
    H,src=load_source()
    reg=registration(src)
    assert all(sha(Path(k))==v for k,v in reg["source_hashes"].items())
    cfg,bd=u.setup();spec=jm.e.spec()
    assert json.dumps(spec,sort_keys=True)==json.dumps(H["model"]["hardware"],sort_keys=True)
    for pack in sys.argv[1:]:
        {"A":stage_a,"B":stage_b,"C":stage_c,"D":stage_d}[pack](H,src,reg,cfg,bd,spec)

if __name__=="__main__":
    with n.free_roll_model():
        main()


