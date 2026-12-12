"""Reproduce and screen the signed fixed-pose unloading task. No path reselect."""
import csv
import hashlib
import json
import os
from collections import Counter
from datetime import datetime
from pathlib import Path
import sys

os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
import scipy
from scipy import sparse
from scipy.optimize import linprog

OUT=Path(__file__).resolve().parent
ROOT=OUT.parent
OLD=ROOT/"第六轮_O7P7水平A板_左右064镜像差异归因与共用Roll弹性复核"
JM=ROOT/"第六轮_O7P7-AA2工程裕量与实体交接"
P2=ROOT/"第六轮_O7P7水平足板_第二阶段配载诊断"
HP=ROOT/"第六轮_O7P7水平足板_第一阶段SolidWorks"
TASKS=ROOT/"第六轮_任务书待联合审核"
STEM="Paraxis_O7P7水平A板主动Pitch与被动弹性Roll双侧连续卸载路径可行性"
TASK=TASKS/(STEM+"_正式执行任务书_v1.0_待三方签批.md")
SIGN=TASKS/(STEM+"_v1.0_三方签批记录.md")
PATH=JM/"D_C-L-balanced-2_路径与节点.json"
EX=JM/"实体_路径变换同帧扳手和轮式定姿.json"
PROOF=OLD/"B_两组严格镜像独立接触与弹性证书.json"
sys.path.insert(0,str(OLD))
import mirror_064 as m

hp,u,n,jm,gate,stage=m.hp,m.u,m.n,m.jm,m.gate,m.prior
S=m.S
N=hp.CELLS
SIDEKIT=np.array([1.,-1.])
BP=-1.5476713930766144
KP=8.476756881183793
TOTAL=147.15
EQ=1.e-7
LIMIT={"A":12,"B":32,"C":152,"D":44}
START=11702
WIDEN=1.e-9

def norm(x):
    return m.norm(x)

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def read(p):
    return hp.read(p)

def save(n,x):
    (OUT/n).write_text(json.dumps(norm(x),ensure_ascii=False,indent=2)+"\n",encoding="utf-8")

def tab(n,data):
    rr=norm(data)
    with (OUT/n).open("w",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rr[0]))
        w.writeheader()
        for r in rr:
            w.writerow({k:json.dumps(v,ensure_ascii=False) if isinstance(v,(list,dict)) else v for k,v in r.items()})

def now():
    return datetime.now().astimezone().isoformat(timespec="milliseconds")

def journal(n="调用.jsonl"):
    f=OUT/n
    return [json.loads(s) for s in f.read_text(encoding="utf-8").splitlines()] if f.is_file() else []

def write(n,x):
    with (OUT/n).open("a",encoding="utf-8") as f:
        f.write(json.dumps(norm(x),ensure_ascii=False)+"\n")
        f.flush()
        os.fsync(f.fileno())

def solve(pack,key,tag,problem,method="highs-ipm",retry=False):
    qs=journal()
    k=sum(v["pack"]==pack for v in qs)
    assert k<LIMIT[pack] and len(qs)<240 and START+len(qs)<24000
    data=dict(id=len(qs)+1,pack=pack,pack_call=k+1,frame_id=key,label=tag,method=method,retry=retry,started=now())
    write("调用.jsonl",data)
    status="exception"
    try:
        z=linprog(problem["obj"],A_ub=problem["ub"],b_ub=problem["u"],A_eq=problem["eq"],b_eq=problem["b"],
                  bounds=problem["bounds"],method=method,options=dict(time_limit=16.,
                      primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9))
        status=int(z.status)
    finally:
        write("返回.jsonl",dict(data,status=status,ended=now()))
    if status not in (0,2) and not retry:
        return solve(pack,key,tag+"_retry",problem,"highs-ds" if method=="highs-ipm" else "highs-ipm",True)
    return z

def prepare():
    seal=sha(TASK)
    assert seal=="d66c2ee507c9fa86315ad0b7d38bbc29de967c58bd4385f2ce761f1431afccc0"
    assert seal.upper() in SIGN.read_text(encoding="utf-8-sig") and "执行前累计 11,702" in SIGN.read_text(encoding="utf-8-sig")
    ls=[OLD/"专项交付_SHA256.json",JM/"结项文件_SHA256.json",P2/"阶段交付_SHA256.json"]
    for manifest in ls:
        assert all(sha(manifest.parent/k)==v for k,v in read(manifest).items()),manifest
    assert read(OLD/"专项验收与调用总账.json")["cumulative"]==START
    raw=read(PATH)["proof"]["rows"][:65]
    ex=read(EX)["paths"]["L"]["selected"][:65]
    assert len(raw)==len(ex)==65
    stop=[float(q["foot_load_N"][1][2]) for q in raw]
    progress=1.-np.array(stop)/73.575
    final_loaded=max(i for i,v in enumerate(stop[:64]) if v>0)
    screen=sorted({min(range(1,64),key=lambda i:(abs(progress[i]-x),i)) for x in (.25,.50,.75)}|{final_loaded})
    assert screen==[16,32,48,63]
    pins=[TASK,SIGN,PATH,EX,PROOF,*ls,Path(m.__file__),Path(gate.__file__),Path(hp.__file__),Path(__file__),hp.GEO,hp.MASS_FILE,
          HP/"数学第一阶段只读复核"/"HP_正逆覆盖与阻断.csv"]
    rec=dict(start_time=now(),task_sha=seal,approval_sha=sha(SIGN),start=START,budgets=LIMIT,
             dependencies={str(k):sha(k) for k in pins},register_sha_counts=[len(read(p)) for p in ls],
             b_Nm=BP,k_Nm_per_rad=KP,q_units="rad",roll_tolerance_Nm=EQ,
             max_force_N=1e-5,max_moment_Nm=1e-6,raw_indices="000..064 only",
             parity="world Y=0; polar S and axial -S; hardware Roll and Yaw sign corrected on R; eight-axis map checked",
             selected_screen=[dict(i=i,Fz_unloading_N=stop[i],normalized_progress=progress[i],source=ex[i]["frame_id"]) for i in screen],
             solve_plan="A archive replay; B four two-sided exact nodes then order from 001 to first failure; D minimax and independent rows for failures, analytic necessary lower bounds; C only after all B screen passes",
             retries="per solve at most one alternate basis for numerical or timeout status, no retry on infeasible",
             solver={"primal_tolerance":1e-9,"dual_tolerance":1e-9,"seconds_per_trial":16},
             python=sys.version,numpy=np.__version__,scipy=scipy.__version__)
    registration=OUT/"执行登记与输入指纹.json"
    if registration.exists():
        original=read(registration)
        expected=dict(original["dependencies"])
        previous=OUT/"unload_path_gate_首轮源快照.py"
        assert sha(previous)==expected[str(Path(__file__).resolve())]
        actual=dict(rec["dependencies"])
        actual[str(Path(__file__).resolve())]=sha(previous)
        assert actual==expected and original["selected_screen"]==norm(rec["selected_screen"])
    else:
        save("执行登记与输入指纹.json",rec)
    return raw,ex,screen

def index_rows(raw,ex):
    rows=[]
    for i,(r,s) in enumerate(zip(raw,ex)):
        lo=float(r["foot_load_N"][1][2])
        fz=np.asarray(r["foot_load_N"])[:,2]
        for j,side in enumerate("LR"):
            rows.append(dict(source_path_id=s["path_id"],source_frame_id=s["frame_id"],source_node=i,
                target_path_id=s["path_id"] if j==0 else "C-L-balanced-2/strict_right",
                target_pose_frame_id=s["frame_id"] if j==0 else s["frame_id"]+"/strict_reflect",
                bearing_direction=side,source_Fz_L_R_N=fz,target_Fz_L_R_N=fz if j==0 else fz[::-1],
                normalized_unloading=1.-lo/73.575,contact_mode=s["contact_mode"],
                target_body_m_rad=np.asarray(r["pose"]) if j==0 else np.asarray(r["pose"])*m.BODY,
                site_map="same physical material IDs" if j==0 else "swap physical L/R and reflect local Y for cell ID; recalculate forces",
                history_AA2_left_source=s["path_id"],frame_coverage="登记，不等同求解或接续"))
    tab("逐侧源帧派生帧及法向份额索引.csv",rows)

class Study:
    def __init__(self,raw,ex):
        self.cfg,self.bd=u.setup()
        self.spec=jm.e.spec()
        self.raw=raw
        self.ex=ex
        self.sys={}
        self.cache={}
        self.vectors={}
        self.witnesses={}
        self.hard={}
        self.selection=[]
        self.conflicts=[]
        self.direct={}
        self.board=hp.CELLDATA["HPT_slot32"]
        xyz,ar=self.board
        assert len(xyz)==720 and abs(sum(ar)*1e6-17360)<1e-7
        assert np.max(abs(ar.reshape(36,20)-ar.reshape(36,20)[:,::-1]))<1e-12
        assert self.spec["id"]=="AA2"

    def frame(self,i,side):
        k=(i,side)
        if k in self.sys:
            return self.sys[k]
        f=self.raw[i]; info=self.ex[i]
        ref=np.asarray(f["pose"]) if side=="L" else np.asarray(f["pose"])*m.BODY
        pri=dict(f,side=side,index=i,pose=ref)
        if side=="R":
            pri["foot_load_N"]=np.asarray(f["foot_load_N"])[::-1]@S
        sid=info["frame_id"] if side=="L" else info["frame_id"]+"/strict_reflect"
        s=u.state(self.cfg,self.bd,side,ref,0.)
        reason=u.geom(s,side,0.)
        if reason:
            d=dict(i=i,side=side,key=sid,stop=reason)
            self.sys[k]=d
            return d
        if max(abs(s["theta_deg"]-90).ravel())>10+EQ:
            d=dict(i=i,side=side,key=sid,stop="spherical_theta")
            self.sys[k]=d
            return d
        assert abs(s["closure_m"])<=u.VOLUMES["position_m"]
        assert np.max(abs(s["pressure_lowest_m"]))<1e-7 and min(s["wheel_gaps"].ravel())>u.VOLUMES["position_m"]
        mat,ids,hw,law,_,desired=hp.pressure_model(s,pri,"slot_mass",self.bd,self.spec)
        assert all(v>=-EQ for v in desired) and abs(sum(desired)-TOTAL)<EQ
        assert np.max(abs(np.asarray(s["orientation"])[:,:,2]-[0,0,1]))<1e-8
        sys=gate.candidate(dict(key=sid,i=i,side=side,st=s,mat=mat,ids=ids,hw=hw,h=law,desired=desired,stop=None,
                a=-mat["q"][stage.INDEX]*stage.SIGNS,T=-mat["qF"][stage.INDEX]*stage.SIGNS[:,None]))
        sys["spring_q_rad"]=s["angles"][:,0]*SIDEKIT
        sys["spring_Roll_Nm"]=BP-KP*sys["spring_q_rad"]
        if side=="L":
            check=hp.geometry_check(s,dict(f,exchange=info))
            assert check is None,(i,check)
        else:
            left=self.frame(i,"L")
            if left["stop"]:
                sys["stop"]="source_left_geometry"
            else:
                mm=m.verify_mapping(left,sys)
                assert max(mm["geometry_max_mm"],mm["CoM_max_mm"])<1e-6
                assert max(mm["rigid_max_reflect_error"],mm["axes_world_error"])<1e-8
                assert max(mm["q_local_error_deg"],mm["motor_angle_error_deg"])<1e-6
                assert np.max(abs(sys["spring_Roll_Nm"]-left["spring_Roll_Nm"][::-1]))<=EQ
                sys["independent_geometry_mirror_errors"]=mm
        self.sys[k]=sys
        return sys

    def stats(self,s,x):
        a=stage.fast(s,x)
        pp=hp.direct(s["st"],s["mat"],s["ids"],x,s["hw"],"slot_mass",True)
        chk=pp["checks"]
        f=np.asarray(x[:-1]).reshape(-1,3)
        pts=np.asarray([p[3] for p in s["mat"]["points"]]); side=np.array([p[0] for p in s["mat"]["points"]])
        active=f[:,2]>1e-7
        slopes=np.deg2rad(np.arange(8)*45)
        dir=np.stack([np.cos(slopes),np.sin(slopes)],axis=1)
        util=np.zeros(len(f))
        util[active]=(f[active,:2]@dir.T).max(axis=1)/(.45*np.cos(np.pi/8)*f[active,2])
        max_ind=int(np.argmax(util))
        reserve=np.array([p[4] or 0 for p in s["mat"]["points"]])
        press=np.divide(f[:,2],reserve,out=np.zeros(len(f)),where=reserve>0)*100.
        p_ind=int(np.argmax(press))
        ts=a["tau_shared_Nm"][gate.ROLL]
        delta=s["spring_Roll_Nm"]-ts
        pitch=np.asarray(a["tau_physical_RPY_Nm"])[:,1]
        active=np.asarray(s["st"]["motor_deg"])
        zmask=np.isin(side,np.where(s["desired"]<=EQ)[0])
        assert max(abs(a["foot_force_world_N"][:,2]-s["desired"]))<1e-5
        assert (not zmask.any()) or (max(abs(f[zmask].ravel()))<1e-7)
        assert max(a["residuals"].values())<1e-7
        assert chk["force_global_error_N"]<1e-5 and chk["moment_global_error_Nm"]<1e-6
        assert max(chk["leg_map_error_Nm"],chk["ankle_map_error_Nm"])<1e-6
        assert max(press)<=80+1e-6 and max(util)<=1+1e-7
        assert all(m0 is None or m0>=5-1e-6 for m0 in a["CoP_edge_mm"])
        assert max(abs(pitch))<=16+1e-7 and max(abs(active))<=49+1e-7
        p_idx=int(np.argmax(abs(pitch)))
        leg_idx=int(np.argmax(abs(a["legs_Nm"])))
        legs=["L_M1","L_M2","L_M3","L_M4","R_M1","R_M2","R_M3","R_M4"]
        az_idx=int(np.argmax(abs(active)))
        return dict(checked_world_force_N=a["foot_force_world_N"],E_force_on_CPE_N=a["E_force_on_CPE_N"],
                E_moment_on_CPE_Nm=a["E_moment_on_CPE_Nm"],Roll_shared_needed_Nm=ts,elastic_Roll_Nm=s["spring_Roll_Nm"],
                Roll_local_shared_q_rad=s["spring_q_rad"],Roll_elastic_minus_required_Nm=delta,Roll_max_error_Nm=max(abs(delta)),
                yaw_reaction_CPE_Nm=-a["tau_physical_RPY_Nm"][:,2],Pitch_Nm=pitch,Pitch_reserve_Nm=16-max(abs(pitch)),Pitch_worst_leg="LR"[p_idx],
                foot_angles_phys_deg=np.rad2deg(s["st"]["angles"]),CoP_world_m=a["CoP_world_m"],CoP_edges_mm=a["CoP_edge_mm"],
                CoP_reserve_mm=min(m0 for m0 in a["CoP_edge_mm"] if m0 is not None)-5,
                leg_net_Nm=a["legs_Nm"],leg_margin_Nm=a["leg_margin_Nm"],leg_worst_axis=legs[leg_idx],
                active_angles_deg=active,active_reserve_deg=49-max(abs(active)),active_worst_axis=legs[az_idx],
                theta_deg=s["st"]["theta_deg"],theta_margin_deg=10-max(abs(s["st"]["theta_deg"]-90).ravel()),
                friction_facet_fraction=max(util),facet_leg_cell=["LR"[side[max_ind]],int(s["ids"][max_ind]%720)],
                pressure_peak_kPa=max(press),pressure_leg_cell=["LR"[side[p_ind]],int(s["ids"][p_ind]%720)],
                force_residual_N=chk["force_global_error_N"],moment_residual_Nm=chk["moment_global_error_Nm"],
                independent_map_leg_error_Nm=chk["leg_map_error_Nm"],independent_map_ankle_error_Nm=chk["ankle_map_error_Nm"],
                closure_mm=1000*s["st"]["closure_m"],contact_world_m=pts,world_contact_force_N=f,contact_global_id=s["ids"])

    def keep(self,s,result,x,code):
        id=f'{s["i"]:03d}_{s["side"]}_{code}'
        checked=self.stats(s,x)
        entry={k:v for k,v in checked.items() if k not in ("contact_world_m","world_contact_force_N","contact_global_id")}
        result.update(entry,pressure_vector_key=id)
        self.vectors[id]=np.asarray(x)
        self.witnesses[id]=dict(frame_id=s["key"],tag=code,positions=checked["contact_world_m"],
                                forces=checked["world_contact_force_N"],grid_global_0_based=checked["contact_global_id"])

    def exact_problem(self,s):
        M=s["mat"];a,T=gate.roll_map(s)
        return gate.with_eq(M,T,s["spring_Roll_Nm"]-a)

    def check(self,i,side,pack="B"):
        key=(i,side)
        if key in self.cache:
            return self.cache[key]
        s=self.frame(i,side)
        base=dict(i=i,side=side,frame_id=s["key"],pack=pack,expected_Fz_L_R_N=s.get("desired"),
                  geometry=s.get("stop"),exact_status=None,conclusion="未通过")
        if not s["stop"]:
            previous=next((v for v in journal("返回.jsonl") if v["frame_id"]==s["key"]
                            and v["label"]=="fixed_elastic_Roll_equalities" and v["status"]==2),None)
            if previous is None:
                r=solve(pack,s["key"],"fixed_elastic_Roll_equalities",self.exact_problem(s))
            else:
                from types import SimpleNamespace
                r=SimpleNamespace(status=2,success=False,message=f"原始返回 {previous['id']} 记录不可行")
            base["exact_status"]=int(r.status)
            base["solver_message"]=r.message
            if r.success:
                self.keep(s,base,r.x,"exact")
                assert base["Roll_max_error_Nm"]<=EQ
                base["conclusion"]="独立样点可行"
            elif r.status not in (2,):
                base["conclusion"]="未决"
        self.cache[key]=base
        print("screen",i,side,base["exact_status"],base["conclusion"],flush=True)
        return base


    def baseline(self):
        book=read(PROOF)["L_mother"]["independent"]["frames"]
        endpoint=[(0,"L",self.ex[0]["frame_id"]),(64,"L",self.ex[64]["frame_id"]),
                  (64,"R",self.ex[64]["frame_id"]+"/strict_reflect")]
        for i,side,key in endpoint:
            s=self.frame(i,side)
            assert not s["stop"]
            record=book[key]
            assert record["witness"]["checks"]["moment_global_error_Nm"]<1e-6
            assert np.asarray(record["grid_indices"]).tolist()==s["ids"].tolist()
            assert max(abs(np.ravel(np.asarray(record["world_contact_points_m"])-[p[3] for p in s["mat"]["points"]])))<1e-8
            base=dict(i=i,side=side,frame_id=s["key"],pack="A",expected_Fz_L_R_N=s["desired"],
                geometry=None,exact_status=0,conclusion="归档同约束精确见证回放",solver_message="无新增求解")
            self.keep(s,base,np.asarray(record["nodal_force_and_epigraph"]),"A_replay")
            assert base["Roll_max_error_Nm"]<=EQ
            self.cache[i,side]=base
        L=self.frame(0,"L");R=self.frame(0,"R")
        # Both directions use the same named physical-leg E0 force grid.
        entry=book[self.ex[0]["frame_id"]]
        xx=np.asarray(entry["nodal_force_and_epigraph"])
        assert np.array_equal(L["ids"],R["ids"])
        v=dict(i=0,side="R",frame_id=R["key"],pack="A",expected_Fz_L_R_N=R["desired"],geometry=None,exact_status=0,
            conclusion="共同E0逐格物理力原样回放",solver_message="无新增求解")
        self.keep(R,v,xx,"A_replay")
        assert v["Roll_max_error_Nm"]<=EQ
        self.cache[0,"R"]=v
        W=self.witnesses
        L0=W[self.cache[0,"L"]["pressure_vector_key"]];R0=W[v["pressure_vector_key"]]
        assert np.array_equal(L0["forces"],R0["forces"])
        data=dict(E0_source=self.ex[0]["frame_id"],same_physical_load=True,Fz_world_N=v["checked_world_force_N"],
                  L0=self.cache[0,"L"],R0=self.cache[0,"R"],endpoints=[self.cache[64,s] for s in ("L","R")],
                  stance_L_world_m=L["st"]["stance"],stance_R_world_m=R["st"]["stance"])
        save("A_共同E0与双侧064独立回放.json",data)

    def analytic(self,s):
        """Roll-difference necessity, certified directly using source equality rows."""
        p=s["mat"];a,T=gate.roll_map(s)
        # Equal pivot heights and world +X axes make demand_L - demand_R a
        # consequence of total moment balance and the prescribed normal split.
        piv=s["st"]["base"][:,0]; ax=s["st"]["axes"][:,0]
        cm=s["hw"]["CoM_world_m"]
        assert np.max(abs(ax-np.tile([1,0,0],(2,1))))<1e-8
        assert abs(piv[0,2]-piv[1,2])<1e-8
        gravity_difference=a[0]-a[1]
        values=s["desired"]
        constant=gravity_difference+float(piv[:,1]@values)-TOTAL*cm[1]
        demand_rows=T[0]-T[1]
        # Coefficients separately derived from the world moment transported to Roll pivots.
        ident=np.zeros(len(p["b"]))
        ident[3]=-1.
        ident[2]=piv[1,1]-cm[1]
        ident[1]=cm[2]-piv[0,2]
        ident[-1]=piv[0,1]-piv[1,1]
        eq_res=max(abs(demand_rows-ident@p["eq"]))
        sum_check=gravity_difference+ident@p["b"]
        assert eq_res<1e-8 and abs(sum_check-constant)<1e-9
        z=s["spring_Roll_Nm"][0]-s["spring_Roll_Nm"][1]
        return dict(frame_id=s["key"],signed_required_mirror_L_minus_R_Nm=constant,
            elastic_mirror_L_minus_R_Nm=z,signed_difference_of_residuals_Nm=z-constant,
            lower_bound_Linf_Roll_Nm=abs(z-constant)/2,
            identity_max_coeff_error=eq_res,actual_total_CoM_y_m=cm[1],Roll_pivot_y_L_R_m=piv[:,1],
            actual_normal_Fz_L_R_N=values,gravity_Roll_difference_Nm=gravity_difference,
            method="世界 X 合矩与 Fz 分载固定双足镜像净 Roll 差；对实际两残差使用三角不等式。以原接触矩阵逐列独立核对")

    def minimax(self,i,side,ind=False):
        s=self.frame(i,side)
        base=self.cache[i,side]
        if s["stop"] or base["exact_status"]!=2:
            return
        a,T=gate.roll_map(s); target=s["spring_Roll_Nm"]
        M=s["mat"];c=len(M["obj"])
        z=sparse.csr_matrix
        bounds=M["bounds"]+[(0.,None)]
        p=dict(eq=sparse.hstack([M["eq"],z((len(M["b"]),1))],format="csr"),b=M["b"],
               ub=sparse.vstack([sparse.hstack([M["ub"],z((len(M["u"]),1))]),z(np.column_stack([T,-np.ones(2)])),
                              z(np.column_stack([-T,-np.ones(2)]))],format="csr"),
               u=np.r_[M["u"],target-a,a-target],obj=np.r_[np.zeros(c),1.],bounds=bounds)
        r=solve("D",s["key"],"roll_gap_minimax_independent" if ind else "roll_gap_minimax",
             p,method="highs-ds" if ind else "highs-ipm")
        if r.success:
            f=dict(i=i,side=side,frame_id=s["key"],diagnosis="独立DS" if ind else "原配载内点",
                status=int(r.status),minimum_gap_Nm=r.x[-1],message=r.message)
            self.keep(s,f,r.x[:-1],"DS" if ind else "IPM")
            assert abs(f["Roll_max_error_Nm"]-r.x[-1])<EQ
            analytic=self.analytic(s)
            assert r.x[-1]>=analytic["lower_bound_Linf_Roll_Nm"]-EQ
            primal=float(r.fun)
            weights=np.asarray(r.ineqlin.marginals);eqw=np.asarray(r.eqlin.marginals)
            lv,uv=r.lower.marginals,r.upper.marginals
            dual=weights@p["u"]+eqw@p["b"]
            dual+=sum(v*aa for v,(aa,_) in zip(lv,p["bounds"]) if aa is not None)
            dual+=sum(v*bb for v,(_,bb) in zip(uv,p["bounds"]) if bb is not None)
            station=m.dmax(p["eq"].T@eqw+p["ub"].T@weights+lv+uv-p["obj"])
            assert abs(primal-dual)<1e-7 and station<1e-7
            f.update(dual_gap_support_Nm=dual,duality_residual_Nm=primal-dual,dual_stationarity=station,
                     analytical_lower=analytic,independent_type="八边形摩擦由逐格力重算；作用反作用和站坐标按归档定义")
            self.conflicts.append(f)
            self.direct[i,side]=analytic
            print("gap",i,side,ind,primal,analytic["lower_bound_Linf_Roll_Nm"],flush=True)
            return f
        f=dict(i=i,side=side,frame_id=s["key"],diagnosis="放开Roll平衡仍不可行",status=int(r.status),message=r.message)
        # A relaxed infeasibility cannot be assigned to Roll; check base formulation separately.
        state=solve("D",s["key"],"base_without_roll_hard_constraints",M,method="highs-ds")
        f.update(base_status=int(state.status),base_message=state.message)
        self.conflicts.append(f)
        return f

def unpack(evidence):
    return evidence.get("pressure_vector_key","")

def stop_summary(st,screen):
    side_rows=[]
    for side in "LR":
        entries=sorted([v for (i,s),v in st.cache.items() if s==side],key=lambda z:z["i"])
        observed={v["i"]:v for v in entries}
        proven=[v["i"] for v in entries if v["exact_status"]==0]
        failed=[v["i"] for v in entries if v["exact_status"]==2 or v["geometry"]]
        pref=-1
        for i in range(65):
            if i not in proven:
                break
            pref=i
        mid=[i for i in proven if 0<i<64]
        side_rows.append(dict(side=side,selected_screen=screen,
             first_known_failure=min(failed,default=None),tested_nodes=[v["i"] for v in entries],
             no_gap_node_prefix_End=pref,last_point_only_pass=max(proven,default=None),
             last_interior_pass=max(mid,default=None),
             not_tested=[i for i in range(65) if i not in observed],continuous_proven_intervals=0))
    return side_rows

def export(st,summary,gate3):
    public=[]
    fields=("Roll_max_error_Nm","Roll_local_shared_q_rad","Roll_elastic_minus_required_Nm",
            "checked_world_force_N","Pitch_Nm","yaw_reaction_CPE_Nm","E_force_on_CPE_N","E_moment_on_CPE_Nm",
            "leg_net_Nm","leg_margin_Nm","leg_worst_axis","Pitch_reserve_Nm","Pitch_worst_leg","active_angles_deg",
            "active_reserve_deg","active_worst_axis","theta_deg","theta_margin_deg","pressure_peak_kPa",
            "pressure_leg_cell","friction_facet_fraction","facet_leg_cell","CoP_reserve_mm","CoP_edges_mm",
             "force_residual_N","moment_residual_Nm","closure_mm","independent_map_leg_error_Nm","independent_map_ankle_error_Nm")
    for (_,side),case in sorted(st.cache.items()):
        row={k:case.get(k) for k in ("i","side","frame_id","pack","expected_Fz_L_R_N","geometry","exact_status","conclusion","solver_message")}
        row.update({k:case.get(k) for k in fields})
        row["pressure_vector_key"]=unpack(case)
        public.append(row)
    tab("B_逐帧双侧验收矩阵.csv",public)
    if st.conflicts:
        a=[]
        for f in st.conflicts:
            item={k:f.get(k) for k in ("i","side","frame_id","diagnosis","status","minimum_gap_Nm","message",
                   "Roll_elastic_minus_required_Nm","Roll_shared_needed_Nm","elastic_Roll_Nm","pressure_vector_key")}
            item.update({k:f.get(k) for k in fields})
            item.update(lower=f.get("analytical_lower",{}).get("lower_bound_Linf_Roll_Nm"),
                        duality_residual_Nm=f.get("duality_residual_Nm"),dual_stationarity=f.get("dual_stationarity"),
                        base_feasibility_status=f.get("base_status"))
            a.append(item)
        tab("D_失败样点与独立缺矩复核.csv",a)
        save("D_失败诊断与原始证书.json",st.conflicts)
    save("A_B_C_各关口与停止条件.json",dict(
        A="共同E0和两侧064回放通过，E0按物理腿和格ID完全相同",
        B="通过，已进入加密" if gate3 else "有中间样点未通过，后续加密关口未开启",
        C_started=gate3,summary=summary))
    cells,area=st.board
    vec={"cell_center_E_mm_each_foot":cells*1000,"cell_effective_area_mm2_each_foot":area*1e6}
    for k,x in st.witnesses.items():
        vec[k+"_points_world_m"]=x["positions"]
        vec[k+"_force_world_N"]=x["forces"]
        vec[k+"_grid_global_0based"]=x["grid_global_0_based"]
    np.savez_compressed(OUT/"逐材料格有效面积坐标和三向反力.npz",**vec)
    save("逐材料格配载索引.json",{k:dict(frame_id=x["frame_id"],tag=x["tag"],point_count=len(x["forces"])) for k,x in st.witnesses.items()})
    edges=[]
    for side in "LR":
        for i in range(64):
            l=st.cache.get((i,side));r=st.cache.get((i+1,side))
            valid=bool(l and r and l["exact_status"]==r["exact_status"]==0)
            vec_change=None
            if valid:
                w1=st.witnesses[l["pressure_vector_key"]];w2=st.witnesses[r["pressure_vector_key"]]
                a=np.zeros((2*N,3));b=a.copy()
                a[w1["grid_global_0_based"]]=w1["forces"];b[w2["grid_global_0_based"]]=w2["forces"]
                vec_change=np.max(abs(a-b),axis=0)
            edges.append(dict(side=side,interval=f"{i:03d}→{i+1:03d}",left_exact_status=l.get("exact_status") if l else None,
               right_exact_status=r.get("exact_status") if r else None,sampled_neighbor_compatible=valid,
               max_same_cell_abs_dXYZ_N=vec_change,verified_interior=False,
               conclusion="端点配载可比较，尚无区间证明" if valid else "端点受阻或区间缺测"))
    tab("相邻区间覆盖与格力变动.csv",edges)

def main():
    initial_calls=journal()
    raw,ex,scr=prepare()
    if initial_calls:
        assert len(initial_calls)==10
        save("诊断中断及续跑版本.json",dict(retained_started=10,retained_successful_infeasible_tests=9,
             prior_D_result_without_primal_artifact=10, rerun_policy="仅补回第10次诊断的原始向量，九个B不可行状态原样复用",
             first_source_sha256=sha(OUT/"unload_path_gate_首轮源快照.py"),
             revised_source_sha256=sha(Path(__file__)),
             fix="用已导入模块的 m.dmax 计算对偶残差并在续跑时复用历史状态",
             timestamp=now()))
    index_rows(raw,ex)
    z=Study(raw,ex)
    z.baseline()
    print("A done",flush=True)
    for i in scr:
        for r in "LR":
            z.check(i,r)
    gate3=all(z.cache[i,r]["exact_status"]==0 for i in scr for r in "LR")
    if not gate3:
        # Determine the first positive-order obstruction on both sides near the shared start.
        for side in "LR":
            screening_failure=min((i for i in scr if z.cache[i,side]["exact_status"]!=0),default=scr[-1])
            for i in range(1,screening_failure+1):
                status=z.check(i,side)
                if status["exact_status"]!=0:
                    break
            for (i,s),r in sorted(z.cache.copy().items()):
                if (s==side and r["exact_status"]==2):
                    diag=z.minimax(i,s)
                    if diag and diag["status"]==0:
                        check=z.minimax(i,s,True)
                        assert check["status"]==0 and abs(check["minimum_gap_Nm"]-diag["minimum_gap_Nm"])<EQ
    else:
        for idx in (range(0,65,4),range(0,65,2),range(1,64,2)):
            drain=False
            for i in idx:
                for s in "LR":
                    if z.check(i,s,pack="C")["exact_status"]!=0:
                        drain=True
            if drain:
                break
        for i,s in list(z.cache):
            if z.cache[i,s]["exact_status"]==2:
                z.minimax(i,s)
    sum0=stop_summary(z,scr)
    export(z,sum0,gate3)
    W=journal();V=journal("返回.jsonl")
    assert [w["id"] for w in W]==[v["id"] for v in V]
    c=Counter(v["pack"] for v in W)
    save("专项验收与总账.json",dict(used=len(W),budget=240,prior=START,cumulative=START+len(W),limit=24000,
        per_pack={k:c[k] for k in LIMIT},solver_return_counts=Counter(str(v["status"]) for v in V),
        sample_result=sum0,C_started=gate3,robot_promoted=0,contact_wheel_transition_not_in_scope=True,
        no_lift_no_CAD=True,stop="提交三方联合审核"))
    print("FINAL",c,sum0,flush=True)

if __name__=="__main__":
    with n.free_roll_model():
        main()



