"""Signed A/B/C driver. One row per counted call, with zero hidden solves."""
import csv
import hashlib
import json
import math
from pathlib import Path
from collections import Counter, defaultdict
import sys

sys.dont_write_bytecode=True
from differential import *

O=Path(__file__).resolve().parent
ROOT=O.parent
TASKS=ROOT/"第六轮_任务书待联合审核"
STEM="Paraxis_O7P7双电机并联差动主动足踝候选"
TASK=TASKS/(STEM+"_正式执行任务书_v1.0_待三方签批.md")
PROPOSAL=TASKS/(STEM+"_正式研究提案_v1.0_待联合审核.md")
SEAL="ab92c586d50370456fc3dc5a934bfabd37574a750079b52162ada1a213f595a9"
PPIN="756850921f48fe7b808399033e00a4a0116522a408fb68a62bf804ac302e8176"
GATE=ROOT/"第六轮_O7P7水平A板_真实足踝与执行器适配_第一关"
JM=ROOT/"第六轮_O7P7-AA2工程裕量与实体交接"
FOOT=ROOT/"第六轮_O7P7水平足板_第一阶段SolidWorks"
AA=ROOT/"第六轮_O7P7原布置AA2双侧连续接续"
PRIOR=ROOT/"第六轮_O7P7固定足印双足Roll耦合与运动学可行域"
FOOT_SRC=GATE/"01_130节点260物理足侧同帧需求.csv"
LIFT_SRC=AA/"全程同帧姿态角度力矩与接触.csv"
WHEEL_SRC=GATE/"01_450mm水平四轮孤立证据.csv"
STOCK_SRC=JM/"SolidWorks_AA2实体边界"/"AA2_研究外形定义.json"
JSON_SRC=JM/"实体_路径变换同帧扳手和轮式定姿.json"
BALANCE=ROOT/"第六轮_O7P7_Roll三工况与触地零载转换"/"A_064同帧原始格力与符号回算.csv"
BUDGET={"root":{"A":8,"B":48,"C":16},"explicit":{"A":32,"B":2000,"C":160},"interval":{"A":0,"B":96,"C":32}}
FN={"root":"非线性求根调用.jsonl","explicit":"显式几何与传力调用.jsonl","interval":"区间盒调用.jsonl"}
COUNT=Counter()
CACHE={}
REUSED=[]

def val(x):
    if isinstance(x,np.ndarray):
        return x.tolist()
    if isinstance(x,np.generic):
        return x.item()
    if isinstance(x,Path):
        return str(x)
    raise TypeError(type(x).__name__)

def j(p):
    return json.loads(p.read_text(encoding="utf-8-sig"))

def save(name,x):
    (O/name).write_text(json.dumps(x,default=val,ensure_ascii=False,indent=2,allow_nan=False)+"\n",encoding="utf8")

def rows(p):
    with p.open(encoding="utf-8-sig",newline="") as t:
        return list(csv.DictReader(t))

def table(name, records):
    data=list(records)
    with (O/name).open("w",encoding="utf-8-sig",newline="") as f:
        if not data:
            return
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in data for k in r)))
        w.writeheader()
        for r in data:
            w.writerow({k:json.dumps(v,ensure_ascii=False,default=val) if isinstance(v,(np.ndarray,list,tuple,dict)) else v for k,v in r.items()})

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def log(stage,kind,labels,fn,*args):
    k=(kind,stage)
    if COUNT[k]>=BUDGET[kind][stage]:
        raise RuntimeError(f"{k} budget exhausted")
    COUNT[k]+=1
    record=dict(call_id=f"{stage}-{kind}-{COUNT[k]:03}",package=stage,kind=kind,**labels)
    def write_record(target, data):
        with (O/target).open("a",encoding="utf8") as f:
            f.write(json.dumps(data,ensure_ascii=False,default=val,allow_nan=False)+"\n")
    write_record(FN[kind],record)
    result=None
    try:
        result=fn(*args)
        return record["call_id"],result
    finally:
        summary={k:result[k] for k in ("stop","success","iterations","residual_m","rigorous_regular") if result is not None and k in result}
        write_record("三类调用返回.jsonl",dict(record,return_status="done" if result is not None else "error",**summary))

def frame(row, archive, geom_version="main"):
    d,s=row["direction"],row["physical_leg"]
    idx=int(s=="R")
    r,p,y=np.deg2rad([float(row[f"local_{n}_axis_deg"]) for n in ("Roll","Pitch","Yaw")])
    assert abs(y)<1e-11
    physical_slots=s if d=="L" else ("R" if s=="L" else "L")
    old=archive["paths"]["L"]["selected"][int(row["node"])]["actual"][physical_slots]
    def reflection(v,axis=False):
        return MIR@np.asarray(v)*(-1 if axis else 1) if d=="R" else np.asarray(v)
    S=reflection(old["footplate"]["origin_world_m"])
    E=np.asarray(json.loads(row["E_world_m"]))
    base=np.asarray(json.loads(row["Roll_Pitch_Yaw_pivots_world_m"]))
    axes=np.asarray(json.loads(row["Roll_Pitch_Yaw_axes_world"]))
    Rws=np.array(old["footplate"]["R_world_from_local"])
    if d=="R":
        Rws=MIR@Rws@MIR
    Rcomp=Rws@rx(r)@ry(p)
    neutral_R=Rws@rx(r)@ry(p)@neutral_hand["rest"][s]
    realCPE=np.array(old["CPE"]["R_world_from_local"])
    if d=="R":
        realCPE=MIR@realCPE@MIR
    assert np.max(abs(neutral_R-realCPE))<1e-10
    assert np.max(abs(base[1]-E))<2e-8
    assert np.max(abs(base[0]-S-Rws@Z))<1e-10
    assert np.max(abs(axes[0]-Rws@EX))<1e-10 and np.max(abs(axes[1]-Rws@rx(r)@EY))<1e-10
    assert np.linalg.norm(reflection(old["joints_world_m"]["E"])-E)<1e-8
    Q=-np.array([float(row["Pitch_net_actuator_output_Nm"]),float(row["mirror_Roll_demand_Nm"])])
    f=dict(label=row["frame_id"],group=d,side=s,index=int(row["node"]),version=row["version"],key=row["force_key"],
           geometry_file=row["geometry_file"],geometry_key=row["geometry_key"],force_file=row["force_file"],
           allocation_file=row["allocation_file"],q=np.array([p,(1-2*idx)*r]),Q=Q,physical_r_rad=r,
           role=row["role"],s=float(row["path_parameter_s"]),R=Rcomp,E=E,Ep=base[1],S=S,
           Rws=Rws,axes=axes,E_F=np.asarray(json.loads(row["E_force_on_CPE_world_N"])),
           E_M=np.asarray(json.loads(row["E_moment_on_CPE_about_E_world_Nm"])),
           Yaw_old=float(row["Yaw_reaction_on_CPE_Nm"]),Ground=np.asarray(json.loads(row["world_ground_F_N"])),
           Ground_M_E=np.asarray(json.loads(row["sole_contact_moment_world_at_E_Nm"])),leg_margin=float(row["leg_margin_Nm"]),
           actual_joints={k:reflection(v) for k,v in old["joints_world_m"].items()},
           surface="A板",kind=geom_version)
    return f

def archive_inputs(resume=False,detail=False):
    assert TASK.stat().st_size==15433 and sha(TASK)==SEAL
    assert PROPOSAL.stat().st_size==13848 and sha(PROPOSAL)==PPIN
    assert j(PRIOR/"ABC_零预算总账与输入指纹.json")["global_after"]==11939
    archived=j(JSON_SRC)
    material=j(FOOT/"HP_材料边界与镜像扫掠投影.geojson")
    poly={s:np.asarray(next(r["geometry"]["coordinates"][0][:-1] for r in material["features"]
                           if r["properties"].get("profile")=="HPT_slot32" and r["properties"]["physical_leg"]==s))
          for s in "LR"}
    sources={TASK,PROPOSAL,FOOT_SRC,LIFT_SRC,WHEEL_SRC,STOCK_SRC,JSON_SRC,BALANCE,
        GATE/"01_逐相邻节点_每单位路径参数角位移.csv",GATE/"01_优先与边界工况.csv",
        GATE/"专项交付_SHA256.json",GATE/"03_AA2原比较质量逐件账.csv",
        FOOT/"HP_材料边界与镜像扫掠投影.geojson",FOOT/"HP_第一阶段三方审核报告.md",
        ROOT/"第六轮_F1足踝支承装配_独立复核"/"F1G_三方审核报告.md",
        PRIOR/"ABC_零预算总账与输入指纹.json",Path(__file__),O/"differential.py"}
    for pin in TASKS.glob("Paraxis_O7P7半被动足踝第二关_拓扑一致性*"):
        sources.add(pin)
    if (O/"interval_cover.py").exists():
        sources.add(O/"interval_cover.py")
    if detail:
        prior_B=j(O/"B_继续执行指纹.json")["inputs"]
        assert sha(O/"B_优先端点执行时驱动源码快照.py")==prior_B[str(Path(__file__))]
    prior=j(GATE/"专项交付_SHA256.json")
    for src in sources:
        if src.parent==GATE and src.name in prior:
            assert sha(src)==prior[src.name]
    primary=rows(FOOT_SRC)
    source_alt=rows(GATE/"01_优先与边界工况.csv")
    alt=[r for r in source_alt if r["node"]=="63" and (r["direction"],r["node"],r["physical_leg"],r["version"]) not in
         {(p["direction"],p["node"],p["physical_leg"],p["version"]) for p in primary} and r["force_key"]]
    # Selection and force provenance are pinned before a geometry is evaluated.
    assert len(primary)==260 and len({(p["direction"],p["node"],p["physical_leg"],p["version"]) for p in primary})==260
    for r in primary+alt:
        for k in ("allocation_file","force_file","geometry_file"):
            if r[k] and Path(r[k]).is_file():
                sources.add(Path(r[k]))
    e0={}
    rest={}
    for s in "LR":
        r=next(p for p in primary if p["direction"]=="L" and p["node"]=="0" and p["physical_leg"]==s)
        g0=archived["paths"]["L"]["selected"][0]["actual"][s]
        e0[s]=np.deg2rad([float(r["local_Pitch_axis_deg"]),(1 if s=="L" else -1)*float(r["local_Roll_axis_deg"])])
        rr=float(r["local_Roll_axis_deg"])*np.pi/180.
        rest[s]=(np.array(g0["footplate"]["R_world_from_local"])@rx(rr)@ry(e0[s][0])).T@np.array(g0["CPE"]["R_world_from_local"])
    global neutral_hand
    neutral_hand=dict(rest=rest,e0_q=e0)
    F=[frame(r,archived) for r in primary]
    ALT=[frame(r,archived,"063最大CoP替代") for r in alt]
    wheel=[]
    wheel0=archived["wheel"][0]
    for r in rows(WHEEL_SRC):
        s=r["physical_leg"]
        k=int(s=="R")
        a=wheel0["actual"][s]
        S=np.array(a["footplate"]["origin_world_m"])
        rxp,py,_=np.deg2rad(json.loads(r["physical_RPY_deg"]))
        Rws=np.array(a["footplate"]["R_world_from_local"])
        E=np.array(a["joints_world_m"]["E"])
        R=Rws@rx(rxp)@ry(py)
        assert np.max(abs(R@rest[s]-np.array(a["CPE"]["R_world_from_local"])))<1e-12
        wheel.append(dict(label=r["frame_id"],version="450 mm A板孤立配载",key=r["load_provenance"],side=s,
             q=np.array([py,(1-2*k)*rxp]),Q=-np.array(json.loads(r["shaft_gravity_hold_RPY_Nm"]))[[1,0]]*[1,1-2*k],
             R=R,E=E,Ep=E,S=S,Rws=Rws,axes=np.stack([Rws@EX,Rws@rx(rxp)@EY,R@EZ]),
             E_F=np.array(json.loads(r["E_force_on_CPE_N"])),E_M=np.array(json.loads(r["E_moment_on_CPE_Nm"])),
             Ground=np.zeros(3),Ground_M_E=np.zeros(3),actual_joints={k:np.array(v) for k,v in a["joints_world_m"].items()},
             source_row=r,kind="wheel"))
    # The archived short lift is AA2, which is a different allocation and
    # sole mass from the main slot_mass table. Only track the actual swing foot.
    lift=[]
    for d in "LR":
        data=[r for r in rows(LIFT_SRC) if r["origin_side"]==d]
        i=next(i for i,r in enumerate(data) if float(r["actual_lift_mm"])>1e-6)
        swing="R" if d=="L" else "L"
        k=int(swing=="R")
        for label,r in zip(("触地零载末帧","首个正离地","5mm短段末"),(data[i-1],data[i],data[-1])):
            rpy=np.deg2rad(np.array(json.loads(r["ankle_angles_deg"]))[k])
            torque=np.asarray(json.loads(r["drive_ankle_output_Nm"]))[k]
            assert abs(rpy[2])<1e-10
            lift.append(dict(label=f"{d}/{r['stage']}/{r['node']}/{label}",side=swing,group=d,
                version="原布置AA2原足板",key=r["source"],q=np.array([rpy[1],rpy[0]*(1-2*k)]),
                Q=-torque[[1,0]]*[1,1-2*k],kind="lift",s=float(r["s"]),lift_mm=float(r["actual_lift_mm"]),
                weight_source=str(LIFT_SRC),contact_N=json.loads(r["force_N"])[k]))
    q_rot=np.array([f["q"] for f in F])
    source_angles=np.array([[f["q"][0],f["physical_r_rad"]] for f in F])
    # Domain uses the signed task's full physical Roll extremes, then the
    # physical side's sigma conversion. The ranges are symmetric here.
    box={s:np.array([np.min(source_angles*[1,1 if s=="L" else -1],axis=0),
                     np.max(source_angles*[1,1 if s=="L" else -1],axis=0)]).T for s in "LR"}
    mass=rows(GATE/"03_AA2原比较质量逐件账.csv")
    steel=j(STOCK_SRC)["stock_mm"]
    PE=archived["model"]["geometry"]["independent_mm"]["PE"]/1000.
    geometries={}
    for i,delta in enumerate(DIFFS):
        name=f"G{i:02d}"
        for s in "LR":
            g=side_geometry(name,PARAMS|delta,archived["paths"]["L"]["selected"][0]["actual"][s],e0[s],PE,s)
            g["board_poly_m"]=poly[s]/1000.
            g["material_pass"]=all(polygon_inside(p,poly[s]) for p in g["sole_projection_xy_mm"])
            g["length_pass"]=bool(np.min(g["L"])>=.050 and np.max(g["L"])<=.400)
            g["neutral_joints"]={key:g["P0"]@(np.array(point)-np.array(archived["paths"]["L"]["selected"][0]["actual"][s]["joints_world_m"]["E"]))
                 for key,point in archived["paths"]["L"]["selected"][0]["actual"][s]["joints_world_m"].items()}
            g["stock"]=steel
            geometries[name,s]=g
    def pins():return {str(p):sha(p) for p in sorted(sources)}
    hashes=pins()
    if resume:
        before=j(O/"执行冻结与指纹.json")["inputs"]
        assert all(hashes[k]==v for k,v in before.items() if k!=str(Path(__file__)))
        assert hashes[str(Path(__file__))]!=before[str(Path(__file__))]
        assert sha(O/"A_执行时驱动源码快照.py")==before[str(Path(__file__))]
    pin_name="BC_完整回放执行指纹.json" if detail else ("B_继续执行指纹.json" if resume else "执行冻结与指纹.json")
    save(pin_name,dict(inputs=hashes,e0_q_rad=e0,rest_rotation=rest,box_p_qR_rad=box,
         primary_angle_extrema_p_qR_rad=[np.min(q_rot,axis=0),np.max(q_rot,axis=0)],
         indexing_order=["direction","node","physical_leg","version","force_key"],swing_events=lift,
         geom_tol={"rod_m":1e-6,"branch_rad":1e-5,"axis_static_Nm":1e-6},budget=BUDGET,baseline=11939,
         software={"python":sys.version,"numpy":np.__version__}))
    table("输入同帧四级索引.csv",(dict(kind=f["kind"],direction=f.get("group"),node=f.get("index"),physical_leg=f["side"],
          frame=f["label"],version=f["version"],force_key=f["key"],q_rad=f["q"],Q_Nm=f["Q"],archive=f.get("geometry_file"),
          allocation_file=f.get("allocation_file"),force_file=f.get("force_file"),geometry_key=f.get("geometry_key"),
          path_parameter_s=f.get("s"),physical_r_rad=f.get("physical_r_rad")) for f in F+ALT+lift+wheel))
    save("A_种子及坐标字典.json",{f"{n}/{s}":{k:v for k,v in g.items() if k!="stock"} for (n,s),g in geometries.items()})
    return F,ALT,lift,wheel,geometries,box,mass,hashes

def a_package(F,geometries,mass):
    audit=[]
    cases=[next(f for f in F if f["group"]==d and f["side"]==s and f["index"]==i)
           for d,s,i in (("L","L",0),("L","R",0),("L","L",64),("L","R",64),("R","R",64),("R","L",64))]
    for f in cases[2:]:
        S=external_hosts(f,mass)[0]
        I=external_hosts(f,mass)[1]
        mR=np.cross(f["Ep"]-(f["S"]+f["Rws"]@Z),S[0])+S[1]
        roll=(1 if f["side"]=="L" else -1)*(mR@f["axes"][0])
        pitch=(S[1]+I[1])@f["axes"][1]
        assert np.max(abs(f["Q"]-[pitch,roll]))<1e-6,(f["label"],f["side"],f["Q"],pitch,roll)
    baseline=None
    for i in range(16):
        n=f"G{i:02d}"
        if not all(geometries[n,s]["length_pass"] and geometries[n,s]["material_pass"] for s in "LR"):
            continue
        series=[]
        for f in cases:
            g=geometries[n,f["side"]]
            call,x=log("A","explicit",labels(g,f,"A-解析逆解和作用端核对"),evaluate,g,f,mass,False)
            series.append(x)
            audit.append(dict(explicit_id=call,**labels(g,f,"A-解析逆解"))|x)
        if not all(x["stop"] is None for x in series):
            if COUNT["explicit","A"]+len(cases)>BUDGET["explicit"]["A"]:
                break
            continue
        assert max(np.max(abs(q["theta_rad"])) for q in series[:2])<1e-11
        solved=True
        for f,res in zip(cases,series):
            g=geometries[n,f["side"]]
            initial=g["e0_q"]
            call,x=log("A","root",labels(g,f,"A-给曲柄正解")|{"initial_q_rad":initial,"max_iter":24},
                       forward_newton,g,res["theta_rad"],initial)
            dx=max(abs(x["q_rad"]-f["q"]))
            ic,indep=log("A","explicit",labels(g,f,"A-独立刚体与叉积入口"),independent,g,f["q"],res["theta_rad"],f["Q"])
            eQ=max(abs(indep["Q_recovered_Nm"]-f["Q"]))
            powers=abs(indep["motor_power_W"]-indep["ankle_power_W"])
            ok=(x["success"] and dx<=1e-5 and max(abs(res["residual_m"]))<=1e-6 and eQ<=1e-6 and
                max(abs(indep["B_m_rad"]-res["B_m_rad"]))<1e-10 and
                max(abs(indep["A_m_rad"]-res["A_m_rad"]).ravel())<1e-10 and
                np.all(powers<=1e-8+1e-8*np.maximum(abs(indep["motor_power_W"]),abs(indep["ankle_power_W"]))))
            audit.append(dict(root_id=call,independent_id=ic,**labels(g,f,"A-正解与独立刚体虚位移"),forward=x,angle_diff_rad=dx,
                recovered_Q_error_Nm=eQ,power_error_W=powers,independent=indep,pass_checks=ok,
                independent_FBD_Q_Nm=f["Q"],rank_A=2,rank_B=2,rank_combined_constraints=2,
                system_dof=2,locked_motor_instantaneous_dof=0))
            solved=solved and ok
        if solved:
            baseline=n
            break
        if COUNT["root","A"]+len(cases)>BUDGET["root"]["A"]:
            break
    table("A_自由度正逆解分支与虚功核对.csv",audit)
    save("A_关口判定.json",dict(pass_A=baseline is not None,baseline=baseline,
                    geometry_calls=COUNT["explicit","A"],root_calls=COUNT["root","A"]))
    return baseline

def labels(g,f,name):
    return dict(seed=g["seed"],side=g["side"],frame=f["label"],version=f["version"],q_rad=f["q"],
                direction=f.get("group"),node=f.get("index"),force_key=f.get("key"),mode=name)

def external_hosts(f,mass):
    # Static comparison ledger. Hosts carry the original AA2 mass in their
    # original points, including the A-board mass correction.
    f0=np.zeros((3,3)); m0=np.zeros((3,3))
    if "Ground" not in f:
        return None
    E=f["Ep"]
    f0[0]=f["Ground"]
    m0[0]=f["Ground_M_E"]+np.cross(f["E"]-E,f["Ground"])
    mass_parts=[dict(host="sole",kg=".1736",offset_mm="[-22.0506912442396,0,-25]"),*mass]
    R=np.array([f["Rws"],f["Rws"]@rx(f["q"][1]*(1 if f["side"]=="L" else -1)),
                 f["R"]@neutral_hand["rest"][f["side"]]])
    origins=np.stack((f["S"],E,f["E"]))
    for part in mass_parts:
        h=("sole","carrier","CPE").index(part["host"])
        xyz=origins[h]+R[h]@np.array(json.loads(part["offset_mm"]))*.001
        load=-9.81*float(part["kg"])*EZ
        f0[h]+=load
        m0[h]+=np.cross(xyz-E,load)
    return list(zip(f0,m0))

def support_ledger(g,f,res,mass):
    if res.get("f_N") is None or "Ground" not in f:
        return None
    ext=external_hosts(f,mass)
    E=f["Ep"]; R=f["R"]
    rr=f["S"]+f["Rws"]@Z
    p=E+res["p_m"]@R.T
    n=res["n"]@R.T
    c=E+res["c_m"]@R.T
    shaft=E+g["o"]@R.T
    axis=g["a"]@R.T
    fr=res["f_N"][:,None]*n
    crank_moment=np.cross(c-shaft,-fr)
    Mrod=np.cross(p-E,fr).sum(axis=0)
    launch=fr.sum(axis=0)
    rF=-(ext[0][0]+launch)
    rM=-(ext[0][1]+Mrod+np.cross(E-rr,ext[0][0]+launch))
    pF=-(ext[0][0]+ext[1][0]+launch)
    pM=-(ext[0][1]+ext[1][1]+Mrod)
    axle_F=np.einsum("ij,ij->i",axis,-fr)
    M_T=np.einsum("ij,ij->i",axis,crank_moment)
    radial=-fr-axle_F[:,None]*axis
    bend=crank_moment-M_T[:,None]*axis
    cpe_F=-pF-launch+ext[2][0]
    cpe_M=-pM+np.cross(c-E,-fr).sum(axis=0)+ext[2][1]
    ferr=np.linalg.norm(cpe_F-f["E_F"])
    merr=np.linalg.norm(cpe_M-(f["E_M"]+np.cross(f["E"]-E,f["E_F"])))
    return dict(rod_on_S_world_N=fr,rod_world_E_couple_Nm=Mrod,Roll_I_on_S_F_N=rF,Roll_I_on_S_M_Nm=rM,
                Pitch_CPE_on_I_F_N=pF,Pitch_CPE_on_I_M_Nm=pM,Pitch_reaction_roll_axis_check_Nm=rM@f["axes"][0],
                Pitch_free_axis_check_Nm=pM@f["axes"][1],Yaw_lock_I_on_CPE_Nm=-pM@f["axes"][2],
                crank_on_stator_axial_N=axle_F,crank_radial_N=np.linalg.norm(radial,axis=1),
                crank_tilt_Nm=np.linalg.norm(bend,axis=1),crank_couple_Nm=crank_moment,crank_total_root_Nm=np.linalg.norm(crank_moment,axis=1),
                radial_station_range_formula="对称两站：每站径向合力向量 F_perp/2 ± (M_perp×a)/d，单站幅值在 | |F_perp|/2−|M_perp|/d | 至 |F_perp|/2+|M_perp|/d；作用点须在两站中面，实际轴向分配待定",
                source_E_wrench_force_N=f["E_F"],source_E_wrench_M_Nm=f["E_M"],derived_F_N=cpe_F,derived_M_Nm=cpe_M,
                E_force_balance_error_N=ferr,E_moment_balance_error_Nm=merr,
                frozen_mass_only=True,Pitch_Roll_freedom_uses_moment_checks=True)

def envelope(g,f,res):
    if "theta_rad" not in res:
        return {}
    p,c,o=res["p_m"],res["c_m"],g["o"]
    vdir=g["P0"]@g["v0"]
    udir=g["P0"]@g["u0"]
    wdir=g["P0"]@g["w0"]
    # Stock CPE is fore/aft +z along E->C, x transverse. Its doglegs come
    # in mirrored pairs, so handed x sign cannot change the union.
    frame=np.array([vdir,wdir,udir]).T
    stock=g["stock"]
    wheel_axes=vdir
    v=g["neutral_joints"]
    obstacles=[]
    for tag in ("CPE","CPE_other"):
        for k,item in enumerate(stock[tag]):
            solid,kind,*vals=item
            assert solid=="+" and kind=="cyl"
            ax=frame@np.asarray(vals[3:6])
            obstacles.append((f"{tag}.{k}",frame@np.asarray(vals[:3])*.001,ax,0.,vals[7]*.001,vals[6]*.001,0.))
    # The two tire bands and metal core are taken separately.
    W,A=v["W"],v["A"]
    for tag,center,lo,hi,rad,inner in (("主轮胎环",W,-14,14,83.50718781016766,38.),
        ("主轮轮毂",W,-18.25,18.25,38.,0.),("辅轮正胎带",A,12,20,64.16565212421119,5.09),
        ("辅轮负胎带",A,-20,-12,64.16565212421119,5.09),("辅轮中芯",A,-20,20,12.,5.09)):
        obstacles.append((tag,center,wheel_axes,lo*.001,hi*.001,rad*.001,inner*.001))
    minima={}
    robust_neg=[]
    margins=[]
    for i in range(2):
        for part,x,y in (("杆",c[i],p[i]),("曲柄",o[i],c[i])):
            npts=65
            xyz=x+np.linspace(0,1,npts)[:,None]*(y-x)
            step=np.linalg.norm(y-x)/(2*(npts-1))
            for tag,c0,a,lo,hi,r,inn in obstacles:
                dist=cylinder_sdf(xyz,c0,a,lo,hi,r,inn)
                hit=int(np.argmin(dist))
                v=dist[hit]
                margins.append((v-step,f"{part}{i+1}/{tag}"))
                k=f"{part}{i+1}/{tag}"
                minima[k]=v*1000.
                if v<-1e-7:
                    robust_neg.append(dict(pair=k,point_m=xyz[hit],proxy_interior_depth_mm=-v*1000.,
                                          segment_fraction=hit/(npts-1)))
            RY,RX,_=coordinates(f["q"],g["side"])
            coords=(xyz@RY-Z)@RX+Z
            poly=g["board_poly_m"]
            mat_hit=np.where((coords[:,2]>-.05+1e-7)&(coords[:,2]<-.042-1e-7))[0]
            for k in mat_hit:
                if polygon_inside(coords[k,:2],poly):
                    robust_neg.append(dict(pair=f"{part}{i+1}/A板",point_m=xyz[k],segment_fraction=k/(npts-1),
                                           proxy_interior_depth_mm=1000*min(coords[k,2]+.05,-.042-coords[k,2])))
                    break
    rdist=pair_distance(c[0],p[0],c[1],p[1])
    alt=pair_distance(o[0],c[0],o[1],c[1])
    mixed=min(pair_distance(o[0],c[0],c[1],p[1]),pair_distance(o[1],c[1],c[0],p[0]))
    for minor,v in (("杆—杆中心线",rdist),("曲柄—曲柄中心线",alt),("曲柄—对杆中心线",mixed)):
        margins.append((v,minor))
        if v<1e-10:
            robust_neg.append(dict(pair=minor,proxy_interior_depth_mm=0.,grade="中心线交叉"))
    val,key=min(margins)
    return dict(known_centerline_min_lower_mm=val*1000,limiting_proxy_pair=key,
                rod_rod_centerline_mm=rdist*1000,crank_crank_centerline_mm=alt*1000,
                mixed_crank_rod_centerline_mm=mixed*1000,proxy_sample_min_distances_mm=minima,
                centerline_intrusions=robust_neg,
                radius_ceiling_if_confirmed_mm=max(0.,1000*val),
                mask_scope="归档 CPE直段与狗腿、有限胎环、轮毂、辅轮双带与板材边界。I/支座、规格未定机壳、邻腿、电缆与工具需实体取证",
                CPE_stock_transform_columns=frame)

def evaluate(g,f,mass,space=True):
    ans=inverse(g,f["q"],f.get("Q"))
    if "J" not in ans:
        return ans
    q0=g["e0_q"]
    if space:
        ans.update(envelope(g,f,ans))
    if f.get("kind") in ("main","063最大CoP替代","wheel"):
        ans["supports"]=support_ledger(g,f,ans,mass)
    initial=inverse_angle_for_joints(g,q0)
    n, cc=ans["n"],ans["c_m"]-g["o"]
    ns=(n@ry(-f["q"][0]))@rx(-f["q"][1]*(1 if g["side"]=="L" else -1))
    def angle(a,b):
        return np.rad2deg(np.arccos(np.clip(np.einsum("ij,ij->i",a,b),-1,1)))
    ans["required_ball_swivel_from_E0_deg"]=dict(at_sole=angle(ns,initial[0]),
        at_crank=angle(np.array([Rotation.from_rotvec(-w*t).apply(v) for w,t,v in zip(g["a"],ans["theta_rad"],n)]),initial[1]))
    return ans

def inverse_angle_for_joints(g,q0):
    # Neutral angles and neutral strut directions follow directly from
    # assembly dimensions; no additional geometry or load version is evaluated.
    p0,_=points(q0,g,g["side"])
    n=(p0-g["o"]-g["e"])/g["L"][:,None]
    soles=(n@ry(-q0[0]))@rx(-q0[1]*(1 if g["side"]=="L" else -1))
    return soles,n

def choose_priority(F,ALT,lift,wheel,geometries,box,mass):
    prime=sorted((f for f in F if f["index"] in (0,63,64)),key=lambda x:(x["index"],x["group"],x["side"]))
    summary=[]
    rows=[]
    all_set={}
    for i in range(16):
        name=f"G{i:02d}"
        g=geometries[name,"L"]
        caseout=[]
        prereq=g["length_pass"] and g["material_pass"]
        if prereq:
            for f in prime+ALT+lift+wheel:
                gg=geometries[name,f["side"]]
                id,res=query("B",gg,f,"优先端点",mass)
                combined=labels(gg,f,"优先端点")|{"evaluation":id}|res
                rows.append(combined)
                caseout.append((f,res,id))
        metric=[x for f,x,_ in caseout if f["kind"] in ("main","wheel","lift")]
        misses=[(f,x) for f,x,_ in caseout if f["kind"] in ("main","wheel","lift") and x["stop"]]
        solid_hits=[(f,x) for f,x,_ in caseout if f["kind"] in ("main","wheel","lift") and x.get("centerline_intrusions")]
        w=[(f,x) for f,x,_ in caseout if f["kind"]=="wheel"]
        accept=prereq and not misses and not solid_hits
        sr=dict(seed=name,L_m=g["L"],parameters=g["params"],board_material_pass=g["material_pass"],
                CPE_mount_mask=g["mask"],length_pass=g["length_pass"],endpoint_evaluations=len(caseout),
                kinematic_regular_count=sum(x["stop"] is None for x in metric),
                first_kinematic_blocker=None if not misses else labels(geometries[name,misses[0][0]["side"]],misses[0][0],misses[0][1]["stop"]),
                kinematic_block_count=len(misses),hard_proxy_intrusion_count=len(solid_hits),
                first_intrusion=None if not solid_hits else dict(frame=solid_hits[0][0]["label"],side=solid_hits[0][0]["side"],
                     exact_proxy=solid_hits[0][1]["centerline_intrusions"]),
                wheel_reason_by_side=[dict(side=f["side"],stop=x["stop"],disc=x["inverse_discriminant_m4"],hits=x.get("centerline_intrusions",[])) for f,x in w],
                admit_full=bool(accept))
        result=[x for x in metric if "J" in x]
        drive=[x for x in result if "Q_Nm" in x]
        if result:
            sr.update(worst_J_speed_gain=max(x["J_singular"][0] for x in result),min_sigmaA_mrad=min(x["A_singular_m_rad"][-1] for x in result),
                      min_absB_mrad=min(min(abs(x["B_m_rad"])) for x in result),
                      min_root_separation_rad=min(min(x["branch_separation_rad"]) for x in result),
                      min_proxy_radius_lower_mm=min(x["known_centerline_min_lower_mm"] for x in result))
        if drive:
            sr.update(same_spec_hold_Nm=max(x["common_drive_hold_Nm"] for x in drive),rod_peak_N=max(x["rod_peak_N"] for x in drive))
        summary.append(sr)
        all_set[name]=caseout
    table("B_G00-G15_种子执行矩阵.csv",summary)
    table("B_优先端点与淘汰见证.csv",rows)
    jlist=[r for r in summary if r["admit_full"]]
    def vector(r):
        return np.array([r["same_spec_hold_Nm"],r["worst_J_speed_gain"],r["rod_peak_N"],-r["min_sigmaA_mrad"],
                         -r["min_absB_mrad"],-r["min_proxy_radius_lower_mm"]])
    front=[r for r in jlist if not any(np.all(vector(s)<=vector(r)) and np.any(vector(s)<vector(r)) for s in jlist if s is not r)]
    priority=sorted(front,key=lambda x:(-x["min_sigmaA_mrad"],x["rod_peak_N"],x["same_spec_hold_Nm"]))
    admitted=[]
    if priority:
        admitted.append(priority[0]["seed"])
    if len(priority)>1:
        other=min(priority[1:],key=lambda r:(r["same_spec_hold_Nm"],r["worst_J_speed_gain"]))
        admitted.append(other["seed"])
    save("B_入围与停止状态.json",dict(admissible=[x["seed"] for x in jlist],pareto=[x["seed"] for x in front],
        full_pass_reservations=admitted,full_budget_each=260,first_rule="先最低 A 奇异值裕量，再杆力；第二套保留低保持矩的取舍",
        signed_b_stop=(not admitted)))
    print("B entry",[(r["seed"],r["kinematic_block_count"],r["hard_proxy_intrusion_count"]) for r in summary],admitted,flush=True)
    return admitted,summary,all_set

def finalize(A, admitted, recommendation,hashes):
    for kind in FN:
        for stage in "ABC":
            assert COUNT[kind,stage]<=BUDGET[kind][stage]
        (O/FN[kind]).touch(exist_ok=True)
    assert all(sha(Path(f))==v for f,v in hashes.items())
    totals={kind:{stage:COUNT[kind,stage] for stage in "ABC"} for kind in FN}
    booked=sum(totals["root"].values())
    table("缓存重读原调用索引.csv",REUSED)
    save("三本调用总账与停点.json",dict(actual=totals,budgets=BUDGET,baseline=11939,cumulative=11939+booked,global_cap=24000,
         original_full_quasistatic_certificates=1,full_robot_promotions=0,recommendation=recommendation,passed_A=A,
         admitted_B=admitted,new_contact_allocation=0,new_robot_poses=0,CAD_designs=0,real_mass_backsubstitutions=0,
         input_pins_match=True,reused_records=len(REUSED)))

def main():
    detail=sys.argv[1:]==["--resume-detail"]
    resume=sys.argv[1:]==["--resume-B"] or detail
    if not resume and any((O/p).exists() for p in (*FN.values(),"三类调用返回.jsonl")):
        raise SystemExit("已有调用账。复现请在同级的独立空目录中运行，不能覆盖已记预算。")
    F,ALT,lift,wheel,geom,box,mass,hashes=archive_inputs(resume,detail)
    if resume:
        for kind,name in FN.items():
            ledger=O/name
            if ledger.exists():
                for line in ledger.read_text(encoding="utf8").splitlines():
                    r=json.loads(line)
                    assert r["package"]=="A" or (detail and r["package"]=="B" and r["mode"]=="优先端点")
                    COUNT[kind,r["package"]]+=1
        done=j(O/"A_关口判定.json")
        assert done["pass_A"] and done["geometry_calls"]==COUNT["explicit","A"] and done["root_calls"]==COUNT["root","A"]
        A=done["baseline"]
    else:
        A=a_package(F,geom,mass)
    if A is None:
        finalize(A,[],None,hashes)
        return
    if detail:
        admitted,seeds=reload_endpoint_index()
        raw=rows(O/"B_优先端点与淘汰见证.csv")
        initial={name:[] for name in admitted}
        for name in admitted:
            for f in lift+wheel:
                r=next(r for r in raw if r["seed"]==name and r["frame"]==f["label"] and r["side"]==f["side"])
                rec={k:np.array(json.loads(r[k])) for k in ("theta_rad","A_m_rad","B_m_rad","tau_Nm") if r[k]}
                rec["stop"]=r["stop"] or None
                initial[name].append((f,rec,r["evaluation"]))
    else:
        admitted,seeds,initial=choose_priority(F,ALT,lift,wheel,geom,box,mass)
    recommendation=None
    if admitted:
        recommendation=finish_candidates(admitted,initial,F,ALT,lift,wheel,geom,box,mass)
    finalize(A,admitted,recommendation,hashes)

def query(stage,g,f,mode,mass,space=True):
    key=(g["seed"],g["side"],tuple(f["q"]),f["version"],f.get("key"),space)
    if stage!="C" and key in CACHE:
        entry=CACHE[key]
        REUSED.append(dict(reused_id=entry[0],package=stage,**labels(g,f,mode)))
        return entry
    entry=log(stage,"explicit",labels(g,f,mode),evaluate,g,f,mass,space)
    if stage!="C":
        CACHE[key]=entry
    return entry


def reload_endpoint_index():
    seeds=rows(O/"B_G00-G15_种子执行矩阵.csv")
    selected=j(O/"B_入围与停止状态.json")["full_pass_reservations"]
    for row in seeds:
        assert row["seed"].startswith("G")
    return selected,seeds

def regular_cover(stage,g,start,n,seed_boxes=None):
    from interval_cover import box_evaluate
    queue=[(None,"b",np.asarray(start),0)] if seed_boxes is None else list(seed_boxes)
    out=[]
    unresolved=[]
    for i in range(n):
        if not queue:
            break
        parent,id,box,depth=queue.pop(0)
        iid,res=log(stage,"interval",dict(seed=g["seed"],side=g["side"],rad_box=box,precision_digits=32,
                    box_id=id,parent=parent),box_evaluate,g,box)
        out.append(dict(eval_id=iid,box_id=id,parent=parent,rad_box=box,depth=depth,**res))
        if not res["rigorous_regular"]:
            # Refine in the larger fraction of the original rectangular span.
            normalized=(box[:,1]-box[:,0])/(start[:,1]-start[:,0])
            ix=int(np.argmax(normalized))
            mid=(box[ix,0]+box[ix,1])/2
            x,y=box.copy(),box.copy()
            x[ix,1],y[ix,0]=mid,mid
            queue.extend((iid,id+s,b,depth+1) for s,b in (("0",x),("1",y)))
    unresolved=queue
    return out, unresolved

def finite_pose(label,version,q,side):
    return dict(label=label,version=version,key=label,side=side,q=np.asarray(q),Q=None,kind="geometry")

def motor_mass_ledger(g,mass):
    base=[r for r in mass if r["part"] in ("Roll_motor_stator_rotor","Roll_reduction_housing","Roll_driven_flange",
               "Pitch_motor_stator_rotor","Pitch_reduction_housing","Pitch_driven_flange")]
    removal=sum(float(r["kg"]) for r in base)
    assert abs(removal-.650)<1e-12
    cases=[]
    for r in base:
        host=r["host"]
        x=np.array(json.loads(r["offset_mm"]))/1000
        p0,r0=g["e0_q"]
        xyz=x if host=="sole" else (rx(r0)@x if host=="carrier" else (rx(r0)@ry(p0)@neutral_hand["rest"][g["side"]]@x))
        cases.append(dict(seed=g["seed"],side=g["side"],old=r["part"],host=r["host"],sign=-1,
                          mass_kg=float(r["kg"]),E0_com_world_basis_at_E_m=xyz,local_tensor_kg_m2=None,
                          evidence="原AA2概念质量账，非实体秤重"))
    for i in range(2):
        th=np.zeros(2)
        p,_=points(g["e0_q"],g,g["side"])
        c=g["o"]+g["e"]
        model=[("电机组壳体/底座","CPE",g["o"][i],f"m_M{i+1}+m_B{i+1}","轴心仅几何参考，真实局部质心与惯量未知"),
               ("曲柄","曲柄",g["o"][i]+.5*g["e"][i],f"m_C{i+1}","均匀直臂半长质心仅代理"),
               ("杆与两球端","活动杆",.5*(c[i]+p[i]),f"m_R{i+1}+m_J{i+1}","均匀杆为中点，球端需单列真实质量"),
               ("鞋座与挂点紧固","S",p[i],f"m_S{i+1}","挂点仅几何参考，外形质量未知")]
        for nm,host,xyz,sym,evidence in model:
            cases.append(dict(seed=g["seed"],side=g["side"],new=nm+str(i+1),host=host,sign=1,mass_kg=sym,
                E0_com_world_basis_at_E_m=g["P0"].T@xyz,local_tensor_kg_m2=None,evidence=evidence))
    return cases

def finish_candidates(admitted,initial,F,ALT,lift,wheel,geom,box,mass):
    grid_data=[]; full_data=[]; paths=[]; independent_rows=[]; cases_summary=[]; boxes=[]
    mass_table=[]
    speed=[]; energy=[]
    for name in admitted:
        chosen={}
        # First preserve all 260 exact source rows for each geometry.
        for f in F:
            g=geom[name,f["side"]]
            eid,r=query("B",g,f,"260足侧主表回放",mass)
            full_data.append(labels(g,f,"主回放")|dict(call=eid,path_s=f["s"],source_leg_margin_Nm=f["leg_margin"],
                body_host_frame_R=f["R"],source_version=f["version"],source_normal_N=float(f["Ground"][2]))|r)
            chosen[f["group"],f["side"],f["index"]]=(f,r,eid)
        for group in "LR":
            for side in "LR":
                seq=[chosen[group,side,i] for i in range(65)]
                if not all("J" in x[1] for x in seq):
                    continue
                theta=np.unwrap([v[1]["theta_rad"] for v in seq],axis=0)
                for i in range(64):
                    f,r,eid=seq[i]
                    end,s,neid=seq[i+1]
                    dt=end["s"]-f["s"]
                    vel=(theta[i+1]-theta[i])/dt
                    ank=(end["q"]-f["q"])/dt
                    speed.append(dict(seed=name,group=group,physical_side=side,from_key=f["label"],to_key=end["label"],
                                     from_id=eid,to_id=neid,ds=dt,theta_unwrapped_start_rad=theta[i],
                                     theta_unwrapped_end_rad=theta[i+1],theta_rad_per_path_s=vel,
                                     ankle_p_qR_rad_per_path_s=ank,tangent_left_rad_per_path_s=r["J"]@ank,
                                     start_tau_crank_Nm=r["tau_Nm"],end_tau_crank_Nm=s["tau_Nm"],
                                     at_start_power_W_per_dsdt=r["tau_Nm"]*vel,
                                     motor_rpm_per_N_per_dsdt=vel*60/(2*np.pi),
                                     forward_motor_tau_Nm_times_N_for_eta08=r["tau_Nm"]/.8,
                                     reverse_motor_tau_Nm_times_N_for_eta07=r["tau_Nm"]*.7,
                                     time_basis="s为路径参数，需实测ds/dt；效率为灵敏度假设"))
        sides={}
        for side in "LR":
            g=geom[name,side]
            mass_table+=motor_mass_ledger(g,mass)
            p,q=box[side]
            grid_counts=Counter()
            samples=[(i,j) for i,j in ((0,0),(0,8),(8,0),(8,8),(0,4),(4,0),(4,8),(8,4),(4,4))]
            samples.extend((i,j) for i in range(9) for j in range(9) if (i,j) not in samples)
            for i,j in samples:
                f=finite_pose(f"{side}/9x9/{i}/{j}","足式复合角域，无同版外载",np.array([np.linspace(*p,9)[i],np.linspace(*q,9)[j]]),side)
                eid,r=query("B",g,f,"角域复合采样",mass)
                grid_data.append(labels(g,f,"角域复合采样")|dict(call=eid,i=i,j=j)|r)
                grid_counts["closed"]+=r["stop"] is None
                grid_counts["proxy_hit"]+=bool(r.get("centerline_intrusions"))
            fW=next(f for f in wheel if f["side"]==side)
            track=[]
            for i in range(17):
                qhere=g["e0_q"]+(i/16)*(fW["q"]-g["e0_q"])
                f=finite_pose(f"{side}/450mm内部直线/{i:02}","450mm踝内部几何直线，无整机同帧",qhere,side)
                eid,r=query("B",g,f,"踝内部450 mm连通诊断",mass)
                d=labels(g,f,"450mm内部角诊断")|dict(call=eid,progress=i/16)|r
                track.append(d)
                paths.append(d)
            bad=[a for a in track if a["stop"] or a.get("centerline_intrusions")]
            sides[side]=dict(grid_feasible=grid_counts["closed"],grid_proxy_hits=grid_counts["proxy_hit"],
               straight_path_feasible=sum(r["stop"] is None and not r.get("centerline_intrusions") for r in track),
               first_straight_blocker=None if not bad else {k:bad[0].get(k) for k in
                   ("frame","progress","stop","q_rad","inverse_discriminant_m4","centerline_intrusions")})
        # The exact geometric mirrors share the same interval proof;
        # compare every material parameter and the implicit sign map.
        L,R=geom[name,"L"],geom[name,"R"]
        assert np.max(abs(L["L"]-R["L"]))<1e-14
        assert np.max(abs(L["o"]@MIR-R["o"]))<1e-13 and np.max(abs(-L["a"]@MIR-R["a"]))<1e-13
        interval, missing=regular_cover("B",L,box["L"],48)
        boxes.extend(dict(seed=name,physical_side="L",mirror="R由奇偶向量镜像证明",**r) for r in interval)
        all_returns=[(f,r,eid) for f,r,eid in chosen.values() if "tau_Nm" in r]
        assert all_returns
        extremes={}
        find=lambda fun:max(all_returns,key=lambda record:fun(record[1]))
        for t in range(2):
            f,r,eid=find(lambda a:abs(a["tau_Nm"][t]))
            extremes[f"M{t+1}_hold_peak"]=dict(label=f["label"],group=f["group"],side=f["side"],q=f["q"],eid=eid,
                                            tau=r["tau_Nm"],rod=r["f_N"],Q=f["Q"],J=r["J"])
        f,r,eid=find(lambda a:np.max(abs(a["f_N"])))
        extremes["rod_peak"]=dict(label=f["label"],side=f["side"],q=f["q"],eid=eid,rod=r["f_N"],tau=r["tau_Nm"])
        f,r,eid=find(lambda a:a["J_singular"][0])
        extremes["max_active_velocity_gain"]=dict(label=f["label"],side=f["side"],eid=eid,singular=r["J_singular"])
        srows=[x for x in speed if x["seed"]==name]
        pa=max(srows,key=lambda a:max(abs(a["theta_rad_per_path_s"])),default=None)
        # Independent points: both E0 sides, all four 064 role/sides, both
        # 450 standalones. Also algebraic checks at highest composite load
        # and at the short suspension events where compatible source exists.
        indep_cases=[]
        indep_cases += [(chosen["L",s,0][0],chosen["L",s,0][1],True) for s in "LR"]
        indep_cases += [(chosen[d,s,64][0],chosen[d,s,64][1],True) for d in "LR" for s in "LR"]
        for f in wheel:
            x=compact_inverse_from_seed(initial[name],f)
            indep_cases.append((f,x,True))
        for which in ("M1_hold_peak","M2_hold_peak"):
            w=extremes[which]
            match=next((f,r) for f,r,eid in all_returns if eid==w["eid"])
            indep_cases.append((*match,False))
        for f in lift:
            indep_cases.append((f,compact_inverse_from_seed(initial[name],f),False))
        for f,r,do_root in indep_cases:
            g=geom[name,f["side"]]
            if not r or r.get("stop"):
                independent_rows.append(labels(g,f,"C-缺解析逆解")|dict(pass_check=False))
                continue
            id1,res=log("C","explicit",labels(g,f,"C-不同实现位置和力臂"),independent,g,f["q"],r["theta_rad"],f["Q"])
            fwd=None
            resid=None
            rid=None
            if do_root:
                if f["kind"]=="wheel":
                    # The 17-point diagnostic supplies preceding same-branch
                    # coordinates if feasible; otherwise wheel point's
                    # independent forward check starts from its archived angle.
                    prev=next(x for x in paths if x["seed"]==name and x["side"]==g["side"] and x["progress"]==15/16)
                    start=np.array(prev["q_rad"] if prev["stop"] is None else f["q"])
                else:
                    start=g["e0_q"] if f["index"]==0 else chosen[f["group"],f["side"],63][0]["q"]
                rid,fwd=log("C","root",labels(g,f,"C-指定正解回代")|{"initial_q_rad":start,"max_iter":24},
                           forward_newton,g,r["theta_rad"],start)
                resid=np.max(abs(fwd["q_rad"]-f["q"]))
            errA=np.max(abs(res["A_m_rad"]-r["A_m_rad"]))
            errB=np.max(abs(res["B_m_rad"]-r["B_m_rad"]))
            errQ=np.max(abs(res["Q_recovered_Nm"]-f["Q"]))
            errT=np.max(abs(res["tau_Nm"]-r["tau_Nm"]))
            errors=abs(res["motor_power_W"]-res["ankle_power_W"])
            good=(max(abs(res["length_residual_m"]))<=1e-6 and e_ok(errA,errB,errQ,errT) and
                np.all(errors<=1e-8+1e-8*np.maximum(abs(res["motor_power_W"]),abs(res["ankle_power_W"]))) and
                (not do_root or fwd["success"] and resid<=1e-5))
            independent_rows.append(labels(g,f,"C-独立点闭环与虚功")|dict(independent_id=id1,root_id=rid,forward=fwd,
                angle_diff_rad=resid,max_err_A=errA,max_err_B=errB,max_err_Q_Nm=errQ,max_err_tau_Nm=errT,
                power_error_W=errors,pass_check=bool(good),independent=res))
        # Give each candidate a bounded C subdivision reserve if B remains incomplete.
        Cint,missing=regular_cover("C",L,box["L"],16,missing)
        boxes.extend(dict(seed=name,physical_side="L",mirror="R由奇偶向量镜像证明",**r) for r in Cint)
        ready=[row for row in independent_rows if row["seed"]==name]
        cand=[r for f,r,_ in chosen.values()]
        support=[r["supports"] for r in cand if r.get("supports")]
        station=dict(max_motor_force_radial_N=max(max(s["crank_radial_N"]) for s in support),
            max_motor_force_axial_N=max(max(abs(s["crank_on_stator_axial_N"])) for s in support),
            max_motor_overturn_Nm=max(max(s["crank_tilt_Nm"]) for s in support),
            max_roll_reaction_N=max(np.linalg.norm(s["Roll_I_on_S_F_N"]) for s in support),
            max_pitch_reaction_N=max(np.linalg.norm(s["Pitch_CPE_on_I_F_N"]) for s in support),
            max_CPE_Yaw_constraint_Nm=max(abs(s["Yaw_lock_I_on_CPE_Nm"]) for s in support),
            max_original_E_force_residual_N=max(s["E_force_balance_error_N"] for s in support),
            max_original_E_moment_residual_Nm=max(s["E_moment_balance_error_Nm"] for s in support),
            max_EI_min_Nm2_per_SF_K2=max(max(r["Euler_EI_min_Nm2_per_SF_K2"]) for f,r,_ in all_returns))
        import math
        certified=[d for d in interval+Cint if d["rigorous_regular"]]
        area=lambda x:float(np.prod(np.diff(x,axis=1)))
        cov=sum(area(d["rad_box"]) for d in certified)/area(box["L"])
        assert abs(cov+sum(area(r[2]) for r in missing)/area(box["L"])-1.)<1e-10
        cases_summary.append(dict(seed=name,full_rows=len(cand),full_closed=sum(r["stop"] is None for r in cand),
            full_proxy_hits=sum(bool(r.get("centerline_intrusions")) for r in cand),foot_grid_and_wheel=sides,
            interval_full_cover=not missing,interval_fraction_certified=cov,interval_certified_count=len(certified),
            interval_undecided=[dict(parent=p,id=k,rad=bb,depth=d) for p,k,bb,d in missing],
            min_interval_A_lower_mrad=min((q["sigma_minA_lower_m_rad"] for q in certified),default=None),
            min_interval_B_lower_mrad=min((q["smallest_B_lower_m_rad"] for q in certified),default=None),
            station_proxy=station,extremes=extremes,peak_speed_sample=pa,
            C_cases=len(ready),C_pass=sum(r["pass_check"] for r in ready),
            all_main_regular=all(r["stop"] is None and not r.get("centerline_intrusions") for r in cand),
            worst_hold_Nm=max(r["common_drive_hold_Nm"] for _,r,_ in all_returns),
            min_node_singular_A=min(r["A_singular_m_rad"][-1] for _,r,_ in all_returns),
            max_node_singular_J=max(r["J_singular"][0] for _,r,_ in all_returns),
            radius_proxy_mm=min(r["known_centerline_min_lower_mm"] for _,r,_ in all_returns),
            max_joint_swivel_deg=max(max(max(v) for v in r["required_ball_swivel_from_E0_deg"].values()) for _,r,_ in all_returns)))
    for name,data in (("B_260足侧驱动和承力完整回放.csv",full_data),("B_复合足式角域9x9.csv",grid_data),
                      ("B_450mm_17点内部角连通.csv",paths),("B_逐段曲柄力矩和路径速度.csv",speed),
                      ("BC_方向舍入区间盒.csv",boxes),("C_独立正逆解与虚功复核.csv",independent_rows),
                      ("B_拆装质量和运动刚体需求账.csv",mass_table)):
        table(name,data)
    save("BC_候选结论与未覆盖域.json",cases_summary)
    eligible=[r for r in cases_summary if r["all_main_regular"] and r["C_cases"]==r["C_pass"]
              and all(x["straight_path_feasible"]==17 and x["grid_proxy_hits"]==0
                      for x in r["foot_grid_and_wheel"].values())]
    # Endpoints-only or incompletely connected stow remains a useful
    # mathematical comparison. Recommendation remains optional.
    choice=max(eligible,key=lambda r:(r["interval_fraction_certified"],-r["worst_hold_Nm"]),default=None)
    return choice["seed"] if choice else None

def e_ok(a,b,q,t):
    return a<=1e-10 and b<=1e-10 and q<=1e-6 and t<=1e-6

def compact_inverse_from_seed(arch,f):
    return next((r for prev,r,_ in arch if prev["label"]==f["label"] and prev["side"]==f["side"]),None)


if __name__=="__main__":
    main()


