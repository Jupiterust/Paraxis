"""Signed O7P7 high-mount comparison. Ledgered forward roots only."""
from pathlib import Path
import csv, json, hashlib, sys, re
from collections import Counter
from dataclasses import dataclass
import numpy as np

sys.dont_write_bytecode=True
O=Path(__file__).resolve().parent
B=O.parent
PR=B/"第六轮_O7P7双电机并联差动主动足踝候选"
GR=B/"第六轮_O7P7_G08同规格双驱动与支承球铰适配"
TJ=B/"第六轮_任务书待联合审核"
STEM="Paraxis_O7P7高置同轴双驱动跨主轮双侧长杆与G08结构对照"
TASK=TJ/(STEM+"_正式执行任务书_v1.0_待三方签批.md")
PRO=TJ/(STEM+"_正式研究提案_v1.0_待联合审核.md")
sys.path.insert(0,str(PR))
import run as old
from cross_geometry import *

LIMIT={"root":{1:6,2:24,3:12},"interval":{1:0,2:48,3:16},
       "explicit_A":{1:12,2:456,3:24},"explicit_B":{1:28,2:1144,3:96}}
FN={"root":"数值求根","interval":"区间盒","explicit_A":"显式A_G08","explicit_B":"显式B"}
COUNTS=Counter()

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def j(p):return json.loads(p.read_text(encoding="utf-8-sig"))
def vals(x):
    if isinstance(x,Path):return str(x)
    if isinstance(x,np.ndarray):return x.tolist()
    if isinstance(x,np.generic):return x.item()
    raise TypeError(type(x).__name__)
def save(n,value):
    (O/n).write_text(json.dumps(value,ensure_ascii=False,indent=2,default=vals,allow_nan=False)+"\n",encoding="utf8")
def csvs(path):
    with path.open(encoding="utf-8-sig",newline="") as f:return list(csv.DictReader(f))
def table(n,rows):
    rr=list(rows)
    with (O/n).open("w",encoding="utf-8-sig",newline="") as f:
        fields=list(dict.fromkeys(k for r in rr for k in r))
        if not fields:
            f.write("record\n")
            return
        wr=csv.DictWriter(f,fieldnames=fields)
        wr.writeheader()
        for r in rr:
            wr.writerow({k:json.dumps(v,ensure_ascii=False,default=vals) if isinstance(v,(dict,list,tuple,np.ndarray)) else v for k,v in r.items()})
def append(fn,row):
    with (O/fn).open("a",encoding="utf8") as p:
        p.write(json.dumps(row,ensure_ascii=False,default=vals,allow_nan=False)+"\n")
def call(stage,k,g,f,extra,fun,*args):
    s=(stage,k)
    if COUNTS[s]>=LIMIT[k][stage]:raise RuntimeError(f"budget exhausted {s}")
    COUNTS[s]+=1
    i=f"G{stage}-{k}-{COUNTS[s]:04d}"
    key=dict(call_id=i,gate=stage,class_id=k,seed=g["seed"],side=g["side"],frame=f["frame"],
             version=f["version"],direction=f.get("direction"),node=f.get("node"),source=f.get("source"),source_call=f.get("source_call"))
    append(FN[k]+"调用.jsonl",key|extra)
    status="exception"
    r={}
    try:
        r=fun(*args)
        status="returned"
        return i,r
    finally:
        append("调用返回.jsonl",key|dict(status=status)|{x:r[x] for x in ("stop","success","iterations","rigorous_regular") if x in r})

def array(d,k):
    return np.asarray(json.loads(d[k]),dtype=float)
def vectorize(g):
    return {k:np.array(v,dtype=float) if isinstance(v,list) else v for k,v in g.items()}

def inputs():
    for p,n,d in ((TASK,13745,"c9582f1c91821c018022a286d8ea57a92b7acdce724d5be6ddb149920fb7424e"),
                  (PRO,10948,"6aafd6e1b4503e1fddcdbde3a43ee952e7e3151fc621fa332c6fed15d4cdbf77")):
        assert p.stat().st_size==n and sha(p)==d
    refs=[(TJ/t).resolve() for t in re.findall(r"\[[^\]]+\]\(([^)]+)\)",TASK.read_text(encoding="utf-8-sig"))]
    assert len(refs)==8 and all(r.is_file() for r in refs)
    assert j(GR/"关键结果及零额度执行账.json")["global_after"]==11961
    names=dict(main="B_260足侧驱动和承力完整回放.csv",grid="B_复合足式角域9x9.csv",
               stow="B_450mm_17点内部角连通.csv",priority="B_优先端点与淘汰见证.csv")
    manifest=j(PR/"专项交付_SHA256.json")
    pin={TASK,PRO,*refs,PR/"专项交付_SHA256.json",GR/"关键结果及零额度执行账.json",
         old.FOOT_SRC,old.STOCK_SRC,old.JSON_SRC,old.WHEEL_SRC,
         PR/"BC_完整回放执行指纹.json",PR/"A_种子及坐标字典.json",PR/"run.py",PR/"differential.py",PR/"interval_cover.py",
         Path(__file__),O/"cross_geometry.py"}
    for n in [*names.values(),"A_种子及坐标字典.json","BC_完整回放执行指纹.json","run.py","differential.py","interval_cover.py"]:
        p=PR/n
        assert sha(p)==manifest[n],n
        pin.add(p)
    prev=j(PR/"BC_完整回放执行指纹.json")
    for fn in (old.FOOT_SRC,old.STOCK_SRC,old.JSON_SRC,old.WHEEL_SRC):
        assert sha(fn)==prev["inputs"][str(fn)],fn
    arch=j(old.JSON_SRC)
    spec=j(old.STOCK_SRC)
    cfg=j(PR/"A_种子及坐标字典.json")
    old.neutral_hand={k:{s:np.array(v) for s,v in d.items()} for k,d in (("rest",prev["rest_rotation"]),("e0_q",prev["e0_q_rad"]))}
    domain={s:np.array(v) for s,v in prev["box_p_qR_rad"].items()}
    feet={}
    for s in "LR":
        g=vectorize(cfg["G08/"+s])
        g["stock"]=spec["stock_mm"]
        g["neutral_joints"]={k:np.array(v) for k,v in g["neutral_joints"].items()}
        E0=arch["paths"]["L"]["selected"][0]["actual"][s]
        rw=unit(E0["wheel_axis_world"])
        if rw@g["v0"]<0:rw=-rw
        assert np.linalg.norm(rw-g["v0"])<1e-12
        g["wheel_axis_local"]=g["P0"]@rw
        g["w_axis_cross_residual"]=np.linalg.norm(np.cross(g["u0"],rw)-g["w0"])
        g["obstacles"]=stock_cylinders(g)
        feet[s]=g
    geos={("A",s):feet[s] for s in "LR"}
    for i,(xi,o) in enumerate(VARIANTS,1):
        n=f"B{i:02d}"
        for s in "LR":
            g=B_seed(n,s,feet["L"],xi,o,feet[s])
            g["obstacles"]=feet[s]["obstacles"]
            geos[n,s]=g
        left,right=geos[n,"L"],geos[n,"R"]
        assert np.max(abs(left["o"]@MIR-right["o"]))<1e-11 and np.max(abs(left["a"]@(-MIR)-right["a"]))<1e-11
        assert np.max(abs(left["L"]-right["L"]))<1e-11
    pin={str(p):sha(p) for p in sorted(pin)}
    save("A_签批与初始输入指纹.json",pin)
    save("A_全精度种子和坐标字典.json",{f"{n}/{s}":{k:v for k,v in g.items() if k not in ("stock","obstacles")} for (n,s),g in geos.items()})

    raws={(r["direction"],r["node"],r["physical_leg"],r["version"]):r for r in csvs(old.FOOT_SRC)}
    world={}
    for k,row in raws.items():
        fr=old.frame(row,arch)
        world[k]=fr
    for k,f in world.items():
        d,i,s,v=k
        peer=world[d,i,"L" if s=="R" else "R",v]
        f["neighbor"]=peer["R"],peer["Ep"]
    ww=arch["wheel"][0]["actual"]
    wheel_world={}
    for s,a in ww.items():
        if s not in "LR": continue
        R=np.array(a["CPE"]["R_world_from_local"])@old.neutral_hand["rest"][s].T
        E=np.array(a["joints_world_m"]["E"])
        wheel_world[s]=dict(R=R,Ep=E)
    for s,f in wheel_world.items():
        p=wheel_world["R" if s=="L" else "L"]
        f["neighbor"]=(p["R"],p["Ep"])
    src={}
    for k,n in names.items():
        store=[]
        for idx,r in enumerate(csvs(PR/n),2):
            if r["seed"]!="G08":continue
            f=dict(frame=r["frame"],side=r["side"],q=array(r,"q_rad"),Q=array(r,"Q_Nm") if r.get("Q_Nm") else None,
                   direction=r.get("direction") or None,node=int(r["node"]) if r.get("node") else None,version=r["version"],
                   force_key=r.get("force_key") or None,source=str(PR/n),source_line=idx,
                   source_call=r.get("call") or r.get("evaluation"),dataset=k,raw=r,key=None)
            wk=(r["direction"],r["node"],r["side"],r["version"])
            if wk in world:
                f.update(world[wk])
                # Both frame dictionaries use q, but the former is kept for the source ref.
                assert np.max(abs(f["q"]-array(r,"q_rad")))<1e-10
            if r["frame"].endswith("wheel/0") and k=="priority":
                f.update(wheel_world[f["side"]])
            f["idx"]=(f["frame"],f["side"],f["direction"],f["node"],f["version"],f["force_key"])
            store.append(f)
        src[k]=store
    prim=[f for f in src["main"] if f["node"] in (0,63,64)]
    prim+= [f for f in src["priority"] if f["frame"].endswith("5mm短段末") or f["frame"].endswith("wheel/0")]
    assert len(prim)==16
    assert len(src["main"]+src["grid"]+src["stow"])==456
    table("A_冻结工况索引.csv",(dict(source=f["source"],line=f["source_line"],record=f["source_call"],
        frame=f["frame"],side=f["side"],direction=f["direction"],node=f["node"],version=f["version"],
        force_key=f["force_key"],q_rad=f["q"],load=f["Q"],priority=f in prim if False else f["idx"] in {p["idx"] for p in prim})
        for f in src["main"]+src["grid"]+src["stow"]+prim[12:]))
    mass=csvs(old.GATE/"03_AA2原比较质量逐件账.csv")
    return geos,src,prim,domain,pin,mass

def installation(g,A):
    P0=g["P0"]
    origin=(g["o"].mean(axis=0)-g["neutral_joints"]["W"])@P0
    dzA=(g["o"].mean(axis=0)-A["o"].mean(axis=0))@P0
    a=g["wheel_axis_local"]
    x=g["o"][1]-g["o"][0]
    return dict(seed=g["seed"],side=g["side"],station_E_mm=1000*g["centerline_station_m"],E0_Wrelative_z_mm=1000*origin[2],
                E0_Arelative_z_mm=1000*dzA[2],E0_above_wheel_top_mm=1000*(origin[2]-.08350718781016766),
                shaft_separation_mm=1000*np.linalg.norm(x),axis_centers_collinearity_residual_mm=1000*np.linalg.norm(np.cross(x,a)),
                axis_wheel_axis_rad=[float(np.arctan2(np.linalg.norm(np.cross(p,a)),abs(p@a))) for p in g["a"]],
                shaft_angular_misalignment_rad=float(np.arctan2(np.linalg.norm(np.cross(*g["a"])),abs(g["a"][0]@g["a"][1]))),
                high_B=bool(origin[2]>0. and dzA[2]>0.),L_eye_mm=g["L"]*1000)

def from_archive(r):
    keys=("inverse_discriminant_m4","assembly_sign","theta_rad","branch_separation_rad","p_m","c_m","n","A_m_rad","B_m_rad","A_singular_m_rad",
          "B_over_rho","J","J_singular","mix_matrix","f_N","tau_Nm","Q_Nm","residual_m","branch_roots_rad")
    out={k:array(r,k) for k in keys if r.get(k)}
    out["stop"]=r.get("stop") or None
    return out

def check_point(g,f,peer,mass):
    if g["seed"]=="G08":
        kin=from_archive(f["raw"])
    else:
        kin=inverse(g,f["q"],f.get("Q"))
    if kin["stop"]:
        return kin
    r=restrictions(g,f,kin["p_m"],kin["c_m"],peer)
    res=kin|r
    if "f_N" in kin:
        res["EI_req_SF1_Ke1_Lu_eye_Nm2"]=np.maximum(kin["f_N"],0.)*g["L"]**2/np.pi**2
        if f.get("Ground") is not None:
            res["supports"]=old.support_ledger(g,f,kin,mass)
        elif f["raw"].get("supports") and g["seed"]=="G08":
            res["supports"]=json.loads(f["raw"]["supports"])
    theta=kin["theta_rad"]
    U,X,_=coordinates(f["q"],g["side"])
    rod_plate=-kin["n"]@U@X
    rod_crank=Rotation.from_rotvec(-g["a"]*theta[:,None]).apply(kin["n"])
    pin=np.array([EY,EY])
    tilt=lambda n,a:np.rad2deg(np.arcsin(np.clip(np.einsum("ij,ij->i",n,a),-1.,1.)))
    res.update(rod_directions_host={"crank":rod_crank,"sole":rod_plate},
        fixed_pin_tilt_deg={"crank":tilt(rod_crank,g["a"]),"sole":tilt(rod_plate,pin)})
    return res

def exposure(g,f,res,i):
    q0={k:v for k,v in res.items() if k!="proxy_pairs"}
    return dict(seed=g["seed"],side=g["side"],frame=f["frame"],direction=f.get("direction"),node=f.get("node"),version=f["version"],
                force_key=f.get("force_key"),source=f["source"],source_line=f["source_line"],source_call=f["source_call"],
                local_eval=i,q_rad=f["q"],qnet_Nm=f["Q"])|q0

def ledger_point(stage,g,f,geos,mass):
    suf="A" if g["seed"]=="G08" else g["seed"]
    k="explicit_A" if suf=="A" else "explicit_B"
    near=geos[suf,"R" if g["side"]=="L" else "L"]
    return call(stage,k,g,f,dict(role="归档位姿同口径空间及传力",q_rad=f["q"]),check_point,g,f,near,mass)

def gate1(geos,prim,mass):
    a_cases=[f for f in prim if (f["direction"]=="L" and f["node"]==0) or (f["node"]==64 and f["side"]==f["direction"])
              or f["frame"].endswith("wheel/0")]
    assert len(a_cases)==6
    audit=[];ea={}
    for f in a_cases:
        g=geos["A",f["side"]]
        i,r=ledger_point(1,g,f,geos,mass)
        assert not r["stop"]
        n0=independent(g,f["q"],r["theta_rad"],f["Q"])
        _,x=call(1,"root",g,f,dict(initial_q_rad=f["q"],limit=24),forward_newton,g,r["theta_rad"],f["q"])
        powered=max(abs(n0["motor_power_W"]-n0["ankle_power_W"]))
        assert x["success"] and max(abs(x["q_rad"]-f["q"]))<=1e-5 and max(abs(x["residual_m"]))<=1e-6
        assert max(abs(n0["tau_Nm"]-r["tau_Nm"]))<1e-6 and powered<1e-8
        ea[f["side"]]=f if f["node"]==0 else ea.get(f["side"])
        audit.append(exposure(g,f,r,i)|installation(g,g)|dict(forward=x,max_independent_power_W=powered))
    groups={}
    for (name,s),g in geos.items():
        if name=="A":continue
        f=ea[s]
        assert f is not None
        i,r=ledger_point(1,g,f,geos,mass)
        m=installation(g,geos["A",s])
        g1=not r["stop"] and m["high_B"] and all(x["full_cross"] for x in r["projection"]) and not r["hard_hits"] and r["min_side_gap_mm"]>1e-7
        audit.append(exposure(g,f,r,i)|m|dict(gate1_B_pass=bool(g1)))
        groups.setdefault(name,[]).append(bool(g1))
    table("A_关口一高置共轴与E0走杆.csv",audit)
    names=[name for name,z in groups.items() if all(z)]
    print("B gate1",names,flush=True)
    return names,audit

def finite_pass(r,f):
    if r["stop"]: return False
    if any(x["hard_hits"] for x in [r]):
        return False
    if r["min_side_gap_mm"] is not None and r["min_side_gap_mm"]<=0:
        return False
    if f["node"]==0 and f["dataset"]=="main" and not all(x["full_cross"] for x in r["projection"]):
        return False
    return True

def range_values(data):
    feasible=[(f,r,i) for f,r,i in data if not r["stop"]]
    loads=[(f,r,i) for f,r,i in feasible if "tau_Nm" in r]
    v=dict(n=len(data),closed=len(feasible),load_count=len(loads),
           hard_hit_count=sum(bool(r.get("hard_hits")) for _,r,_ in data),
           uncertain_proxy_count=sum(r.get("min_all_proxy",{}).get("lower_bound_mm",1.)<=0 and not r.get("hard_hits") for _,r,_ in data),
           number_side_not_clear=sum(r.get("min_side_gap_mm") is not None and r["min_side_gap_mm"]<=0 for _,r,_ in data))
    pk=lambda X,fn,minmax: (lambda it: (dict(value=fn(it[1]),frame=it[0]["frame"],side=it[0]["side"],
                    version=it[0]["version"],source=it[0]["source_call"],call=it[2]) if it is not None else None))(minmax(X,key=lambda it:fn(it[1]),default=None))
    for key,func,sequence,agg in [
        ("min_wheel_3D_mm",lambda r:r["min_rod_mainwheel"]["lower_bound_mm"],feasible,min),
        ("min_side_mm",lambda r:r["min_side_gap_mm"],[it for it in feasible if it[1]["min_side_gap_mm"] is not None],min),
        ("rad_limit_mm",lambda r:r["nominal_rod_radius_ceiling_with_other_crank_zero_mm"],feasible,min),
        ("sigmaA_min",lambda r:r["A_singular_m_rad"][-1],feasible,min),
        ("B_min",lambda r:min(abs(r["B_m_rad"])),feasible,min),
        ("root_gap_min",lambda r:min(r["branch_separation_rad"]),feasible,min),
        ("J_max",lambda r:r["J_singular"][0],feasible,max),
        ("rod_force_max",lambda r:max(abs(r["f_N"])),loads,max),
        ("drive_max",lambda r:max(abs(r["tau_Nm"])),loads,max),
        ("EI_max",lambda r:max(r["EI_req_SF1_Ke1_Lu_eye_Nm2"]),loads,max)]:
        v[key]=pk(sequence,func,agg)
    return v

def gate2(geos,src,prim,A,mass):
    archive={}; rows=[]; full={}; details=[]
    for name in (f"B{i:02d}" for i in range(1,13)):
        run=[]
        for f in prim:
            g=geos[name,f["side"]]
            i,r=ledger_point(2,g,f,geos,mass)
            run.append((f,r,i))
            rows.append(exposure(g,f,r,i))
        archive[name]=run
    table("B_16工况逐种子闸门.csv",rows)
    matrix=[]; eligible=[]
    for n,z in archive.items():
        triggers=[]
        for f,r,i in z:
            if f["frame"].endswith("5mm短段末"): continue
            if not finite_pass(r,f):
                triggers.append(dict(call=i,frame=f["frame"],side=f["side"],stop=r["stop"],
                    signed_side_mm=r.get("min_side_gap_mm"),hard_hits=r.get("hard_hits"),
                    projection=r.get("projection")))
        passed=n in A and not triggers
        stats=range_values(z)
        matrix.append(dict(seed=n,gate1_E0=n in A,admissible=passed,stops=triggers,**stats))
        if passed:eligible.append(n)
    table("B_种子晋选矩阵.csv",matrix)
    by={r["seed"]:r for r in matrix}
    # Pareto screen, base-space vs actual cost; retain a stand-only
    # comparator when available, then a different trade-off.
    def metrics(n):
        s=by[n]
        return np.array([-s["min_wheel_3D_mm"]["value"],-s["rad_limit_mm"]["value"],
                         s["drive_max"]["value"],s["rod_force_max"]["value"],
                         s["J_max"]["value"],s["EI_max"]["value"],-s["sigmaA_min"]["value"]])
    pareto=[n for n in eligible if not any(m!=n and np.all(metrics(m)<=metrics(n)) and np.any(metrics(m)<metrics(n)) for m in eligible)]
    nominated=[]
    pair=[n for n in eligible if n in ("B01","B02","B03")]
    if pair:
        nominated.append(max(pair,key=lambda n:by[n]["min_wheel_3D_mm"]["value"]))
    options=[n for n in pareto if n not in nominated]
    if options:
        nominated.append(min(options,key=lambda n:(by[n]["drive_max"]["value"],-by[n]["rad_limit_mm"]["value"])))
    if not pair and len(options)>1:
        rest=[n for n in options if n not in nominated]
        nominated.append(max(rest,key=lambda n:(by[n]["min_wheel_3D_mm"]["value"],by[n]["rad_limit_mm"]["value"])))
    complete=src["main"]+src["grid"]+src["stow"]
    for name in ["A",*nominated]:
        out=[]
        refs={f["idx"]:(r,i) for f,r,i in archive.get(name,[])}
        for f in complete:
            g=geos[name,f["side"]]
            old_val=refs.get(f["idx"])
            if old_val:
                r,i=old_val
                append("缓存引用.jsonl",dict(stage=2,seed=name,source_call=f["source_call"],reused=i,side=f["side"],frame=f["frame"]))
            else:
                i,r=ledger_point(2,g,f,geos,mass)
            out.append((f,r,i))
            details.append(exposure(g,f,r,i))
        full[name]=out
    table("B_456条同口径完整对比.csv",details)
    save("B_晋选及完整回放汇总.json",dict(eligible=eligible,pareto=pareto,admitted=nominated,
         priority_matrix=matrix,complete={n:range_values(z) for n,z in full.items()},
         category_summary={n:{k:range_values([(f,r,i) for f,r,i in z if f["dataset"]==k]) for k in ("main","grid","stow")} for n,z in full.items()}))
    return nominated,archive,full

def pole_reactions(r,axis,g,f):
    z=r.get("supports")
    if z is None:return None
    a=f["R"]@g["a"][axis]
    F=-np.asarray(z["rod_on_S_world_N"][axis])
    M=np.asarray(z["crank_couple_Nm"][axis])
    A=F@a
    Fp=F-A*a
    coeff=np.cross(a,M)
    radial_M=M-(M@a)*a
    return dict(reaction_B_expression="(a×M_O+xA Fperp)/(xB−xA)",reaction_A_expression="−Fperp−RB",
                axis_world=a,F_O_N=F,M_O_Nm=M,Fax_N=A,radial_N=np.linalg.norm(Fp),
                overturn_Nm=np.linalg.norm(radial_M),Fperp_N=Fp,a_cross_M_Nm=coeff,
                moment_coefficient_residual_Nm=np.linalg.norm(np.cross(a,coeff)+radial_M),
                axial_split="定位/浮动端未知；若单定位无预紧，定位端−Fax，浮动端0")

def interval_run(stage,geos,names,domain,quota,initial=None):
    from interval_cover import box_evaluate
    made=[];left={}
    if not names:return made,left
    reserved=quota//len(names)
    for n in names:
        g=geos[n,"L"]
        bounds=domain["L"]
        queue=[("0",bounds,None)] if initial is None else initial[n]
        rdx=0
        while queue and rdx<reserved:
            bid,box,parent=queue.pop(0)
            f=dict(frame=bid,version="名义足式矩形",side="L")
            i,z=call(stage,"interval",g,f,dict(box=box,round_digits=32,parent=parent),box_evaluate,g,box)
            rdx+=1
            made.append(dict(seed=n,box_id=bid,parent=parent,box=box,call=i,mirrored_side="R（刚体镜像）",**z))
            if not z["rigorous_regular"]:
                w=(box[:,1]-box[:,0])/(bounds[:,1]-bounds[:,0])
                k=int(np.argmax(w));mid=box[k].mean()
                a,b=box.copy(),box.copy()
                a[k,1]=mid;b[k,0]=mid
                queue.extend(((bid+"a",a,i),(bid+"b",b,i)))
        left[n]=queue
    return made,left

def independent_wheel(g,f,p,c):
    """Recheck interval entries in two local basis coordinates."""
    a=g["wheel_axis_local"]
    W=g["neutral_joints"]["W"]
    e=g["P0"]@g["u0"]; b=np.cross(a,e)
    lens=np.stack([e,b],axis=0)
    data=[]
    for i in range(2):
        x=lens@(c[i]-W); v=lens@(p[i]-c[i])
        k=v@v; h=x@v
        cs=x@x-.08350718781016766**2
        if h*h-k*cs<0. or k<1e-26:
            disk=None
        else:
            root=np.sqrt(h*h-k*cs)
            l=max(0.,(-h-root)/k);u=min(1.,(-h+root)/k)
            disk=(l,u) if l<=u else None
        # Two-dimensional closest point on each finite radial/axial section.
        t=np.linspace(0.,1.,1025)
        line=c[i]+t[:,None]*(p[i]-c[i])-W
        yy=line@a
        rr=np.linalg.norm(line-yy[:,None]*a,axis=1)
        best=[]
        for tag,lo,hi,half in (("主轮胎环",.038,.08350718781016766,.014),("主轮轮毂",0.,.038,.01825)):
            s=np.maximum(lo-rr,rr-hi) if lo else rr-hi
            z=abs(yy)-half
            w=np.hypot(np.maximum(s,0.),np.maximum(z,0.))+np.minimum(np.maximum(s,z),0.)
            j0=int(np.argmin(w))
            best.append(dict(part=tag,min_mm=w[j0]*1000.,t=t[j0],lower_mm=1000*(w[j0]-np.linalg.norm(p[i]-c[i])/2048)))
        data.append(dict(rod=i+1,disk_t=disk,wheel_signed_certified_range=best))
    return data

def Ccheck(g,f,r):
    tx=independent(g,f["q"],r["theta_rad"],f["Q"])
    err=np.max(abs(r["p_m"]-tx["p_m"]))
    if f["Q"] is not None:
        powers=max(abs(tx["motor_power_W"]-tx["ankle_power_W"]))
        torque=max(abs(r["tau_Nm"]-tx["tau_Nm"]))
    else:
        powers=torque=None
    ww=independent_wheel(g,f,tx["p_m"],tx["c_m"])
    rr=[]
    for p,z in zip(r["projection"],ww):
        a,b=p["disk_t"],z["disk_t"]
        d=0. if a is None and b is None else (1. if a is None or b is None else max(abs(np.array(a)-b)))
        rr.append(d)
    sep=max(rr)
    allw=[rrr for q in ww for rrr in q["wheel_signed_certified_range"]]
    w_lo=min(a["lower_mm"] for a in allw)
    w_hi=min(a["min_mm"] for a in allw)
    p0=r["min_rod_mainwheel"]
    consistent=max(p0["lower_bound_mm"],w_lo)<=min(p0["signed_sample_mm"],w_hi)+1e-9
    aerr=float(np.max(abs(r["A_m_rad"]-tx["A_m_rad"])))
    berr=float(np.max(abs(r["B_m_rad"]-tx["B_m_rad"])))
    passed=err<1e-6 and max(abs(tx["length_residual_m"]))<1e-6 and sep<1e-8 and consistent and aerr<1e-9 and berr<1e-9 and (torque is None or torque<1e-6 and powers<1e-8)
    return dict(check_pass=bool(passed),rigid_position_err_m=err,length_error_m=tx["length_residual_m"],power_err_W=powers,
             torque_err_Nm=torque,A_max_error_m_rad=aerr,B_max_error_m_rad=berr,projection_error=sep,
             direct_independent_wheel=ww,overlapping_distance_enclosures=bool(consistent),old_wheel_lower=p0)

def mass_requirements(allgeo):
    z=[]
    for (n,s),g in allgeo.items():
        if n=="A":continue
        A=allgeo["A",s]
        a=A["o"]@A["P0"];b=g["o"]@g["P0"]
        F=b.sum(axis=0)-a.sum(axis=0)
        K=lambda w:sum((v@v)*np.eye(3)-np.outer(v,v) for v in w)
        z.append(dict(seed=n,side=s,origin="E0 E 与世界平行轴",oA_m=a,oB_m=b,
            first_moment_difference_kg_m_per_1kg_each=F,center_pair_shift_m=F/2,
            inertia_tensor_shift_kg_m2_per_1kg_each=K(b)-K(a),
            equation="轴心集中等质量比较；实际壳体质心、杆/球端/支架质量及局部惯量待证"))
    return z

def compare_and_C(geos,src,prim,archives,full,admitted,domain,mass):
    A={f["idx"]:(f,r,i) for f,r,i in full["A"]}
    c_roots=0
    checks=[]; comparisons=[];shaft=[]; mass_rows=mass_requirements(geos)
    a_need=[(f,A[f["idx"]][1],A[f["idx"]][2]) if f["idx"] in A else None for f in prim]
    for n,run in archives.items():
        for f,r,i in run:
            # 450 reference and old lift have no equivalent row in full
            # priority; their A values come from gate-1 archive outputs.
            aa=A.get(f["idx"])
            if aa is None: continue
            aa=aa[1]
            row=dict(name=n,family="单站位" if n in ("B01","B02","B03") else "B02局部对照",
                ref_seed="G08",frame=f["frame"],side=f["side"],direction=f["direction"],node=f["node"],
                source=f["source_call"],B_call=i,B_stop=r["stop"])
            if not r["stop"]:
                row.update(A_wheel_mm=aa["min_rod_mainwheel"]["lower_bound_mm"],B_wheel_mm=r["min_rod_mainwheel"]["lower_bound_mm"],
                    A_side_mm=aa["min_side_gap_mm"],B_side_mm=r["min_side_gap_mm"],
                    A_torque_Nm=aa.get("tau_Nm"),B_torque_Nm=r.get("tau_Nm"),
                    A_rod_N=aa.get("f_N"),B_rod_N=r.get("f_N"),
                    A_EI=aa.get("EI_req_SF1_Ke1_Lu_eye_Nm2"),B_EI=r.get("EI_req_SF1_Ke1_Lu_eye_Nm2"))
            comparisons.append(row)
    table("C_站位配对及传力代价.csv",comparisons)
    for n in ["A",*admitted]:
        z=full[n]
        run=[it for it in z if it[0]["dataset"]=="main" and it[0]["node"] in (0,64)]
        if n!="A":
            run += [it for it in archives[n] if it[0]["frame"].endswith("wheel/0")]
        else:
            run += [min((it for it in z if it[0]["dataset"]=="stow" and it[0]["side"]==s),key=lambda it:abs(float(it[0]["raw"]["progress"])-1)) for s in "LR"]
        chosen=[it for it in z if not it[1]["stop"]]
        if chosen:
            run+=[min(chosen,key=lambda it:it[1]["min_rod_mainwheel"]["lower_bound_mm"])]
            run+=[min(chosen,key=lambda it:it[1]["nominal_rod_radius_ceiling_with_other_crank_zero_mm"])]
        seen=set()
        for f,r,i in run:
            if i in seen or r["stop"]:continue
            seen.add(i)
            g=geos[n,f["side"]]
            kind="explicit_A" if n=="A" else "explicit_B"
            ic,cc=call(3,kind,g,f,dict(role="独立坐标、虚功及主轮重算",reuses=i),Ccheck,g,f,r)
            start=None
            if n!="A" and ((f["dataset"]=="main" and f["node"] in (0,64) and f["direction"]=="L") or f["frame"].endswith("wheel/0")):
                if f["node"]==64:
                    pre=next(p for p,pre,_ in z if p["side"]==f["side"] and p["direction"]=="L" and p["node"]==63 and not pre["stop"])
                    start=pre["q"]
                elif f["frame"].endswith("wheel/0"):
                    pre=next((p for p,rr,_ in z if p["side"]==f["side"] and p["dataset"]=="stow" and p["raw"]["progress"]=="0.9375" and not rr["stop"]),None)
                    start=pre["q"] if pre is not None else f["q"]
                else:start=g["e0_q"]
            if start is not None:
                rid,out=call(3,"root",g,f,dict(initial_q=start,limit=24),forward_newton,g,r["theta_rad"],start)
                cc.update(root_id=rid,forward=out,q_err_rad=max(abs(out["q_rad"]-f["q"])))
                cc["check_pass"]=cc["check_pass"] and out["success"] and cc["q_err_rad"]<=1e-5
            checks.append(dict(seed=n,frame=f["frame"],side=f["side"],version=f["version"],check=ic,source=i,**cc))
        for f,r,i in z:
            if r.get("supports") is None:continue
            g=geos[n,f["side"]]
            for k in (0,1):
                sf=pole_reactions(r,k,g,f)
                shaft.append(dict(seed=n,frame=f["frame"],side=f["side"],version=f["version"],force_key=f["force_key"],
                                  channel=k+1,source=i,**sf))
    table("C_独立几何及虚功核验.csv",checks)
    table("C_两站支承反力系数及扳手.csv",shaft)
    table("C_单位质量一阶矩与平行轴系数.csv",mass_rows)
    return checks

def main():
    assert not (O/"调用返回.jsonl").exists(),"拒绝覆盖已记调用"
    geos,src,prim,domain,pin,mass=inputs()
    A,audit=gate1(geos,prim,mass)
    stop=None;admitted=[]; checks=[];cov=[]
    if A:
        admitted,archives,full=gate2(geos,src,prim,A,mass)
        bboxes,left=interval_run(2,geos,admitted,domain,48)
        checks=compare_and_C(geos,src,prim,archives,full,admitted,domain,mass)
        cboxes,left=interval_run(3,geos,admitted,domain,16,left)
        cov=bboxes+cboxes
        save("C_未覆盖区间.json",left)
        table("BC_有向区间判别.csv",cov)
        stop="完成指定复核；等待三方决定" if admitted else "B无通过优先工况的候选；原A完成完整空间对照，未启动B完整回放"
    else:
        stop="B全部在高置/E0走杆或实体代理关口失败；按任务书停止"
    actual={kind:{s:COUNTS[s,kind] for s in (1,2,3)} for kind in LIMIT}
    assert all(act<=LIMIT[k][s] for k,by in actual.items() for s,act in by.items())
    assert all(sha(Path(k))==v for k,v in pin.items())
    count=sum(actual["root"].values())
    save("C_三本预算总账与停点.json",dict(gate1_B=A,B_full=admitted,stop=stop,counts=actual,
            caps=LIMIT,global_before=11961,global_after=11961+count,ceiling=24000,
            prior_certificates=1,full_robot_promotions=0,input_pins_match=True,
            check_total=len(checks),check_pass=sum(x["check_pass"] for x in checks),interval_evaluations=len(cov),
            new_robot_poses=0,new_contact_solve=0,new_CAD=0,new_mass_backsub=0,measured=0,procurement=0))
    print(A,admitted,stop,actual,flush=True)
if __name__=="__main__":
    main()


