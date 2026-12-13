
"""Reproduce approved CPE mounting, transmission and matched spatial comparisons."""
from pathlib import Path
import csv, hashlib, json, math, os, re, sys
from collections import Counter
from datetime import datetime, timezone

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.dont_write_bytecode = True
import numpy as np
from scipy.spatial.transform import Rotation

OUT=Path(__file__).resolve().parent
BASE=OUT.parent
OLD=BASE/"第六轮_O7P7高置同轴跨轮双杆结构对照"
DIFF=BASE/"第六轮_O7P7双电机并联差动主动足踝候选"
G0=BASE/"第六轮_CPE绿标单杆夹持面_负责人确认"
NATIVE=BASE/"第六轮_O7P7-AA2工程裕量与实体交接"/"SolidWorks_AA2实体边界"
TASK=BASE/"第六轮_任务书待联合审核"/"Paraxis_CPE指定安装区高置同轴双驱动足踝_正式执行任务书_v1.0_待三方签批.md"
SEAL="3A897EDAA9FE009CEBDC11D325FEF3B9EBC15A54AE31B95F9A2DAFD23D1A7EF3"
sys.path[:0]=[str(OLD),str(DIFF)]
from differential import points, inverse, independent, forward_newton, coordinates, cylinder_sdf, pair_distance
from cross_geometry import projection, box_sdf, extrude_sdf
from interval_cover import box_evaluate
import run as archived

MIR=np.diag([1.,-1.,1.])
EX,EY,EZ=np.eye(3)
STATIONS={"低":229., "中":226.1, "高":223.2}
SF=(1,1.5,2)
VALUES=[
 ("低",120,12,24,135),("中",120,12,24,135),("高",120,12,24,135),
 ("中",64,12,24,135),("中",96,12,24,135),("中",120,0,24,135),("中",120,24,24,135),
 ("中",120,12,18,135),("中",120,12,32,135),("中",120,12,24,90),("中",120,12,24,165),
 ("中",96,24,24,135),("中",96,12,18,135),("中",120,24,24,90),("中",120,12,32,165),("低",120,24,24,135)]
CFG=dict(foot_total_width_mm=10.,foot_split_z_from_F_mm=[[-5.,-1.],[1.,5.]],
    clamp_pads_wrapping_deg=[-60.,60.], clamp_backing_saddle_radius_mm=[6.,8.],
    host_full_contact_seat_proxy="两片包角各120°名义分区；+n侧主脚，锁紧件及反侧背垫待图",
    radial_bridge_proxy_radius_mm=2., shaft_radius_mm=4., shaft_seat_near_far_external_mm=[12.,30.],
    trial_housing_radius_mm=10., trial_housing_inward_mm=16., seat_proxy_radius_mm=8.,
    foot_tool_radius_mm=8., nominal_tool_insertion_mm=12.,
    trial_uniform_rod_radius_mm=4., trial_neck_r_mm=6.25,trial_eye_r_mm=11.9,trial_step_radius_mm=9.,
    trial_plate_crank_pin_half_width_mm=14., trial_pin_radius_mm=4.,
    longitudinal_overhang_mm=0., folds="原几何，无整机求姿",
    geometry_bounds="距离函数沿中心线用1-Lipschitz包界，入体见证分中心线与具名尺寸代理；A板为冻结数学轮廓")
CAP={"root":{"B":16,"C":16,"D":8},"explicit":{"B":256,"C":944,"D":64},"box":{"C":32,"D":16}}
FILES={"root":"调用_求根.jsonl","explicit":"调用_显式.jsonl","box":"调用_严格区间盒.jsonl"}
COUNTS=Counter()
CASE_COUNTS=Counter()
GEOS={}
F_STOCK={}
FRAMES={}
STASH={}

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest().upper()

def j(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))

def rows(path):
    with Path(path).open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))

def val(x):
    if isinstance(x,Path):return str(x)
    if isinstance(x,np.ndarray):return x.tolist()
    if isinstance(x,np.generic):return x.item()
    raise TypeError(type(x).__name__)

def save(name,x):
    (OUT/name).write_text(json.dumps(x,default=val,ensure_ascii=False,indent=2,allow_nan=False)+"\n",encoding="utf-8")

def line(name,x):
    with (OUT/name).open("a",encoding="utf-8") as t:
        t.write(json.dumps(x,default=val,ensure_ascii=False,allow_nan=False)+"\n")

def table(name,data):
    data=list(data)
    keys=list(dict.fromkeys(k for r in data for k in r))
    with (OUT/name).open("w",encoding="utf-8-sig",newline="") as t:
        if not keys:
            t.write("status\n未进入\n")
            return
        wr=csv.DictWriter(t,fieldnames=keys)
        wr.writeheader()
        for r in data:
            wr.writerow({k:json.dumps(v,default=val,ensure_ascii=False) if isinstance(v,(np.ndarray,list,dict,tuple)) else v for k,v in r.items()})

def vec(r,k):
    return np.array(json.loads(r[k]),dtype=float)

def key(f):
    return {k:f.get(k) for k in ("frame","side","direction","node","version","force_key","source_call","old_eval","dataset")}

def call(kind,pack,seed,f,fun,*args,role="原工况",partition=None):
    assert COUNTS[kind,pack]<CAP[kind][pack]
    if partition:
        name,lim=partition
        assert CASE_COUNTS[kind,pack,name]<lim
        CASE_COUNTS[kind,pack,name]+=1
    COUNTS[kind,pack]+=1
    cid=f"{pack}-{kind}-{COUNTS[kind,pack]:04d}"
    entry=dict(call=cid,pack=pack,kind=kind,seed=seed,**key(f),role=role,
               bucket=partition[0] if partition else None,
               timestamp_utc=datetime.now(timezone.utc).isoformat(),
               max_iterations=24 if kind=="root" else None)
    line(FILES[kind],entry)
    try:
        answer=fun(*args)
    except BaseException as err:
        line("调用返回.jsonl",entry|dict(status="failed",error=repr(err)))
        raise
    line("调用返回.jsonl",entry|dict(status="returned",status_detail={k:answer[k] for k in ("stop","success","iterations","rigorous_regular") if k in answer}))
    return cid,answer

def mirror(f,s):
    return MIR if s=="R" else np.eye(3)

def load_inputs():
    assert sha(TASK)==SEAL and TASK.stat().st_size==16332
    refs=[]
    for name in re.findall(r"\[[^\]]+\]\(([^)]+)\)",TASK.read_text(encoding="utf-8-sig")):
        p=(TASK.parent/name).resolve()
        assert p.is_file(),p
        if p not in refs:refs.append(p)
    confirm=j(G0/"CPE_G0_尺寸与依据.json")
    for path,value in confirm["hashes"].items():
        assert sha(path)==value.upper(),path
    historical=j(OLD/"专项交付_SHA256.json")
    for name in ("A_全精度种子和坐标字典.json","B_16工况逐种子闸门.csv","B_456条同口径完整对比.csv",
                 "C_独立几何及虚功核验.csv","C_三本预算总账与停点.json","cross_geometry.py"):
        assert sha(OLD/name)==historical[name].upper(),name
    pin=j(DIFF/"BC_完整回放执行指纹.json")
    for p in (archived.FOOT_SRC,archived.JSON_SRC,archived.STOCK_SRC,archived.WHEEL_SRC):
        assert sha(p)==pin["inputs"][str(p)].upper(),p
    archived.neutral_hand={k:{s:np.array(v) for s,v in pin[n].items()}
                           for k,n in (("rest","rest_rotation"),("e0_q","e0_q_rad"))}
    archive=j(archived.JSON_SRC)
    main_foot={}
    for r in rows(archived.FOOT_SRC):
        f=archived.frame(r,archive)
        main_foot[f["group"],f["index"],f["side"]]=f
    assert len(main_foot)==260
    full_world={}
    for f in main_foot.values():
        peers=main_foot[f["group"],f["index"],"LR"[f["side"]=="L"]]
        full_world[f["group"],f["index"],f["side"]]=dict(f,neighbor=peers)
    wheel0=archive["wheel"][0]["actual"]
    wheel={}
    wr={r["physical_leg"]:r for r in rows(archived.WHEEL_SRC)}
    for s in "LR":
        a=wheel0[s]; co=wr[s]
        S=np.array(a["footplate"]["origin_world_m"])
        roll,pitch,_=np.deg2rad(json.loads(co["physical_RPY_deg"]))
        Rws=np.asarray(a["footplate"]["R_world_from_local"])
        R=Rws@archived.rx(roll)@archived.ry(pitch)
        E=np.array(a["joints_world_m"]["E"])
        assert np.max(abs(R@archived.neutral_hand["rest"][s]-np.array(a["CPE"]["R_world_from_local"])))<1e-12
        wheel[s]=dict(R=R,E=E,Ep=E,S=S,Rws=Rws,axes=np.stack([Rws@EX,Rws@archived.rx(roll)@EY,R@EZ]),
                     E_F=vec(co,"E_force_on_CPE_N"),E_M=vec(co,"E_moment_on_CPE_Nm"),
                     Ground=np.zeros(3),Ground_M_E=np.zeros(3),actual_joints={k:np.array(v) for k,v in a["joints_world_m"].items()})
    for s in "LR":wheel[s]["neighbor"]=wheel["LR"[s=="L"]]
    source_names=("B_16工况逐种子闸门.csv","B_456条同口径完整对比.csv")
    arrays=[rows(OLD/n) for n in source_names]
    history={}
    for i,aa in enumerate(arrays):
        for r in aa: history.setdefault((r["seed"],join(r)),r)
    def sheet(r,n):
        f=dict(**{k:r[k] for k in ("frame","side","direction","version","force_key","source_call","source","source_line")},
               old_eval=r["local_eval"],node=int(r["node"]) if r["node"] else None,
               q=vec(r,"q_rad"),Q=vec(r,"qnet_Nm") if r["qnet_Nm"] else None,
               dataset=n,lookup=join(r))
        if f["node"] is not None:
            f.update({k:v for k,v in full_world[f["direction"],f["node"],f["side"]].items()
                      if k not in ("side","q","Q","version")})
            q=full_world[f["direction"],f["node"],f["side"]]["q"]
            assert max(abs(q-f["q"]))<1e-10
        elif r["frame"].endswith("wheel/0"):
            f.update(wheel[f["side"]])
        return f
    aold=sorted([r for r in arrays[0] if r["seed"]=="B05"],key=lambda r:r["local_eval"])
    priority=sorted([sheet(r,"priority") for r in aold],
                    key=lambda f:0 if f["node"]==0 else (1 if f["node"]==64 else (2 if f["frame"].endswith("wheel/0") else (3 if f["node"]==63 else 4))))
    full=[sheet(r,"foot" if r["node"] else ("grid" if "9x9" in r["frame"] else "stow")) for r in arrays[1] if r["seed"]=="B05"]
    assert [r["local_eval"] for r in aold]==[f"G2-explicit_B-{i:04d}" for i in range(65,81)] and len(full)==456
    assert len({f["lookup"] for f in full})==456 and len(set(f["lookup"] for f in full)&set(f["lookup"] for f in priority))==12
    for r in aold:
        assert "|"+r["local_eval"]+"|"+r["source_call"]+"|"+(r["direction"] or "—")+"|"+r["side"]+"|"+r["frame"]+"|"+r["version"]+"|"+r["force_key"]+"|" in TASK.read_text(encoding="utf-8-sig")
    masses=archived.GATE/"03_AA2原比较质量逐件账.csv"
    native_catalog=j(NATIVE/"AA2_实体边界机读.json")
    native=[v for v in native_catalog["cad_native"] if v["frame_id"]=="C-L-balanced-2/L/000" and v["concept"]=="reduced" and
            v["id"].endswith("_reduced") and "_Installation" not in v["id"]]
    assert len(native)==2
    deps=[TASK,Path(__file__),*refs,*map(Path,confirm["hashes"]),NATIVE/"AA2_实体边界机读.json",OLD/"专项交付_SHA256.json",
          OLD/"cross_geometry.py",OLD/"C_三本预算总账与停点.json",DIFF/"BC_完整回放执行指纹.json",DIFF/"differential.py",
          DIFF/"run.py",DIFF/"interval_cover.py",archived.FOOT_SRC,archived.JSON_SRC,archived.WHEEL_SRC,masses,*[Path(v["file"]) for v in native]]
    for v in native: assert sha(v["file"])==v["artifact_sha256"].upper()
    save("A_输入及签批指纹.json",{str(f):dict(sha256=sha(f),bytes=f.stat().st_size) for f in dict.fromkeys(deps)})
    assert j(OLD/"C_三本预算总账与停点.json")["global_after"]==11979
    return confirm,native,full_world,priority,full,history, pin, rows(masses)

def join(row):
    return tuple(row[k] for k in ("frame","side","direction","node","version","force_key"))

def tr(body):
    t=np.array(body["transform"])
    assert abs(t[12]-1)<1e-12
    return t[:9].reshape(3,3).T,t[9:12]

def unit(v):return v/np.linalg.norm(v)

def cmapping(vis,confirm,world):
    seed=j(OLD/"A_全精度种子和坐标字典.json")
    stock=j(archived.STOCK_SRC)["stock_mm"]
    mappings={}
    stand=[]
    residuals=[]
    fork=[]
    tops=[]
    for nat in vis:
        s=nat["side"]
        bodies=nat["bodies"]
        Rn,C=tr(bodies["CPE"])
        Rt,W=tr(bodies["wheel"])
        Rp,E=tr(bodies["footplate"])
        Rcalc=world["L",0,s]["R"]
        J=world["L",0,s]["actual_joints"]
        ell=np.linalg.norm(J["C"]-J["E"])
        u=unit(C-E)
        a=Rcalc@EY
        n=np.cross(u,a)
        assert np.dot(u,Rn[:,2]) < -(1.-1e-12)
        assert abs(a@Rt[:,2])>1-1e-12
        if s=="L":
            exp=np.stack([confirm[f"local_{axis}_world"] for axis in "xyz"],axis=1)
            assert np.max(abs(exp-Rn))<1e-12
            assert np.max(abs(np.array(confirm["local_origin_world_mm"])*.001-C))<1e-12
        expected=seed["B05/"+s]
        values={k: np.linalg.norm(q-J[k])*1000 for k,q in (("C",C),("E",E),("W",W))}
        assert max(values.values())<1e-8
        U,AW,NW=Rcalc.T@u,Rcalc.T@a,Rcalc.T@n
        Q,P=Rcalc.T@Rn,Rcalc.T@(C-E)
        base=dict({k:np.array(v) if isinstance(v,list) else v for k,v in expected.items()})
        assert np.linalg.norm(base["P0"]@base["u0"]-U)<1e-12
        assert np.linalg.norm(base["wheel_axis_local"]-AW)<1e-12
        rail=[]
        for label in ("CPE","CPE_other"):
            for i,(_,kind,*values_cyl) in enumerate(stock[label]):
                assert kind=="cyl"
                x,y,z,ax,ay,az,r,length=values_cyl
                pos=Q@(np.array([x,y,z])*.001)+P
                axis=Q@np.array([ax,ay,az])
                rail.append((f"{label}.{i}",pos,axis,0.,length*.001,r*.001,0.))
                c2=pos+length*.001*axis
                assert abs(np.linalg.norm(axis)-1)<1e-12
                resid=None
                if label=="CPE":
                    fs=[z0 for z0 in bodies["CPE"]["faces"] if z0["kind"]=="cylinder"]
                    xyz=C+Rn@(np.array([x,y,z])*.001)
                    matches=[np.linalg.norm(np.array(ff["p_mm"])-1000*xyz) for ff in fs
                             if abs(np.array(ff["n"])@(Rn@np.array([ax,ay,az])))>1-1e-10]
                    resid=min(matches,default=None)
                    assert resid is not None and resid<1e-8,(s,label,i,resid)
                fork.append(dict(side=s,part=f"{label}.{i}",start_native_mm=[x,y,z],
                             axis_native=[ax,ay,az],start_comp_mm=pos*1000,end_comp_mm=c2*1000,
                             native_start_residual_mm=resid,rod_d_mm=2*r,length_mm=length,
                             provenance="AA2原生圆柱面可配" if resid is not None else "原形另一侧分带棒料，左安装全装及几何镜像"))
        base.update(u=U,aw=AW,nw=NW,CE=ell,oC=P,R_native_to_comp=Q,world_R=Rcalc,world_E=E,
                    native_local_x_world=Rn[:,0],native_local_y_world=Rn[:,1],native_local_z_world=Rn[:,2],
                    rail=rail,stock=stock,native=nat["id"],stand_native=nat)
        base["neutral_joints"]={k:np.array(v) for k,v in base["neutral_joints"].items()}
        assert max(np.linalg.norm(base["neutral_joints"][k]-Rcalc.T@(J[k]-E)) for k in ("C","E","W","A"))<1e-12
        sW=float((W-E)@u)
        assert abs((W-E)@a)<1e-10 and np.linalg.norm(W-(E+sW*u))<1e-10
        base["sW"]=sW
        mappings[s]=base
        residuals.append(dict(side=s,native_model=nat["file"],C_world_mm=C*1000,E_world_mm=E*1000,W_world_mm=W*1000,
                              C_E_W_alignment_mm={k:float(np.linalg.norm(p-J[k])*1000) for k,p in (("C",C),("E",E),("W",W))},native_z_from_C_world=Rn[:,2],
                              native_axis_x_world=Rn[:,0],native_axis_y_world=Rn[:,1],wheel_NATIVE_oriented_axis=Rt[:,2],
                              a_math_world=a,axis_unsigned_error_rad=np.linalg.norm(np.cross(a,Rt[:,2])),
                              mm_scale=1000,CE_mm=ell*1000,W_z_native_mm=(ell-sW)*1000,origin_comp_mm=P*1000,
                              native_to_comp_basis=Q,fork_start_native_mm=confirm["first_fork_breakout_mm"],
                              checked_max_error_mm=max(np.linalg.norm(q-J[k])*1000 for k,q in (("C",C),("E",E),("W",W)))))
        for tag,z in STATIONS.items():
            fixed=C+Rn[:,2]*z*.001
            zrange=(z-5,z+5)
            assert min(zrange[0]-218.2,234-zrange[1])>=-1e-12
            stand.append(dict(side=s,station=tag,z_F_mm=z,s_E_to_C_mm=ell*1000-z,contact_foot_mm=[zrange[0],zrange[0]+4,zrange[1]-4,zrange[1]],
                              full_z_range_mm=zrange,edge_tolerance_allowance_mm=max(0.,min(zrange[0]-218.2,234-zrange[1])),
                              nominal_fork_gap_mm=confirm["first_fork_breakout_mm"]-zrange[1],
                              F_world_mm=fixed*1000,axis_center_same_z_error_mm=abs((fixed-C)@Rn[:,2]*1000-z),
                              xi=(ell-z*.001-sW)/(ell-sW),sW_mm=sW*1000))
        tops.append(dict(side=s,world_axis=Rt[:,2],native_mat_det=float(np.linalg.det(Rn)),CE=ell))
    left,right=mappings["L"],mappings["R"]
    assert np.max(abs(MIR@left["world_E"]-right["world_E"]))<1e-12
    assert np.max(abs(MIR@left["oC"]-right["oC"]))<1e-12
    left_rails=[x for x in left["rail"]]
    right_rails=[x for x in right["rail"]]
    for _,p,u,_,leng,rad,_ in left_rails:
        assert any(np.linalg.norm(MIR@p-pp)<1e-11 and np.linalg.norm(MIR@u-uu)<1e-11 and abs(ll-leng)<1e-11
                   for _,pp,uu,_,ll,rr,_ in right_rails)
    a_leg={s:{k:v for k,v in v0.items() if k in ("u","aw","nw","CE","oC","sW","R_native_to_comp","rail")} for s,v0 in mappings.items()}
    save("A_安装模型.json",dict(maps=a_leg,assumptions=CFG,stations=stand,
         tolerances=dict(kinematic_residual_m=1e-6,max_power_error_W=1e-8,positive_intersection_sdf_m=-1e-8,
                         serial_and_parallel_singularity_min_m_per_rad=1e-11,forward_same_q=1e-5),
         left_right_note="原生两足输入采用相同有向零件底图；整腿镜像将横向圆柱.2与另一侧.1互换，有向轴与物理外向独立。两侧中心线和分叉双轨并集互为镜像。"))
    table("A_原生坐标核对.csv",residuals)
    table("A_棒料及轮架逐段转换.csv",fork)
    table("A_每足三个夹持站.csv",stand)
    return mappings,stand



def new_geos(spec,bank):
    for i,(tag,width,h,r,angle) in enumerate(VALUES,1):
        nm=f"N{i:02d}"
        left=bank["L"]
        u,a,n=left["u"],left["aw"],left["nw"]
        center=(left["CE"]-STATIONS[tag]*.001)*u+h*.001*n
        h0=(left["CE"]-STATIONS[tag]*.001)*u
        rad=.001*r
        ph=math.radians(angle)
        vec0=rad*(math.cos(ph)*u+math.sin(ph)*np.cross(a,u))
        ax=np.stack([a,-MIR@a])
        positions=np.stack([center+.0005*width*a,center-.0005*width*a])
        crank=np.stack([vec0,MIR@vec0])
        for s,m in bank.items():
            R=MIR if s=="R" else np.eye(3)
            parity=-1 if s=="R" else 1
            g=dict(m,seed=nm,station=tag,zF=STATIONS[tag],F=h0@R,center=center@R,
                   o=positions@R,a=parity*(ax@R),e=crank@R,rho_m=rad,width_mm=width,h_mm=h,
                   gamma_deg=angle,side=s)
            g["v"]=np.cross(g["a"],g["e"])
            p,_=points(g["e0_q"],g,s)
            g["p0"]=p
            g["L"]=np.linalg.norm(p-g["o"]-g["e"],axis=1)
            g["branch"]=np.sign(np.einsum("ij,ij->i",p-g["o"],g["v"]))
            g["physical_outward"]=np.stack([unit(x-g["center"]) for x in g["o"]])
            g["axis_sign"]=np.sign(np.einsum("ij,ij->i",g["physical_outward"],g["a"]))
            assert np.max(abs(STATIONS[tag]-(g["F"]-g["oC"])@g["R_native_to_comp"][:,2]*1000))<1e-8
            assert np.max(abs((g["o"]-g["F"])@g["u"]))<1e-11
            assert np.min(np.einsum("ij,ij->i",g["physical_outward"],g["o"]-g["center"]))>0
            spec[nm,s]=g
        ga,gb=spec[nm,"L"],spec[nm,"R"]
        for k in ("o","p0","e","physical_outward"):
            assert np.linalg.norm(ga[k]@MIR-gb[k])<1e-11,(nm,k)
        for k in ("a","v"):
            assert np.linalg.norm((-1 if k=="a" else 1)*ga[k]@MIR-gb[k])<1e-11,(nm,k)
        assert np.linalg.norm(ga["L"]-gb["L"])<1e-11
    old=j(OLD/"A_全精度种子和坐标字典.json")
    for name in ("G08","B05"):
        for s in "LR":
            source=old[("A" if name=="G08" else name)+"/"+s]
            g=dict(bank[s])|{k:np.array(source[k]) if isinstance(source[k],list) else source[k]
                             for k in ("o","e","a","v","L","branch","rho_m","e0_q","sole_points")}
            g.update(seed=name,side=s,center=g["o"].mean(axis=0),
                     width_mm=float(1000*np.linalg.norm(g["o"][1]-g["o"][0])),station="历史")
            g["F"]=g["center"]@g["u"]*g["u"]
            g["h_mm"]=float(np.linalg.norm((g["center"]-g["F"]))*1000)
            g["physical_outward"]=np.stack([unit(x-g["center"]) for x in g["o"]])
            g["axis_sign"]=np.sign(np.einsum("ij,ij->i",g["physical_outward"],g["a"]))
            spec[name,s]=g
    meta=[]
    for (nm,s),g in spec.items():
        if nm in ("G08","B05"):continue
        meta.append(dict(seed=nm,side=s,station=g["station"],z_F_mm=g["zF"],
                         width_mm=g["width_mm"],normal_offset_mm=g["h_mm"],longitudinal_overhang_mm=0.,
                         crank_R_mm=1000*g["rho_m"],initial_gamma_deg=g["gamma_deg"],
                         fixed_F_comp_m=g["F"],output_center_m=g["center"],plate_eyes_comp_m=g["p0"],
                         crank_axes_math=g["a"],physical_drive_axis=g["physical_outward"],theta_to_physical_sign=g["axis_sign"],
                         drive_station_midpoints_m=g["o"],near_far_support_mm=CFG["shaft_seat_near_far_external_mm"],
                         output_crank_eye_E0_m=g["o"]+g["e"],L_eye_mm=g["L"]*1000,E0_branch=g["branch"],
                         nominal_stator_seats_comp_m=g["o"]-g["physical_outward"]*.016))
    table("B_冻结种子杆长与分支.csv",meta)

def obstacle_list(g,f,peer):
    W,A=g["neutral_joints"]["W"],g["neutral_joints"]["A"]
    a=g["aw"]
    props=list(g["rail"])+[
        ("主轮胎环",W,a,-.014,.014,.08350718781016766,.038),("主轮轮毂",W,a,-.01825,.01825,.038,0.),
        ("辅轮正带",A,a,.012,.020,.06416565212421119,.00509),("辅轮负带",A,a,-.020,-.012,.06416565212421119,.00509),
        ("辅轮中芯",A,a,-.020,.020,.012,.00509)]
    use_world=f.get("R") is not None and f.get("actual_joints") is not None
    if use_world:
        R,E=f["R"],f["Ep"]
        for tag,keys,d in (("DP",("D","P"),.007),("OC",("C","O"),.006),("OD",("D","O"),.006)):
            J=f["actual_joints"]
            if "O" not in J and tag in ("OD","OC"):continue
            v,w=(R.T@(J[k]-E) for k in keys)
            props.append((tag,v,unit(w-v),0.,np.linalg.norm(w-v),d,0.))
    near=f.get("neighbor")
    if use_world and near is not None:
        nr,ne=near["R"],near["Ep"]
        props.extend(("邻腿"+label,R.T@(nr@v+ne-E),R.T@(nr@b),lo,hi,r,inside)
                     for label,v,b,lo,hi,r,inside in peer["rail"])
        J=near["actual_joints"]
        for label,lo,hi,r,inr,p0 in (("邻腿主轮胎环",-.014,.014,.08350718781016766,.038,"W"),
                                     ("邻腿主轮毂",-.01825,.01825,.038,0.,"W"),
                                     ("邻腿辅轮占位",-.020,.020,.06416565212421119,0.,"A")):
            props.append((label,R.T@(J[p0]-E),R.T@nr@peer["aw"],lo,hi,r,inr))
        v,w=(R.T@(J[k]-E) for k in ("D","P"))
        props.append(("邻腿DP",v,unit(w-v),0.,np.linalg.norm(w-v),.007,0.))
    py,roll,_=coordinates(f["q"],g["side"])
    def evaluation(x):
        v={tag:cylinder_sdf(x,pos,b,lo,hi,r,inside) for tag,pos,b,lo,hi,r,inside in props}
        xp=x@py
        z=np.array([0.,0.,.014])
        for j,(_,_,*b) in enumerate(g["stock"]["carrier"],1):
            c=np.array([b[0],b[1],b[2]+b[-1]/2])*.001
            v[f"I盒{j}"]=box_sdf(xp,c,np.array(b[-3:])*.0005)
        v["A板"]=extrude_sdf((xp-z)@roll+z,g["board_poly_m"],-.05,-.042)
        if use_world:
            v["地面"]=(x@R.T+E)[:,2]
        if use_world and near is not None and "q" in near:
            near_p,near_r,_=coordinates(near["q"],peer["side"])
            yp=((x@R.T+E-ne)@nr)@near_p
            v["邻腿A板"]=extrude_sdf((yp-z)@near_r+z,peer["board_poly_m"],-.05,-.042)
        return v
    return evaluation,use_world,props

def min_witness(xs, n, measure, radius, tag, seg, r, store, allow=()):
    X=np.linspace(xs[0],xs[1],n)
    uncertainty=np.linalg.norm(xs[1]-xs[0])*1000/(2*(n-1))
    for name,val in measure(X).items():
        if name in allow:continue
        i=int(val.argmin())
        e=0. if name=="地面" else uncertainty
        d=float(val[i]*1000)
        point=X[i]
        rec=dict(piece=tag, rod=r, section=seg, obstacle=name,sample=i,sample_t=i/(n-1),
                 point_comp_mm=point*1000, signed_sample_mm=d,lower_mm=d-e,uncertainty_mm=e,
                 shape_proxy_outer_radius_mm=radius,
                 residual_proxy_lower_mm=d-e-radius, axis_witness_in_obstacle=d < -1e-5)
        store.append(rec)

def structural(g,f,k,physical_present):
    q=f["q"]
    u=g["u"]; a=g["aw"]; n=g["nw"]
    Mref=physical_present.get("R")
    P_FR=g["F"]
    F_array=k["f_N"][:,None]*(-k["n"])
    m_crank=np.cross(k["c_m"]-g["o"],F_array)
    t=np.einsum("ij,ij->i",m_crank,g["a"])
    assert np.max(abs(t+k["tau_Nm"]))<1e-7
    forces=F_array.sum(axis=0)
    clamp_M=np.cross(k["c_m"]-P_FR,F_array).sum(axis=0)
    num=[]
    xa,xb=np.asarray(CFG["shaft_seat_near_far_external_mm"])*.001
    for i,(ax,F,M) in enumerate(zip(g["physical_outward"],F_array,m_crank),1):
        fax=ax@F
        Fr=F-fax*ax
        B=(np.cross(ax,M)+xa*Fr)/(xb-xa)
        A=-Fr-B
        TF=-(ax@M)*ax
        A_full=A-fax*ax
        assert np.linalg.norm(F+A_full+B)<1e-8
        assert np.linalg.norm(M+np.cross(xa*ax,A_full)+np.cross(xb*ax,B)+TF)<1e-8
        num.append(dict(channel=i,F_curve_comp_N=F,M_axis_origin_comp_Nm=M,output_axis_o_comp_m=g["o"][i-1],
                        physical_axis=ax,axial_N=fax,radial_N=np.linalg.norm(Fr),overturn_Nm=np.linalg.norm(M-(ax@M)*ax),
                        stator_torque_comp_Nm=-TF,near_Rradial_vector_N=A,far_Rradial_vector_N=B,near_combined_N=np.linalg.norm(A_full),
                        far_radial_N=np.linalg.norm(B),near_full_comp_N=A_full,
                        near_center_comp_m=g["o"][i-1]+xa*ax,far_center_comp_m=g["o"][i-1]+xb*ax,
                        xa_mm=xa*1000,xb_mm=xb*1000,world_force_N=Mref@F if Mref is not None else None,
                        world_axis_reference_m=physical_present["Ep"]+Mref@g["o"][i-1] if Mref is not None else None))
    torsion=clamp_M@u
    f_axial=forces@u
    clamp_shear=forces-f_axial*u
    th=np.deg2rad(np.array(CFG["clamp_pads_wrapping_deg"]))
    area=np.diff(th)[0]*6*8
    # Two opposed normal sectors may double area; credit only the defined two
    # axially separated, same-side load pads for this demand expression.
    friction_torsion=abs(torsion)/.006
    muN=math.hypot(friction_torsion,f_axial)
    e0=k["f_N"].clip(0)*g["L"]**2/math.pi**2
    res=dict(axes=num,F_sum_on_station_comp_N=forces,M_sum_at_F_comp_Nm=clamp_M,clamp_F_axis_signed_N=f_axial,
             clamp_shear_N=np.linalg.norm(clamp_shear),clamp_torsion_Nm=torsion,
             min_mu_normal_resultant_N=muN,trial_pad_total_curve_area_mm2=area,
             clamp_need="若均由摩擦承担：μN≥hypot(|F_u|,|M_u|/0.006)；仅为必要下界；夹持承压、防转和外部侧力提升另验",
             rod_pressure_N=k["f_N"].clip(0),EI_pin_pin_each_SF_Nm2={str(sf):sf*e0 for sf in SF},
             Lu_Ke_note="眼距作为无独立横向支点的名义 L_u，K_e=1；实际 EI、端连接、偏心及材料许用未证")
    return res

def pins(g,f,k):
    py,roll,_=coordinates(f["q"],g["side"])
    dirs={"crank":Rotation.from_rotvec(-g["a"]*k["theta_rad"][:,None]).apply(k["n"]),
          "sole":-k["n"]@py@roll}
    py0,rx0,_=coordinates(g["e0_q"],g["side"])
    p0,_=points(g["e0_q"],g,g["side"])
    n0=(p0-g["o"]-g["e"])/g["L"][:,None]
    zero={"crank":n0,"sole":-n0@py0@rx0}
    records=[]
    for label in ("sole","crank"):
        for i,a in enumerate((EY,EY) if label=="sole" else g["a"]):
            v,ref=dirs[label][i],zero[label][i]
            theta=math.degrees(math.atan2(v@a,np.linalg.norm(np.cross(a,v))))
            ang=math.degrees(math.atan2(a@np.cross(ref,v),ref@v-(a@v)*(a@ref)))
            records.append(dict(end=label,rod=i+1,axis=a,signed_tilt_deg=theta,free_spin_deg=ang,
                           install_ref_E0=ref,local_dir=v,rod_signed_N=k["f_N"][i] if "f_N" in k else None,
                           scope="固定销坐标的需求。真实偏摆容量和外壳首碰待实物接口"))
    return records

def geometry(g,f,k,peer,n=1025):
    R,E=f.get("R"),f.get("Ep")
    up=R.T@EZ if R is not None else g["P0"]@EZ
    p,c=k["p_m"],k["c_m"]
    evaluator,use_world, props=obstacle_list(g,f,peer)
    a=g["aw"]; w=g["neutral_joints"]["W"]
    new=g["seed"].startswith("N")
    geom=[]
    projection_rows=[]
    raw=[]
    segmented=[]
    counterpart=[]
    for i in range(2):
        eps=np.sign((g["o"][i]-g["center"])@a)
        projection_rows.append(projection(w,a,up,c[i],p[i],eps))
        min_witness((c[i],p[i]),n,evaluator,0.,"杆轴中心线","全段",i+1,raw)
        min_witness((g["o"][i],c[i]),n,evaluator,0.,"曲柄中心线","全段",i+1,raw)
        v=c[i]; y=p[i]
        def X(s):return v+(y-v)*s/g["L"][i]
        L=g["L"][i]
        items=[(0,0,11.9,"曲柄眼包络"),(.011,.0365,6.25,"曲柄侧颈"),(.0365,.043,8.,"曲柄侧尾"),
               (.043,.048,9.,"曲柄侧转接"),(.048,L-.048,4.,"中间管体"),
               (L-.048,L-.043,9.,"足板端转接"),(L-.043,L-.0365,8.,"足板端尾"),
               (L-.0365,L-.011,6.25,"足板端颈"),(L,L,11.9,"足板眼包络")]
        for u0,u1,rr,label in items:
            if u1>=u0:
                min_witness((X(u0),X(u1)),65,evaluator,rr,label,[1000*u0,1000*u1],i+1,segmented)
        outward=g["physical_outward"][i]
        py,rx,_=coordinates(f["q"],g["side"])
        for tag,O,ax in (("曲柄",c[i],outward),("足板",p[i],py@rx@EY)):
            for sign in (-1,1):
                endpoints=tuple(O+sign*x*.001*ax for x in (17,29))
                min_witness(endpoints,65,evaluator,8.,tag+"工具代理",f"{sign:+d} 17–29 mm",i+1,geom)
        # A 10-mm radius housing, short inward from each output plane, is
        # compared as a shape diagnostic, with no assumption of commercial fit.
        a0=g["o"][i]
        for label,l0,l1,rad in (("壳体代理",-16,0,10),("近站座代理",9,15,8),("远站座代理",27,33,8)):
            endpoints=tuple(a0+x*.001*outward for x in (l0,l1))
            min_witness(endpoints,65,evaluator,rad,label,[l0,l1],i+1,geom)
        # Allocate a fixed CPE-normal bridge above the two split pad bands.
        # Intentional pad contacts are confined to the signed z-range; the
        # bridge shape is merely an assumed stub, separated from contact.
        if new:
            root=g["F"]+.008*g["nw"]
            shaft=g["o"][i]-.016*outward
            mid=root+((shaft-root)@a)*a
            min_witness((root,mid),65,evaluator,2.,"横桥试算",[8,g["h_mm"]],i+1,geom)
            min_witness((mid,shaft),65,evaluator,2.,"法向连接试算",[8,g["h_mm"]],i+1,geom)
    for name,x,y,u,v in (("两杆",c[0],p[0],c[1],p[1]),("两曲柄",g["o"][0],c[0],g["o"][1],c[1]),
                         ("杆1对曲柄2",c[0],p[0],g["o"][1],c[1]),("杆2对曲柄1",c[1],p[1],g["o"][0],c[0])):
        counterpart.append(dict(pair=name,centerline_distance_mm=1000*pair_distance(x,y,u,v)))
    best=lambda pool:min(pool,key=lambda m:m["lower_mm"])
    rods=[m for m in raw if m["piece"]=="杆轴中心线"]
    cranks=[m for m in raw if m["piece"]=="曲柄中心线"]
    cpe=lambda m:m["obstacle"].startswith("CPE")
    wheel=lambda m:m["obstacle"] in ("主轮轮毂","主轮胎环")
    hits=[z for z in raw if z["axis_witness_in_obstacle"]]
    # Intrusion of a rod axis alone does not locate material in a hollow tube.
    # A contained cross section in a named solid gives a stronger proxy witness.
    for z in hits:
        z["solid_proxy_witness"] = z["piece"]=="曲柄中心线" or z["signed_sample_mm"] < -11.9
        if z["piece"]=="杆轴中心线" and not z["solid_proxy_witness"]:
            i=z["rod"]-1
            t=z["sample_t"]
            s0=g["L"][i]*t
            nearest=min(s0,g["L"][i]-s0)
            if nearest>=.048:
                d=(p[i]-c[i])/g["L"][i]
                v=unit(np.cross(d,EY)) if abs(d@EY)<.99 else unit(np.cross(d,EX))
                u=np.cross(d,v)
                aa=np.arange(24)*math.pi/12
                x=np.array(z["point_comp_mm"])*.001+.0035*(np.cos(aa)[:,None]*v+np.sin(aa)[:,None]*u)
                vv=evaluator(x)[z["obstacle"]]
                off=int(vv.argmin())
                if vv[off] < -1e-8:
                    z["solid_proxy_witness"]=True
                    z["tube_annulus_mm"]=x[off]*1000
                    z["tube_annulus_signed_mm"]=float(vv[off]*1000)
    model_structural=[z for z in geom if "工具" not in z["piece"]]
    tools=[z for z in geom if "工具" in z["piece"]]
    pivot_projection=[z for zz in projection_rows for z in zz["material"] if z["signed_side_gap_mm"] is not None]
    side_min=min((z["signed_side_gap_mm"] for z in pivot_projection),default=None)
    radial_stations=[m for m in geom if m["piece"] in ("近站座代理","远站座代理")]
    vol_limit=lambda s:min(s,key=lambda row:row["residual_proxy_lower_mm"])
    return dict(crossing=projection_rows,min_wheel=best([z for z in rods if wheel(z)]),min_cpe=best([z for z in raw if cpe(z)]),
                min_crank=best(cranks),min_overall=best(raw),min_side_mm=side_min,axis_hits=hits,
                segment_tight=vol_limit(segmented),structure_tight=vol_limit(model_structural),tool_tight=vol_limit(tools),
                by_pair_axis=raw,by_segment=segmented,mounts_and_tools=geom,counterpart=counterpart,
                finite_circle_station_OD_limit_mm=2*min(z["lower_mm"] for z in radial_stations),
                trial_total_axial_width_mm=g["width_mm"]+66.,
                scope="已查同帧世界DP、地面与邻腿代理" if use_world else "局部映射，无世界地面和邻腿；OC/OD、活动支承细节及完整机构扫掠待核")

def examine(g,f,peer,mass,subdivisions=1025):
    k=inverse(g,f["q"],f["Q"])
    if k["stop"]:
        return k
    err=float(max(abs(k["residual_m"])))
    assert err<1e-6
    if f["Q"] is not None:
        assert k["power_map_error_Nm"]<1e-8
        k["physical_theta_rad"]=k["theta_rad"]*g["axis_sign"]
        k["physical_tau_Nm"]=k["tau_Nm"]*g["axis_sign"]
        k["force_and_mount"]=structural(g,f,k,f)
        if f.get("Ground") is not None:
            s=archived.support_ledger(g,f,k,mass)
            if s:
                k["ankle_support"]=s
    k["pins"]=pins(g,f,k)
    k.update(geometry(g,f,k,peer,subdivisions))
    return k

def gate_failure(r,f):
    if r["stop"]:return r["stop"]
    if any(x["solid_proxy_witness"] for x in r["axis_hits"]):
        return "必要运动杆或曲柄在当前具名代理内有正入体见证"
    if f["node"]==0 and not all(e["full_cross"] for e in r["crossing"]):
        return "E0 未满足由上入下出的指定侧跨轮"
    if r["min_side_mm"] is not None and r["min_side_mm"]<=0:
        return "已穿过轮材料投影时缺同侧通道"
    return None


def compact(k):
    if k["stop"]:
        return k
    flat={k0:v for k0,v in k.items() if k0 not in ("by_pair_axis","by_segment","mounts_and_tools")}
    def min_per(items,field,key_fields):
        bank={}
        for t in items:
            tag=tuple(tuple(t[f]) if isinstance(t[f],list) else t[f] for f in key_fields)
            if tag not in bank or t[field]<bank[tag][field]:
                bank[tag]=t
        return list(bank.values())
    flat["axis_min_by_part"]=min_per(k["by_pair_axis"],"lower_mm",("piece","rod","obstacle"))
    flat["seg_min_by_piece"]=min_per(k["by_segment"],"residual_proxy_lower_mm",("piece","rod"))
    flat["mounts_min_by_piece"]=min_per(k["mounts_and_tools"],"residual_proxy_lower_mm",("piece","rod","section"))
    return flat

def flat_row(cid,g,f,k):
    d=dict(call=cid,seed=g["seed"],**key(f),q_rad=f["q"],Q_Nm=f["Q"],source=f.get("source"),
           source_line=f.get("source_line"),stop=k["stop"],blocked=gate_failure(k,f),load_available=f["Q"] is not None,
           disc_m4=k.get("inverse_discriminant_m4"),root_separation_rad=k.get("branch_separation_rad"))
    if k["stop"]:return d
    mounts=k.get("force_and_mount")
    d.update(close_error_m=max(abs(np.array(k["residual_m"]))),theta_rad=k["theta_rad"],
             physical_theta_rad=k.get("physical_theta_rad",np.array(k["theta_rad"])*g["axis_sign"]),
             sigmaA_min_mm_rad=float(k["A_singular_m_rad"][-1])*1000,
             min_abs_B_mm_rad=float(np.min(np.abs(k["B_m_rad"])))*1000,max_speed_multiplier=float(k["J_singular"][0]),
             min_wheel_mm=k["min_wheel"]["lower_mm"],min_cpe_mm=k["min_cpe"]["lower_mm"],
             min_whole_mm=k["min_overall"]["lower_mm"],min_crank_mm=k["min_crank"]["lower_mm"],
             side_gap_mm=k["min_side_mm"],crank_holding_Nm=k.get("tau_Nm"),
             physical_crank_holding_signed_Nm=k.get("physical_tau_Nm"),f_rod_N=k.get("f_N"),
             pressure_peak_N=max(mounts["rod_pressure_N"]) if mounts else None,
             EI_K1_SF1_Nm2=max(mounts["EI_pin_pin_each_SF_Nm2"]["1"]) if mounts else None,
             crank_max_same_sample_Nm=k.get("common_drive_hold_Nm"),
             max_loaded_support_N=max(z["near_combined_N"] for z in mounts["axes"]) if mounts else None,
             clamp_min_mu_N_N=mounts["min_mu_normal_resultant_N"] if mounts else None,
             max_abs_pin_tilt_deg=max(abs(z["signed_tilt_deg"]) for z in k["pins"]),
             cross_end_status=[z["disk_status"] for z in k["crossing"]],
             axis_hits=[v for v in k["axis_hits"] if v["solid_proxy_witness"]],
             closest_named_piece=k["min_overall"],assembly_open_proxy_lower_mm=k["tool_tight"]["residual_proxy_lower_mm"],
             station_OD_lower_mm=k["finite_circle_station_OD_limit_mm"],
             trial_segment_lower_mm=k["segment_tight"]["residual_proxy_lower_mm"],
             trial_structure_lower_mm=k["structure_tight"]["residual_proxy_lower_mm"],
             proof="名义闭环与既有外载；外廓、装拆、支承仅具名代理或缺证")
    return d

def pop_history():
    for fn in FILES.values():
        file=OUT/fn
        if file.exists():
            for raw in file.read_text(encoding="utf-8").splitlines():
                item=json.loads(raw)
                COUNTS[item["kind"],item["pack"]]+=1
                if item["bucket"]:
                    CASE_COUNTS[item["kind"],item["pack"],item["bucket"]]+=1
        else:
            file.touch(exist_ok=False)
    if (OUT/"显式中间量.jsonl").exists():
        for l in (OUT/"显式中间量.jsonl").read_text(encoding="utf-8").splitlines():
            x=json.loads(l)
            STASH[x["pack"],x["seed"],tuple(x["lookup"])]=x["call"],x["data"]
    if (OUT/"求根与区间结果.jsonl").exists():
        for l in (OUT/"求根与区间结果.jsonl").read_text(encoding="utf-8").splitlines():
            x=json.loads(l)
            STASH[x["pack"],x["kind"],x["seed"],x["label"]]=x["call"],x["data"]

def evaluate(pack,seed,f,mass,partition=None,dense=1025):
    cache=(pack,seed,f["lookup"])
    if cache not in STASH:
        g=GEOS[seed,f["side"]]
        peer=GEOS[seed,"LR"[f["side"]=="L"]]
        def job():
            return compact(examine(g,f,peer,mass,dense))
        cid,rec=call("explicit",pack,seed,f,job,partition=partition)
        # Normalize cached arrays and cold reads to the same representation.
        rec=json.loads(json.dumps(rec,default=val,allow_nan=False))
        line("显式中间量.jsonl",dict(pack=pack,seed=seed,lookup=f["lookup"],call=cid,data=rec))
        STASH[cache]=(cid,rec)
    return STASH[cache]

def other_call(pack,kind,seed,f,label,fn,*args,partition=None):
    cache=(pack,kind,seed,label)
    if cache not in STASH:
        cid,result=call(kind,pack,seed,f,fn,*args,partition=partition,role=label)
        line("求根与区间结果.jsonl",dict(pack=pack,kind=kind,seed=seed,label=label,call=cid,data=result))
        STASH[cache]=cid,result
    return STASH[cache]

def metric(run, name):
    cases=[(f,c,k) for f,c,k in run if not k["stop"] and f["dataset"]!="lift" and "5mm短段末" not in f["frame"]]
    direct={"CPE":"min_cpe","curve":"min_crank","overall":"min_overall","wheel":"min_wheel"}
    def witness(f,c,k,value,err=0):
        return dict(value=float(value),err=float(err),call=c,**key(f))
    if name in direct:
        witnesses=[]
        for f,c,k in cases:
            zz=k[direct[name]]
            witnesses.append(witness(f,c,k,zz["lower_mm"],zz["uncertainty_mm"])|dict(pair=zz["obstacle"],piece=zz["piece"]))
        return min(witnesses,key=lambda w:w["value"],default=None)
    if name in ("pressure064","support064","drive064"):
        strong=[(f,c,k) for f,c,k in cases if f["node"]==64 and f["side"]==f["direction"] and "f_N" in k]
        def value(k):
            m=k["force_and_mount"]
            if name=="pressure064":return max(m["rod_pressure_N"])
            if name=="drive064":return k["common_drive_hold_Nm"]
            return max(x["near_combined_N"] for x in m["axes"])
        return max((witness(f,c,k,value(k),1e-7) for f,c,k in strong),key=lambda w:w["value"],default=None)
    if name=="Bmin":
        return min((witness(f,c,k,1000*min(abs(np.asarray(k["B_m_rad"]))),1e-8) for f,c,k in cases),
                   key=lambda w:w["value"],default=None)
    if name=="EImax":
        return max((witness(f,c,k,max(k["force_and_mount"]["EI_pin_pin_each_SF_Nm2"]["1"]),1e-8)
                    for f,c,k in cases if "f_N" in k),key=lambda w:w["value"],default=None)
    if name=="side":
        return min((witness(f,c,k,k["min_side_mm"],1e-8) for f,c,k in cases if k["min_side_mm"] is not None),
                   key=lambda w:w["value"],default=None)
    if name=="Jmax":
        return max((witness(f,c,k,k["J_singular"][0],1e-10) for f,c,k in cases),key=lambda w:w["value"],default=None)
    raise ValueError(name)

def matched(a,b):
    ia={f["lookup"]: (f,c,k) for f,c,k in a}
    ib={f["lookup"]: (f,c,k) for f,c,k in b}
    same=ia.keys()&ib.keys()
    okay=[x for x in ia if x in same and not ia[x][2]["stop"] and not ib[x][2]["stop"]]
    return [(ia[k],ib[k]) for k in okay]

def change(seed,base,metric_name,direction,rel=False):
    exact={"width":"width_mm","eye":"L"}
    overlap=matched(seed,base)
    if metric_name in exact:
        k=exact[metric_name]
        def get(run):
            name=run[0][2]["_seed"]
            gg=GEOS[name,"L"]
            return dict(value=gg[k]+66 if k=="width_mm" else max(gg[k])*1000,
                        err=1e-8,call=None,frame="原 E0 冻结布局",seed=name)
        w0,w1=get(base),get(seed)
    else:
        w0=metric([b for a,b in overlap],metric_name)
        w1=metric([a for a,b in overlap],metric_name)
    if not w0 or not w1:
        return dict(metric=metric_name,parent=w1,N02=w0,complete_pairs=len(overlap),pass_threshold=False,
                    reason="没有同键同版本闭环值")
    gap=direction*(w1["value"]-w0["value"])
    uncertainty=w0["err"]+w1["err"]
    threshold=abs(w0["value"])*.01 if rel and w0["value"] else (.25 if not rel else math.inf)
    passed=math.isfinite(threshold) and gap>=threshold and gap>uncertainty
    return dict(metric=metric_name,improvement=gap,combined_uncertainty=uncertainty,
                threshold=threshold if math.isfinite(threshold) else None,pass_threshold=passed,
                parent=w1,N02=w0,complete_pairs=len(overlap))

def trigger(n,bank):
    definitions={
        "N12":(("N05","width",-1,False),("N07","CPE",1,False)),
        "N13":(("N05","width",-1,False),("N08","curve",1,False)),
        "N14":(("N07","overall",1,False),("N10","Bmin",1,False)),
        "N15":(("N09","pressure064",-1,True),("N11","Bmin",1,False)),
        "N16":(("N01","eye",-1,False),("N07","CPE",1,False))}
    baseline=bank["N02"]
    specs=definitions[n]
    parents=[]
    for k,m,d,r in specs:
        parent=bank[k]
        sub=[change(parent,baseline,m,d,r)]
        if n=="N14" and k=="N10":
            repaired=[dict(new=c,old=bc,**key(f)) for f,c,x in parent for f0,bc,base0 in baseline
                      if f0["lookup"]==f["lookup"] and base0["stop"] and not x["stop"] and "5mm短段末" not in f["frame"]]
            sub.append(dict(metric="同键合法闭环恢复",witness=repaired,pass_threshold=bool(repaired)))
        if n=="N15" and k=="N11":
            sub.append(change(parent,baseline,"curve",1))
        if n=="N16" and k=="N01":
            sub.append(change(parent,baseline,"support064",-1,True))
        harms=[change(parent,baseline,cat,dr,relative) for cat,dr,relative in
               (("CPE",-1,False),("curve",-1,False),("overall",-1,False),("Bmin",-1,False),
                ("pressure064",1,True),("support064",1,True),("drive064",1,True))]
        stops=[dict(call=c,reason=gate_failure(x,f),**key(f)) for f,c,x in parent
               if "5mm短段末" not in f["frame"] and gate_failure(x,f)]
        trade=bool(stops) or any(x["pass_threshold"] for x in harms)
        parents.append(dict(parent=k,improvements=sub,tradeoffs=[x for x in harms if x["pass_threshold"]],
                            remaining_stops=stops,improvement_satisfied=any(x["pass_threshold"] for x in sub),trade=trade))
    allow=all(p["improvement_satisfied"] for p in parents) and any(p["trade"] for p in parents)
    return dict(seed=n,reference="N02",triggered=allow,parents=parents,
                rule="逾0.25毫米／毫米每弧度或1%，且超过合并误差；各父项按共同键；至少一项有明确代价或阻断")


def screen(prio,mass):
    bank={}; choices=[]; closure={}; gates=[]
    check_order=list(range(1,17))
    for ix in check_order:
        name=f"N{ix:02d}"
        if ix>=12:
            t=trigger(name,bank)
            choices.append(t)
            save("B_耦合种子触发记录.json",choices)
            if not t["triggered"]:continue
        results=[]
        for f in prio:
            cid,k=evaluate("B",name,f,mass)
            k["_seed"]=name
            results.append((f,cid,k))
            if len(results)==1 and not k["stop"]:
                g=GEOS[name,f["side"]]
                rh,r=other_call("B","root",name,f,"E0正解",forward_newton,
                                g,np.array(k["theta_rad"]),f["q"],24)
                closure[name]=dict(call=rh,success=r["success"] and max(abs(np.asarray(r["q_rad"])-f["q"]))<=1e-5,
                                   iterations=r["iterations"],max_error_m=max(abs(np.asarray(r["residual_m"]))))
        bank[name]=results
        stops=[(f,c,k,gate_failure(k,f)) for f,c,k in results if "5mm短段末" not in f["frame"] and gate_failure(k,f)]
        first=[dict(call=c,reason=ww,**key(f),axis_examples=[v for v in k.get("axis_hits",[]) if v["solid_proxy_witness"]][:4],
                    crossing=k.get("crossing"),disc=k.get("inverse_discriminant_m4")) for f,c,k,ww in stops]
        certificate=closure.get(name)
        entry=not stops and certificate and certificate["success"]
        gates.append(dict(seed=name,entered=bool(entry),root_E0=certificate,priority_evaluated=len(results),
                          closed=sum(not x[2]["stop"] for x in results),
                          worst={m:metric(results,m) for m in ("CPE","curve","overall","Bmin","wheel","side","EImax","drive064","pressure064","support064","Jmax")},
                          E0_cross_loss=sum(f["node"]==0 and not k["stop"] and not all(x["full_cross"] for x in k["crossing"]) for f,c,k in results),
                          stops=first))
        print("B",name, "blocked",len(stops),"closed",gates[-1]["closed"],"eligible",bool(entry),flush=True)
    table("B_16条优先逐种子矩阵.csv",(flat_row(c,GEOS[n,f["side"]],f,k) for n,x in bank.items() for f,c,k in x))
    save("B_晋选矩阵及停点.json",gates)
    eligible=[x for x in gates if x["entered"]]
    def values(x):
        w=x["worst"]
        return np.array([w["drive064"]["value"],-w["wheel"]["value"],-w["CPE"]["value"],-w["side"]["value"],
                         w["EImax"]["value"],w["Jmax"]["value"],-w["Bmin"]["value"]])
    winners=[a for a in eligible if not any(np.all(values(b)<=values(a)) and np.any(values(b)<values(a)) for b in eligible)]
    admitted=[]
    if winners:
        opt=min(winners,key=lambda r:(r["worst"]["drive064"]["value"],r["worst"]["EImax"]["value"],r["seed"]))
        space=min(winners,key=lambda r:(-min(r["worst"]["wheel"]["value"],r["worst"]["CPE"]["value"]),
                                        -r["worst"]["side"]["value"],r["worst"]["EImax"]["value"],r["seed"]))
        admitted=[opt["seed"]]
        if space!=opt:
            admitted.append(space["seed"])
        else:
            next_pick=[x for x in winners if x is not opt and any(values(x)<values(opt))]
            if next_pick:
                admitted.append(min(next_pick,key=lambda r:(r["worst"]["EImax"]["value"],r["seed"]))["seed"])
    save("B_晋选结果.json",dict(eligible=[g["seed"] for g in eligible],pareto=[g["seed"] for g in winners],admitted=admitted,
         partial_checks="保守量不确定按条件性看待。优先样点门槛完整覆盖；旧AA2悬足单列。"))
    return bank,gates,admitted

def worst_frames(data,limit):
    """Pick unique available fixed targets from the passed archive."""
    available=[(f,c,k) for f,c,k in data if not k["stop"]]
    selected=[x for x in available if x[0]["node"]==64 and x[0]["side"]==x[0]["direction"]]
    funcs=[lambda x:x[2]["min_wheel"]["lower_mm"], lambda x:x[2]["min_cpe"]["lower_mm"],
           lambda x:-max(abs(z["signed_tilt_deg"]) for z in x[2]["pins"]),
           lambda x:-max((z["near_combined_N"] for z in x[2].get("force_and_mount",{}).get("axes",[])),default=-1),
           lambda x:x[2]["min_overall"]["lower_mm"],lambda x:-x[2]["J_singular"][0]]
    selected += [min(available,key=f) for f in funcs]
    selected += [x for x in available if x[0]["frame"].endswith("wheel/0") or x[0]["node"]==0]
    unique=list({x[0]["lookup"]:x for x in selected}.values())
    return unique[:limit]

def boxes(pack,n,bounds,cap):
    record=[];queue=[("0",bounds,None)]
    g=GEOS[n,"L"]
    while queue and len(record)<cap:
        label,box,parent=queue.pop(0)
        f=dict(frame=label,side="L",version="足式矩形 D独立分区" if pack=="D" else "足式矩形")
        if pack=="D" and label=="0":
            j0=int(np.argmax(box[:,1]-box[:,0]))
            a,b=box.copy(),box.copy()
            a[j0,1]=b[j0,0]=box[j0].mean()
            queue.extend((("Da",a,None),("Db",b,None)))
            continue
        ci,k=other_call(pack,"box",n,f,"box-"+label,box_evaluate,g,box,partition=(n,cap))
        record.append(dict(seed=n,pack=pack,label=label,parent=parent,call=ci,limits_rad=box,**k))
        if not k["rigorous_regular"]:
            j0=int(np.argmax((box[:,1]-box[:,0])/(bounds[:,1]-bounds[:,0])))
            a,b=box.copy(),box.copy()
            a[j0,1]=b[j0,0]=box[j0].mean()
            queue.extend(((label+"a",a,ci),(label+"b",b,ci)))
    return record,[dict(label=l,limits_rad=b,parent=p) for l,b,p in queue]

def full_check(admit,bank,full,priority,pin,mass):
    out={}; skip=[]; root=[]; br=[]; gaps={}
    lim=np.array(pin["box_p_qR_rad"]["L"])
    for n in admit:
        known={x[0]["lookup"]:x for x in bank[n]}
        one=[]
        for f in full+list(x for x in priority if x["lookup"] not in {r["lookup"] for r in full}):
            if f["lookup"] in known:
                _,cid,k=known[f["lookup"]]
                skip.append(dict(seed=n,reused=cid,**key(f)))
            else:
                cid,k=evaluate("C",n,f,mass,partition=(n,472))
            one.append((f,cid,k))
        assert len(one)==460
        out[n]=one
        for f,c,k in worst_frames(one,8):
            g=GEOS[n,f["side"]]
            x,ans=other_call("C","root",n,f,"同版姿态正解 "+c,forward_newton,g,np.array(k["theta_rad"]),f["q"],24,partition=(n,8))
            root.append(dict(seed=n,call=x,source_explicit=c,**key(f),error_rad=max(abs(np.array(ans["q_rad"])-f["q"])),**ans))
        b,gap=boxes("C",n,lim,16)
        br+=b
        gaps[n]=gap
        print("C",n,len(one),len(b),flush=True)
    table("C_456标准工况及补查.csv",(flat_row(c,GEOS[n,f["side"]],f,k) for n,v in out.items() for f,c,k in v))
    table("C_优先记录缓存复用.csv",skip)
    table("C_正解复核.csv",root)
    table("C_严格区间盒.csv",br)
    save("C_区间未覆盖队列.json",gaps)
    return out,root,br,gaps

def independently(g,f,k,peer):
    old_n=np.array(k["theta_rad"])
    z=independent(g,f["q"],old_n,f["Q"])
    consistent=float(np.max(abs(z["p_m"]-np.asarray(k["p_m"]))))
    length=max(abs(z["length_residual_m"]))
    Aerr=max(abs(z["A_m_rad"]-np.asarray(k["A_m_rad"])).flat)
    Berr=float(np.max(abs(z["B_m_rad"]-np.array(k["B_m_rad"]))))
    p_err=0. if f["Q"] is None else float(np.max(abs(z["motor_power_W"]-z["ankle_power_W"])))
    t_err=0. if f["Q"] is None else float(np.max(abs(z["tau_Nm"]-np.array(k["tau_Nm"]))))
    rc=geometry(g,f,z,peer,2049)
    ranges=[]
    for field in ("min_wheel","min_cpe","min_overall"):
        a,b=k[field],rc[field]
        ranges.append(dict(metric=field,old_pair=a["obstacle"],adjusted_pair=b["obstacle"],
                           old_low=a["lower_mm"],old_hi=a["signed_sample_mm"],ref_low=b["lower_mm"],ref_hi=b["signed_sample_mm"],
                           intersect=max(a["lower_mm"],b["lower_mm"])<=min(a["signed_sample_mm"],b["signed_sample_mm"])+1e-8))
    need=structural(g,f,{"theta_rad":old_n,"c_m":z["c_m"],"n":(z["p_m"]-z["c_m"])/g["L"][:,None],**z},f) if f["Q"] is not None else None
    return dict(stop=None,check=consistent<=1e-8 and length<=1e-6 and Aerr<=1e-9 and Berr<=1e-9 and
                p_err<=1e-8 and t_err<=1e-6 and all(q["intersect"] for q in ranges),
                pose_error_m=consistent,length_error_m=length,A_error=Aerr,B_error=Berr,
                torque_error_Nm=t_err,virtual_work_error_W=p_err,ranges=ranges,force_and_mount=need)

def package_d(admit,full,priority,previous,pin,mass):
    baseline=[]; compare={}; audits=[]; roots=[]; dboxes=[]
    for n in ("G08","B05"):
        vals=[]
        for f in priority:
            c,k=evaluate("D",n,f,mass,partition=("history_"+n,16))
            vals.append((f,c,k))
            archived_row=previous.get((n,f["lookup"]))
            zz=flat_row(c,GEOS[n,f["side"]],f,k)
            baseline.append(zz|dict(history_same_key_available=archived_row is not None,
                                    historical_axis_witness=archived_row.get("min_all_proxy") if archived_row else None,
                                    old_vs_new_CPE_scope="历史净距请读上轮独立表；本行全部棒料已转换"))
        compare[n]=vals
    for n in admit:
        seq=full[n]
        for f,c,k in worst_frames(seq,12):
            g=GEOS[n,f["side"]];peer=GEOS[n,"LR"[f["side"]=="L"]]
            rid,x=other_call("D","explicit",n,f,"独立复核 "+c,independently,g,f,k,peer,partition=("new_total",32))
            audits.append(dict(seed=n,call=rid,source_eval=c,**key(f),**x))
        for f,c,k in worst_frames(seq,4):
            g=GEOS[n,f["side"]]
            initial=f["q"]+np.array([1e-4,-1e-4])
            a,z=other_call("D","root",n,f,"偏初值 "+c,forward_newton,g,np.array(k["theta_rad"]),initial,24,partition=(n,4))
            roots.append(dict(seed=n,call=a,source_explicit=c,**key(f),error_rad=max(abs(np.asarray(z["q_rad"])-f["q"])),**z))
        bb,gap=boxes("D",n,np.array(pin["box_p_qR_rad"]["L"]),8)
        dboxes.extend(bb)
    table("D_旧G08与B05同键修正空间.csv",baseline)
    table("D_新候选独立核验.csv",audits)
    table("D_偏初值正解.csv",roots)
    table("D_独立细分区间盒.csv",dboxes)
    return compare,audits,roots,dboxes


def mass_sheet(bank,mass):
    detail=[]; profile=[]
    for item in mass:
        removable="motor_" in item["part"] or "reduction_" in item["part"] or "driven_flange" in item["part"]
        detail.append(dict(side="单足同类",part=item["part"],status="原踝端拟移除" if removable else "既有支承功能保留比较",
                           kg=item["kg"],host=item["host"],offset_in_host_mm=item["offset_mm"],
                           known_level=item["mass_evidence"],new_kg=None))
    for part in ("两驱动壳体与定子","两曲柄","两杆及四球铰","两站及桥","安装脚及紧固","线束防护"):
        detail.append(dict(side="单足同类",part=part,status="替换新件质量待图",kg=None,new_kg=None,
                           known_level="具体方案未知。需质量、质心、完整惯量张量及所在刚体"))
    old_removed=sum(float(x["kg"]) for x in detail if x["status"]=="原踝端拟移除")
    for n in bank:
        for s in "LR":
            g=GEOS[n,s]
            cr=GEOS["G08",s]
            O=g["o"]; O0=cr["o"]
            R=g["world_R"]
            cx=O.mean(axis=0)-O0.mean(axis=0)
            def point_inertia(arr):
                return sum((x@x)*np.eye(3)-np.outer(x,x) for x in arr)
            profile.append(dict(seed=n,side=s,old_reference="G08输出中心",E0_E_to_axle_center_m=(R@O.T).T,
                                old_comparison_mass_to_remove_per_foot_kg=old_removed,
                                relative_two_driver_cg_m_per_equal_mass=R@cx,
                                first_moment_change_kgm_if_1kg_each=2*(R@cx),
                                inertia_change_kgm2_if_1kg_each=R@(point_inertia(O)-point_inertia(O0))@R.T,
                                matching_frame="E0 E点，平行世界轴；驱动中心点质量参照",
                                full_replacement_mass_and_inertia=None,
                                comparison="M新=两驱动+曲柄+杆+四关节+支承桥+紧固和走线；差额为新替换总量−原档概念质量，保留功能另记"))
    table("04_替换质量逐件表.csv",detail)
    table("04_质心与平行轴系数.csv",profile)

def aftercare():
    source=j(OUT/"A_输入及签批指纹.json")
    protect={p:dict(**h,protected=sha(p)==h["sha256"]) for p,h in source.items()}
    assert all(x["protected"] for x in protect.values())
    save("A_结束只读指纹回验.json",protect)

def main():
    confirm,vis,w,prio,full,history,pin,mass=load_inputs()
    map0,stand=cmapping(vis,confirm,w)
    new_geos(GEOS,map0)
    pop_history()
    bank,b_gate,admit=screen(prio,mass)
    mass_sheet(bank,mass)
    if admit:
        replay,croots,cb,cg=full_check(admit,bank,full,prio,pin,mass)
        compare,audits,droots,db=package_d(admit,replay,prio,history,pin,mass)
    else:
        replay={};croots=[];cb=[];cg={};compare={};audits=[];droots=[];db=[]
        for n in ("C_456标准工况及补查.csv","C_优先记录缓存复用.csv","C_正解复核.csv","C_严格区间盒.csv",
                  "D_旧G08与B05同键修正空间.csv","D_新候选独立核验.csv","D_偏初值正解.csv","D_独立细分区间盒.csv"):
            table(n,[])
    physical=[]
    for n,rr in replay.items():
        failures=[dict(call=c,reason=gate_failure(r,f),**key(f)) for f,c,r in rr
                   if gate_failure(r,f) and "5mm短段末" not in f["frame"]]
        controls={m:metric(rr,m) for m in ("CPE","curve","overall","Bmin","wheel","side","EImax","drive064","pressure064","support064","Jmax")}
        leftover=cg[n]
        if all(a["check"] for a in audits if a["seed"]==n) and not failures and not leftover and all(
                a["success"] and a["error_rad"]<=1e-5 for a in croots+droots if a["seed"]==n):
            physical.append(n)
        line("05_候选回放结论.jsonl",dict(seed=n,failures=failures,controls=controls,pending_boxes=leftover,
              archived_460=len(rr),movement_count=Counter(f["dataset"] for f,_,_ in rr),
              scope="名义全样点。末端外壳、工具及支座合力容量缺证。"))
    # A candidate can be recommended for another evidence stage only. The
    # matrix retains all attributed conflicts and excludes missed joint wells.
    end=("B无候选，C/D未进入" if not admit else "已完成获准候选归档回放与同键复核")
    result=dict(approved=SEAL,B_evaluated=[x["seed"] for x in b_gate],C_admitted=admit,
                post_C_math_candidates=physical,stop=end,possible_recommendations=len(physical),
                C_ranges={n:{"rows":len(v),"standard_rows":len(v)-4,
                             "hard_block_count":sum(bool(gate_failure(k,f)) for f,c,k in v if "5mm短段末" not in f["frame"])}
                          for n,v in replay.items()},
                D_history_reassessed={n:len(v) for n,v in compare.items()},
                D_independent=len(audits),D_independent_pass=sum(bool(x["check"]) for x in audits),
                D_root=len(droots),D_box=len(db),C_box=len(cb),
                C_uncovered= {k:len(v) for k,v in cg.items()})
    save("05_关口与结项机读.json",result)
    aftercare()
    totals={kind:{p:COUNTS[kind,p] for p in "BCD"} for kind in FILES}
    calls={k:sum(v.values()) for k,v in totals.items()}
    recovery=(OUT/"调用返回.jsonl").read_text(encoding="utf8").splitlines()
    assert sum(calls.values())==len(recovery)
    fail=[x for l in recovery if (x:=json.loads(l))["status"]=="failed"]
    save("05_三本调用总账.json",dict(A=dict(root=0,explicit=0,box=0),actual=totals,totals=calls,caps=CAP,
        partition_actual=[dict(kind=k[0],pack=k[1],bucket=k[2],n=v) for k,v in CASE_COUNTS.items()],
        failed_error_entries=fail,global_before=11979,global_after=11979+calls["root"],global_cap=24000,
        certificate=1,promotion=0,reoptimize_pose=0,contact_solve=0,mass_recompute=0,
        CAD_modified=0,hold="提交三方审核"))
    print(json.dumps(result,default=val,ensure_ascii=False),flush=True)

if __name__=="__main__":
    main()


