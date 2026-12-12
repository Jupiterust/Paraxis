"""G08 archival coordinate and wrench arithmetic only. No solver or geometry replay."""
import csv, json, hashlib, math, sys
from pathlib import Path
from collections import Counter
from itertools import combinations
import numpy as np
from scipy.spatial.transform import Rotation as Rot

O = Path(__file__).resolve().parent
B = O.parent
D = B/"第六轮_O7P7双电机并联差动主动足踝候选"
T = B/"第六轮_任务书待联合审核"
stem = "Paraxis_O7P7_G08同规格双驱动持续保持与支承及球铰安装角域适配"
task = T/(stem+"_正式执行任务书_v1.0_待三方签批.md")
prop = T/(stem+"_正式研究提案_v1.0_待联合审核.md")
pinned = {task:(11993,"8736648c1e0c5701fa0832e361733490f40e43a0e664c36ce7c53485328d102d"),
          prop:(10602,"2c5a15270bbe0262834eef397a280fcbd7c697b446516044f73d70559d4180bc")}
source_names = {"main":"B_260足侧驱动和承力完整回放.csv","grid":"B_复合足式角域9x9.csv",
                "stow":"B_450mm_17点内部角连通.csv","priority":"B_优先端点与淘汰见证.csv",
                "speed":"B_逐段曲柄力矩和路径速度.csv","mount":"C_I研究包络与安装反查.csv",
                "mass":"B_拆装质量和运动刚体需求账.csv"}
Ey = np.array([0.,1.,0.])
H = np.diag([1.,-1.,1.])

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads(p.read_text(encoding="utf-8-sig"))
def csvrows(p):
    with p.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))
def clean(x):
    if isinstance(x,np.ndarray): return x.tolist()
    if isinstance(x,np.generic): return x.item()
    if isinstance(x,Path): return str(x)
    raise TypeError(type(x))
def save(n,x):
    (O/n).write_text(json.dumps(x,default=clean,ensure_ascii=False,indent=2,allow_nan=False)+"\n",encoding="utf8")
def write(n,rr):
    with (O/n).open("w",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rr for k in r)))
        w.writeheader()
        for r in rr:
            w.writerow({k:json.dumps(v,default=clean,ensure_ascii=False) if isinstance(v,(list,tuple,np.ndarray,dict)) else v for k,v in r.items()})
def arr(r,k): return np.array(json.loads(r[k]))
def key(r):
    return dict(frame=r["frame"],side=r["side"],direction=r.get("direction"),node=r.get("node"),
                version=r["version"],force_key=r.get("force_key"),eval_id=r.get("call") or r.get("evaluation"))
def angle(u,v):
    return math.degrees(math.atan2(np.linalg.norm(np.cross(u,v)),np.dot(u,v)))

def torque_tables(src):
    main,priority,speed=src["main"],src["priority"],src["speed"]
    frames={(r["direction"],r["node"],r["frame"],r["side"]):r for r in main}
    extrema=[]
    values=[]
    pair=[]
    for r in main+priority:
        if not r["tau_Nm"]:continue
        tau=arr(r,"tau_Nm")
        mate=frames.get((r["direction"],r["node"],r["frame"],"R" if r["side"]=="L" else "L"))
        if mate and (mate["version"],mate["force_key"])!=(r["version"],r["force_key"]):mate=None
        values.append(dict(**key(r),scope="主回放" if r in main else "指定参考",tau_crank_Nm=tau,
             other_physical_foot_tau_Nm=arr(mate,"tau_Nm") if mate else None,
             axial_rod_force_N=arr(r,"f_N"),
             D_module_flange_Nm=tau,R_module_flange_lossless_Nm=-tau/2,
             R_motion_drive_eta095_Nm=-tau/(2*.95),R_motion_backdrive_eta095_Nm=-tau*.95/2,
             R_eta095_scope="运动灵敏度，静态保持摩擦无标定",D_static_phase_current=None,
             R_static_phase_current=None,bus_same_frame_A=None))
    write("A_双轴同帧保持与供电接口.csv",values)
    for side in "LR":
        for d in "LR":
            group=[x for x in main if (x["side"],x["direction"])==(side,d)]
            assert len(group)==65
            for channel in range(2):
                for fun in (min,max):
                    r=fun(group,key=lambda x:arr(x,"tau_Nm")[channel])
                    other=frames[(d,r["node"],r["frame"],"R" if side=="L" else "L")]
                    extrema.append(dict(**key(r),channel=channel+1,criterion=fun.__name__,same_frame_tau_Nm=arr(r,"tau_Nm"),
                           same_frame_other_foot_tau_Nm=arr(other,"tau_Nm"),force_on_rods_N=arr(r,"f_N")))
    write("A_双方向双物理足有符号极值.csv",extrema)
    for r in speed:
        w=arr(r,"theta_rad_per_path_s")
        t=arr(r,"start_tau_crank_Nm")
        pair.append(dict(seed="G08",direction=r["group"],side=r["physical_side"],from_frame=r["from_key"],to_frame=r["to_key"],
             from_eval=r["from_id"],to_eval=r["to_id"],crank_rpm_per_dsdt=w*60/(2*np.pi),
             D_rotor_rpm_per_dsdt=40*w*60/(2*np.pi),R_module_flange_rpm_per_dsdt=-2*w*60/(2*np.pi),
             R_rotor_rpm_per_dsdt=-72*w*60/(2*np.pi),
             D_flange_torque_Nm=t,R_flange_motion_Nm=-np.where(t*w>=0, t/(2*.95),.95*t/2),
             power_direction=["驱动" if v>0 else "回驱" if v<0 else "保持" for v in t*w]))
    write("A_逐段正驱回驱与转速比例.csv",pair)
    return extrema,pair

def bases(g):
    # One fixed conventional symmetric pin installation per host. The
    # pin follows the crank motor line at the crank and the S +Y line
    # at the plate; the drawing's neutral shank lies in the pin plane.
    p0=np.array(g["sole_points"])
    axis=np.array(g["a"])
    e=np.array(g["e"])
    o=np.array(g["o"])
    p0r=float(g["e0_q"][1])*(1 if g["side"]=="L" else -1)
    U=Rot.from_rotvec([0.,-g["e0_q"][0],0.]).as_matrix()
    X=Rot.from_rotvec([-p0r,0.,0.]).as_matrix()
    z=np.array([0.,0.,.014])
    p=(p0-z)@X.T
    p=(p+z)@U.T
    n=(p-o-e)/np.array(g["L"])[:,None]
    result={}
    for i in range(2):
        for end,pin,d in (("曲柄",axis[i],n[i]),("足板",Ey,-n[i]@U@X)):
            d=d-(pin@d)*pin
            result[i,end]=(pin,d/np.linalg.norm(d))
    return result

def bearing_angles(src,g):
    poses=[]; missing=[]
    mid={s:bases(g[s]) for s in "LR"}
    save("B_固定销轴及E0安装中位登记.json",[
        dict(side=s,rod=i+1,end=end,case="PHS8-A1/E0-平面中位",pin=p,neutral_projection=m,
             host="曲柄固连0位（轴转回E0）" if end=="曲柄" else "足板S",
             evidence="普通平耳板接触情形 α1；销孔接口和耳板尚待原生图，未使用 α2/α3 隔套假设",
             nominal_symmetric_half_tilt_deg=8.) for s,v in mid.items() for (i,end),(p,m) in v.items()])
    for name in ("main","grid","stow","priority"):
        for r in src[name]:
            if not r["n"] or not r["theta_rad"]:
                missing.append(dict(source=name,**key(r)))
                continue
            s=r["side"];sign=1 if s=="L" else -1
            n=arr(r,"n");q=arr(r,"q_rad");theta=arr(r,"theta_rad")
            U=Rot.from_rotvec([0.,-q[0],0.]).as_matrix()
            X=Rot.from_rotvec([-sign*q[1],0.,0.]).as_matrix()
            d_c=Rot.from_rotvec(-theta[:,None]*np.array(g[s]["a"])).apply(n)
            d_s=-n@U@X
            for i in range(2):
                for end,v in (("曲柄",d_c[i]),("足板",d_s[i])):
                    pin,neutral=mid[s][i,end]
                    m=float(np.clip(v@pin,-1,1))
                    t=math.degrees(math.asin(m))
                    pv=v-m*pin
                    a=math.degrees(math.atan2(pin@np.cross(neutral,pv),neutral@pv))
                    f=arr(r,"f_N")[i] if r.get("f_N") else None
                    poses.append(dict(source=name,**key(r),rod=i+1,end=end,mid="PHS8-A1/E0-平面中位",
                      scenario="450内部" if name=="stow" else "复合角" if name=="grid" else "足式主" if name=="main" else "优先",
                      q_rad=q,theta_rad=theta[i],local_unit_direction=v,fixed_pin_local=pin,
                      free_sweep_about_pin_deg=a,limited_tilt_signed_deg=t,alpha1_half_limit_deg=8.,
                      alpha1_margin_deg=8.-abs(t),rod_compression_pos_N=f,
                      axial_force_on_rod_end_pin_abs_N=abs(f*m) if f is not None else None,
                      radial_force_on_rod_end_pin_abs_N=abs(f)*np.sqrt(1.-m*m) if f is not None else None,
                      load_evidence="同帧原载荷" if f is not None else "无同版外载",
                      original_version=r["version"]))
    write("B_四端固定中位逐点方向及载荷.csv",poses)
    summary=[]
    for side in "LR":
        for i in (1,2):
            for end in ("曲柄","足板"):
                for scope in ("main","grid","stow","priority","all"):
                    rr=[r for r in poses if r["side"]==side and r["rod"]==i and r["end"]==end and (scope=="all" or scope==r["source"])]
                    w=min(rr,key=lambda r:r["alpha1_margin_deg"])
                    ar=[r for r in rr if r["axial_force_on_rod_end_pin_abs_N"] is not None]
                    ax=max(ar,key=lambda z:z["axial_force_on_rod_end_pin_abs_N"],default=None)
                    rad=max(ar,key=lambda z:z["radial_force_on_rod_end_pin_abs_N"],default=None)
                    u=np.array([r["local_unit_direction"] for r in rr])
                    pair=float(np.rad2deg(np.arccos(np.clip(np.min(u@u.T),-1,1))))
                    summary.append(dict(side=side,rod=i,end=end,source=scope,n=len(rr),n_with_load=len(ar),
                      min_signed_tilt_deg=min(r["limited_tilt_signed_deg"] for r in rr),
                      max_signed_tilt_deg=max(r["limited_tilt_signed_deg"] for r in rr),
                      min_free_sweep_deg=min(r["free_sweep_about_pin_deg"] for r in rr),
                      max_free_sweep_deg=max(r["free_sweep_about_pin_deg"] for r in rr),worst_tilt_margin_deg=w["alpha1_margin_deg"],
                      tilt_frame=w["frame"],tilt_source=w["source"],tilt_eval=w["eval_id"],tilt_q=w["q_rad"],
                      pair_direction_farthest_deg=pair,lower_if_true_circular_cone_deg=pair/2.,
                      peak_axial_N=ax["axial_force_on_rod_end_pin_abs_N"] if ax else None,peak_axial_frame=ax["frame"] if ax else None,
                      peak_radial_N=rad["radial_force_on_rod_end_pin_abs_N"] if rad else None,peak_radial_frame=rad["frame"] if rad else None))
    write("B_四端各场景最差角度及载荷矩阵.csv",summary)
    write("B_缺失方向证据.csv",missing)
    return summary

def support_tables(src,g):
    records=[]; stress=[]
    for r in src["main"]+src["priority"]:
        if not r["supports"]:
            continue
        z=json.loads(r["supports"])
        tau=arr(r,"tau_Nm"); f=arr(r,"f_N")
        axle=g[r["side"]]["a"]
        main=r.get("body_host_frame_R")
        if main:
            R=arr(r,"body_host_frame_R")
        else:
            # Support tables have actual world vectors but only main
            # carried the independent world-frame columns in the export.
            R=None
        for axis in range(2):
            values=dict(**key(r),crank=axis+1,tau_Nm=tau[axis],rod_compression_positive_N=f[axis],
                force_radial_N=z["crank_radial_N"][axis],force_axial_signed_N=z["crank_on_stator_axial_N"][axis],
                overturn_at_G08_output_origin_Nm=z["crank_tilt_Nm"][axis],
                total_moment_Nm=z["crank_total_root_Nm"][axis],E_F_world_N=z["source_E_wrench_force_N"],
                E_M_world_Nm=z["source_E_wrench_M_Nm"],E_rebuild_F_error_N=z["E_force_balance_error_N"],
                E_rebuild_M_error_Nm=z["E_moment_balance_error_Nm"],
                Roll_F_N=z["Roll_I_on_S_F_N"],Roll_M_at_Roll_Nm=z["Roll_I_on_S_M_Nm"],
                Pitch_F_N=z["Pitch_CPE_on_I_F_N"],Pitch_M_at_Pitch_Nm=z["Pitch_CPE_on_I_M_Nm"],
                Yaw_lock_Nm=z["Yaw_lock_I_on_CPE_Nm"])
            if R is not None:
                a=R@np.asarray(axle[axis])
                F=-np.array(z["rod_on_S_world_N"][axis])
                M=np.array(z["crank_couple_Nm"][axis])
                assert abs(np.dot(F,a)-values["force_axial_signed_N"])<1e-8
                assert abs(np.linalg.norm(M-(M@a)*a)-values["overturn_at_G08_output_origin_Nm"])<1e-8
                values.update(axis_world=a,output_load_F_world_N=F,output_load_M_world_Nm=M,
                    reaction_a_formula="rA_perp=-F_perp+(M_O × a + xA*F_perp)/d；各位置须沿同一轴带符号",
                    reaction_b_formula="更一般：RB=(a × M_O+xA*F_perp)/d, RA=-F_perp-RB；d=xB-xA，xA/B从G08曲柄轴原点沿a取值")
                # Numerical reference norms for the transmitted wrench at the
                # frozen origin. Support centers are deliberately left symbolic.
                assert abs(np.dot(M,a)+tau[axis])<1e-8
            records.append(values)
            stress.append(dict(**key(r),rod=axis+1,compression_N=f[axis],L_m=g[r["side"]]["L"][axis],
                   EI_Nm2_per_SF_and_Ke_squared=max(f[axis],0)*g[r["side"]]["L"][axis]**2/math.pi**2))
    # Drop a redundant symbolic line to preserve one authoritative equation.
    for r in records:r.pop("reaction_a_formula",None)
    write("B_输出及踝支承同帧扳手与反力关系.csv",records)
    write("B_逐杆受压与EI下限.csv",stress)
    main=[r for r in records if r["frame"].endswith("064") or r["frame"].endswith("064/strict_reflect")]
    peaks={}
    for lab,fn in (("radial",lambda z:z["force_radial_N"]),("axial",lambda z:abs(z["force_axial_signed_N"])),
                   ("overturn",lambda z:z["overturn_at_G08_output_origin_Nm"]),("roll",lambda z:np.linalg.norm(z["Roll_F_N"])),
                   ("pitch",lambda z:np.linalg.norm(z["Pitch_F_N"]))):
        q=max(records,key=fn)
        peaks[lab]=dict(value=fn(q),complete_same_frame=q)
    return peaks,max(stress,key=lambda x:x["EI_Nm2_per_SF_and_Ke_squared"])

def main():
    for f,(n,h) in pinned.items():
        assert f.stat().st_size==n and sha(f)==h
    past=read(D/"三本调用总账与停点.json")
    assert past["cumulative"]==11961 and past["recommendation"]=="G08"
    manifest=read(D/"专项交付_SHA256.json")
    names=[*source_names.values(),"A_种子及坐标字典.json","BC_候选结论与未覆盖域.json",
           "三本调用总账与停点.json","C_三方决策与复现入口.md"]
    for n in names: assert sha(D/n)==manifest[n],n
    pins={str(f):sha(f) for f in [*pinned,D/"专项交付_SHA256.json",*(D/n for n in names)]}
    src={k:[r for r in csvrows(D/n) if r["seed"]=="G08"] for k,n in source_names.items()}
    assert {k:len(src[k]) for k in ("main","grid","stow","priority","speed")}=={"main":260,"grid":162,"stow":34,"priority":24,"speed":256}
    cfg=read(D/"A_种子及坐标字典.json")
    geom={side:cfg["G08/"+side] for side in "LR"}
    last=next(r for r in src["main"] if r["direction"]=="L" and r["node"]=="64" and r["side"]=="L")
    assert np.max(abs(arr(last,"tau_Nm")-[11.59096391792841,10.699619933904094]))<1e-10
    extremes,speed=torque_tables(src)
    bs=bearing_angles(src,geom)
    sp,ei=support_tables(src,geom)
    assert all(sha(Path(k))==v for k,v in pins.items())
    save("关键结果及零额度执行账.json",dict(input_pins=pins,counts={k:len(v) for k,v in src.items()},
         global_before=11961,global_after=11961,max_total=24000,old_certificates=1,full_robot_promotions=0,
         zero={k:0 for k in ("root","explicit_transmission","boxes","poses","LP","mass_backsub","CAD","procurement","manufacture","bench")},
         extrema=extremes,max_speed_rpm_per_dsdt=max(np.max(abs(r["crank_rpm_per_dsdt"])) for r in speed),
         ball_all=[r for r in bs if r["source"]=="all"],support_extrema=sp,strut_worst=ei,
         recommendation_count=0,shaft_chosen="档案固定轴及已公布部件，轴承座站位待证"))
if __name__=="__main__":main()

