
"""Archive-only reproduction of the signed N16 actuator input package."""
import csv
import hashlib
import json
import math
import re
from collections import Counter
from pathlib import Path

import numpy as np

OUT=Path(__file__).resolve().parent
ROOT=OUT.parent
UP=ROOT/"第六轮_CPE指定安装区高置同轴双驱动联合优化"
TASK=ROOT/"第六轮_任务书待联合审核"/"Paraxis_N16专用双驱动执行器设计需求反求_正式执行任务书_v1.0_待三方签批.md"
SHA="8C4BEB4E8A5A6F321230E17039B0093A7FCF3CBB56CF9233DC75C2B24F93D9CE"
MIR=np.diag([1.,-1.,1.])
CAP={"source":460,"independent":20}
LOG={"source":"账_源记录后处理.jsonl","independent":"账_独立复核.jsonl"}
CNT=Counter()
MAIN="C_456标准工况及补查.csv"
CACHE="C_优先记录缓存复用.csv"
MID="显式中间量.jsonl"
SPEED="03_两轴路径差商非真实时间.csv"
MAP="A_安装模型.json"
SEED="B_冻结种子杆长与分支.csv"
MASS="04_替换质量逐件表.csv"
INERTIA="04_质心与平行轴系数.csv"
KEY=("frame","side","direction","node","version","force_key")
META=(*KEY,"dataset","source_call","old_eval","call","source","source_line")
KIND={"foot":"足式同版","grid":"复合角未给外载","stow":"踝内收纳诊断未给外载","wheel":"450 mm A板同版孤立","lift":"旧AA2离地参考"}

def sha(p):
    a=hashlib.sha256()
    with Path(p).open("rb") as i:
        for b in iter(lambda:i.read(1024*1024),b""):a.update(b)
    return a.hexdigest().upper()

def js(p):
    return json.loads(Path(p).read_text(encoding="utf-8-sig"))

def rows(p):
    with Path(p).open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))

def enc(x):
    if isinstance(x,np.ndarray):return x.tolist()
    if isinstance(x,np.generic):return x.item()
    if isinstance(x,Path):return str(x)
    raise TypeError(type(x).__name__)

def dum(x):
    return json.dumps(x,default=enc,ensure_ascii=False,allow_nan=False)

def save(name,data):
    (OUT/name).write_text(json.dumps(data,default=enc,ensure_ascii=False,allow_nan=False,indent=2)+"\n",encoding="utf-8")

def table(name,rr):
    data=list(rr)
    fields=list(dict.fromkeys(k for r in data for k in r))
    with (OUT/name).open("w",encoding="utf-8-sig",newline="") as f:
        wr=csv.DictWriter(f,fieldnames=fields)
        wr.writeheader()
        for r in data:
            wr.writerow({k:dum(v) if isinstance(v,(list,tuple,dict,np.ndarray)) else v for k,v in r.items()})

def append(name,data):
    with (OUT/name).open("a",encoding="utf-8") as f:f.write(dum(data)+"\n")

def tup(r):
    return tuple(r[k] for k in KEY)

def vec(r,k):
    o=r[k]
    return np.asarray(json.loads(o) if isinstance(o,str) else o,dtype=float)

def catalog():
    assert sha(TASK)==SHA and TASK.stat().st_size==14035
    raw=TASK.read_text(encoding="utf-8-sig")
    refs=list(dict.fromkeys((TASK.parent/s).resolve() for s in re.findall(r"\[[^\]]+\]\(([^)]+)\)",raw)))
    assert len(refs)==10 and all(x.is_file() for x in refs),len(refs)
    assert refs[0].stat().st_size==10267
    assert sha(refs[0])=="867EFE4AED019EE575306C78DD60798E2FA5BA038B713AC80453E2ED0C5AB167"
    up_archive=js(UP/"专项交付_SHA256.json")
    archive_names=[MAIN,CACHE,MID,SPEED,MAP,SEED,MASS,INERTIA,"05_三本调用总账.json","A_原生坐标核对.csv",
                   "A_输入及签批指纹.json","A_每足三个夹持站.csv","A_棒料及轮架逐段转换.csv","cpe_drive.py",
                   "05_证据边界与最终判断.json","Paraxis_CPE高置同轴双驱动_三方审核报告.md"]
    for n in archive_names:
        assert sha(UP/n)==up_archive[n]["sha256"] and (UP/n).stat().st_size==up_archive[n]["bytes"],n
    archive=j_to_id()
    rr=[r for r in rows(UP/MAIN) if r["seed"]=="N16"]
    assert len(rr)==len({r["call"] for r in rr})==len({tup(r) for r in rr})==460
    wanted={r["call"]:r for r in rr}
    reuse={tup(r):r for r in rows(UP/CACHE) if r["seed"]=="N16"}
    assert len(reuse)==16
    mids={}
    with (UP/MID).open(encoding="utf-8") as f:
        for n,x in enumerate(f,1):
            entry=json.loads(x); call=entry["call"]
            if call not in wanted:continue
            r=wanted[call]
            assert entry["seed"]=="N16" and tuple(entry["lookup"])==tup(r) and call not in mids
            cached=reuse.get(tup(r))
            assert (cached is not None)==(entry["pack"]=="B")
            if cached:
                assert cached["reused"]==call and cached["source_call"]==r["source_call"]
            data=entry["data"]
            group=r["dataset"] if r["dataset"]!="priority" else ("wheel" if r["frame"].endswith("wheel/0") else "lift")
            r.update(group=group,archive_pack=entry["pack"],middle_file_line=n,cache_reuse=call if cached else "",
                     stop_note=entry.get("status"))
            mids[call]=data
    assert len(mids)==460
    assert Counter(r["group"] for r in rr)=={"foot":260,"grid":162,"stow":34,"wheel":2,"lift":2}
    source_paths=list(dict.fromkeys([TASK,*refs,*(UP/n for n in archive_names),UP/"专项交付_SHA256.json",archive]))
    sig={str(p):dict(bytes=p.stat().st_size,sha256=sha(p)) for p in source_paths}
    assert js(UP/"05_三本调用总账.json")["global_after"]==12018
    E0=js(UP/MAP)
    setup={s:dict(E0["maps"][s]) for s in ("L","R")}
    for r in rows(UP/SEED):
        if r["seed"]!="N16":continue
        side=r["side"]; g=setup[side]
        g.update({k:vec(r,k) for k in ("fixed_F_comp_m","drive_station_midpoints_m","output_crank_eye_E0_m","physical_drive_axis",
             "theta_to_physical_sign","crank_axes_math","plate_eyes_comp_m","near_far_support_mm","L_eye_mm","E0_branch")})
        g.update({k:np.asarray(v,dtype=float) for k,v in E0["maps"][side].items() if k in ("oC","u","aw","nw","R_native_to_comp")})
        R=g["R_native_to_comp"]
        assert np.max(abs(R.T@R-np.eye(3)))<1e-12 and np.linalg.det(R)>0
        assert np.max(abs((g["crank_axes_math"]*g["theta_to_physical_sign"][:,None])-g["physical_drive_axis"]))<1e-12
        assert np.linalg.norm((R.T@(g["fixed_F_comp_m"]-g["oC"]))*1000-[0,0,229])<1e-9
    save("冻结输入与签批指纹.json",sig)
    return rr,mids,setup,E0,sig,archive

def j_to_id():
    upstream=js(UP/"A_输入及签批指纹.json")
    p=next(Path(k) for k in upstream if "130节点260物理足侧同帧需求.csv" in k)
    assert sha(p)==upstream[str(p)]["sha256"]
    return p

def p_native(g,p):
    return g["R_native_to_comp"].T@(np.asarray(p)-g["oC"])

def v_native(g,v):
    return g["R_native_to_comp"].T@v

def maxdiff(a,b):
    return float(np.max(np.abs(np.asarray(a)-np.asarray(b))))

def metadata(r):
    return {k:r[k] for k in META+("group","cache_reuse","archive_pack","middle_file_line")}

def sector(d):
    if d["scope"].startswith("已查"):
        return "同帧世界DP／地面／邻腿代理及本足轮、CPE、I、A板"
    return "本足固定几何代理；无同帧世界DP、地面或邻腿"

def log_call(kind,r,fn,*data,reason=""):
    assert CNT[kind]<CAP[kind]
    CNT[kind]+=1
    ident=("S" if kind=="source" else "I")+f"-{CNT[kind]:04d}"
    stamp=dict(id=ident,category=kind,reason=reason,**metadata(r))
    append(LOG[kind],stamp|dict(state="start"))
    try:
        ret=fn(r,*data)
    except BaseException as e:
        append(LOG[kind],stamp|dict(state="failed",error=repr(e)))
        raise
    append(LOG[kind],stamp|dict(state="returned"))
    return ident,ret

def payload(r,d,g):
    loc=metadata(r)
    if str(r["load_available"]) not in ("True","False"):raise ValueError("不明外载字段")
    on=r["load_available"]=="True"
    assert (on==bool(r["Q_Nm"])==("f_N" in d)==("force_and_mount" in d)),r["call"]
    pipe=d["force_and_mount"] if on else None
    sig=g["theta_to_physical_sign"]
    theta=vec(d,"theta_rad")*sig
    src_theta=vec(r,"physical_theta_rad")
    assert maxdiff(theta,src_theta)<1e-12
    assert maxdiff(d["assembly_sign"],g["E0_branch"])==0
    T=vec(d,"tau_Nm")*sig if on else None
    if T is not None:
        assert maxdiff(T,vec(r,"physical_crank_holding_signed_Nm"))<1e-12
        assert maxdiff(T,d["physical_tau_Nm"])<1e-12
    Jp=np.diag(sig)@vec(d,"J")
    O,U,F=g["drive_station_midpoints_m"],vec(d,"c_m"),g["fixed_F_comp_m"]
    tilt=[max(abs(z["signed_tilt_deg"]) for z in d["pins"] if z["rod"]==i) for i in (1,2)]
    angular=dict(**loc,load_available=on,load_class=KIND[r["group"]],branch=d["assembly_sign"],q_rad=r["q_rad"],
        theta1_rad=theta[0],theta2_rad=theta[1],theta1_deg=math.degrees(theta[0]),theta2_deg=math.degrees(theta[1]),
        tau1_Nm=T[0] if on else None,tau2_Nm=T[1] if on else None,
        tau1_is_zero=bool(T[0]==0) if on else None,tau2_is_zero=bool(T[1]==0) if on else None,
        Q_legacy_pair_Nm=d.get("Q_Nm"),J_physical_2x2_rad_rad=Jp,speed_multiplier_max=d["J_singular"][0],
        axis1_nat=v_native(g,g["physical_drive_axis"][0]),axis2_nat=v_native(g,g["physical_drive_axis"][1]),
        U1_native_mm=p_native(g,U[0])*1000,U2_native_mm=p_native(g,U[1])*1000,
        tilt_max_channel1_deg=tilt[0],tilt_max_channel2_deg=tilt[1],
        dwell_s=None,duty=None,omega_actual_rpm=None)
    exterior=[]
    for w in d["mounts_min_by_piece"]:
        lower=w["lower_mm"]
        exterior.append(dict(**loc,channel=w["rod"],piece=w["piece"],zone=w["section"],environment=sector(d),
            world_available=sector(d).startswith("同帧"),obstacle=w["obstacle"],control_native_mm=p_native(g,vec(w,"point_comp_mm")*.001)*1000,
            centerline_clear_sample_mm=w["signed_sample_mm"],discretization_mm=w["uncertainty_mm"],
            radius_limit_before_allowances_mm=lower,diameter_limit_before_allowances_mm=2*max(0,lower),
            allocated_proxy_radius_mm=w["shape_proxy_outer_radius_mm"],residual_after_proxy_before_tolerances_mm=w["residual_proxy_lower_mm"],
            allowance_design="径向预留 Δr 待定，控制 R+Δr≤中心线界；各检查段统一取最小值；不含新增硬件相互占位"))
    space=dict(**loc,coverage=sector(d),mainwheel=d["min_wheel"],CPE=d["min_cpe"],closest=d["min_overall"],
        eye_and_pipe_min=d["segment_tight"],structure_min=d["structure_tight"],tool_min=d["tool_tight"],space_pairs=d["counterpart"],
        outward_projection=d["crossing"],archive_named_pairs=sorted({a["obstacle"] for a in d["axis_min_by_part"]}))
    if not on:
        return angular,exterior,space,[],[],None
    closure={}
    wr=[]; supp=[]
    v0=np.asarray(g["physical_drive_axis"])
    f_all=[];m_all=[];f_check=[];m_check=[]
    def wrench(name,num,point,force,moment,action):
        rn=p_native(g,point)*1000
        f=v_native(g,force);m=v_native(g,moment)
        return dict(**loc,reference=name,channel=num,coordinate="对应物理足原生 CPE 右手系",
                    applied_to=action,ref_native_mm=rn,ref_computational_m=point,
                    Fx_N=f[0],Fy_N=f[1],Fz_N=f[2],Mx_Nm=m[0],My_Nm=m[1],Mz_Nm=m[2],
                    F_comp_N=force,M_comp_Nm=moment,coverage=sector(d))
    for i,a in enumerate(pipe["axes"]):
        assert a["channel"]==i+1
        ax=v0[i]
        force=vec(a,"F_curve_comp_N")
        m=vec(a,"M_axis_origin_comp_Nm")
        assert maxdiff(ax,a["physical_axis"])<1e-12 and maxdiff(O[i],a["output_axis_o_comp_m"])<1e-12
        f_source=-float(d["f_N"][i])*vec(d,"n")[i]
        mo=np.cross(U[i]-O[i],f_source)
        drive_res=float(abs(ax@m+T[i]))
        assert maxdiff(force,f_source)<1e-8 and maxdiff(m,mo)<1e-8 and drive_res<1e-7
        f_all.append(force);m_all.append(m+np.cross(O[i]-F,force))
        f_check.append(f_source);m_check.append(np.cross(U[i]-F,f_source))
        axl=float(ax@force); rad=force-axl*ax
        axis_couple=(ax@m)*ax
        over=m-axis_couple
        xA,xB=(float(a[k])*.001 for k in ("xa_mm","xb_mm"))
        assert maxdiff([xA*1000,xB*1000],g["near_far_support_mm"])<1e-10
        rA,rB=vec(a,"near_full_comp_N"),vec(a,"far_Rradial_vector_N")
        pA,pB=vec(a,"near_center_comp_m"),vec(a,"far_center_comp_m")
        assert maxdiff(pA,O[i]+xA*ax)<1e-12 and maxdiff(pB,O[i]+xB*ax)<1e-12
        exF=np.linalg.norm(force+rA+rB)
        exM=np.linalg.norm(m+np.cross(pA-O[i],rA)+np.cross(pB-O[i],rB)+T[i]*ax)
        assert max(exF,exM)<1e-8
        wr.append(wrench(f"O{i+1}",i+1,O[i],force,m,"杆经曲柄作用于驱动总成的外载")|
                  dict(ax_native=v_native(g,ax),signed_axial_N=axl,force_radial_native_N=v_native(g,rad),
                    radial_N=np.linalg.norm(rad),overturn_native_Nm=v_native(g,over),overturn_Nm=np.linalg.norm(over),
                    signed_axial_external_moment_Nm=float(ax@m),actuator_hold_on_crank_Nm=T[i],
                    stator_reaction_to_housing_native_Nm=v_native(g,axis_couple),
                    O_world_source_m=a["world_axis_reference_m"],F_world_source_N=a["world_force_N"]))
        supp.append(dict(**loc,channel=i+1,near_outward_mm=xA*1000,far_outward_mm=xB*1000,span_mm=(xB-xA)*1000,
          near_ref_native_mm=p_native(g,pA)*1000,far_ref_native_mm=p_native(g,pB)*1000,
          near_on_shaft_native_N=v_native(g,rA),far_on_shaft_native_N=v_native(g,rB),
          near_radial_only_native_N=v_native(g,vec(a,"near_Rradial_vector_N")),
          near_axial_on_shaft_N=-axl,far_axial_on_shaft_N=0.,
          near_combined_N=np.linalg.norm(rA),far_radial_N=np.linalg.norm(rB),
          rotor_drive_on_shaft_Nm=T[i],housing_reaction_couple_native_Nm=v_native(g,axis_couple),
          force_balance_residual_N=exF,moment_balance_residual_Nm=exM,torque_cancel_residual_Nm=drive_res,
          layout="近双向定位／远浮动。站位沿物理外向轴，从O起12／30 mm"))
    fF=vec(pipe,"F_sum_on_station_comp_N"); mF=vec(pipe,"M_sum_at_F_comp_Nm")
    errs=dict(force_total_residual_N=max(np.linalg.norm(np.sum(f_all,axis=0)-fF),np.linalg.norm(np.sum(f_check,axis=0)-fF)),
              moment_total_residual_Nm=max(np.linalg.norm(np.sum(m_all,axis=0)-mF),np.linalg.norm(np.sum(m_check,axis=0)-mF)))
    assert max(errs.values())<1e-8
    u=g["u"]
    fz,mz=float(fF@u),float(mF@u)
    transverse=fF-fz*u; tilt_M=mF-mz*u
    friction=math.hypot(fz,mz/.006)
    assert abs(friction-pipe["min_mu_normal_resultant_N"])<1e-8
    wr.append(wrench("F","",F,fF,mF,"驱动总成经支座作用于 CPE；CPE反力整体反号"))
    closure=dict(**loc,along_u_axis_native=v_native(g,u),axial_F_along_u_N=fz,
                 transverse_F_native_N=v_native(g,transverse),transverse_F_norm_N=np.linalg.norm(transverse),
                 torsion_about_u_Nm=mz,bending_native_Nm=v_native(g,tilt_M),bending_norm_Nm=np.linalg.norm(tilt_M),
                 pure_friction_muN_lower_N=friction,clamp_area_assumed_mm2=pipe["trial_pad_total_curve_area_mm2"],
                 mean_pressure_coeff_MPa_over_mu=friction/pipe["trial_pad_total_curve_area_mm2"],
                 full_mech_axial_stop_demand_N=abs(fz),full_mech_anti_rotation_demand_Nm=abs(mz),**errs)
    return angular,exterior,space,wr,supp,closure


# Independent review uses component-wise arithmetic in native coordinates;
# it does not call payload() or any of the old mechanism evaluators.
def plus(a,b):return tuple(math.fsum((a[i],b[i])) for i in range(3))
def sub(a,b):return tuple(a[i]-b[i] for i in range(3))
def times(k,a):return tuple(k*x for x in a)
def inner(a,b):return math.fsum(x*y for x,y in zip(a,b))
def across(a,b):
    return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def mag(a):return math.hypot(*a)
def distance(a,b):return mag(sub(a,b))

def independent_check(r,d,g,derived):
    # Source column vectors are native basis axes expressed in archive space.
    axes=list(zip(*g["R_native_to_comp"].tolist()))
    def transform(x):return tuple(inner(a,x) for a in axes)
    zero=g["oC"]
    def point(x):return transform(sub(x,zero))
    sig=(1.,-1.) if r["side"]=="L" else (-1.,1.)
    angular,ext,space,wps,reactions,cf=derived
    alpha=tuple(q*s for q,s in zip(d["theta_rad"],sig))
    eps_ang=math.hypot(*(alpha[i]-angular[f"theta{i+1}_rad"] for i in range(2)))
    assert eps_ang<1e-12 and r["stop"]==""
    check_rad=[]
    for z in ext:
        q=math.fsum([z["centerline_clear_sample_mm"],-z["discretization_mm"],-z["allocated_proxy_radius_mm"]])
        check_rad.append(abs(q-z["residual_after_proxy_before_tolerances_mm"]))
    assert max(check_rad)<1e-9
    if "f_N" not in d:
        assert not wps and not reactions and cf is None and not r["Q_Nm"]
        return dict(result="通过（仅几何/角位置）",moment_and_force="无同版外载",theta_err_rad=eps_ang,
                    gap_arithmetic_error_mm=max(check_rad))
    P=point(g["fixed_F_comp_m"])
    pieces=[]
    axis_scores=[]
    for j,a in enumerate(d["force_and_mount"]["axes"]):
        O=point(g["drive_station_midpoints_m"][j]); U=point(d["c_m"][j])
        A=transform(times(sig[j],g["crank_axes_math"][j]))
        v=times(-1,d["rod_direction_at_plate"][j])
        # Compute force from rod scalar and plate direction, then reverse
        # its action on the plate; this is independent of the support ledger.
        rod_on_crank=transform(times(-d["f_N"][j],v))
        eval_f=transform(a["F_curve_comp_N"])
        raw_m=transform(a["M_axis_origin_comp_Nm"])
        local_M=across(sub(U,O),rod_on_crank)
        m_F=across(sub(U,P),rod_on_crank)
        shift=plus(local_M,across(sub(O,P),rod_on_crank))
        assert distance(shift,m_F)<1e-8
        # Translate to a deterministic virtual point to verify the sign by
        # direct eye lever arm. The 7 mm is an algebra check, not a size.
        H=plus(O,times(.007,A))
        mh_a=across(sub(U,H),rod_on_crank)
        mh_b=plus(local_M,across(sub(O,H),rod_on_crank))
        xa=float(a["xa_mm"])/1000
        xb=float(a["xb_mm"])/1000
        F_ax=inner(A,rod_on_crank)
        F_r=sub(rod_on_crank,times(F_ax,A))
        # Compute moments about near station rather than the archive origin.
        at_N=plus(local_M,across(times(-xa,A),rod_on_crank))
        RB=times(1./(xb-xa),across(A,at_N))
        RA=times(-1.,plus(rod_on_crank,RB))
        M_drive=times(-inner(A,local_M),A)
        f_res=mag(plus(rod_on_crank,plus(RA,RB)))
        m_res=mag(plus(at_N,plus(across(times(xb-xa,A),RB),M_drive)))
        tau=angular[f"tau{j+1}_Nm"]
        axis_scores.append(dict(channel=j+1,force_error_N=distance(eval_f,rod_on_crank),
            O_moment_error_Nm=distance(raw_m,local_M),F_moment_formula_residual_Nm=distance(shift,m_F),
            virtual_H_moment_error_Nm=distance(mh_a,mh_b),
            torque_cancel_residual_Nm=abs(tau+inner(A,local_M)),
            near_vector_error_N=distance(RA,reactions[j]["near_on_shaft_native_N"]),
            far_vector_error_N=distance(RB,reactions[j]["far_on_shaft_native_N"]),
            freebody_force_residual_N=f_res,freebody_moment_residual_Nm=m_res))
        pieces.append((rod_on_crank,m_F))
    total_f=plus(pieces[0][0],pieces[1][0])
    total_m=plus(pieces[0][1],pieces[1][1])
    w=d["force_and_mount"]
    eF=distance(total_f,transform(w["F_sum_on_station_comp_N"]))
    eM=distance(total_m,transform(w["M_sum_at_F_comp_Nm"]))
    for rec in axis_scores:
        for k,v in rec.items():
            if k!="channel":assert v<(1e-7 if k=="torque_cancel_residual_Nm" else 1e-8),(r["call"],rec)
    assert max(eF,eM)<1e-8
    # Read F and reproject via the native z direction, which is minus u.
    muN=math.hypot(total_f[2],total_m[2]/.006)
    return dict(result="通过",theta_err_rad=eps_ang,gap_arithmetic_error_mm=max(check_rad),
                force_balance_error_N=eF,moment_balance_error_Nm=eM,
                F_rebuilt_native_N=total_f,M_F_rebuilt_native_Nm=total_m,
                F_XYZ_and_MXYZ_axes=axis_scores,clamp_error_N=abs(muN-cf["pure_friction_muN_lower_N"]))

def source_order(full):
    ref=[r for r in full if r["node"]=="0" and r["direction"]=="L"]
    ref+= [r for r in full if r["node"]=="64"]
    ref+= [r for r in full if r["group"]=="wheel"]
    assert len(ref)==8 and len({r["call"] for r in ref})==8
    rank={r["call"]:i for i,r in enumerate(ref)}
    return sorted(full,key=lambda r:rank.get(r["call"],len(ref))),[r["call"] for r in ref]

def draw_setup(g,E0):
    rr=[]
    anchors={}
    for side,side_g in g.items():
        coord=side_g["R_native_to_comp"]
        O=side_g["drive_station_midpoints_m"]
        U=side_g["output_crank_eye_E0_m"]
        F=side_g["fixed_F_comp_m"]
        a=side_g["physical_drive_axis"]
        x=side_g["near_far_support_mm"]*.001
        components=[("C/native origin","",side_g["oC"]),("E/math origin","",np.zeros(3)),("F","",F)]
        for c in range(2):
            components += [(f"O{c+1}",c+1,O[c]),(f"U{c+1} E0",c+1,U[c]),
                           ("near 12",c+1,O[c]+x[0]*a[c]),("far 30",c+1,O[c]+x[1]*a[c]),
                           ("inner trial 16",c+1,O[c]-.016*a[c])]
        for name,i,q in components:
            rr.append(dict(side=side,channel=i,ref=name,native_xyz_mm=p_native(side_g,q)*1000,comp_xyz_m=q,
                           phys_outward_native=v_native(side_g,a[i-1]) if i else None))
        anchors[side]=dict(comp_origin_native_mm=p_native(side_g,np.zeros(3))*1000,
            native_origin_comp_m=side_g["oC"],R_comp_from_native=coord,R_native_from_comp=coord.T,
            O_native_mm=[p_native(side_g,x)*1000. for x in O],
            U_E0_native_mm=[p_native(side_g,x)*1000. for x in U],
            F_native_mm=p_native(side_g,F)*1000,physical_axis_native=[v_native(side_g,y) for y in a],
            q_sign=side_g["theta_to_physical_sign"],near_mm=12,far_mm=30)
    table("A_接口点与两外向轴.csv",rr)
    save("A_右手坐标与尺寸链.json",dict(feet=anchors,nominal_slots=E0["stations"],assumptions=E0["assumptions"],
          transforms="p_native=R_native_from_comp @ (p_comp−C_comp), in m; vector_native=R_native_from_comp@vector_comp. Two axes follow RH from each physical outward side.",
          radial_radius_reference="centerline radius before allowances in mm, common gap required when the coaxial extents have overlapping radial ranges",
          optional_planes="H_i=O_i+d_i*a_i; axial shoulder and stack remain to be specified"))

def edges_from(output,rr,src,stowpath):
    param={(r["direction"],r["node"],r["physical_leg"]):float(r["path_parameter_s"]) for r in rows(src)}
    stow={r["frame"]:float(r["progress"]) for r in rows(stowpath) if r["seed"]=="G08"}
    assert len(stow)==34
    from_old={(r["direction"],r["physical_side"],r["start_call"],r["end_call"]):r for r in rows(UP/SPEED) if r["seed"]=="N16"}
    assert len(from_old)==256
    groups={}
    for c,x in output.items():
        r=x[0];kind=r["group"]
        if kind=="foot":
            p=param[(r["direction"],r["node"],r["side"])]
            index=int(r["node"])
            name=kind+"/"+r["direction"]+"/"+r["side"]
        elif kind=="stow":
            p=stow[r["frame"]]
            index=int(r["frame"].split("/")[-1])
            name=kind+"/"+r["side"]
        else:
            continue
        groups.setdefault(name,[]).append((p,index,x[0]))
    edges=[]; reversals=[]; has_turn=set(); work={}
    for name,g in groups.items():
        g.sort()
        a=np.unwrap([[x[2]["theta1_rad"],x[2]["theta2_rad"]] for x in g],axis=0)
        assert len(g)==65 if name.startswith("foot") else len(g)==17
        assert abs(g[0][0])<1e-12 and abs(g[-1][0]-1)<1e-12
        sl=[]
        for i,(p,index,r1) in enumerate(g):
            previous=g[i-1][2]["call"] if i else None
            after=g[i+1][2]["call"] if i<len(g)-1 else None
            work[r1["call"]]=dict(sequence=name,p=p,theta1_unwrapped_rad=a[i,0],theta2_unwrapped_rad=a[i,1],
                                  previous_call=previous,next_call=after)
            if not after:continue
            p2,nxt,r2=g[i+1]
            dp=p2-p
            assert dp>0 and nxt-index==1
            da=a[i+1]-a[i]
            s=da/dp; c=60/(2*math.pi)
            sl.append(s)
            if name.startswith("foot"):
                v=from_old[(r1["direction"],r1["side"],r1["call"],r2["call"])]
                assert maxdiff(s,vec(v,"reduced_axis_rad_per_sparam"))<1e-11
                assert abs(float(v["delta_s"])-dp)<1e-12
            edges.append(dict(path=name,group=r1["group"],side=r1["side"],direction=r1["direction"],
               prev_source_call=r1["call"],next_source_call=r2["call"],prev_frame=r1["frame"],next_frame=r2["frame"],
               prev_force_key=r1["force_key"],next_force_key=r2["force_key"],p0=p,p1=p2,delta_p=dp,
               delta_theta1_rad=da[0],delta_theta2_rad=da[1],slope1_rad_per_p=s[0],slope2_rad_per_p=s[1],
               rpm1_coeff_if_uniform_1_over_T=c*s[0],rpm2_coeff_if_uniform_1_over_T=c*s[1],
               note="区间平均；统一无量纲进度p且p=t/T时rpm=列值/T秒；收纳仅角域诊断"))
        for axle in range(2):
            last=None
            for i,w in enumerate(sl):
                sign=np.sign(w[axle]) if abs(w[axle])>1e-10 else 0
                if not sign:continue
                if last and sign!=last[0]:
                    j=last[1]
                    before=g[j][2]; after=g[i+1][2]
                    reversals.append(dict(path=name,physical_side=g[i][2]["side"],channel=axle+1,
                         incoming_sign=int(last[0]),outgoing_sign=int(sign),bracket_p=[g[j][0],g[i+1][0]],
                         prev_frame=before["frame"],next_frame=after["frame"],
                         before_call=before["call"],turn_sample_call=g[i][2]["call"],after_call=after["call"],
                         sampled_turn="样点差商换号，连续零速时刻未定"))
                    has_turn.add((name,axle+1))
                last=(sign,i)
    for c,e in work.items():output[c][0].update(e)
    table("B_相邻双轴角增量与条件转速.csv",edges)
    table("B_换向区间.csv",reversals)
    return edges,reversals

def static_summaries(out,mids,g,edges,turns):
    angles=[p[0] for p in out.values()]
    fixed=[x for x in angles if x["group"] in ("foot","grid","stow","wheel")]
    angle_max=[]; controls=[]
    for side in ("L","R"):
        records=[z for z in angles if z["side"]==side]
        for group in (*KIND,"all_standard_and_wheel"):
            part=([z for z in fixed if z["side"]==side] if group=="all_standard_and_wheel" else
                  [z for z in records if z["group"]==group])
            for i in (1,2):
                a=f"theta{i}_deg"
                lo,hi=min(part,key=lambda z:z[a]),max(part,key=lambda z:z[a])
                angle_max.append(dict(group=group,side=side,channel=i,theta_min_deg=lo[a],theta_max_deg=hi[a],range_deg=hi[a]-lo[a],
                  min_call=lo["call"],max_call=hi["call"],min_frame=lo["frame"],max_frame=hi["frame"],min_both_deg=[lo["theta1_deg"],lo["theta2_deg"]],
                  max_both_deg=[hi["theta1_deg"],hi["theta2_deg"]],zero_note="E0各轴装配θ=0；归档最值不含止挡、连续运动和安全预留"))
        for group in ("foot","wheel","lift"):
            part=[z for z in records if z["group"]==group]
            for i in (1,2):
                a=f"tau{i}_Nm"
                for typ,func in (("minimum_signed",min),("maximum_signed",max),("maximum_magnitude",max)):
                    chosen=func(part,key=lambda z:abs(z[a]) if typ=="maximum_magnitude" else z[a])
                    controls.append(dict(demand=typ,control_channel=i,**chosen))
    table("B_逐足逐轴行程与控制原行.csv",angle_max)
    table("B_有符号扭矩极值带同帧双轴.csv",controls)
    maxima=[]
    for kind in ("foot","stow"):
        aa=[v for v in edges if v["group"]==kind]
        for leg in "LR":
            for i in (1,2):
                sub=[v for v in aa if v["side"]==leg]
                field=f"rpm{i}_coeff_if_uniform_1_over_T"
                lo,hi=min(sub,key=lambda t:t[field]),max(sub,key=lambda t:t[field])
                maxima.append(dict(path_class=kind,physical_side=leg,channel=i,M_in_uniform=lo[field],P_in_uniform=hi[field],
                    min_from=lo["prev_source_call"],min_to=lo["next_source_call"],max_from=hi["prev_source_call"],max_to=hi["next_source_call"],
                    min_pair_coeffs=[lo["rpm1_coeff_if_uniform_1_over_T"],lo["rpm2_coeff_if_uniform_1_over_T"]],
                    max_pair_coeffs=[hi["rpm1_coeff_if_uniform_1_over_T"],hi["rpm2_coeff_if_uniform_1_over_T"]]))
    table("B_条件转速系数极值.csv",maxima)
    table("A_逐帧分区外廓与装拆界.csv",(r for a,b,c,d,e,f in out.values() for r in b))
    space_min=[]
    for scope in ("standard_plus_wheel","legacy_lift","world_only"):
        folded={}
        for a,b,c,d,e,f in out.values():
            for y in b:
                if scope=="legacy_lift" and a["group"]!="lift":continue
                if scope=="standard_plus_wheel" and a["group"]=="lift":continue
                if scope=="world_only" and not y["world_available"]:continue
                k=(scope,y["side"],y["channel"],y["piece"],dum(y["zone"]))
                if k not in folded:folded[k]=[0,y]
                folded[k][0]+=1
                if y["radius_limit_before_allowances_mm"]<folded[k][1]["radius_limit_before_allowances_mm"]:folded[k][1]=y
        for key,(num,y) in folded.items():
            space_min.append(dict(aggregation=scope,sample_count=num,**y))
    table("A_双通道共用分区包络控制行.csv",space_min)
    with (OUT/"A_空间覆盖逐记录.jsonl").open("w",encoding="utf-8") as f:
        for q in out.values(): f.write(dum(q[2])+"\n")
    return angle_max,controls,maxima,space_min

def stiffness_pair(s,r):
    return maxdiff(s,r)

def review_selection(out,heads,limits,edges,turns):
    chosen={cid:"关口0必核" for cid in heads}
    def put(cid,why):
        if cid not in chosen and len(chosen)<20:
            chosen[cid]=why
    for i in ("B-explicit-0240","B-explicit-0241"):
        put(i,"旧版离地键与作用端")
    cand=[x[0] for x in out.values()]
    for s in "LR":
        rr=[q for q in cand if q["group"]=="stow" and q["side"]==s]
        put(max(rr,key=lambda x:abs(x["theta1_rad"]))["call"],"踝内收纳角极值")
    for y in turns:
        for k in ("turn_sample_call",):
            put(y[k],"足式输出换向差商括号内")
    for _,selector in [
       ("minTool",lambda p:p[2]["tool_min"]["residual_proxy_lower_mm"]),
       ("minCPE",lambda p:p[2]["CPE"]["lower_mm"]),
       ("minWheel",lambda p:p[2]["mainwheel"]["lower_mm"]),
       ("maxTilt",lambda p:-max(p[0]["tilt_max_channel1_deg"],p[0]["tilt_max_channel2_deg"])),
       ("maxSampleRate",lambda p:-p[0]["speed_multiplier_max"]),
       ("maxSupport",lambda p:-max((y["near_combined_N"] for y in p[4]),default=0)),
       ("maxFriction",lambda p:-p[5]["pure_friction_muN_lower_N"] if p[5] else 0)]:
        l=sorted(out.values(),key=selector)
        put(l[0][0]["call"],_)
    for side in ("L","R"):
        for ch in (1,2):
            s=next(z for z in limits if z["side"]==side and z["channel"]==ch and z["group"]=="all_standard_and_wheel")
            put(s["min_call"],"负向行程控制值")
            put(s["max_call"],"正向行程控制值")
    for x in sorted(edges,key=lambda y:-max(abs(y["slope1_rad_per_p"]),abs(y["slope2_rad_per_p"]))):
        if len(chosen)==20:break
        put(x["next_source_call"],"最大路径参数速率相邻端点")
    assert len(chosen)==20
    return chosen


def mass_table():
    r=rows(UP/MASS)
    old=[x for x in r if x["kg"]]
    changes={"removed":[x for x in old if "移除" in x["status"]],
             "kept":[x for x in old if "保留" in x["status"]]}
    original={k:math.fsum(float(x["kg"]) for x in q) for k,q in changes.items()}
    assert abs(original["removed"]-.650)<1e-12 and abs(original["kept"]-.220)<1e-12
    tables=[dict(record_type="归档概念估计",part=x["part"],role=x["status"],host=x["host"],
                 original_per_foot_g=float(x["kg"])*1000,original_both_feet_g=float(x["kg"])*2000,
                 center_original_host_mm=x["offset_in_host_mm"],source=x["known_level"]) for x in old]
    families=[("各轴电磁件","每足1和2","固定定子／转动转子","m_EM1+m_EM2","转子惯量在实际转轴；外壳若共用另记"),
              ("各轴减速器","每足1和2","固定与转动分列","m_G1+m_G2","级间支架及齿轮勿重复记输出支承"),
              ("输出支承与轴","每足1和2","近/远站与轴分列","m_S1+m_S2","若包括在驱动总成，外围件栏不重复"),
              ("共用壳体","每足1套","CPE 固定","m_H","壳体一足只计一次"),
              ("脚／支承桥／紧固件","按每足","CPE 固定","m_F","已纳入壳体的部分登记归属"),
              ("曲柄／法兰","每足1和2","输出运动","m_C1+m_C2","按真实H与输出轴惯量"),
              ("两杆与四杆端","按每足","连杆运动","m_R","各杆端布置的质量及转动惯量分开"),
              ("编码器线束密封","按每足","实际固定/随动","m_P","列旧保留以及新增差额"),
              ("原既有支承、轴承、定位功能的替换","每足待定","CPE／I／S","Δm_kept","发生改动时列原移除、新替换及净变化")]
    for part,num,host,tag,step in families:
        tables.append(dict(record_type="设计者待填",part=part,role="新增或按原保留件的净替换",host=host,
                           per_axis_or_shared=num,m_symbol_per_foot=tag,new_per_foot_g=None,new_both_feet_g=None,
                           part_CG_native_mm=None,part_inertia_local_kgm2=None,source=step))
    table("D_每轴每足双足质量分配.csv",tables)
    coeff=[r for r in rows(UP/INERTIA) if r["seed"]=="N16"]
    assert len(coeff)==2
    table("D_两足平行轴冻结系数.csv",coeff)
    return original

def frame_values(r,kind):
    value=r[f"{kind}_comp_"+("N" if kind=="F" else "Nm")]
    return np.asarray(value)

def mirror_audit(out):
    pairs=(("共享 E0","B-explicit-0226","B-explicit-0227"),
           ("064 强侧","B-explicit-0230","B-explicit-0233"),
           ("064 弱侧","B-explicit-0232","B-explicit-0231"),
           ("450 隔离配载","B-explicit-0234","B-explicit-0235"))
    result=[]
    for why,l,r in pairs:
        left,right=out[l],out[r]
        assert left[0]["side"]=="L" and right[0]["side"]=="R"
        assert left[0]["version"]==right[0]["version"]
        forces=[];moments=[];torques=[]
        for p,q in zip(left[3],right[3]):
            assert p["reference"]==q["reference"]
            f=frame_values(p,"F");rf=frame_values(q,"F")
            m=frame_values(p,"M");rm=frame_values(q,"M")
            forces.append(np.linalg.norm(MIR@f-rf))
            moments.append(np.linalg.norm(-MIR@m-rm))
            if p["channel"]:
                torques.append(abs(p["actuator_hold_on_crank_Nm"]+q["actuator_hold_on_crank_Nm"]))
        fa,ma,ta=max(forces),max(moments),max(torques)
        assert fa<1e-8 and ma<1e-8 and ta<1e-7
        result.append(dict(pair=why,left=l,right=r,left_version=left[0]["version"],right_version=right[0]["version"],
                    force_keys=[left[0]["force_key"],right[0]["force_key"]],force_error_N=fa,moment_error_Nm=ma,
                    torque_antiparity_error_Nm=ta,convention="在计算系力按S、矩按det(S)S、物理外向扭矩换号；原生系独立换基"))
    table("C_双侧镜像同参考点复核.csv",result)
    return result

def main():
    for f in LOG.values():
        assert not (OUT/f).exists(), "复现用独立同级目录；当前调用账保留"
    rr,mids,g,E0,sig,archive=catalog()
    stow_path=Path(next(r["source"] for r in rr if r["group"]=="stow"))
    seal=js(stow_path.parent/"专项交付_SHA256.json")[stow_path.name]
    assert sha(stow_path)==seal.upper()
    sig[str(stow_path)]=dict(bytes=stow_path.stat().st_size,sha256=sha(stow_path))
    sig[str(Path(__file__))]=dict(bytes=Path(__file__).stat().st_size,sha256=sha(__file__))
    save("冻结输入与签批指纹.json",sig)
    order,heads=source_order(rr)
    draws=draw_setup(g,E0)
    out={};ind=[]
    def independent_row(r,why):
        ni,x=log_call("independent",r,independent_check,mids[r["call"]],g[r["side"]],out[r["call"]],reason=why)
        ind.append(dict(independent_id=ni,focus=why,**metadata(r),**x))
        append("独立复核原始返回.jsonl",ind[-1])
    for ii,r in enumerate(order):
        ci,result=log_call("source",r,payload,mids[r["call"]],g[r["side"]],
                            reason="关口0原始自由体" if ii<8 else "关口1同键归档提取")
        result[0]["post_id"]=ci
        for v in result[1]+[result[2]]+result[3]+result[4]+([result[5]] if result[5] is not None else []):
            v["post_id"]=ci
        out[r["call"]]=result
        if ii<8:
            independent_row(r,"关口0必核")
        if ii==7:
            mx=mirror_audit(out)
            a=out["B-explicit-0230"]
            near=a[4][0]; ff=a[5]
            assert abs(a[0]["tau1_Nm"]-7.123128153314676)<1e-8
            assert abs(a[0]["tau2_Nm"]+8.440992964926227)<1e-8
            assert abs(near["near_combined_N"]-1047.376622107366)<1e-8
            assert abs(near["far_radial_N"]-359.57358019933304)<1e-8
            assert abs(ff["pure_friction_muN_lower_N"]-1083.9724385034465)<1e-8
            table("C_关口0八工况核对.csv",ind)
            print("G0 8 source + 8 independent passed",flush=True)
    edges,turns=edges_from(out,rr,archive,stow_path)
    limits,ctrl,speed,space_controls=static_summaries(out,mids,g,edges,turns)
    output=review_selection(out,heads,limits,edges,turns)
    indexed={r["call"]:r for r in rr}
    for c,why in output.items():
        if c not in heads:independent_row(indexed[c],why)
    table("附_20次独立复核残差.csv",ind)
    table("B_460行双通道需求.csv",(x[0] for x in out.values()))
    table("C_O1_O2_F六维扳手.csv",(n for x in out.values() for n in x[3]))
    table("C_两站反力逐行及作用端.csv",(n for x in out.values() for n in x[4]))
    table("C_F夹持需求与力矩闭合.csv",(x[5] for x in out.values() if x[5] is not None))
    z=[dict(**metadata(r),post_id=out[r["call"]][0]["post_id"],loaded=out[r["call"]][0]["load_available"],
            archive_geometry_mask=out[r["call"]][2]["coverage"],independent_why=output.get(r["call"])) for r in rr]
    table("附_460源记录与复用追溯.csv",z)
    orig=mass_table()
    checks={path:dict(**info,unchanged=sha(path)==info["sha256"]) for path,info in sig.items()}
    assert all(q["unchanged"] for q in checks.values())
    save("源文件执行后指纹核对.json",checks)
    loaded=Counter(t["group"] for t in z if t["loaded"])
    assert loaded=={"foot":260,"wheel":2,"lift":2} and sum(len(x[3]) for x in out.values())==792
    assert dict(CNT)==CAP
    state=dict(stage0_cases=heads,by_group=Counter(t["group"] for t in z),loaded_by_group=loaded,
             source_postprocess=CNT["source"], independent=CNT["independent"], counted_failed=0,
             cached_upstream_records=sum(bool(r["cache_reuse"]) for r in rr),zero_input_source_filled=0,
             new_root=0,new_explicit=0,new_box=0,new_pose=0,new_load=0,mass_replay=0,
             cad=0,procurement=0,measured=0,before_global=12018,after_global=12018,certificates=1,promotions=0,stop="提交联合审核")
    save("后处理总账及停点.json",state)
    stand=out["B-explicit-0230"]
    xpress=dict(control064=stand[0],control064_support=stand[4],control064_clamp=stand[5],control064_6d=stand[3],
            cards=[limits,ctrl,speed],mirrors=mx,n_reversals=len(turns),n_intervals=Counter(r["group"] for r in edges),
            mass_original_kg=orig)
    save("N16需求反求控制值机读.json",xpress)
    print(dum(state),flush=True)

if __name__=="__main__":
    main()

