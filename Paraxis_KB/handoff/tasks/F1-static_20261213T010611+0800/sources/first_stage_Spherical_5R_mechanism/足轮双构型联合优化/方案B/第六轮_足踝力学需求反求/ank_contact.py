"""Standing and archived unloaded-foot envelopes, with exact pressure witnesses."""
from ank_common import *

def registration():
    old=read_json(OLD/"R62A_验收决策.json")
    assert old["budget"]["total_R6"]==4503
    cfg=[TASK,OLD/"R62A_验收决策.json",OLD/"R62A_路径搜索实时摘要.jsonl",OLD/"R62A_路径逐节点原始.jsonl",
         OLD/"R62A_加密逐节点.csv",OLD/"R62A_E0对位俯仰试案.json",
         R62/"R6-2_详细候选输入.json",R62/"r62_model.py",R62/"r62_detailed.py",
         R62/"R6-2_轻筛逐工况.csv",E/"E2_45_level_0_41_逐帧.csv",
         B/"B4_394_C2_quintic_width_1.25_有限宽平面逐帧.csv",
         CAD/"E5_脚掌轴序与OC_CE安装候选.json",CAD/"E5_原生本体扫掠.csv"]
    dump("输入指纹与执行登记.json",dict(approved_source=TASK,registered_at=time_stamp(),prior=4503,
        limits=LIMITS,solver="HiGHS-IPM/DS, each external dispatch logged",seed="deterministic archive and fixed starts",
        model=dict(mass_kg=15,mu=.45,gap_mm=.05,tile_mm=5,pressure_kPa=100,CoP_inset_mm=5,
                   active_deg=50,theta_half_deg=10,continuous_Nm=CAP,
                   force_tol_N=1e-5,moment_tol_Nm=1e-6,passive_axis_tol_Nm=ROLL_BAND),
        native_right_left="cad and existing mathematical axis assignments retained; no assumed right-left mirror law",
        file_sha256={str(p):digest(p) for p in cfg},scripts={p.name:digest(p) for p in HERE.glob("ank_*.py")},
        sample_policy="C021 both topologies all 17 fixed nodes; three controls fixed nodes 0,4,8,12,16; archived best 33 nodes verified separately; E0 horizontal and approved pitched counterfactual"))
    dump("踝轴与坐标字典.json",dict(world_m="x forward, y left-to-right in model, z up",axes=LABELS,
        ordering="intrinsic XYZ of sole^T*leg_frame*installed_neutral^T; Roll-first, angles in degrees in files",
        point="common Roll and Pitch use their corresponding zero-offset origins; 14 mm Roll origin and Pitch/Yaw origins are reconstructed by axes_and_offset",
        sign="Q = axis dot (ground moment at that axis + sole gravity moment); reacting support supplies -Q on shoe",
        locked_yaw="right-hand world axis through the native locked yaw origin; reported rigid reaction; no free yaw command",
        cap_Nm=CAP,pressure="rigid flat polygon clipped to retained sole blocks; 5 mm finite cells, cap 100 kPa",
        virtual_work="local_CPE feeds via pitch/roll/yaw constraints into CPE; C2_remote adds -decode*d(reference)/d(phi,theta) times pitch Q; a differential equivalent action, actual bilateral anchor geometry remains open"))


def available(st,design):
    gap=st["wheel_gaps"].min()
    return strict_geometry(st) if gap>=0. else (strict_geometry(st) or ("wheel_near_boundary" if gap<-5e-5 else None))


def evaluate(case,top,design,st,laws,ledger,key,**options):
    evidence=options.pop("evidence","fixed reconstructed geometry")
    refs=options.pop("refs",("C2_remote",))
    objective=options.pop("minimum_left",False)
    fixed=options.pop("fit_archived",False)
    mode=options.pop("mode",("E","E"))
    dirs=options.pop("dirs",axis_dirs())
    joint_witness=options.pop("witness",False)
    oldrow=options.pop("archived",None)
    data=dict(case=case,topology=top,key=key,evidence=evidence,mode=mode,**frame_data(st),refs={})
    if oldrow is not None:
        data["archive_joined_left_N"]=oldrow.get("joined_left_N")
        data["archive_ankle_residuals_Nm"]=oldrow.get("joined_metrics",{}).get("signed_passive_error_Nm")
    data["geometry_status"]=available(st,design) if mode==("E","E") else None
    data["C2_transfer_Nm"]=demanded_law(st,laws)
    for ref in refs:
        system=build(st,design,mode,laws,reference=ref,**options)
        if system is None:
            data["refs"][ref]=dict(status="contact_geometry")
            continue
        p=support(system,ledger,f"{key}/{ref}",dirs,sparse_witness=joint_witness)
        row=dict(support=p,reference_map_motor_per_Nm=system["reaction"],
                 gravity_axis_Nm=system["q"].reshape(2,3))
        if objective:
            r=ledger.lp(f"{key}/{ref}/min_left",system,system["force"][0,0,2])
            row["minimum_left"]=metrics(system,r)
        if fixed:
            fit=fit_legacy(system,st,laws)
            r=ledger.lp(f"{key}/{ref}/C2_balance",fit)
            row["archived_C2"]=metrics(fit,r)
        data["refs"][ref]=row
    return data


def standing(run="站立"):
    base=book()
    laws,neutral=d.setup()
    pitched=read_json(OLD/"R62A_E0对位俯仰试案.json")
    ledger=Ledger("E0",run)
    seen={x["key"] for x in readl(HERE/"水平与俯仰站立联合可行集.jsonl")}
    unique=[*axis_dirs(),("pitch_sum",np.array([0,1,0,0,1,0])),("pitch_sum_neg",np.array([0,-1,0,0,-1,0]))]
    for name in CASES:
        case=base[name]
        des,sc,feet=a.from_case(case)
        for top in TOPO:
            p=next(x for x in pitched if x["case_id"]==name and x["topology"]==top)
            for pose,label in (([0,0,0,0,0,.8],"horizontal_E0"),(p["pose"],"pitched_E0_counterfactual")):
                key=f"{name}/{top}/{label}"
                if key in seen: continue
                st=pose_state(des,sc,feet,pose,top,laws,neutral)
                refs=("C2_remote","local_CPE") if name==PRIMARY and label=="horizontal_E0" else ("C2_remote",)
                draws=unique if name==PRIMARY and label=="horizontal_E0" else axis_dirs((0,1,3,4)) if name==PRIMARY or label=="horizontal_E0" else []
                if len(draws)*len(refs)+len(refs)>ledger.limit-ledger.count: draws=[]
                result=evaluate(name,top,des,st,laws,ledger,f"{name}/{top}/{label}",fit_archived=True,
                                dirs=draws,refs=refs,witness=name==PRIMARY and label=="horizontal_E0",
                                evidence="archived aligned E0 or pitched counterfactual")
                stream("水平与俯仰站立联合可行集.jsonl",result)
    print("standing",ledger.count,flush=True)


def unload():
    base=book()
    laws,neutral=d.setup()
    history=select_archive()
    ledger=Ledger("unload","卸载包络")
    for (name,top),(summary,source) in history.items():
        use=range(17) if name==PRIMARY else (0,4,8,12,16)
        for i in use:
            row=source[i]
            design,sc,feet,st=known_pose(row,base[name],top,laws,neutral)
            directions=axis_dirs() if name==PRIMARY else axis_dirs((0,1,3,4))
            result=evaluate(name,top,design,st,laws,ledger,f"{name}/{top}/unload/{i}",
                           dirs=directions,minimum_left=i in (0,8,16),fit_archived=i in (0,8,16),
                           witness=name==PRIMARY and i in (0,8,16),archived=row,
                           evidence="R6-2A fixed 17-node path, right foot supporting; residual left load archived")
            result.update(frame=i,archive_path=summary["path_id"],time_s=row["time_s"])
            if i==16:
                sys=build(st,design,("E","E"),laws,targets=[(0,0,0.)])
                zero=ledger.lp(f"{name}/{top}/unload/{i}/zero_load",sys)
                result["strict_zero_before_law"]=metrics(sys,zero)
                if zero.success:
                    check=fit_legacy(sys,st,laws)
                    rz=ledger.lp(f"{name}/{top}/unload/{i}/zero_load_C2",check)
                    result["strict_zero_C2"]=metrics(check,rz)
                tau,axis,margin=d.static_single_values(st)
                result["fixed_current_zero_diagnostic"]=dict(torque_Nm=tau,axis_residual_Nm=axis,cop_margin_mm=1000.*margin)
            stream("卸载逐帧联合可行集.jsonl",result)
        print("unload",name,top,ledger.count,flush=True)


if __name__=="__main__":
    with free_roll_model():
        if not (HERE/"输入指纹与执行登记.json").exists():
            registration()
        standing("站立续" if (HERE/"调用_E0_站立.jsonl").exists() else "站立")
        unload()