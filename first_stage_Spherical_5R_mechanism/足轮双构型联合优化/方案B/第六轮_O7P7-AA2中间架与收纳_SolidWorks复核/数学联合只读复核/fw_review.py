"""Read-only attachment alignment, signed wrench and full-plate checks."""
import csv
import hashlib
import json
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
from zipfile import ZipFile
import numpy as np
from scipy.spatial.transform import Rotation

OUT=Path(__file__).resolve().parent
CAD=OUT.parent
ROOT=CAD.parent
BASE=ROOT/"第六轮_O7P7-AA2工程裕量与实体交接"
HAND=BASE/"实体_路径变换同帧扳手和轮式定姿.json"
BASE_N=BASE/"SolidWorks_AA2实体边界"/"AA2_SolidWorks内核采样布尔.csv"
TASKS=ROOT/"第六轮_任务书待联合审核"
STEM="Paraxis_O7P7-AA2中间架避让与Roll支承闭合及轮式收纳专项"
TASK=TASKS/(STEM+"_正式执行任务书_v1.0_待三方签批.md")
SIGN=TASKS/(STEM+"_v1.0_三方签批记录.md")
MATH="O7P7-AA2-JM-v1.0"
VERSION="O7P7-AA2-FW-v1.0"
WHEEL=MATH+"/wheel"
FRAME38="C-L-balanced-2/L/038"
FRAME64="C-L-balanced-2/L/064"
TOL=1.e-7  # audit equality of saved numerical records, not physical clearance


def read(p):
    return json.loads(p.read_text(encoding="utf-8-sig"))


def table(f):
    with f.open(encoding="utf-8-sig",newline="") as h:
        return list(csv.DictReader(h))


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def dump(p,x):
    p.write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False,
          default=lambda v:v.tolist())+"\n",encoding="utf-8")


def tab(name,rows):
    with (OUT/name).open("w",encoding="utf-8-sig",newline="") as f:
        ks=list(dict.fromkeys(k for r in rows for k in r))
        w=csv.DictWriter(f,fieldnames=ks)
        w.writeheader()
        for r in rows:
            w.writerow({k:json.dumps(v,ensure_ascii=False,allow_nan=False,default=lambda x:x.tolist())
                        if isinstance(v,(np.ndarray,list,tuple,dict)) else v for k,v in r.items()})


def v(x):
    return np.asarray(json.loads(x) if isinstance(x,str) else x,dtype=float)


def err(a,b):
    return float(abs(v(a)-v(b)).max())


def gp(arr,key):
    out=defaultdict(list)
    for row in arr:
        out[key(row)].append(row)
    return out


def pair(r):
    return frozenset([r.get("pair_a",r.get("part_a")),r.get("pair_b",r.get("part_b"))])


def matcher(r,pt):
    return pair(r)==frozenset(pt)


def interference(raw):
    return [dict(part_a=r["pair_a"],part_b=r["pair_b"],volume_mm3=float(r["intersection_mm3"]))
        for r in raw if r["interface"]=="independent_moving_clearance" and float(r["intersection_mm3"])>0.]


def refs(manifest):
    approval=sha(TASK)
    assert approval=="525d5661139ede420a6bbfc323c538257881a298557c0188d22057aef5eaa160"
    assert approval.upper() in SIGN.read_text(encoding="utf-8-sig")
    assert manifest["schema"]==VERSION and manifest["math_solve_calls"]==0
    assert all(manifest[g]=="failed" for g in ("F","W1","W2"))
    decisions=table(CAD/"FW_F_W1_W2验收矩阵.csv")
    assert {q["gate"] for q in decisions}=={"F","W1","W2"} and all(q["outcome"]=="fail" for q in decisions)
    assert set(manifest["source_path_ids"].values())=={"C-L-balanced-2","C-R-balanced-2"}
    assert all(sha(Path(z["path"]))==z["sha256"] for z in manifest["input_immutable"])
    assert all(sha(Path(q))==val for q,val in manifest["part_SHA256"].items())
    with ZipFile(CAD/"FW_SolidWorks原生与三方审核资料.zip") as z:
        files={Path(p).name:p for p in z.namelist()}
        assert z.testzip() is None and sum(k.lower().endswith(".sldasm") for k in files)==60
        for q in manifest["native_docs"]:
            p=Path(q["file"])
            assert p.parent==CAD and q["sha256"]==sha(p)
            assert q["sha256"]==hashlib.sha256(z.read(files[p.name])).hexdigest()
            assert all(Path(r).parent==CAD/"Parts" and Path(r).is_file() for r in q["refs"])
        for p,d in manifest["part_SHA256"].items():
            assert hashlib.sha256(z.read(files[Path(p).name])).hexdigest()==d
    return dict(user_approved_document=approval,sources_verified=len(manifest["input_immutable"]),
         candidate_assemblies=len(manifest["native_docs"]),candidate_parts=len(manifest["part_SHA256"]))


def F_data(cad,foot,nat,kern,box):
    rows=[]
    summary=[]
    origin=[q for q in table(BASE_N) if q["frame_id"]==FRAME38 and q["side"]=="R" and matcher(q,["carrier","CPE"])]
    assert len(origin)==1 and origin[0]["status" if "status" in origin[0] else "evidence"]=="positive_native_boolean"
    bv=float(origin[0]["volume_mm3"])
    group=gp(box,lambda z:(z["revision"],z["path_id"],z["frame_id"],z["physical_leg"],z["envelope"]))
    assert len(group)==2*171*2*2
    for (rv,pathid,frame,leg,ext),items in group.items():
        a=foot[frame]; i=("L","R").index(leg)
        assert a["path_id"]==pathid
        readback=[float(items[0][ax+"_deg"]) for ax in ("Roll","Pitch","Yaw")]
        assert err(readback,a["paired_ankle_local_deg"][i])<TOL
        assert len({(x["part_A"],x["part_B"]) for x in items})==len(items)
        matching=[x for x in items if {x["part_A"],x["part_B"]}=={"carrier","CPE"}][0]
        rows.append(dict(gate="F",candidate="F"+rv,path_id=pathid,frame_id=frame,physical_leg=leg,body_concept=ext,
            model=MATH,original_math_frame=frame,support_side=a["support"],phase=a["phase"],
            position_mm=a["lift_mm"],pair_status=matching["evidence"],
            carrier_cpe_residual_mm3=matching["native_intersection_mm3"],geometry_source="original anchor and posture",
            downstream="all affected; no modified mass/contact model",
            neighbor_before=items[0]["prev"],neighbor_after=items[0]["next"]))
    for rv in ("1","2"):
        k=[q for q in kern if q["family"]=="F" and q["rev"]==rv and q["status"]=="positive_native_boolean" and matcher(q,["carrier","CPE"])]
        assert len(k)==32
        n=[r for r in nat if r["revision"]==rv and r["frame_id"]==FRAME38 and r["leg"]=="R" and matcher(r,["carrier","CPE"])]
        assert len(n)==2
        highest=max(k,key=lambda z:float(z["volume_mm3"]))
        v0=float(n[0]["intersection_mm3"]);v1=float(highest["volume_mm3"])
        assert all(float(y["intersection_mm3"])==v0 for y in n) and highest["frame_id"]==FRAME38 and highest["side"]=="R"
        assert abs(v0-v1)<1.e-9 and all(r["bool_status"]=="0" for r in n)
        q=dict(gate="F",candidate="F"+rv,path_id="C-L-balanced-2",frame_id=FRAME38,physical_leg="R",
               result="fail",source_original_volume_mm3=bv,residual_native_doc_mm3=v0,residual_kernel_mm3=v1,
               positive_kernel_frame_leg_count=len(k),center_world_mm=json.loads(highest["centroid_xyz_mm"]),
               ear_geometry="旧离散耳座改一体耳，分段轴颈",
               axial_positive_two_way="欠内侧反向挡止、锁紧与端隙/装拆实体依据",
               tolerance="源报告描述 F1 肩部数值接触带，未提供定量布尔、距离或制造容差；交体全精度为正，不能据显示精度判零",
               input_volume_document_pair=n[0]["id"])
        extra=[r for r in nat if r["revision"]==rv and r["frame_id"]==FRAME38 and r["leg"]=="R" and matcher(r,["carrier","post_pos"])]
        assert len(extra)==2
        q["carrier_post_pos_max_mm3"]=max(float(r["intersection_mm3"]) for r in extra)
        summary.append(q)
    return rows,summary


def support(foot):
    data=table(CAD/"FW_原扳手按实际占位跨距换算.csv")
    assert len(data)==2052 and len({(q["revision"],q["frame_id"],q["leg"],q["station"]) for q in data})==2052
    audited=[]
    for r in data:
        side=r["leg"];ax=0 if r["station"]=="Roll" else 1
        f=foot[r["frame_id"]];w=f["interface"][("L","R").index(side)]
        assert r["source_path"]==f["path_id"] and w["side"]==side
        E=v(w["point_E_world_m"]); P=v(w["hinge_axis_origin_world_m"][ax]); u=v(w["hinge_axis_world"][ax])
        action=w["foot_and_installation_on_upstream_E"]; F=v(action["F_world_N"]); M=v(action["M_E_world_Nm"])
        A=v(r["end_A_world_m"]);B=v(r["end_B_world_m"])
        mid=(A+B)*.5;span=np.linalg.norm(B-A)
        midpoint=M+np.cross(E-mid,F)
        perpf=F-u*(u@F);perpm=midpoint-u*(u@midpoint)
        radial_A=float(np.linalg.norm(perpf/2.+np.cross(u,perpm)/span))
        radial_B=float(np.linalg.norm(perpf/2.-np.cross(u,perpm)/span))
        mismatch=max(err(E,r["E_world_m"]),err(P,r["hinge_world_m"]),err(mid,r["span_mid_world_m"]),
             err(F,r["F_global_N"]),err(u,r["axis"]),abs(span*1000.-float(r["span_mm"])),
             err(midpoint,r["M_mid_world_Nm"]),abs(radial_A-float(r["reaction_A_magnitude_N"])),
             abs(radial_B-float(r["reaction_B_magnitude_N"])))
        assert mismatch<TOL and r["structural_proof"]==""
        audited.append(dict(candidate="F"+r["revision"],path_id=r["source_path"],frame_id=r["frame_id"],
              physical_leg=side,station=r["station"],wrench_F_N=F,wrench_M_E_Nm=M,E_world_m=E,hinge_world_m=P,
              mid_world_m=mid,span_mm=span*1000.,axis=u,
              equivalent_radial_A_N=radial_A,equivalent_radial_B_N=radial_B,M_mid_Nm=midpoint,analytic_difference=mismatch,
              loading="force and couple on the upstream CPE; equivalent radial benchmark, no actual bearing split"))
    subset=[a for a in audited if a["frame_id"]==FRAME64 and a["physical_leg"]=="L" and a["station"]=="Roll"]
    assert len(subset)==2
    return audited,subset


def whole_plate(tf):
    R=v(tf[:9]).reshape(3,3)
    t=v(tf[9:12])*1000.
    pp=np.array(list(product((-150.,30.),(-50.,50.),(-50.,-42.))))
    # SolidWorks MathTransform uses row vectors.
    return min((pp@R+t)[:,2])


def W1(cad,math,nat):
    by=gp(nat,lambda n:n["id"])
    out=[]
    base=next(z for z in math["wheel"] if z["grade_mm"]==0)
    native=[n for n in cad["native_docs"] if n["wheel_grade"] is not None and not n.get("sequence")]
    for n in native:
        side=n["leg"]; g=n["wheel_grade"]; f=n["frame_id"]; rv=n["revision"]; x=("L","R").index(side)
        z=n["bodies"]; floor=whole_plate(z["footplate"]["transform"])
        assert abs(floor-z["footplate"]["bounds_mm"][2])<TOL
        contacts={k:z[k]["bounds_mm"][2] for k in ("wheel","aux_wheel")}
        # Auxiliary bands/prominent geometry are recorded as four-wheel
        # rigid ground contact. Check both sides on the combined table later.
        assert max(abs(a) for a in contacts.values())<TOL
        cy=interference(by[n["id"]])
        flag=f.startswith("FW-W1/")
        archive=f"{WHEEL}/{g}"
        out.append(dict(gate="W1",candidate="F"+str(rv),path_id=WHEEL,frame_id=f,physical_leg=side,
            body_concept=n["concept"],result="fail" if cy or g and floor<g else "unknown",
            grade_mm=g,source_math_frame=archive,frame_kind="alternative geometric frame" if flag else "source exact pose",
            relative_pitch_deg=n["pitch_rel"],full_plate_CAD_oriented_Z_mm=float(floor),
            clearance_target_met=None if not g else bool(floor>=g),
            rigid_contact_Z_by_wheel_mm=contacts,wheel_geometry="main and auxiliary on this side touch",
            forbidden_pair_volume_mm3=cy,aux_each_min_N_required=10.,
            new_force_state="no evidence for F1/F2; archived load allocation is source comparison only",
            native_id=n["id"]))
    for g,f in ((20,"FW-W1/20/107.0"),(39,"FW-W1/39/110.0")):
        refs=[r for r in out if r["frame_id"]==f and r["candidate"]=="F2" and r["body_concept"]=="reduced"]
        assert len(refs)==2 and {r["physical_leg"] for r in refs}=={"L","R"}
        assert all(r["clearance_target_met"] and len(r["forbidden_pair_volume_mm3"])==3 and r["result"]=="fail" for r in refs)
    return out


def W2(meta,raw,table_rows,native,kern):
    seqmap=gp(raw,lambda z:z["sequence"])
    index={(r["frame_id"],r["physical_leg"],r["body_contact"]):r for r in table_rows}
    assert len(index)==len(table_rows)==433*2*3
    native_by=gp(native,lambda q:q["frame_id"])
    result=[];frames=[];first_rows=[]
    for z in meta["sequence_summary"]:
        a=z["sequence"];track=seqmap[a]
        assert len(track)==z["count"] and len({r["frame_id"] for r in track})==len(track)
        assert track[0]["frame_id"]==z["start"] and track[-1]["frame_id"]==z["end"]
        assert z["new_contact_load_solution"] is None
        for i,r in enumerate(track):
            f=r["frame_id"]
            assert r["terminal_forces_N"] is None and r["first_aux_5N"] is None
            for side in ("L","R"):
                for b in ("footplate","wheel","aux_wheel"):
                    info=index[f,side,b]
                    assert info["ground_reaction_N"]=="" and info["contact_5N_confirmed"]==""
                    assert info["contact_state"]==r["contact"][side][b] and abs(float(info["lower_Z_mm"])-r["floor_mm"][side][b])<TOL
                frames.append(dict(gate="W2",candidate="F2",path_id=f"FW-W2/{a}",original_path_id=WHEEL,
                     frame_id=f,physical_leg=side,source_math_frame=MATH+"/wheel/39",
                     direct_math_frame_match=False,source_state="wheel branch only; altered station",
                     reference_four_wheel_hardware_pose=MATH+"/wheel/0",
                     derived_terminal_pose="FW-W1/39/110.0",
                     both_contact_types_known_geometrically=True,frame_role="start collision" if i==0 else "post-block geometry only",
                     first_aux_5N_confirmed=False,terminal_loads_proved=False))
        start=z["start"]; k=[t for t in kern if t["frame_id"]==start and t["status"]=="positive_native_boolean"]
        assert {t["leg"] for t in k}=={"L","R"} and len(k)==(12 if a=="aux_first" else 6)
        for side in ("L","R"):
            selected=[t for t in k if t["leg"]==side]
            peak=max(selected,key=lambda t:float(t["volume_mm3"]))
            implied=[dict(part_a=t["pair_a"],part_b=t["pair_b"],volume_mm3=float(t["volume_mm3"]),
                           centroid_world_mm=json.loads(t["centroid_xyz_mm"])) for t in selected]
            assert matcher(peak,["roll_case","CPE"] if a=="aux_first" else ["post_pos","CPE"])
            doc=[t for t in native_by[start] if t["leg"]==side and pair(t)==pair(peak)]
            assert bool(doc)==(side=="L")
            if doc: assert abs(float(doc[0]["intersection_mm3"])-float(peak["volume_mm3"]))<1.e-7
            row=dict(gate="W2",candidate="F2",path_id=f"FW-W2/{a}",original_path_id=WHEEL,frame_id=start,physical_leg=side,
                 result="fail",continuously_passed_intervals=0,
                 largest_blocking_pair=[peak["pair_a"],peak["pair_b"]],most_mm3=float(peak["volume_mm3"]),
                 all_blocking_pairs=implied,native_saved_on_this_leg=bool(doc),body_pitch_delta_deg=track[0]["relative_pitch_deg"],
                 body_tilt_deg=track[0]["body_tilt_about_wheel_deg"],start_wheel_contact=track[0]["contact"][side],
                 geometry_contact_events=z["contact_first"],downstream="geometry diagnosis only",
                 primary_condition="already in wheel branch; no approach from foot travel",samples_only=len(track),
                 aux_5N_and_terminal_load="none")
            result.append(row);first_rows.append(row)
    return result,frames


def main():
    meta=read(CAD/"FW_实体见证机读.json")
    math=read(HAND); assert math["model"]["version"]==MATH
    pin=refs(meta)
    foot={f["frame_id"]:f for leg in math["paths"].values() for f in leg["selected"]+leg["additional_checked_intervals"]}
    assert len(foot)==171
    nat=table(CAD/"FW_原生定姿逐对.csv");assert len(nat)==1260
    kern=table(CAD/"FW_SolidWorks内核采样.csv");assert len(kern)==230
    f,ff=F_data(meta,foot,nat,kern,table(CAD/"FW_F_171帧双侧筛查.csv"))
    wg=W1(meta,math,nat)
    wr,wframes=W2(meta,read(CAD/"FW_W2_接地时序.json"),table(CAD/"FW_W2_逐轮与足板接地.csv"),nat,kern)
    load,peak=support(foot)
    changes=table(CAD/"FW_逐件变化账.csv")
    assert len(changes)==16
    for r in changes:
        assert r["new_manufactured_mass_kg"]==r["physical_efficiency"]==""
        r.update(related_paths=list(meta["source_path_ids"].values()),all_archived_pose_count=171,physical_leg_scope="L & R",
                 new_math_model="pending authorization; keep original frozen evidence",entities_reviewed="separate CAD occupancy")
    combined=[*ff,*wg,*wr]
    for row in combined:
        row.update(frozen_math_version=MATH,CAD_study_version=VERSION)
    tab("三关口复核矩阵.csv",combined)
    tab("逐件变化账与回代影响.csv",changes)
    tab("受影响数学帧与派生姿态清单.csv",
        f+[dict(gate="W1",candidate=q["candidate"],path_id=q["path_id"],frame_id=q["frame_id"],
              physical_leg=q["physical_leg"],body_concept=q["body_concept"],original_math_frame=q["source_math_frame"],
              direct_math_frame_match=q["frame_kind"]=="source exact pose",frame_role=q["frame_kind"]) for q in wg]+wframes)
    tab("2052组同帧扳手与支承跨距复核.csv",load)
    dump(OUT/"只读回读验收数据.json",dict(pin=pin,F=ff,W1=wg,W2=wr,roll64=peak,
         safety_status="F/W1/W2 fail; independent math unchanged",math_solve_calls=0,cumulative_calls=11184,
         reviewed_contact_rows=433*6,screened_math_frame_rows=len(f),candidate_change_items=len(changes),
         hardware_assumptions=meta["hardware"],support_max_difference=max(q["analytic_difference"] for q in load),
         inputs={p.name:sha(p) for p in [TASK,SIGN,HAND,BASE_N,*CAD.glob("*.csv"),*CAD.glob("*.json"),
                                       CAD/"FW_SolidWorks原生与三方审核资料.zip"]}))
    print(pin,len(f),len(wg),len(wframes),len(load),len(combined),flush=True)


if __name__=="__main__":
    main()

