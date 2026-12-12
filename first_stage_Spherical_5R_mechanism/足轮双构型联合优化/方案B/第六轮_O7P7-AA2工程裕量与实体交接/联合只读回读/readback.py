"""Read-only alignment of the O7P7-AA2 SolidWorks handoff."""
import csv
import hashlib
import json
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
from zipfile import ZipFile
import numpy as np

OUT=Path(__file__).resolve().parent
ROOT=OUT.parent
CAD=ROOT/"SolidWorks_AA2实体边界"
HAND=ROOT/"实体_路径变换同帧扳手和轮式定姿.json"
META=CAD/"AA2_实体边界机读.json"
POSE=CAD/"AA2_成对姿态接地与支承.json"
NATIVE=CAD/"AA2_工况核查表.csv"
KERNEL=CAD/"AA2_SolidWorks内核采样布尔.csv"
FORCE=CAD/"AA2_同帧支承扳手与当量反力.csv"
PARTS=CAD/"AA2_原模型与实体逐件差异.csv"
ZIP=CAD/"AA2_SolidWorks原生与复核资料.zip"
SAT=CAD/"AA2_成对姿态包络筛查.csv"
ASSEMBLY="AA2-Frozen-Research-SW2026-v1"
MODEL="O7P7-AA2-JM-v1.0"
AXIS={"Roll":0,"Pitch":1,"Yaw":2}
NORM=("L","R")
WHEEL=(0,20,39)
BLOCK=("carrier","CPE")
EPS=1e-7


def rd(p):
    return json.loads(p.read_text(encoding="utf-8-sig"))


def load_csv(p):
    with p.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def output_json(name,x):
    (OUT/name).write_text(json.dumps(x,default=lambda y:y.tolist(),ensure_ascii=False,
        indent=2,allow_nan=False)+"\n",encoding="utf-8")


def output_csv(name,rows):
    keys=list(dict.fromkeys(k for row in rows for k in row))
    with (OUT/name).open("w",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fieldnames=keys)
        w.writeheader()
        for row in rows:
            w.writerow({k:json.dumps(v,default=lambda y:y.tolist(),ensure_ascii=False,allow_nan=False)
                         if isinstance(v,(list,tuple,dict,np.ndarray)) else v for k,v in row.items()})


def err(a,b):
    return float(np.max(abs(np.asarray(a,dtype=float)-np.asarray(b,dtype=float))))


def vec(x):
    return np.asarray(json.loads(x) if isinstance(x,str) else x,float)


def group(seq,key):
    acc=defaultdict(list)
    for row in seq:
        acc[key(row)].append(row)
    return acc


def key(row):
    return row["path_id"],row["frame_id"],row["side"]


def pair(row,upper=False):
    return frozenset((row["part_A"],row["part_B"])) if upper else frozenset((row["part_a"],row["part_b"]))


def poses(hand,data,meta,native,kernel):
    primary=[(m,"主数组") for q in hand["paths"].values() for m in q["selected"]]
    extra=[(m,"附加区间") for q in hand["paths"].values() for m in q["additional_checked_intervals"]]
    foot={v["frame_id"]:(v,kind) for v,kind in primary+extra}
    assert len(primary)==162 and len(extra)==9 and len(foot)==171
    math={**foot,**{q["frame_id"]:(dict(q,path_id=MODEL+"/wheel",support=None),"450 mm端点") for q in hand["wheel"]}}
    sample=[q for q in data["pose"] if q["case"] in ("selected_export","wheel_endpoint")]
    assert len(sample)==348 and len(set(map(key,sample)))==348
    bases=group(meta["cad_native"],key)
    native_rows=group(native,key); kernel_rows=group(kernel,key)
    results=[]
    for cad in sample:
        f0,klass=math[cad["frame_id"]]
        side=cad["side"]; i=NORM.index(side)
        k=key(cad)
        assert cad["path_id"]==f0["path_id"]
        f=f0["actual"][side]
        ga=np.asarray(f0.get("paired_ankle_local_deg",f0.get("local_ankle_deg")))
        ta=err(ga[i],cad["ankle_angles_deg"])
        tc=err(np.asarray(f0["active_relative_deg"]).ravel(),np.asarray(cad["frame_rotation_data"]).ravel())
        t5=err(f0["theta_phi_deg"],cad["theta_phi_deg"])
        errors=[err(f["joints_world_m"][j],cad["actual"]["joints_world_m"][j]) for j in f["joints_world_m"]]
        errors+=[err(f[x]["origin_world_m"],cad["actual"][x]["origin_world_m"])
                 for x in ("footplate","Roll_Pitch_carrier","CPE","OC","OD","DP")]
        tm=max(errors)
        tr=max(err(f[x]["R_world_from_local"],cad["actual"][x]["R_world_from_local"])
               for x in ("footplate","Roll_Pitch_carrier","CPE","OC","OD","DP"))
        w=err(f["wheel_axis_world"],cad["actual"]["wheel_axis_world"])
        v=np.asarray(cad["axes_world"])
        if klass!="450 mm端点":
            h=f0["interface"][i]
            assert h["side"]==side and cad["contact_mode"]==f0["contact_mode"]
            ao=err(v[0],h["hinge_axis_origin_world_m"])
            ad=err(v[1],h["hinge_axis_world"])
        else:
            ao=err(v[0],f0["ankle_axis_origins_m"][i]);ad=err(v[1],f0["ankle_axis_world"][i])
        assert max(ta,tc,t5,tm,tr,w,ao,ad)<EPS
        assert abs(np.linalg.norm(v[0][0]-v[0][1])-.014)<EPS
        recorded=bases[k]; local_rows=native_rows[k]; kp=kernel_rows[k]
        b=sum(q["evidence"]=="positive_SAT_bound" for q in kp)
        sp=[r for r in kp if r["evidence"]=="positive_native_boolean" and pair(r)==frozenset(BLOCK)]
        if klass!="450 mm端点":
            assert len(sp)==1 and sp[0]["concept"]=="reduced"
        cxy=0.;cz=0.
        direct_axes=[doc for doc in recorded if doc["native_ankle_axes_readback"]]
        for doc in direct_axes:
            for j,ax in enumerate(("Roll_axis","Pitch_axis")):
                q=doc["native_ankle_axes_readback"][ax]
                cxy=max(cxy,err(np.asarray(q["point_mm"])*1e-3,v[0][j]))
                cz=max(cz,err(q["axis"],v[1][j]))
            assert abs(float(doc["axis_spacing_mm"])-14.)<1e-6
        assert cxy<EPS and cz<EPS
        ns=[dict(assembly=q["id"],concept=q["concept"],forbidden_count=sum(
            float(x["intersection_mm3"] or 0)>0 and x["interface_type"]=="independent_or_running_fit"
                for x in local_rows if x["CAD_assembly_version"]==q["id"])) for q in recorded]
        results.append(dict(hardware_id="AA2",math_version=MODEL,CAD_version=ASSEMBLY,path_id=k[0],frame_id=k[1],
                support_side=f0["support"],physical_side=side,coverage_kind=klass,
                angle_delta_deg=ta,active_angle_delta_deg=tc,theta_phi_delta_deg=t5,joint_matrix_mm=1000.*tm,
                rotation_matrix_delta=tr,wheel_axis_delta=w,axis_origin_delta_mm=1000.*ao,axis_direction_delta=ad,
                native_axis_origin_delta_mm=1000.*cxy if direct_axes else None,native_axis_direction_delta=cz if direct_axes else None,
                native_provided_axis_readback_count=len(direct_axes),
                saved_native_assembly_count=len(recorded),native_assemblies=ns,
                measured_positive=[dict(concept=q["concept"],parts=[q["part_A"],q["part_B"]],volume=float(q["intersection_mm3"]))
                    for q in local_rows if q["pose_result"]=="intersection" and q["interface_type"]=="independent_or_running_fit"],
                SAT_pair_exclusions=b,native_kernel_positive_pairs=sum(q["evidence"]=="positive_native_boolean" for q in kp),
                native_kernel_zero_positive_pairs=sum(q["evidence"]=="zero_positive_boolean" for q in kp),
                carrier_CPE_reduced_volume_mm3=float(sp[0]["volume_mm3"]) if sp else None,
                plate_floor_mm=cad["ground_z_mm"]["footplate"],main_wheel_floor_mm=cad["ground_z_mm"]["wheel"],
                aux_wheel_floor_mm=cad["ground_z_mm"]["aux_wheel"],
                match_status="same frame; research occupancy/evidence only"))
    assert {(k[0],k[1],k[2]) for k in map(key,sample)}=={
        (m["path_id"],f,j) for f,(m,_) in math.items() for j in ("L","R")}
    return results,foot


def native_docs(meta,native,kernel,foot):
    given={q["native_id"]:q for q in meta["cad_expected"]}
    found={q["id"]:q for q in meta["cad_native"]}
    assert set(given)==set(found) and len(found)==32
    rows=group(native,lambda r:r["CAD_assembly_version"])
    assert set(rows)==set(found)
    docs=[]
    with ZipFile(ZIP) as archive:
        members={Path(f).name:f for f in archive.namelist()}
        assert len([f for f in archive.namelist() if f.lower().endswith(".sldasm")])==32
        assert archive.testzip() is None
        for name,m in found.items():
            a=given[name]
            assert all(a[k]==m[k] for k in ("path_id","frame_id","grade_mm","side","concept"))
            p=Path(m["file"])
            assert p.parent==CAD and sha(p)==m["artifact_sha256"]
            assert hashlib.sha256(archive.read(members[p.name])).hexdigest()==m["artifact_sha256"]
            refs=[Path(q) for q in m["refs"]]
            assert refs and all(q.parent==CAD/"Parts" and q.is_file() for q in refs)
            assert all(q["frame_id"]==m["frame_id"] and q["side"]==m["side"] and q["concept"]==m["concept"] for q in rows[name])
            docs.append(dict(hardware_id="AA2",math_version=MODEL,CAD_version=ASSEMBLY,
                native_document=name,path_id=m["path_id"],frame_id=m["frame_id"],side=m["side"],
                concept=m["concept"],phase="foot" if m["frame_id"] in foot else "wheel",
                direct_native_rows=len(rows[name]),local_ref_count=len(refs),file=p.as_posix(),
                attachment_links_checked_in_metadata=True,native_artifact_sha256=m["artifact_sha256"],
                provided_native_axis_readback=bool(m["native_ankle_axes_readback"]),native_axis_spacing_mm=m.get("axis_spacing_mm")))
    hist=Counter((r["scope"],r["evidence"]) for r in kernel)
    volumes=[r for r in kernel if r["scope"]=="selected_exchange" and pair(r)==frozenset(BLOCK)]
    assert len(volumes)==342 and all(r["evidence"]=="positive_native_boolean" and float(r["volume_mm3"])>0 for r in volumes)
    bmax=max(volumes,key=lambda z:float(z["volume_mm3"]))
    lo=min(volumes,key=lambda z:float(z["volume_mm3"]))
    e0=group([r for r in native if r["frame_id"]=="C-L-balanced-2/L/000" and r["side"]=="L" and
              not r["CAD_assembly_version"].startswith("AA2_Installation")],lambda r:r["concept"])
    q0=[]
    for typ in ("light","direct","reduced"):
        items=e0[typ]
        q={"concept":typ}
        for label,parts in (("plate_pitch_case",("footplate","pitch_case")),("carrier_cpe",BLOCK),("roll_case_cpe",("roll_case","CPE"))):
            x=next(k for k in items if pair(k,True)==frozenset(parts))
            q[label]=dict(gap_mm=float(x["min_gap_mm"]),volume_mm3=float(x["intersection_mm3"]),native=x["CAD_assembly_version"])
        q0.append(q)
    return docs,dict(kernel=[dict(scope=sc,evidence=b,count=n) for (sc,b),n in hist.items()],
             total_native_boolean=sum(n for (sc,b),n in hist.items() if b!="positive_SAT_bound"),
             total_SAT=sum(n for (sc,b),n in hist.items() if b=="positive_SAT_bound"),
             carrier_all=len(volumes),carrier_max=bmax,carrier_min=lo,E0=q0,
             native_doc_counts=dict(Counter(r["phase"] for r in docs)),unique_native_frame_ids=len({r["frame_id"] for r in docs}),
             native_concepts=dict(Counter(r["concept"] for r in docs)),
             native_forbidden=dict(Counter("wheel" if "/wheel/" in r["frame_id"] else "foot" for r in native if
                 r["pose_result"]=="intersection" and r["interface_type"]=="independent_or_running_fit")))


def lowest(f,thick):
    R=vec(f["R_world_from_local"]);t=vec(f["origin_world_m"])*1000.
    q=np.array(list(product((-150.,30.),(-50.,50.),(-50.,-42.) if thick else (-50.,))))
    return float(min((q@R.T+t)[:,2]))


def wheel_report(hand,data,native):
    ground=[r for r in data["pose"] if r["case"]=="wheel_endpoint"]
    lookup={r["frame_id"]:r for r in hand["wheel"]}
    fixed={}
    q=[]
    for a in ground:
        side=a["side"]; f=lookup[a["frame_id"]]; g=f["grade_mm"];j=NORM.index(side)
        foot=a["actual"]["footplate"]
        one=lowest(foot,False); solid=lowest(foot,True)
        assert err(one,f["ref"]["plate_ground_gap_mm"][j])<1e-7 and err(solid,a["ground_z_mm"]["footplate"])<1e-7
        c=next(x for x in native if key(x)==key(a) and pair(x,True)==frozenset(("footplate","wheel")) and
               not x["CAD_assembly_version"].startswith("AA2_Installation"))
        assert max(abs(a["ground_z_mm"]["wheel"]),abs(a["ground_z_mm"]["aux_wheel"]))<1e-6
        q.append(dict(math_version=MODEL,CAD_version=ASSEMBLY,path_id=a["path_id"],frame_id=a["frame_id"],side=side,
                      grade_mm=g, relative_pitch_deg=(f["ref"]["stance_relative_pitch_change_deg"] or [0.,0.])[j],
                      math_sole_face_Z_mm=one,rigid_plate_min_Z_mm=solid,target_shortfall_mm=None if not g else max(g-solid,0.),
                      math_face_minus_solid_min_mm=one-solid,math_plate_wheel_proxy_mm=f["ref"]["plate_WA_proxy_mm"][j][0],
                      native_plate_wheel_gap_mm=float(c["min_gap_mm"]),
                      native_plate_wheel_overlap_mm3=float(c["intersection_mm3"]),
                      evidence="transformed eight-corner solid and original native fixed pose; not a sweep"))
    for z in ("L","R"):
        rows=[]
        for a in data["pose"]:
            if a["case"]!="fixed_leg_arbitrary_pitch_sample" or a["side"]!=z:
                continue
            Z=lowest(a["actual"]["footplate"],True)
            assert abs(Z-a["ground_z_mm"]["footplate"])<=1.e-7
            rows.append(dict(side=z,path_id=a["path_id"],frame_id=a["frame_id"],
                 rel_pitch_deg=float(a["frame_id"].split("/")[-1]),plate_Z_mm=Z,
                 wheel_Z_mm=a["ground_z_mm"]["wheel"],aux_Z_mm=a["ground_z_mm"]["aux_wheel"]))
        for station in q:
            if station["side"]==z and station["grade_mm"] in (0,39):
                rows.append(dict(side=z,path_id=station["path_id"],frame_id=station["frame_id"],
                   rel_pitch_deg=station["relative_pitch_deg"],plate_Z_mm=station["rigid_plate_min_Z_mm"],
                   wheel_Z_mm=0.,aux_Z_mm=0.))
        rows.sort(key=lambda a:a["rel_pitch_deg"])
        assert len(rows)==77
        negative=[a for a in rows if a["plate_Z_mm"]<0]
        fixed[z]=dict(points=rows,worst=min(rows,key=lambda r:r["plate_Z_mm"]),
                         penetrating=len(negative),first_negative=negative[0],last_negative=negative[-1])
    return q,fixed


def load_audit(foot,native):
    rows=load_csv(FORCE)
    assert len(rows)==1026 and len({(*key(r),r["axis"]) for r in rows})==1026
    q=[]
    for r in rows:
        f=foot[r["frame_id"]][0];i=NORM.index(r["side"]);j=AXIS[r["axis"]]
        a=f["interface"][i]; E=vec(a["point_E_world_m"])
        p=vec(a["hinge_axis_origin_world_m"][j]);u=vec(a["hinge_axis_world"][j])
        F=vec(a["foot_and_installation_on_upstream_E"]["F_world_N"])
        M=vec(a["foot_and_installation_on_upstream_E"]["M_E_world_Nm"])
        C=vec(f["actual"][r["side"]]["CPE"]["R_world_from_local"])
        R=vec(r["support_basis_world"])
        assert f["path_id"]==r["path_id"] and f["contact_mode"]==r["contact_mode"] and a["side"]==r["side"]
        axis_proj=R.T@u
        assert err(R.T@R,np.eye(3))<EPS and np.linalg.det(R)>1.-EPS
        assert err(axis_proj,[0,0,1])<EPS
        axisX=C[:,0]-u*(C[:,0]@u)
        if np.linalg.norm(axisX)<1.e-7:
            axisX=C[:,1]-u*(C[:,1]@u)
        # Check the source CPE X/Y projection under the same near-parallel fallback.
        else:
            alternative=C[:,1]-u*(C[:,1]@u)
            if np.linalg.norm(axisX)<.1 and np.linalg.norm(alternative)>EPS and err(axisX/np.linalg.norm(axisX),R[:,0])>EPS:
                axisX=alternative
        assert err(axisX/np.linalg.norm(axisX),R[:,0])<EPS
        force=R.T@F
        moment=R.T@(M+np.cross(E-p,F))
        distal=vec(a["actual_distal_resultant_at_each_hinge_N"][j])
        radial=float(np.linalg.norm(distal-u*(u@distal)))
        axial=float(u@distal)
        deviations=dict(E_m=err(vec(r["E_world_m"]),E),pivot_m=err(vec(r["pivot_world_m"]),p),
             axis_direction=err(vec(r["unit_axis_world"]),u),CPE_F_N=err(vec(r["F_CPE_N"]),C.T@F),
             CPE_M_E_Nm=err(vec(r["M_E_CPE_Nm"]),C.T@M),station_F_N=err(vec(r["F_station_N"]),force),
             station_M_Nm=err(vec(r["M_station_Nm"]),moment),negative_F_N=err(vec(r["opposing_F_station_N"]),-force),
             negative_M_Nm=err(vec(r["opposing_M_station_Nm"]),-moment),
             distal_radial_N=abs(float(r["distal_axis_radial_N"])-radial),
             distal_axial_N=abs(float(r["distal_axis_axial_signed_N"])-axial),
             overturning_Nm=abs(float(r["overturning_Nm"])-np.linalg.norm(moment[:2])),
             output_signed_Nm=abs(float(r["math_required_axis_Nm"])-a["actual_required_Roll_Pitch_Yaw_Nm"][j]))
        lhs,rhs=None,None
        if j in (0,1):
            span=float(r["candidate_span_mm"])/1000.
            assert abs(span-(.048,.064)[j])<EPS
            half=force[:2]/2.
            couple=(np.cross([0.,0.,1.],np.r_[moment[:2],0.])[:2])/span
            lhs=float(np.linalg.norm(half+couple));rhs=float(np.linalg.norm(half-couple))
            deviations.update(bearing_A_radial_N=abs(float(r["equivalent_bearing_A_radial_N"])-lhs),
                              bearing_B_radial_N=abs(float(r["equivalent_bearing_B_radial_N"])-rhs))
        else:
            assert r["candidate_span_mm"]=="" and r["equivalent_bearing_A_radial_N"]==""
        assert r["actual_bearing_reaction_N"]=="" and max(deviations.values())<EPS,(key(r),r["axis"],deviations)
        q.append(dict(path_id=f["path_id"],frame_id=f["frame_id"],support_side=f["support"],physical_side=r["side"],
              axis=r["axis"],point_E_world_m=E,pivot_world_m=p,unit_axis_world=u,
              force_upstream_station_N=force,force_downstream_station_N=-force,
              couple_upstream_station_Nm=moment,couple_downstream_station_Nm=-moment,
              distal_radial_N=radial,distal_axial_signed_N=axial,
              E_equivalent_overturning_Nm=float(np.linalg.norm(moment[:2])),
              math_required_axis_Nm=float(r["math_required_axis_Nm"]),
              bearing_equiv_A_N=lhs,bearing_equiv_B_N=rhs,actual_bearing_reaction="待结构承力定义及测量",errors=deviations))
    peaks={}
    for ax in AXIS:
        chunk=[r for r in q if r["axis"]==ax]
        keys=["distal_radial_N","distal_axial_signed_N","E_equivalent_overturning_Nm","math_required_axis_Nm"]
        if ax!="Yaw":
            keys+=["bearing_equiv_A_N","bearing_equiv_B_N"]
        peaks[ax]={k:max(chunk,key=lambda z:abs(z[k])) for k in keys}
    probe=[r for r in native if r["CAD_assembly_version"]=="AA2_Installation_C_L_balanced_2_L_000"]
    gaps=[q for q in probe if "carrier" in pair(q,True) and
           any("roll_bearing" in x.lower() for x in pair(q,True))]
    assert sorted(round(float(z["min_gap_mm"]),3) for z in gaps)==[1.,1.414]
    return q,peaks,gaps


def parts_audit(hand):
    original={q["part"]:q for q in hand["model"]["hardware"]["parts"]}
    raw=load_csv(PARTS)
    out=[]
    for item in raw:
        assert item["math_version"]==MODEL and item["CAD_version"]==ASSEMBLY
        q=original.get(item["original_part"])
        item["source_math_match"]="补充研究件或非独立质量条目"
        item["proxy_local_CG_delta_mm"]=None
        if q is not None:
            assert abs(float(item["original_mass_kg"])-q["kg"])<EPS
            assert item["original_rigid_host"]==q["host"] and err(json.loads(item["original_CG_mm"]),q["offset_mm"])<EPS
            item["source_math_match"]="冻结逐件质量、数学所属刚体和局部质心匹配"
            if item["CAD_proxy_CG_in_original_host_mm"]:
                local=vec(item["CAD_proxy_CG_in_original_host_mm"])
                if np.isfinite(local).all():
                    item["proxy_local_CG_delta_mm"]=local-q["offset_mm"]
                else:
                    item["source_math_match"]+="；实体局部坐标未定义"
        assert item["actual_manufactured_mass_kg"]=="" and item["physical_efficiency"]==""
        item["review_disposition"]="占位读数，实体值待回读，暂不回写动力与质量账"
        out.append(item)
    return out


def main():
    hand=rd(HAND);meta=rd(META);x=rd(POSE)
    assert hand["model"]["version"]==meta["model_version"]==MODEL and meta["CAD_version"]==ASSEMBLY
    assert hand["model"]["geometry"]==meta["geometry"] and hand["model"]["hardware"]==meta["hardware"]
    manifest=rd(ROOT/"结项文件_SHA256.json")
    assert all(sha(ROOT/k)==v for k,v in manifest.items())
    assert all(sha(Path(z["path"]))==z["sha256"] for z in meta["source_checks"])
    native=load_csv(NATIVE);kernel=load_csv(KERNEL)
    assert len(native)==418 and len(kernel)==10164
    pose,foot=poses(hand,x,meta,native,kernel)
    docs,coverage=native_docs(meta,native,kernel,foot)
    wh,sw=wheel_report(hand,x,native)
    audited,peaks,gaps=load_audit(foot,native)
    parts=parts_audit(hand)
    with SAT.open(encoding="utf-8-sig",newline="") as f:
        broad=Counter((r["coverage"],r["concept"],r["state"]) for r in csv.DictReader(f))
    broadrows=[dict(coverage=a,concept=b,evidence=c,count=d) for (a,b,c),d in broad.items()]
    output_csv("全量包络筛查覆盖统计.csv",broadrows)
    output_csv("同帧核对表.csv",pose)
    output_csv("32份原生定姿覆盖索引.csv",docs)
    output_csv("轮式定姿净空定义与欠量.csv",wh)
    output_csv("固定四轮Pitch扫掠全样点.csv",sw["L"]["points"]+sw["R"]["points"])
    output_csv("1026组同帧支承扳手与反力复核.csv",audited)
    output_csv("数学与实体逐件差异及证据.csv",parts)
    result=dict(model=MODEL,CAD=ASSEMBLY,total_math_foot_poses=len(foot),pose_leg_rows=len(pose),document_count=len(docs),
         coverage=coverage,stow=wh,sweep={k:{x:y for x,y in v.items() if x!="points"} for k,v in sw.items()},
         load_pairs=len(audited),load_peaks=peaks,Roll_open_interfaces=gaps,
         force_max_errors={k:max(q["errors"].get(k,0.) for q in audited) for k in {k for r in audited for k in r["errors"]}},
         full_part_rows=len(parts),provided_native_axis_files=sum(q["provided_native_axis_readback"] for q in docs),
         unique_saved_native_frame_and_leg=len({(q["frame_id"],q["side"]) for q in docs}),
         broadphase_total=sum(broad.values()),broadphase_detail=broadrows,
         math_source_hashes_ok=True,independent_source_pins=len(meta["source_checks"]),
         original_manifest_checks=len(manifest),
         source_sha256={str(p):sha(p) for p in (HAND,META,POSE,NATIVE,KERNEL,FORCE,PARTS,ZIP,SAT,ROOT/"结项文件_SHA256.json")})
    output_json("回读验收与指纹.json",result)
    print(json.dumps(dict(poses=len(foot),native=len(docs),coverage=coverage["native_doc_counts"],
                same_frame=len(pose),wrenches=len(audited),worst=sw["L"]["worst"],gaps=[v["min_gap_mm"] for v in gaps]),
                ensure_ascii=False))
    print("source files",len(manifest),len(meta["source_checks"]))


if __name__=="__main__":
    main()

