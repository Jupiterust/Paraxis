"""Generate only algebraic and archived-evidence deliverables. No solver."""
import sys
sys.dont_write_bytecode = True

from joint_study import *
from scipy.spatial.transform import Rotation as R

def as_rows(name):
    return list(csv.DictReader(name.open(encoding="utf-8-sig",newline="")))

def point_segment(point,a,b):
    d=b-a
    t=np.clip(np.dot(point-a,d)/np.dot(d,d),0.,1.)
    return np.linalg.norm(a+t*d-point)

def segment_distance(a,b,c,d):
    u=b-a;v=d-c
    values=[point_segment(a,c,d),point_segment(b,c,d),point_segment(c,a,b),point_segment(d,a,b)]
    g=np.array([[u@u,-u@v],[-u@v,v@v]])
    if np.linalg.det(g)>1e-12:
        t=np.linalg.solve(g,[-u@(a-c),v@(a-c)])
        if np.all((0<=t)&(t<=1)):
            values.append(np.linalg.norm(a-c+t[0]*u-t[1]*v))
    return float(min(values))

def events(reps):
    rows=[]; ranges=[]
    for n,p in reps:
        xu,xl,u,l,zu,zl,k,f0,L0=p
        C=u*l+zu*zl
        D=u*zl-zu*l
        width=math.pi/6
        range_def=[-width,width,0.]
        expr=lambda q,j:math.hypot(xu-xl,math.sqrt(u*u+l*l+zu*zu+zl*zl-2*(C*math.cos(q)+j*D*math.sin(q))))
        constants=(xu-xl)**2+u*u+l*l+zu*zu+zl*zl
        amp=math.hypot(C,D)
        for idx,side in enumerate((1,-1)):
            phase=math.atan2(side*D,C)
            for m in range(-2,3):
                q=phase+m*math.pi
                if -width<=q<=width:
                    range_def.append(q)
                    rows.append(dict(type=n,spring_sign=side,q_rad=q,event="力臂过零",length_mm=expr(q,side)))
            arg=(constants-L0*L0)/(2*amp)
            if abs(arg)<1:
                for q0 in (phase-math.acos(arg),phase+math.acos(arg)):
                    for turn in range(-1,2):
                        q=q0+turn*2*math.pi
                        if not(-width<=q<=width):
                            continue
                        range_def.append(q)
                        dl=(C*math.sin(q)-side*D*math.cos(q))/L0
                        Q_other=-spring(q,p)["tension_N"][1-idx]*spring(q,p)["derivative_mm_rad"][1-idx]/1000.
                        Q_open=Q_other-f0*dl/1000.
                        rows.append(dict(type=n,spring_sign=side,q_rad=q,event="松弛折点",length_mm=L0,
                            Q_left_Nm=Q_other if dl>0 else Q_open,Q_right_Nm=Q_open if dl>0 else Q_other))
        vals=[spring(q,p) for q in range_def]
        zero=spring(0,p)
        end=spring(width,p)
        ranges.append(dict(type=n,zero_eye_dist_mm=zero["length_mm"][0],L0_mm=L0,T0_N=zero["tension_N"][0],
            min_distance_mm=min(min(v["length_mm"]) for v in vals),max_distance_mm=max(max(v["length_mm"]) for v in vals),
            max_extension_mm=max(max(v["extension_mm"]) for v in vals),max_tension_N=max(max(v["tension_N"]) for v in vals),
            K_material_0_Nm_rad=zero["material_K"],K_geometry_0_Nm_rad=zero["geometric_K"],
            K_spring_0_Nm_rad=zero["material_K"]+zero["geometric_K"],S_resultant_at_zero_N=np.linalg.norm(zero["S_force_N"]),
            q_plus_30_Q_Nm=end["Q_Nm"],q_plus_30_S_resultant_N=np.linalg.norm(end["S_force_N"]),
            ideal_centerline_lateral_separation_lower_mm=2*min(l,u*math.cos(width)-abs(zu)*math.sin(width))))
    write("G1_分支折点与死点.csv",rows)
    write("G1_解析行程与零角接口.csv",ranges)
    return ranges

def envelopes(reps):
    src=j(jm/"实体_路径变换同帧扳手和轮式定姿.json")
    source=src["model"]["geometry"]["source_record"]["params"]
    main_radius_mm, aux_radius_mm=source[5], source[8]
    cases=[src["paths"]["L"]["selected"][0]]
    cases.extend(next(f for f in src["paths"][g]["selected"] if f["global_sample"]==64) for g in "LR")
    cases.append(src["wheel"][0])
    rows=[]
    for case in cases:
        for leg in "LR":
            v=case["actual"][leg]; sole=v["footplate"]; car=v["Roll_Pitch_carrier"]
            RS=np.array(sole["R_world_from_local"]);RI=np.array(car["R_world_from_local"])
            RS_src=RS.T@RI
            physical_r=math.atan2(RS_src[2,1],RS_src[1,1])
            delta=np.max(np.abs(RS_src-R.from_rotvec([physical_r,0,0]).as_matrix()))
            pivot=1000*np.array(sole["origin_world_m"])+RS@np.array([0,0,14])
            carrier_axis=1000*np.array(car["origin_world_m"])+RI@np.array([0,0,14])
            closure=np.linalg.norm(pivot-carrier_axis)
            assert delta<1e-12 and closure<1e-8
            xyz={k:1000*np.array(vv) for k,vv in v["joints_world_m"].items()}
            for n,p in reps:
                xu,xl,u,l,zu,zl,*_=p
                for sign in (1,-1):
                    A=pivot+RI@np.array([xu,sign*u,zu])
                    B=pivot+RS@np.array([xl,sign*l,zl])
                    W=point_segment(xyz["W"],A,B)
                    auxiliary=point_segment(xyz["A"],A,B)
                    rows.append(dict(frame_id=case["frame_id"],foot=leg,type=n,spring_sign=sign,
                        physical_roll_deg=math.degrees(physical_r),host_transform_residual=delta,pivot_agreement_mm=closure,
                        upper_world_mm=A,lower_world_mm=B,CPE_centerline_mm=segment_distance(A,B,xyz["C"],xyz["E"]),
                        main_center_mm=W,main_radial_sphere_gap_mm=W-math.hypot(main_radius_mm,14.),
                        aux_center_mm=auxiliary,aux_radial_sphere_gap_mm=auxiliary-math.hypot(aux_radius_mm,20.),
                        scope="中心线与保守轮外接球。有限弹簧外径、钩眼和支座未纳入"))
    write("G1_归档定姿中心线空间筛查.csv",rows)
    return rows

def comparison(reps):
    data=[json.loads(s) for s in (O/"G2_初筛姿态.jsonl").read_text(encoding="utf8").splitlines()]
    archive={(r["frame"],r["physical_side"][-1]):r for r in as_rows(hist)}
    tally=j(O/"G2_初筛计数.json")
    out=[]
    for g in "LR":
        winner=tally["summaries"][g]["best"]["delta_world_rotvec_and_xyz"]
        for r in data:
            if r["group"]!=g or r["repeated_local"] or r["stop"] is not None:
                continue
            delta=r["delta_world_rotvec_and_xyz"]
            is_seed=max(abs(v) for v in delta)==0
            if not is_seed and delta!=winner:
                continue
            mirror=r["physical_support"]!=g
            suffix="/strict_reflect" if mirror else ""
            identity=f"C-{g}-balanced-2/{g}/064"+suffix if is_seed else f"TUlip/{g}_064_局部/{r['physical_support']}/dx5" 
            support_index=int(r["physical_support"]=="R")
            angle_gap=abs(r["q_rad"][support_index])-abs(r["q_rad"][1-support_index])
            # Also allow an intermediate tension above 120 N when only the
            # two endpoint angles are declared acceptance angles.
            endpoint_only_gap=max(0.,r["roll_one_sided_lower_gap_Nm"]-18.75*angle_gap**2)
            for idx,foot in enumerate("LR"):
                for n,p in reps:
                    v=spring(r["q_rad"][idx],p)
                    req=r["Q_required_Nm"][idx]
                    archive_row=archive.get((identity,foot))
                    if is_seed:
                        assert archive_row and abs(float(archive_row["Q_R_Nm"])-req)<1e-8
                        assert abs(float(archive_row["q_rad"])-r["q_rad"][idx])<1e-10
                    supported=foot==r["physical_support"]
                    out.append(dict(group=g,frame_id=identity,support=r["physical_support"],physical_foot=foot,type=n,
                        force_N=147.15 if supported else 0.,q_rad=r["q_rad"][idx],Q_required_Nm=req,Q_springs_Nm=v["Q_Nm"],
                        physical_TS_springs_Nm=-sig[idx]*v["Q_Nm"],signed_residual_Nm=v["Q_Nm"]-req,
                        pitch_Nm=r["pitch_Nm"][idx],leg_peak_Nm=max(abs(x) for x in r["leg_Nm"]),
                        eight_leg_axis_Nm=r["leg_Nm"],leg_margin_Nm=r["leg_margin_Nm"],active_margin_deg=r["active_margin_deg"],
                        theta_margin_deg=r["theta_margin_deg"],pressure_kPa=80. if is_seed and supported else None,
                        pressure_axis_necessary_bound_mm=r["pressure_extent_margin_mm"] if supported else None,
                        cop_edge_mm=r["cop_edge_mm"] if supported else None,sole_contact_gap_mm=r["sole_gap_mm"],
                        wheel_min_gap_mm=r["wheel_min_gap_mm"],
                        friction="归档 Fxy=0／μ=0.45" if is_seed and supported else
                            "净水平力为0；新姿态未独立分配格力" if supported else "零载",
                        roll_bound_with_unloaded_exact_Nm=r["roll_one_sided_lower_gap_Nm"],
                        endpoint_only_bound_with_unloaded_exact_Nm=endpoint_only_gap,
                        minimax_residual_lower_Nm=endpoint_only_gap/2,
                        delta_world_and_xyz=delta,body_pose_m_rad=r["body"]))
    write("G2_原姿态与最小缺口姿态同帧对照.csv",out)
    return out

def main():
    refs=pin()
    first=j(O/"G1_输入指纹与准入.json")
    assert refs==first["input"]
    reps=j(O/"G1_挂点与参数.json")["representatives"]
    ranges=events(reps)
    envel=envelopes(reps)
    rows=comparison(reps)
    journal=[json.loads(l) for l in book.read_text(encoding="utf8").splitlines()]
    spent=sum(r["budget_delta"] for r in journal)
    assert spent==8 and len(envel)==48 and len(rows)==48
    late=sorted([B/"第六轮_O7P7水平A板_主动Pitch被动Roll与轻量化AA2"/"B_自由Roll与共用弹性三帧筛查.json",
            gate/"01_450mm水平四轮孤立证据.csv",
            gate/"03_AA2原比较质量逐件账.csv",
            hist.parent/"C_主动Roll原厂资料与轴端条件.md",frozen/"frozen.py"])
    dump("专项总账与输入复核.json",dict(stage_counts={"关口一解析":0,"关口二初筛":spent,"关口二联合":0,"关口三独立":0},
        budget={"关口二初筛":32,"关口二联合":64,"关口三独立":24,"total":120},
        global_before=11931,global_after=11931+spent,global_limit=24000,formula_pose_checks=256,optimizer_root_LP_calls=0,
        historical_interval_certificates=1,vehicle_promotions=0,passive_recommendations=0,original_pins_match=True,
        initial_and_final_sha256=refs,additional_archival_reads_sha256={str(p):sha(p) for p in late},
        exact_event_geometry_count=len(envel),regression_comparison_rows=len(rows)))
    print([(r["type"],r["min_distance_mm"],r["max_distance_mm"],r["K_spring_0_Nm_rad"]) for r in ranges])
    for f in sorted({r["frame_id"] for r in envel}):
        s=[r for r in envel if r["frame_id"]==f]
        print(f, min(r["CPE_centerline_mm"] for r in s),min(r["main_radial_sphere_gap_mm"] for r in s),
              min(r["aux_radial_sphere_gap_mm"] for r in s))
if __name__=="__main__":main()

