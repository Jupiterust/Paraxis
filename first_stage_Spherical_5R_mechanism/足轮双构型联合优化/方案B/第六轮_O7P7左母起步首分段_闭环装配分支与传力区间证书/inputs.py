from pathlib import Path
import json
import sys
import numpy as np

OUT=Path(__file__).resolve().parent
BASE=OUT.parent
HIST=BASE/"第六轮_O7P7水平A板_起步与触地零载典型区间连续配载验证"
sys.path.insert(0,str(HIST))
import frozen as f
import curve as q
import diagnose as prevdiag
import verify_and_evaluate as ev

old=f.old
TASKS=BASE/"第六轮_任务书待联合审核"
NAME="Paraxis_O7P7左母起步首分段闭环装配分支与传力区间证书"
TASK=TASKS/(NAME+"_正式执行任务书_v1.0_待三方签批.md")
SIGN=TASKS/(NAME+"_v1.0_三方签批记录.md")
TASK_HASH="ef0cfe028542914a782bddf3a8b04b39fe8d034d16817d862be2e196071f0ef9"
SIGN_HASH="6c586b6c6310197243a26aba4f3b07866bab5dbe7f5b3f223e786ec85254a4f4"
LEDGER="逐次区间评估.jsonl"
CAP={1:160,2:64,3:32}
START=11927
ROOT=b=(old.n.d.m)
geo=ROOT.geo
lat=geo.lat
ank=ROOT.ankle


def save(name,value):
    (OUT/name).write_text(json.dumps(old.norm(value),ensure_ascii=False,indent=2)+"\n",encoding="utf-8")


def rows(name):
    path=OUT/name
    return [json.loads(x) for x in path.read_text(encoding="utf-8").splitlines()] if path.is_file() else []


def write(name,v):
    with (OUT/name).open("a",encoding="utf-8") as fp:
        fp.write(json.dumps(old.norm(v),ensure_ascii=False)+"\n")


def digest(path):
    return f.sha(path)


def init():
    assert digest(TASK)==TASK_HASH and digest(SIGN)==SIGN_HASH
    assert TASK_HASH.upper() in SIGN.read_text(encoding="utf-8-sig")
    assert f.read(HIST/"专项双账与验收.json")["cumulative"]==START
    pins={str(p):digest(p) for p in (TASK,SIGN,Path(__file__),HIST/"专项交付_SHA256.json")}
    for name,expected in f.read(HIST/"专项交付_SHA256.json").items():
        path=HIST/name
        assert digest(path)==expected,name
        pins[str(path)]=expected
    for path,expected in f.read(HIST/"A_签批与冻结指纹.json")["inputs"].items():
        assert digest(path)==expected,path
        pins[path]=expected
    for mod in (old.n.d,ROOT,ROOT.m,geo,lat,ank,lat.k,geo.support,ank.old):
        pins[str(mod.__file__)]=digest(mod.__file__)
    save("冻结输入指纹.json",dict(SHA256=pins,starting_count=START,solver_cap=0,interval_budget=CAP))
    return f.source.C.study_from_source()


def collect(verify_manifest=True):
    study=init() if verify_manifest else f.source.C.study_from_source()
    cfg=study.bd
    des,sc,feet,laws,neutral=cfg
    base=geo.BASE
    raw=[]
    with np.load(HIST/"BC_连续纠偏系数及端点原始格力.npz",allow_pickle=False) as ar:
        c=ev.get_coeff(ar,0,"L")
        grid=ar["000_L_material_id"]
        cap=ar["000_L_capacity_N"]
        assert c[0][:2].tolist()==[0.,.5] and grid[975]==975
        n=float(c[1][0,975,2])
        assert n.hex()=="-0x1.6d0023ed77c59p-43" and cap[975]==2.
        for t in (0.,.125,.25,.375,.5):
            s=f.system(study,0,"L",t)
            r,fs=prevdiag.sample(study,0,"L",t,c)
            a=s["st"]
            body=a["body"]
            raw.append(dict(t=t,body_m_rad=body,angles_rad=a["angles"],twists_rad=a["st"]["gg"]["pose"][0,5:],
                            dg_from_world_m=a["st"]["gg"]["feet"][0],O_world_m=a["st"]["hip"],
                            original_E_world_m=a["E"],leg_normal_world=a["st"]["gg"]["norm"][0],
                            original_q_rad=a["st"]["q"],closure_mm=a["closure_m"]*1000,
                            fixture_foot_world_m=a["stance"],ankle_frame_R=a["orientation"],
                            active_deg=a["motor_deg"],wheel_gap_mm=a["wheel_gaps"]*1000,
                            accepted_numeric=r["point_numerically_passes"],sole_side_Fz_N=np.asarray(r["per_foot_force_N"])[:,2],
                            exact_fixture_grid_force=bool(np.array_equal(fs,c[1][int(t==.5)])) if t in (0.,.5) else None,
                            fz975_N=fs[975,2]))
        def by_bits(x):
            return {"N":float(x),"hex":float(x).hex(),"ratio_integer":list(float(x).as_integer_ratio())}
        save("端点格975精确反证及历史回放.json",dict(case="000_L",segment_index=0,physical_side="R",global_cell=975,
             local_cell=255,coordinate_index=2,direction="world +Z normal", cell_capacity_N=by_bits(cap[975]),
             zero_endpoint=by_bits(n),midpoint=by_bits(c[1][1,975,2]),strict_nonnegative_endpoint=False,
             continuous_same_endpoint_has_open_relative_neighborhood_negative=True,
             proof="exact binary rational <0. If continuous choose epsilon abs(f(0))/2, then f(t)<f(0)/2<0 near zero.",
             archive_numeric_unchanged=all(r["accepted_numeric"] for r in raw),historical_replay=raw))
        out=dict(design_name=des.name, design_row=np.asarray(des.row),design_lengths_m=des.lengths,
                 p_forward_branch=des.branch,base_name=base.name,base_row=np.asarray(base.row),base_lengths_m=base.lengths,
                 base_forward_branch=base.branch,frozen_fivebar_planar_signs=lat.k.constants(des.row[:10])[2:],
                 rest_generation_pose=np.asarray(ank.old.poses()[0]),rest_track_m=ank.SC.track,rest_foot_track_m=ank.SC.foot_track,
                 rest_height_m=ank.SC.height,standard_reference_body=study.raw[0]["pose"],next_reference_body=study.raw[1]["pose"],
                 theta_ref_deg=[90.,90.],active_reference_deg=ROOT.planar.BASE_ANGLES,
                 frozen_track_m=sc.track,frozen_feet_world_m=feet,frozen_stance=old.n.d.STANCE,
                 offset_m=ank.OPTIONS[4].offset_m,baseline_rest_matrix_archived=ank.REST,
                 axes_ranges_rad=dict(twist=[-.75,.75],roll=[-np.pi/6,np.pi/6],yaw_locked=0.),
                 source_leg_fivebar_min_h2_m2=1e-9,source_spherical_epsilon=1e-8,
                 historical_samples=raw,runtime_float_encoding="JSON decimal values round-trip original binary64; hex recorded for endpoint forces")
        save("冻结几何常数与已归档点值.json",out)
        print(des.name,des.lengths,des.branch)
        for e in raw:
            print(e["t"],"roll yaw",e["angles_rad"][:,[0,2]],"twists",e["twists_rad"],"normal",e["leg_normal_world"],"closure",e["closure_mm"])
        return out


if __name__=="__main__":
    with old.n.free_roll_model():
        collect()
