"""Signed scope and read-only reconstruction of all 26 point witnesses."""
from pathlib import Path
import csv
import hashlib
import json
import sys
from collections import Counter
from contextlib import ExitStack

import numpy as np

OUT = Path(__file__).resolve().parent
ROOT = OUT.parent
FULL = ROOT/"第六轮_O7P7水平A板_全段解析分载与双侧卸载接续"
PRIOR = ROOT/"第六轮_O7P7水平A板_双足法向分载反求"
sys.path.insert(0,str(FULL))
import continuation as source

old=source.old
read=old.read
TASKS=ROOT/"第六轮_任务书待联合审核"
STEM="Paraxis_O7P7水平A板起步与触地零载两个典型区间连续配载验证"
TASK=TASKS/(STEM+"_正式执行任务书_v1.0_待三方签批.md")
SIGN=TASKS/(STEM+"_v1.0_三方签批记录.md")
SEAL="3e3c25260ba0a3794286fd20a2c7578bbce59d35581da522657a550d953a359f"
SIGN_SEAL="83fc91eaa8e515bb02c2dafad05c5713c2300d09815bab7ec793df544303a275"
START=11903
LIMITS={"A":0,"B":16,"C":16,"D":16}
CASES=[(i,s) for i in (0,63) for s in "LR"]
W=147.15
EPS=1e-7


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def save(name,value):
    (OUT/name).write_text(json.dumps(old.norm(value),ensure_ascii=False,indent=2)+"\n",encoding="utf-8")


def table(name,value):
    source.A.table(name,value) if source.A.OUT==OUT else writer(name,value)


def writer(name,value):
    rows=old.norm(value)
    with (OUT/name).open("w",encoding="utf-8-sig",newline="") as fp:
        cols=list(dict.fromkeys(k for r in rows for k in r))
        csv_out=csv.DictWriter(fp,fieldnames=cols)
        csv_out.writeheader()
        for r in rows:
            csv_out.writerow({k:json.dumps(v,ensure_ascii=False) if isinstance(v,(list,dict)) else v for k,v in r.items()})


def signed():
    assert sha(TASK)==SEAL and sha(SIGN)==SIGN_SEAL
    assert SEAL.upper() in SIGN.read_text(encoding="utf-8-sig")
    assert read(FULL/"专项验收与总账.json")["cumulative"]==START
    pins={str(p):sha(p) for p in (TASK,SIGN,Path(__file__),FULL/"三方联合结项归档记录.md")}
    for folder in (FULL,PRIOR):
        manifest=folder/"专项交付_SHA256.json"
        pins[str(manifest)]=sha(manifest)
        for name,value in read(manifest).items():
            path=folder/name
            assert sha(path)==value,name
            pins[str(path)]=value
    for name,value in read(FULL/"A_冻结输入与版本指纹.json")["files"].items():
        assert sha(name)==value,name
        pins[name]=value
    save("A_签批与冻结指纹.json",dict(task=SEAL,sign=SIGN_SEAL,inputs=pins,budgets=LIMITS,
         previous_calls=START,W_N=W,eps_Nm=EPS,b_Nm=old.BP,k_Nm_per_rad=old.KP,
         running_versions=dict(python=sys.version,numpy=np.__version__,scipy=old.scipy.__version__)))
    return source.C.study_from_source()


def archived_rows():
    q=read(FULL/"A_既有配载见证只读回放.json")
    a={r["pressure_vector_key"]:r for r in q}
    c={r["case"]["pressure_vector_key"]:r["case"] for r in read(FULL/"C_063弱载足最大CoP与独立证书.json") if r["tag"]=="CI"}
    d=[r for r in read(FULL/"D_区间采样逐点证据.json") if r["interval_start"]==63]
    return a|c,d


def case_id(i,side):
    return f"{i:03d}_{side}"


def system(study,i,side,t):
    if t in (0.,1.):
        return study.frame(i+int(t),side)
    index={"frame_id":study.ex[i]["frame_id"]+("/strict_reflect" if side=="R" else "")}
    _,s=source.interpolate_system(study,i,t,side,index)
    if side=="R":
        _,l=source.interpolate_system(study,i,t,"L",{"frame_id":study.ex[i]["frame_id"]})
        errs=old.m.verify_mapping(l,s)
        assert max(errs["geometry_max_mm"],errs["CoM_max_mm"])<1e-6
        assert max(errs["rigid_max_reflect_error"],errs["axes_world_error"])<1e-8
    return s


def split(study,s):
    q=study.analytic(s)
    D=float(s["st"]["base"][0,0,1]-s["st"]["base"][1,0,1])
    assert abs(D)>.00001
    c=q["gravity_Roll_difference_Nm"]+W*(s["st"]["base"][1,0,1]-q["actual_total_CoM_y_m"])
    delta=q["elastic_mirror_L_minus_R_Nm"]
    left=(delta-c)/D
    return np.array([left,W-left]), dict(D_m=D,c_Nm=c,delta_tau_Nm=delta,
        column_identity_error=q["identity_max_coeff_error"], CoM_world_m=s["hw"]["CoM_world_m"])


def raw(data,key):
    return [data[key+s] for s in ("_force_world_N","_grid_global_0based","_points_world_m")]


def playback(study,i,side,t,key,pkg,stored,data):
    s=system(study,i,side,t)
    f,ids,points=raw(data,key)
    pts=np.array([p[3] for p in s["mat"]["points"]])
    assert np.array_equal(ids,s["ids"])
    assert np.max(abs(pts-points))<1e-8
    totals=np.array([f[ids//720==j].sum(axis=0) for j in range(2)])
    m=s["mat"]
    checked=study.stats(dict(s, mat=dict(m,b=np.r_[m["b"][:-1],totals[0,2]]),desired=totals[:,2]),
                        np.r_[f.ravel(),max(abs(np.asarray(stored["leg_net_Nm"])))])
    assert checked["Roll_max_error_Nm"]<=EPS and checked["leg_margin_Nm"]>=-EPS
    field_diffs={field:float(np.max(abs(np.asarray(checked[field])-np.asarray(stored[field]))))
        for field in ("leg_net_Nm","Pitch_Nm","yaw_reaction_CPE_Nm","E_force_on_CPE_N","E_moment_on_CPE_Nm")}
    assert max(field_diffs.values())<1e-8
    vals,identity=split(study,s)
    assert max(abs(vals-totals[:,2]))<1e-8
    j=int(side=="L")
    if i==63 and t==1.:
        assert max(abs(f[ids//720==j].ravel()))<1e-8
        assert checked["CoP_edges_mm"][j] is None
    else:
        assert min(totals[:,2])>0.
    return dict(i=i,side=side,t=t,key=key,package=pkg,actual_unloading_N=totals[j,2],
        archive_difference_F_N=totals-np.asarray(stored["checked_world_force_N"]),
        split_residual_N=totals[:,2]-vals,max_grid_coordinate_delta_m=np.max(abs(pts-points)),
        archive_absolute_wrench_differences=field_diffs,identity=identity,
        exact_normal_LR_N=vals,shaft_max_Nm=max(abs(np.asarray(checked["leg_net_Nm"]))),
        roll_residual_Nm=checked["Roll_max_error_Nm"],force_residual_N=checked["force_residual_N"],
        moment_residual_Nm=checked["moment_residual_Nm"],geometry_gap_mm=1000*np.min(s["st"]["wheel_gaps"]),
        closure_mm=checked["closure_mm"],max_ankle_pitch_Nm=max(abs(np.asarray(checked["Pitch_Nm"]))))


def archive(study):
    a,d=archived_rows()
    result=[]
    with ExitStack() as es:
        sets={code:es.enter_context(np.load(p,allow_pickle=False)) for code,p in
              dict(prior=PRIOR/"逐材料格坐标有效面积及三向力.npz",
                   C=FULL/"C_063重配原始格力.npz",D=FULL/"D_区间采样原始格力.npz").items()}
        assert np.array_equal(raw(sets["prior"],"000_L_A_replay")[0],raw(sets["prior"],"000_R_A_replay")[0])
        for i,side in CASES:
            e0=f"{i:03d}_{side}_"+("A_replay" if i==0 else "CI")
            e1=f"{i+1:03d}_{side}_"+("IPM" if i==0 else "A_replay")
            for t,key,h in [(0.,e0,"prior" if i==0 else "C"),(1.,e1,"prior")]:
                result.append(playback(study,i,side,t,key,h,a[key],sets[h]))
            for v in d:
                if i!=63 or v["side"]!=side:
                    continue
                q=v["acceptance"]
                assert v["shared_node_witness_keys"]==[e0,e1]
                result.append(playback(study,i,side,v["t"],q["pressure_vector_key"],"D",q,sets["D"]))
    assert len(result)==26
    for i,s in CASES:
        h=sorted([v for v in result if (v["i"],v["side"])==(i,s)], key=lambda v:v["t"])
        assert np.all(np.diff([v["actual_unloading_N"] for v in h])<0.)
    save("A_端点与既有内点只读回放.json",result)
    writer("A_回放与端点分载.csv",result)
    print("A: 26 witness replays, 0 optimizations",flush=True)


if __name__=="__main__":
    with old.n.free_roll_model():
        archive(signed())
