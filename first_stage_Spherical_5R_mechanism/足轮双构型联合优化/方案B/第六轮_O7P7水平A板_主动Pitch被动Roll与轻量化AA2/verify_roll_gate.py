"""Read-only independent replay of archived Roll support and fixed wrench certificates."""
import csv
import json
import hashlib
import re
from pathlib import Path
import numpy as np

OUT=Path(__file__).resolve().parent

def get(n):
    return json.loads((OUT/n).read_text(encoding="utf-8-sig"))

def raw(n):
    return [json.loads(v) for v in (OUT/n).read_text(encoding="utf-8").splitlines()]

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def save(n,value):
    (OUT/n).write_text(json.dumps(value,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")

def verify():
    book=get("专项验收与调用总账.json")
    assert [v["id"] for v in raw("求解调用账.jsonl")]==[v["id"] for v in raw("求解返回账.jsonl")]==list(range(1,46))
    inp=get("执行登记与输入指纹.json")
    assert all(sha(Path(p))==v for p,v in inp["sources"].items())
    B=get("B_三帧完整边界与扳手.json")
    records=[]
    max_error=0.
    for frame,rr in B.items():
        tag=frame.replace("/","_")
        with np.load(OUT/f"A_{tag}_逐格.npz") as a,np.load(OUT/f"B_{tag}_支持向量.npz") as b:
            for r in rr:
                t=a["roll_a"]+a["roll_T"]@b[r["NPZ_key"]]
                max_error=max(max_error,float(np.max(abs(t-np.asarray(r["witness"]["tau_shared_Nm"])[[0,2]]))))
                assert abs(t@r["direction"]-r["outer_bound_Nm"])<1e-7
                if frame.endswith("/000"):
                    assert abs(t[0]-t[1])<1e-7
        points=np.array([v["witness"]["tau_shared_Nm"] for v in rr])[:,[0,2]]
        records.append(dict(frame_id=frame,proved_affine_dimension=int(np.linalg.matrix_rank(points-points.mean(axis=0),tol=1e-8)),
                            min_mirror_L_R_Nm=points.min(axis=0).tolist(),max_mirror_L_R_Nm=points.max(axis=0).tolist()))
    fixed=get("B_双侧064固定扳手与各自参数.json")["frames"]
    f=np.concatenate([r["tau_Nm"] for r in fixed])
    q=np.concatenate([r["q_rad"] for r in fixed])
    # Signs of the active absolute-torque errors at L/064−L, L/064−R, R/064−R.
    M=np.column_stack([np.ones(4),-q,[1.,-1.,-1.,-1.]])
    M[:,2]*=-1
    a=np.linalg.solve(M[[0,1,3]],f[[0,1,3]])
    resid=a[0]-a[1]*q-f
    assert max(abs(resid))<=a[2]+1e-10 and a[1]>0
    assert abs(book["minimum_max_gap_Nm"]-a[2])<1.e-10
    d=get("E_独立复配与解析下界.json")["forced_lower_and_dual"]
    w=np.asarray(d["dual_multipliers"])
    D=np.column_stack([np.ones(4),-q])
    D=np.column_stack([np.r_[D,-D],-np.ones(8)])
    assert abs(w@np.r_[f,-f]-a[2])<1e-10 and max(abs(w@D-[0,0,1.]))<1e-9 and w.max()<=0.
    eps=a[2]
    # At each one-foot frame all horizontal force and world moment are fixed.
    # Convert observed roll gap to changes in a single moment lever or angular input.
    scale=dict(gap_over_roll_tol=eps/inp["eq_gap_tolerance_Nm"],gap_over_archive_moment_tol=eps/inp["archive_moment_tolerance_Nm"],
        representative_equivalent_roll_angle_change_deg=float(np.rad2deg(eps/a[1])),
        diameter_agnostic_equivalent_lever_change_mm=1000*eps/147.15,
        max_1e_minus_6_deg_roundoff_torque_Nm=float(a[1]*np.deg2rad(1.e-6)))
    save("E_验收支撑回放与工程尺度.json",dict(archive_support_max_error_Nm=max_error,frames=records,
             shared_direct=[float(v) for v in a],signed_roll_residual_Nm=resid.tolist(),uncertainty_scales=scale,
             interpretation="数学停止按签批冻结输入和原数值容差；角度等效和力臂等效用于识别实际公差敏感性，非实机误差预算"))
    r=OUT/"Paraxis_O7P7水平A板主动Pitch被动Roll与轻量化AA2对照结项报告.md"
    if r.exists():
        links=re.findall(r"\]\(([^)]+)\)",r.read_text(encoding="utf-8-sig"))
        assert all((OUT/f).is_file() for f in links),[f for f in links if not (OUT/f).exists()]
    manifest={p.relative_to(OUT).as_posix():sha(p) for p in sorted(OUT.rglob("*"))
               if p.is_file() and p.name!="专项交付_SHA256.json" and "__pycache__" not in p.parts}
    save("专项交付_SHA256.json",manifest)
    assert all(sha(OUT/p)==v for p,v in manifest.items())
    print(len(manifest),records,scale)

if __name__=="__main__":
    verify()

