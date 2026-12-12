"""Independent archived-force and paired-mass audit. No optimizer calls."""
import json
from pathlib import Path
import re
from collections import defaultdict

import numpy as np
import mirror_064 as m

def swap_name(name):
    return {"L":"R","R":"L"}[name[0]]+name[1:] if re.match(r"^[LR][_.]",name) else name

def ledger(s):
    entries={p["part"]:(float(p["mass_kg"]),np.asarray(p["CoM_world_m"])) for p in s["st"]["mass_definition"]["parts"]}
    for h in s["hw"]["parts"]:
        for j,side in enumerate("LR"):
            entries[f"{side}_{h['part']}"]=(float(h["used_kg_per_side"]),np.asarray(h["world_CG_m"][j]))
    entries["remaining_chassis"]=(s["hw"]["remaining_after_kg"],entries["remaining_chassis"][1])
    assert abs(sum(row[0] for row in entries.values())-15)<1e-10
    first=sum(kg*x for kg,x in entries.values())
    assert m.dmax(first-15*s["hw"]["CoM_world_m"])<1e-9
    return entries

def compare(L,R,label):
    a=ledger(L);b=ledger(R)
    rows=[]
    assert len(a)==len(b)
    for name,(ma,pa) in a.items():
        key=swap_name(name)
        mb,pb=b[key]
        delta=pb-m.refl(pa)
        change=mb*pb-ma*m.refl(pa)
        assert abs(ma-mb)<1e-10
        rows.append(dict(pair=label,mother_mass_part=name,opposite_mass_part=key,mother_kg=ma,opposite_kg=mb,
            mother_CoM_m=pa,opposite_CoM_m=pb,opposite_minus_mirror_mm=1000*delta,first_moment_difference_kg_m=change))
    coeff=sum(np.array(r["first_moment_difference_kg_m"]) for r in rows)
    ref=R["hw"]["CoM_world_m"]-m.refl(L["hw"]["CoM_world_m"])
    assert m.dmax(coeff/15-ref)<1e-10
    return rows,float(max(m.dmax(r["opposite_minus_mirror_mm"]) for r in rows))

def direct_contact(data):
    R=[]
    for group,row in data.items():
        for typ in ("joint","independent"):
            for key,v in row[typ]["frames"].items():
                t=np.asarray(v["nodal_force_and_epigraph"][:-1]).reshape(-1,3)
                o=np.asarray(v["world_contact_points_m"])
                angles=np.asarray(v["active_relative_deg"])
                m0=np.asarray(v["physical_side_role_band"])
                z=np.asarray(t[:,2])
                assert min(z)>-1e-8
                n=(z>1e-7)
                # Absolute Coulomb support ratio, evaluated with original octagon planes.
                # No division on zero-normal cells.
                a=np.deg2rad(np.arange(8)*45.)
                ht=np.column_stack((np.cos(a),np.sin(a)))
                fr=float(max(0,np.max((t[n,:2]@ht.T) / (z[n,None]*.45*np.cos(np.pi/8)))))
                assert fr<=1+1e-7
                raw=float(v["witness"]["friction_facet_fraction"])
                F=t.sum(axis=0)
                z1=np.sum(t[m0[:,0]==0,2]); z2=np.sum(t[m0[:,0]==1,2])
                assert np.max(abs(F-[0,0,147.15]))<1e-5
                if z1 < 1e-7 or z2 < 1e-7:
                    n0=m0[:,0]==(0 if z1<1e-7 else 1)
                    assert (not any(n0)) or np.max(abs(t[n0]))<1e-7
                d=v["witness"]["checks"]
                assert d["force_global_error_N"]<1e-5 and d["moment_global_error_Nm"]<1e-6
                assert d["leg_map_error_Nm"]<1e-6
                assert np.max(abs(np.asarray(v["signed_missing_Nm"])))<=1e-7
                R.append(dict(group=group,proof=typ,frame_id=key,physical_L_R_normal_N=[z1,z2],
                       correct_friction_facet_fraction=fr,raw_legacy_utilization=raw,
                       contact_force_world_N=F,contact_moment_world_origin_Nm=np.cross(o,t).sum(axis=0),
                       roll_max_gap_Nm=v["max_error_Nm"],pressure_peak_kPa=v["witness"]["peak_pressure_kPa"],
                       CoP_edge_mm=v["witness"]["CoP_edge_mm"],finite_ankle_Pitch_max_Nm=m.dmax(np.asarray(v["witness"]["tau_physical_RPY_Nm"])[:,1]),
                       leg_margin_Nm=v["witness"]["leg_margin_Nm"],max_abs_active_deg=m.dmax(angles)))
    return R

def main():
    H,src,cfg,bd,spec,ss=m.load()
    data=m.read(m.OUT/"B_两组严格镜像独立接触与弹性证书.json")
    C=direct_contact(data)
    m.tab("E_两派生组原始接触与摩擦独立核验.csv",C)
    real,going=compare(ss[1],ss[2],"原始L母帧对原始R端点")
    allrows=real[:]; accepted={}
    for j,side in enumerate("LR"):
        g=side+"_mother"
        meta,derived=m.derive(ss[j+1],ss[2-j],src,cfg,bd,spec)
        rr,err=compare(ss[j+1],derived,g+"正确侧别配对")
        assert err<1e-6
        allrows.extend(rr)
        accepted[g]=err
    m.tab("E_逐件质量与质心反射核验.csv",allrows)
    m.save("E_独立回放与导出口径说明.json",dict(hardware_part_paired_errors_mm=accepted,
          raw_mass_metadata_readback="B 派生输入原 baseline_item_centroid_mirror_error_mm 使用名称 L_/R_ 替换，未覆盖 L.Mx/R.Mx；E 按实物侧和部件名正确配对，见逐件核验表。",
          raw_friction_metadata_readback="B 源指标对近零切向力可能打印 -1（旧公式把不等式剩余量与利用率混用）；独立 E 由世界接触力与内接八边形逐格重算。",
          corrected_friction_max=max(r["correct_friction_facet_fraction"] for r in C),
          roll_gap_max_Nm=max(r["roll_max_gap_Nm"] for r in C),
          stage_b_mathematics_unchanged=True))
    total=m.read(m.OUT/"专项验收与调用总账.json")
    calls=m.journals("求解调用账.jsonl")
    returns=m.journals("求解返回账.jsonl")
    pre=m.read(m.OUT/"执行登记与输入指纹.json")
    assert all(m.sha(Path(p))==v for p,v in pre["immutable_sources"].items())
    assert len(calls)==len(returns)==6 and [x["id"] for x in calls]==[x["id"] for x in returns]==list(range(1,7))
    assert all(x["status"]==0 for x in returns)
    assert all(x["input_sha256"]==m.sha(m.OUT/("B_"+x["group"]+"_派生输入.json")) for x in calls)
    assert total["cumulative"]==11702 and total["mirror_group_pass"]=={"L_mother":True,"R_mother":True}
    report=m.OUT/"Paraxis_O7P7水平A板左右064镜像差异归因与共用Roll弹性复核结项报告.md"
    if report.is_file():
        references=re.findall(r"\]\(([^)]+)\)",report.read_text(encoding="utf-8-sig"))
        assert all((m.OUT/x).is_file() for x in references),references
    out={v.relative_to(m.OUT).as_posix():m.sha(v) for v in sorted(m.OUT.rglob("*"))
         if v.is_file() and v.name!="专项交付_SHA256.json" and "__pycache__" not in v.parts}
    m.save("专项交付_SHA256.json",out)
    print("audit",accepted,len(allrows),len(C),len(out))

if __name__=="__main__":
    with m.n.free_roll_model():
        main()

