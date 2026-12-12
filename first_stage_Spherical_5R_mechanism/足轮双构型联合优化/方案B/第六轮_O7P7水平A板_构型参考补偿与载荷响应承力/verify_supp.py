"""Check the two gate failures by algebra and verify artifact integrity."""
import csv, json, re, math, hashlib
from pathlib import Path
p=Path(__file__).resolve().parent

def rd(name):
    return json.loads((p/name).read_text(encoding="utf-8-sig"))

def cr(name):
    with (p/name).open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))

def dump(name,x):
    (p/name).write_text(json.dumps(x,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")

def cj(r,k):
    return json.loads(r[k])

def main():
    calls=[json.loads(v) for v in (p/"求解调用账.jsonl").read_text(encoding="utf-8").splitlines()]
    ret=[json.loads(v) for v in (p/"求解返回账.jsonl").read_text(encoding="utf-8").splitlines()]
    book=rd("专项验收与调用总账.json")
    assert [v["id"] for v in calls]==[v["id"] for v in ret]==list(range(1,8))
    assert [v["status"] for v in ret].count(2)==3
    assert book["per_pack"]==dict(A=0,B=5,C=0,D=0,E=2) and book["cumulative"]==11651
    assert all(hashlib.sha256(Path(k).read_bytes()).hexdigest()==v for k,v in rd("执行前登记与输入指纹.json")["inputs"].items())
    d=rd("B_两层质量构型补偿见证.json")
    data=cr("A_两路线同帧机械输入与基线.csv")
    assert len(data)==12
    c=cr("C_真实支承触发与承力缺口.csv")
    assert len(c)==12
    all_inter=[]
    for r,s in zip(data,c):
        assert (r["frame_id"],r["physical_leg"])==(s["frame_id"],s["physical_leg"])
        assert abs(float(r["foot_ground_Fz_N"])-float(s["ground_Fz_N"]))<1.e-8
        assert abs(float(s["signed_force_into_series_guided_pad_N"]) -
                   (float(s["ground_Fz_N"])-.2241*9.81))<1e-8
        assert cj(s,"compression_domain_fixed_mm")==[0.,0.] and float(s["locked_Pitch_contact_force_N"])==0
        if not r["frame_id"].endswith("/064") or float(r["foot_ground_Fz_N"])<100:
            continue
        bj=cj(r,"baseline_leg_torques_Nm");z=cj(r,"sum_Q_Nm_per_N")
        axes=[sorted([(v-11.16)/t,(v+11.16)/t]) for v,t in zip(bj,z)]
        min_force,max_force=max(a[0] for a in axes), min(a[1] for a in axes)
        assert min_force<max_force
        arm=cj(r,"RP_eff_arm_mm")
        req=cj(r,"required_physical_RPY_Nm")
        assert arm[1]<0 and req[1]<0
        max_neg_pitch=max_force*arm[1]/1000
        error=max_neg_pitch-req[1]
        all_inter.append(dict(frame_id=r["frame_id"],leg=r["physical_leg"],four_individual_tension_domains_N=axes,
            combined_tension_interval_N=[min_force,max_force],required_Pitch_Nm=req[1],
            limit_axis_one_based=1+next(i for i,a in enumerate(axes) if a[1]==max_force),
            available_most_negative_Pitch_Nm=max_neg_pitch,forced_Pitch_shortfall_Nm=error))
    best=max(r["forced_Pitch_shortfall_Nm"] for r in all_inter)
    assert abs(best-d["frozen_minimax"]["min_max_demand_gap_Nm"])<1.e-8
    dump("E_腿轴限制造成的解析支链力界.json",all_inter)
    route_status=[
       dict(route_id="B",concept="OC随动单条导向双向弹性支链",static_three_frames="精确复配不可行",
         mass_change_evidence="四接口各+10g压力测试；精确仍不可行",layer_1_gap_Nm=best,
         layer_2_gap_Nm=d["sensitivity_minimax"]["min_max_demand_gap_Nm"],
         mechanical_installation="OC轴线和原安装垫可定位，实际锚座、扫掠与容量待证",promotion="未晋选",
         blocker="单支链双轴力矩比与八腿轴上限"),
       dict(route_id="C",concept="A板法向导向浮动支承、正间隙触发并联Pitch承力挡止",static_three_frames="正行程与冻结接口不相容",
         mass_change_evidence="零行程为几何条件，与质量层无关；未建立真实增替件",
         layer_1_gap_Nm=None,layer_2_gap_Nm=None,
         mechanical_installation="固定基座有留档，候选行程、锁止与刚度暂无实体见证",promotion="未晋选",
         blocker="δ必须为0，正间隙使挡止力为0；余矩无来源"),
    ]
    with (p/"两路线筛查及晋选矩阵.csv").open("w",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(route_status[0]));w.writeheader();w.writerows(route_status)
    report=p/"Paraxis_O7P7水平A板足踝构型参考补偿与载荷响应承力结项报告.md"
    if report.exists():
        links=re.findall(r"\]\(([^)]+)\)",report.read_text(encoding="utf-8-sig"))
        assert all((p/l).is_file() for l in links),[l for l in links if not (p/l).is_file()]
    files={v.relative_to(p).as_posix():hashlib.sha256(v.read_bytes()).hexdigest()
            for v in sorted(p.rglob("*")) if v.is_file() and v.name!="专项交付_SHA256.json" and "__pycache__" not in v.parts}
    dump("专项交付_SHA256.json",files)
    assert all(hashlib.sha256((p/k).read_bytes()).hexdigest()==v for k,v in files.items())
    print("checked",len(files),all_inter)

if __name__=="__main__":
    main()

