"""Build the A demand table from completed arithmetic and the frozen stack."""
from pathlib import Path
import csv
import json
import math

HERE = Path(__file__).resolve().parent

def read(name):
    with (HERE / name).open(encoding="utf-8-sig", newline="") as file:
        return list(csv.DictReader(file))

config = json.loads((HERE / "冻结试算配置.json").read_text(encoding="utf-8-sig"))
stack = config["stack"]
pinned = {"T04", "T05"}
out = []
for row in read("A_六截面刚度质量与弯压.csv"):
    n = float(row["P_N"]) * float(row["sf"])
    inner = float(row["d_mm"])
    i = float(row["I_mm4"])
    outer = float(row["D_mm"])
    moment = float(row["max_bending_ref_Nm"]) if row.get("max_bending_ref_Nm") else None
    sid = row["section"]
    first = dict(section=sid, rod=row["rod"], SF=row["sf"], source=row["source"],
                 test_context="A解析；材料许用未设", design_pressure_N=n)
    out.append(first | dict(mode="均匀截面轴压和初弯", required=f"{row['sigma_uniform_MPa']} MPa 平均净截面",
                            bounded_sensitivity=f"{row.get('compress_max_ref_MPa','')} MPa 弯压试算" if moment else "达到参考Euler限",
                            unknown_or_note=("T01/SF2 近理想屈曲限，二阶小挠度模型失用" if sid=="T01" and row["sf"]=="2" and row["rod"]=="1"
                                             else "单一参考EI下的近似值；管材实际压缩及组合许用未给")))
    out.append(first | dict(mode="管壁局部屈曲与压溃", required=f"P_local ≥ {n:.9f} N；D/t={outer/float(row['t_mm']):.4f}",
                            bounded_sensitivity=f"M_res 试算 {moment:.9f} N·m" if moment else "",
                            unknown_or_note="实际铺层A/B/D、端段削弱、制造缺陷与局部失稳证据缺失；不套各向同性圆筒"))
    if sid not in pinned:
        out.append(first | dict(mode="端部连接与销耳", required=f"轴向传力包络 {n:.9f} N",
                                unknown_or_note="未冻结该截面的接口，保留反求式；无几何或强度通过结论"))
        continue
    di = inner - 2*stack["bond_radial_gap_mm"]
    length = stack["bond_overlap_mm"]
    out.append(first | dict(mode="粘接拔脱/压入与层间剥离", required=f"{n/(math.pi*di*length):.9f} MPa 平均剪应力",
                            bounded_sensitivity=f"插入外径 {di:.2f} mm、有效长度 {length} mm、同载荷线Pe参考 {float(row['P_e_Nm']):.9f} N·m",
                            unknown_or_note="含剥离的端部应力分布、工艺、疲劳与铝/CFRP界面许用缺；不得以均值代替峰值"))
    root_d=stack["thread_nominal_mm"]-1.226869*stack["thread_pitch_mm"]
    out.append(first | dict(mode="螺纹净截面/脱扣", required=f"{n/(math.pi*root_d**2/4):.9f} MPa 轴向净截面",
                            bounded_sensitivity=f"根径代理 {root_d:.9f} mm，拟有效旋合 12 mm",
                            unknown_or_note="实物有效根径、应力集中、螺纹剪切和弯矩能力未证"))
    d=stack["pin_d_mm"]
    span=stack["stack_width_mm"]+stack["ear_thickness_mm"]
    t=stack["ear_thickness_mm"]
    hole_edge=(stack["ear_rim_d_mm"]-d)/2
    out.append(first | dict(mode="销轴剪弯与耳板承压/剪出", required=f"{n/(2*math.pi*d*d/4):.9f} MPa 平均双剪；{32*(n*span/4)/(math.pi*d**3):.9f} MPa 简支销弯",
                            bounded_sensitivity=f"{n/(2*d*t):.9f} MPa 两耳对称承压；{n/(4*hole_edge*t):.9f} MPa 两耳对称名义剪出",
                            unknown_or_note="A取全幅横向上包；B按同帧向量拆分，钢销、铝耳座工艺及力流缺证"))
    out.append(first | dict(mode="材料压溃/端面传力", required=f"{n/float(row['A_mm2']):.9f} MPa 满环接触端压下限",
                            unknown_or_note="若实际端面不传力则不在胶接剪应力之外叠加该需求；实际接触投影更小会增大需求"))
with (HERE / "A_局部屈曲及连接分项需求.csv").open("w", encoding="utf-8-sig", newline="") as file:
    fields=list(dict.fromkeys(k for item in out for k in item))
    w=csv.DictWriter(file,fieldnames=fields)
    w.writeheader()
    w.writerows(out)
print(len(out))

