"""Read-only postprocessing of the one saved endpoint and two LP returns."""
import csv
from step_b import *

def csv_out(name,content):
    with (OUT/name).open("w",encoding="utf-8-sig",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=content[0].keys())
        writer.writeheader();writer.writerows(content)

def review():
    r,a,old,start,k,loads,appendix=preflight()
    b=read("B_唯一新端点几何与误差.json")
    c=read("C_端点载荷与复核.json")
    ledger=read("执行账及输入终检.json")
    assert b["key"]==c["key"]==a["key"] and b["pass_"] and c["pass_"]
    paths=b["stations"]
    a["start"]=start
    p=numerator_ctor(old,a,k)
    tags=[]
    for j_end,t in enumerate([0.,a["lambda_target"]]):
        for i,side in enumerate("LR"):
            mm="WA" if i==0 else "主辅"
            cert=terms(i,t,a,k,p,"iv")
            E=cert["points"]["E"]
            A=cert["points"]["A"]
            Wp=cert["points"]["W"]
            arm=max(np.linalg.norm(el) for el in b["profile"][side])+2e-12
            static_origin=paths[j_end][i]["E"]
            fguard=iv.mpf([-2e-12,2e-12])*iv.mpf(1+arm)
            rr=vec(a["sole_reference"])[i]
            window=[outward(y-(iv.mpf(float(x))+iv.mpf([-2e-12,2e-12]))) for y,x in zip(
                (E[0]+fguard,iv.mpf(static_origin[1])+fguard,E[1]+fguard),rr)]
            he=outward(E[1]-.05+fguard)
            radial=iv.mpf([-2e-12,2e-12])
            gs=outward(A[1]-(iv.mpf(float(start["wheel"][1+2*i]["radius"]))+radial))
            hs=outward(Wp[1]-(iv.mpf(float(start["wheel"][2*i]["radius"]))+radial))
            assert max(abs(x) for x in hs)<1e-7
            assert max(abs(x) for v in window for x in v)<.020
            if i==0:assert gs[0]>0
            else:assert max(abs(x) for x in gs)<1e-7
            body=(vec(a["body_start"])+t*np.r_[a["v0"][:2],np.zeros(3),a["v0"][2]])
            dxyz=(body-vec(a["pose_reference"]))[[0,1,5]]
            roterr=np.abs((rotation_of(body)*rotation_of(a["pose_reference"]).inv()).as_rotvec())
            # At both endpoints, uncertainty here is limited to frozen input and
            # coordinate arithmetic (common exact mathematical reference).
            db=2e-12*(2+abs(t))+1e-15
            assert max(abs(dxyz))+db<.02 and max(roterr)+8e-12<math.radians(3)
            tags.append(dict(endpoint=j_end,side=side,pose_key=a["anchors"][0] if j_end==0 else KEY,
                foot_geometry_bound_XYZ_m=window,lower_face_height_m=he,main_wheel_floor_m=hs,
                aux_wheel_each_collinear_band_floor_m=gs,body_translation_margin_lower_m=.020-abs(dxyz)-db,
                body_rotation_margin_lower_rad=np.deg2rad(3.)-roterr-8e-12,
                foot_contact_mode="positive physical gap with zero tractions",
                left_aux_mode="每带均为正隙" if i==0 else "每带接地"))
    save("B_保守端点窗口与接触界.json",tags)
    calllog=(OUT/"C_调用.jsonl").read_text(encoding="utf8").splitlines()
    retlog=(OUT/"C_返回.jsonl").read_text(encoding="utf8").splitlines()
    assert len(calllog)==len(retlog)==ledger["C_calls"]==2 and ledger["cumulative"]==12367
    assert [json.loads(a)["method"] for a in calllog]==["highs-ipm","highs-ds"]
    with np.load(OUT/"C_同点力学矩阵.npz") as data:
        checks=[]
        for raw,w in zip(retlog,c["results"]):
            rr=json.loads(raw)
            with np.load(OUT/rr["raw_vector"]) as s:
                x=s["x"]
            lhs_eq=mx(data["A"]@x-data["b"])
            lhs_ub=float(np.max(data["U"]@x-data["u"],initial=0.))
            assert lhs_eq<1e-5 and lhs_ub<1e-7
            actual=-(data["axis_map"]@x[:-1]+data["gravity"])
            d=mx(actual-vec(w["signed_tau_Nm"]))
            assert d<1e-6
            checks.append(dict(call=w["call"],method=rr["method"],matrix_balance_residual=lhs_eq,
                               one_sided_violation=lhs_ub,torque_readback_max_error_Nm=d))
    save("C_原求解向量逐项验算.json",checks)
    src=ledger["inputs"]
    for rec in src:
        assert sha(Path(rec["path"]).read_bytes())==rec["actual"],rec["path"]
    report(b,c,ledger,tags,checks)
    book={p.name:dict(bytes=p.stat().st_size,sha256=sha(p.read_bytes())) for p in sorted(OUT.iterdir())
          if p.is_file() and p.name!="交付_SHA256.json"}
    save("交付_SHA256.json",book)
    print("review",len(book),len(src),checks)

def report(b,c,led,window,checks):
    raw=b["raw_improvement"]
    rr=b["roundtrip"]
    L=c["results"][0]
    formats=lambda xs,d=6:"／".join(f"{x:.{d}f}" for x in xs)
    phase=[
        f"| {d['key']} | {d['hub_displacement_m'][0]*1e3:+.6f} | {d['from_rad']:+.9f} | {d['to_rad']:+.9f} | {d['delta_phase_rad']:+.9f} |"
        for d in b["phase"]]
    eps=[]
    for i,one in enumerate(b["uncertainty"]["per_end"]):
        eps.append(f"| {i} | {one['eps_g_mm']:.3e} | {formats(one['eps_X_mm'],11)} | {one['eps_d_mm']:.3e} |")
    contract=[
        dict(item="唯一新端点几何及联合改善",status="通过（冻结模型及原空间代理等级）",
             evidence=f"G下={raw['G_bound_mm'][0]:.9f} mm, D下={raw['D_bound_mm'][0]:.9f} mm"),
        dict(item="新端点三轮准静态承载",status="通过（仅同一端点）",
             evidence="HiGHS IPM/DS 独立通过，三轮下界为正，全部12轴容量内"),
        dict(item="起末点运动接续",status="原平面同支和理想轮地相位接续成立；完整步内验收未决",
             evidence="同支闭式、三轮滚动/侧滑关系；禁碰、全部窗口及力矩仍为端点检查")]
    csv_out("三栏结论.csv",contract)
    btable=[dict(index=0,body="归档",g_mm=raw["g0_mm"],d_mm=raw["d0_mm"],G_mm="",D_mm=""),
            dict(index=1,body="唯一目标",g_mm=raw["g1_mm"],d_mm=raw["d1_mm"],G_mm=raw["G_mm"],D_mm=raw["D_mm"])]
    csv_out("B_单步几何指标.csv",btable)
    report_text=f"""# Paraxis O7P7–N16 第 6 行单步联合改善 · 三方审核

**唯一目标通过端点几何和三轮准静态承载验收。** 左足实降 **{raw["G_mm"]:.9f} mm**，双足相对纵向偏差实减 **{raw["D_mm"]:.9f} mm**。起末点之间已建立原平面装配分支及理想滚动接续。完整步内静力及机械可执行性待证。

| 验收 | 结论 |
|---|---|
| 新端点几何及改善 | 两项实际改善的保守下界均为正，符合原窗口与轮地接触条件，保留原实体代理证据等级。 |
| 新端点三轮静力 | 两个后端分别通过。三保留轮扣误差后均为正载，两足全格及 WA-L 每带三向力为零。 |
| 起末点接续 | 同支闭式与滚动、侧向约束关系已复核。全载荷、全窗口及禁碰只做端点验收，未签发连续准静态证书。 |

## A · 唯一输入与归档

签批原稿为 **14,100 字节**，SHA-256 **{SEAL}**。本次核对直读及历史传递依赖 **{led["verified_sources"]} 项**。第 6 行沿用 B3_释放后探针4 及 D3_三轮最小已查足隙独立复配，两个原始向量的指纹及同姿态一致。采用冻结 C1 参考 **s=17/1024**、**λ*=0.02194964615472573**，机身平移命令 ΔX/Y/Z 为 **{formats(b["actual"]["physical_nominal_mm"],9)} mm**，机身姿态不变。左 CPE 世界 +Y 转动 **{b["actual"]["cpe_command_rotvec"][0][1]:.12f} rad**，右 CPE 方向不变。轮相位基准沿各自物理轴回读，已离地的 WA-L 相位保持未指定。

解析复原采用原平面两圆的已存符号根。N16 使用冻结有向轴及闭式同支反解。A 完成时锁定误差源、两项严格下界、每个接触对象各自的容差。B 用唯一输入闭式复原，新增数值求根 **0 次**。

[签批及唯一输入](A_签批指纹与唯一目标.json)

## B · 端点几何、保守改善与接续

| 指标 | 起点 mm | 新端点 mm | 实际改善 mm | 保守区间 mm |
|---|---:|---:|---:|---:|
| 左足净空 g | {raw["g0_mm"]:.9f} | {raw["g1_mm"]:.9f} | {raw["G_mm"]:.9f} | {raw["G_bound_mm"][0]:.9f}～{raw["G_bound_mm"][1]:.9f} |
| 两足相对纵向偏差 d | {raw["d0_mm"]:.9f} | {raw["d1_mm"]:.9f} | {raw["D_mm"]:.9f} | {raw["D_bound_mm"][0]:.9f}～{raw["D_bound_mm"][1]:.9f} |

以两端原平面与 A 板材料下表面 8 个有效顶点做高度计算，完整材料面的最低值由平面刚体几何覆盖。冻结输入和刚体角度设 2×10⁻¹² m、2×10⁻¹² rad 计算保护量，足板水平角误差按最大力臂传播。在两个固定端点分别以 50 位有向标量运算包住有符号闭式根。两圆判别式均远离零，误差传播无需用最终残差替代位置界。取最小高度和绝对差的 1-Lipschitz 界，再加相减保护 10⁻¹⁰ mm。此处区间覆盖冻结名义模型的数值误差。

| 端点 | 材料高度界 mm | 左／右 X 界 mm | d 界 mm |
|---|---:|---:|---:|
{chr(10).join(eps)}

原窗下，机身 +X 余 **{rr["endpoint_absolute_window_values"]["body_margin_world_mm"][0]:.6f} mm**。左右足 X 余 **{formats([d[0] for d in rr["endpoint_absolute_window_values"]["sole_margin_world_mm"]])} mm**。左辅轮最低带间隙 **{rr["WA_L_each_tread_positive_min_m"]*1e3:.6f} mm**，右足净空 **{b["foot_gaps_m"][1]*1e3:.6f} mm**。WA-L 各带保守正隙以及三轮落在原触地容差内已逐项核对。八腿轴最小角窗余量 **{min(rr["endpoint_absolute_window_values"]["leg_axis_margin_deg"]):.6f}°**。横桥／CPE 仍保留 **−0.343750 mm** 的保守净距下界，当前包络未分离。N16 真实止挡与实体承载待证。

**方向一致性。** 机身位移回读误差 **{rr["independent_mapping_pos_max_error_m"]:.3e} m**，两侧 CPE 转角命令回读误差 **{b["actual"]["cpe_command_error_rad"]:.3e} rad**。对实际两圆闭式在 q₀ 直接微分，24 列无量纲最大差为 **{b["tangent"]["scaled_max_difference"]:.3e}**，归一切向残差 **{b["tangent"]["scaled_equation_residual"]:.3e}**。同一支路的两端割线按原轴、展开角与 λ 乘切向逐项比较。一阶预测 G／D 分别是 **{formats(raw["first_order_predicted_mm"],9)} mm**，端点实际改善与预测的有符号差为 **{formats(raw["actual_AB_delta_from_tangent_mm"],9)} mm**。原两圆符号根在全段有正余量，N16 闭式分支判别式也保持正，端点差由同一独立输入函数下的闭式端点增量重构。无需新增中间姿态。

**滚动与侧滑。** 整段双主轮轮心高固定，右 CPE 方向固定，右辅轮保持接地。三轮同轴平面关系给出材料带的共同相位，胎带几何接触点及侧移按世界原轴回代。归档全带平面模型下，该段最大滚动／侧滑材料关系残量 **{rr["rolling_residual_m"]:.3e} m**。WA-L 持续飞离，未分配转子相位。

| 轮 | 世界 ΔX mm | 起相位 rad | 末相位 rad | Δ相位 rad |
|---|---:|---:|---:|---:|
{chr(10).join(phase)}

[唯一端点与三层方向回代](B_唯一新端点几何与误差.json) · [各端点保守窗口与接触界](B_保守端点窗口与接触界.json)

## C · 同帧静力和独立复核

同一端点三保留轮 WM-L／WM-R／WA-R 法向力 **{formats(np.array(L["physical_force_N"])[list(KEEP),2])} N**，扣除轮载误差后的下界 **{formats(L["lower_N"])} N**。逐带切向力为零，原 q 下两足各 720 格、WA-L 各带三向力为零，CoP 不适用于离地脚。主配载为 HiGHS IPM，独立复核为 HiGHS DS。两份落在同一组力分配结果上。八腿轴控制轴 **{L["controls"]["leg"]}** 余量 **{L["controls"]["leg_reserve_Nm"]:.6f} N·m**，四曲柄控制轴 **{L["controls"]["ankle"]}** 余量 **{L["controls"]["ankle_reserve_Nm"]:.6f} N·m**。最大浮基力与矩平衡残差 **{L["witness"]["metrics"]["checks"]["float_force"]:.3e} N／{L["witness"]["metrics"]["checks"]["float_moment"]:.3e} N·m**，同一力向量的独立轴矩差 **{L["witness"]["independent_joint_error"]:.3e} N·m**。按原虚功作用端输出有质量长杆两端反力与 O₁/O₂/F/E 六维世界系扳手。

主配载首次返回成功后，结果适配器缺少用于输出的轮隙字段，导致后处理停止。已补字段并按原矩阵逐项校验相同，直接回读已保存的原始向量。主配载只调用一次。此前几何适配调试也仅回读原键或同一签批目标，未改变 λ、物理姿态、模型窗口或配载输入。

[逐轮力和分体回读](C_端点载荷与复核.json) · [十二轴同帧](C_十二轴同帧.csv) · [世界系接口扳手](C_世界系接口扳手.csv) · [原始求解向量逐项验算](C_原求解向量逐项验算.json)

## 停点

A／B／C 实际求解 **0／0／2 次**，新增物理姿态 **1 个**，严格区间盒 **0 次**。累计 **12,367／24,000 次**。原冻结模型完整区间证书 **1 项**，整机 **0 晋级**。左足尚有 **11.315159 mm** 净空。首足共触、零到正载交接、完整正逆足轮切换依旧待证。后续是否研究局部延拓、机身 +X 活动窗及实体空间，提交三方另审。

[三栏结论](三栏结论.csv) · [实际调用账及原件终检](执行账及输入终检.json)
"""
    (OUT/"三方审核报告.md").write_text(report_text,encoding="utf8")
    (OUT/"复现说明.md").write_text("""# 复现入口

在当前 Python 3.12 依赖环境，以 UTF-8 启动并禁止缓存写入。先执行 step_a.py 核对签批与输入。运行 run_step.py 时读取同目录永久保留的 C 调用与返回清单，已完成的原矩阵及向量将严格对照后直接回读；新启动的 C 求解会在调用前写日志。审核人员做只读复算时直接运行 review.py，仅读取上游和本工作目录已保存的几何、矩阵和原解，不调用求解器，也不生成任何新姿态。报告和 CSV 在独立目录内输出。本次没有改动任何历史原件。

固定端点的标量区间运算只用于舍入与输入传播。两圆全段支路绑定采用显式公式的 Lipschitz 范围；正隙与纯滚动依据水平平面特征，静力和实体结论维持逐端点口径。
""",encoding="utf8")

if __name__=="__main__":
    review()

