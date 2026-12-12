"""Verify saved evidence and write the joint-review deliverables; no solver calls."""
from extend import *

def csv_file(n,rows):
    with (OUT/n).open("w",newline="",encoding="utf-8-sig") as f:
        cols=list(dict.fromkeys(k for row in rows for k in row))
        w=csv.DictWriter(f,fieldnames=cols)
        w.writeheader()
        for row in rows:
            w.writerow({k:json.dumps(v,ensure_ascii=False,default=val) if isinstance(v,(list,dict,np.ndarray)) else v for k,v in row.items()})

def pack(x,n=6):return "／".join(f"{v:.{n}f}" for v in x)

def review():
    a=get(OUT/"A_签批回归与路线冻结.json")
    book=get(OUT/"执行账与原件终检.json")
    outcomes=book["stops"]
    ledger=lines(OUT/"求解调用.jsonl");ret=lines(OUT/"求解返回.jsonl");ev=lines(OUT/"节点顺序.jsonl")
    assert a["selected"]==["R","X"] and len(a["refs"])==7 and a["task_SHA256"]==SEAL
    assert book["used"]=={"A":0,"B":0,"C":4,"D":4} and book["new_poses"]==4
    assert len(ledger)==len(ret)==8 and sum(v["event"]=="generate_one_fixed_pose" for v in ev)==4
    audit=[];rows=[];ports=[];axes=[];geom={};comparisons=[]
    for direction,db in a["directions"].items():
        head=dict(route=direction,selected=direction in outcomes,
          first_known_predicted_limit=db["predicted_edges"][0]["key"],predicted_X_per_G=db["X_per_g"],predicted_D_per_G=db["d_per_g"])
        if direction not in outcomes:
            comparisons.append(dict(**head,half_B_C_D="未入选",end_B_C_D="未入选",end_evidence="Q 同点解析"))
            continue
        selected_rows=[]
        for tag in ("Half","End"):
            nd=f"{direction}_{tag}"
            stage=[(j,e) for j,e in enumerate(ev) if e["key"]==nd]
            assert [e["event"] for j,e in stage]==["generate_one_fixed_pose","B_gate","C_gate","node_end"]
            if tag=="End":
                prior=next(i for i,e in enumerate(ev) if e["key"]==direction+"_Half" and e["event"]=="node_end" and e["passed_all"])
                assert prior<stage[0][0]
            gate=get(OUT/f"{nd}_关口.json")
            assert gate==outcomes[direction][tag] and gate["passed_all"]
            gg=get(OUT/f"{nd}_B几何.json"); cc=get(OUT/f"{nd}_C主配载.json"); dd=get(OUT/f"{nd}_D独立复核.json")
            geom[nd]=gg
            with np.load(OUT/f"{nd}_同点矩阵.npz") as mat:
                for pkg,w in (("C",cc),("D",dd)):
                    q=w["solver"]
                    x=np.load(OUT/q["vector"])["x"]; jj=q["number"]-1
                    assert ledger[jj]["key"]==ret[jj]["key"]==nd and q==ret[jj] and q["status"]==0
                    eq=mx(mat["A"]@x-mat["b"]); ub=max(0.,np.max(mat["U"]@x-mat["u"]))
                    bv=mat["bounds"];bound=max(0.,np.max(bv[:,0]-x),np.max(x-bv[:,1]))
                    tq=-(mat["axis_map"]@x[:-1]+mat["gravity"])
                    tors=mx(tq-w["signed_torque_Nm"])
                    assert eq<=1e-5 and max(ub,bound)<=1e-7 and tors<=1e-6 and min(w["retained_normal_lower_N"])>0
                    assert w["full_sole_grid"]["zero"] and w["each_WA_L_band_zero"] and w["pass_"]
                    audit.append(dict(node=nd,package=pkg,call=q["number"],method=q["backend"],raw_vector=q["vector"],
                                    max_equal=eq,max_ineq=ub,max_bounds=bound,torque_diff_Nm=tors,
                                    independent_torque_diff_Nm=w["whole_witness"]["independent_joint_error"]))
                    for i,axis in enumerate(AXES):
                        axes.append(dict(node=nd,package=pkg,axis=axis,angle_deg=w["axis_angles_deg"][i],
                                        torque_Nm=w["signed_torque_Nm"][i],margin_Nm=w["model_axis_margins_Nm"][i]))
                    ports.extend([dict(node=nd,package=pkg,**row) for row in w["ports"]])
            t=gg["from_Q"];pr=gg["from_previous"]
            assert min(t["D_bound_mm"][0],pr["D_bound_mm"][0],t["G_bound_mm"][0],pr["G_bound_mm"][0])>0
            item=dict(route=direction,node=nd,parent=gate["parent"],G_mm=t["G_mm"],D_mm=t["D_mm"],
                      G_bounds_mm=t["G_bound_mm"],D_bounds_mm=t["D_bound_mm"],X_cost_mm=t["body_X_cost_mm"],
                      X_per_g=t["X_per_g"],X_per_g_bounds=t["X_per_g_bound"],D_per_g=t["d_per_g"],
                      foot_XYZ_window_change_mm=t["foot_margin_change_mm"],foot_window_remaining_mm=gg["window"]["sole_min_margins_mm"],
                      body_abs_pos_window_margins_mm=gg["window"]["body_both_sign_mm"],body_abs_rot_window_margins_deg=gg["window"]["body_both_sign_deg"],
                      previous_G_mm=pr["G_mm"],previous_D_mm=pr["D_mm"],previous_X_cost_mm=pr["body_X_cost_mm"],
                      previous_G_bounds_mm=pr["G_bound_mm"],previous_D_bounds_mm=pr["D_bound_mm"],
                      previous_x_per_g=pr["X_per_g"],previous_x_per_g_bounds=pr["X_per_g_bound"],
                      previous_d_per_g=pr["d_per_g"],previous_foot_margin_change_mm=pr["foot_margin_change_mm"],
                      wheel_lower_N=np.minimum(cc["retained_normal_lower_N"],dd["retained_normal_lower_N"]),
                      leg_axis=dd["control_leg"],leg_margin_Nm=dd["min_leg_Nm"],curve_axis=dd["control_curve"],
                      curve_margin_Nm=dd["min_crank_Nm"],N16_bridge_CPE_proxy_mm=min(p["data"]["structure"]["residual_proxy_lower_mm"] for p in gg["space"]),
                      B_C_D="通过／通过／通过")
            selected_rows.append(item);rows.append(item)
        end=selected_rows[1]
        ft=np.array([r["foot_window_remaining_mm"] for r in selected_rows]);wh=np.array([r["wheel_lower_N"] for r in selected_rows])
        names=np.array([r["node"] for r in selected_rows])
        leg=min(selected_rows,key=lambda r:r["leg_margin_Nm"]); ankle=min(selected_rows,key=lambda r:r["curve_margin_Nm"])
        comparisons.append(dict(**head,half_B_C_D=selected_rows[0]["B_C_D"],end_B_C_D=end["B_C_D"],
                 end_G_mm=end["G_mm"],end_D_mm=end["D_mm"],end_G_bounds_mm=end["G_bounds_mm"],end_D_bounds_mm=end["D_bounds_mm"],
                 actual_X_per_G=end["X_per_g"],actual_X_per_G_bounds=end["X_per_g_bounds"],
                 checked_peak_positive_X_mm=max(0.,*[r["X_cost_mm"] for r in selected_rows]),peak_control_node=end["node"],
                 end_body_window_mm=end["body_abs_pos_window_margins_mm"],end_body_rotation_window_deg=end["body_abs_rot_window_margins_deg"],
                 end_feet_window_mm=end["foot_window_remaining_mm"],foot_XYZ_min_by_side_mm=ft.min(axis=0),
                 foot_control_node=names[ft.argmin(axis=0)],wheel_lower_N=wh.min(axis=0),wheel_control_node=names[wh.argmin(axis=0)],
                 leg_axis=leg["leg_axis"],leg_min_Nm=leg["leg_margin_Nm"],leg_control_node=leg["node"],
                 curve_axis=ankle["curve_axis"],curve_min_Nm=ankle["curve_margin_Nm"],curve_control_node=ankle["node"],
                 end_evidence="有限样点几何与三轮静力"))
    R,X=rows[1],rows[3]
    assert X["X_per_g_bounds"][1]<R["X_per_g_bounds"][0]
    assert abs(R["G_mm"]-X["G_mm"])<1e-10 and abs(R["D_mm"]-X["D_mm"])<1e-10
    for v in book["read_fingerprints"]:
        p=Path(v["path"]); assert p.stat().st_size==v["bytes"] and sha(p.read_bytes())==v["sha256"],p
    csv_file("逐节点窗口载荷与效率.csv",rows); csv_file("方向决策矩阵.csv",comparisons)
    csv_file("八组十二轴同帧.csv",axes); csv_file("八组接口六维扳手.csv",ports)
    out("原始向量和关口独立验收.json",dict(ledger=audit,order=ev))
    out("联合审核机读.json",dict(recommended=["X"],complete=["R","X"],scope="原窗局部延拓，跟踪左足负X边界",
        unresolved=["连续准静态承载","全段窗口与实体禁碰","首次足触地与载荷交接","整机正逆切换"],
        new=4,cumulative=book["cumulative"],certificate=1,promotion=0,H_mm=a["H_mm"],
        ratio_R=R["X_per_g_bounds"],ratio_X=X["X_per_g_bounds"],
        saved_body_X_mm=R["X_cost_mm"]-X["X_cost_mm"],calls=book["used"],boxes=0))
    write_report(a,book,rows,geom,R,X)
    manifest={p.name:dict(bytes=p.stat().st_size,sha256=sha(p.read_bytes())) for p in sorted(OUT.iterdir())
              if p.is_file() and p.name!="交付_SHA256.json"}
    out("交付_SHA256.json",manifest)
    print("Reviewed",len(manifest),"outputs",len(book["read_fingerprints"]),"frozen inputs")

def write_report(a,book,rows,geom,R,X):
    dirs="\n".join(f"| {k} | {pack(q['v'])} | {q['a']:.6f} | {q['b']:.6f} | {q['X_per_g']:.6f} | {q['predicted_edges'][0]['key']} | {'入选' if k in a['selected'] else '同点对照'} |"
                   for k,q in a["directions"].items())
    pairs="\n".join(f"| {r['node']} | {r['G_mm']:.9f} | {r['D_mm']:.9f} | {r['X_cost_mm']:.6f} | {r['X_per_g']:.6f} | {pack(r['X_per_g_bounds'],9)} | {r['B_C_D']} |" for r in rows)
    borders="\n".join(f"| {x['node']} | {x['body_abs_pos_window_margins_mm'][0][0]:.6f} | {x['foot_window_remaining_mm'][0][0]:.6f} | {x['foot_window_remaining_mm'][1][0]:.6f} | {pack(x['wheel_lower_N'])} | {x['leg_axis']} {x['leg_margin_Nm']:.6f} | {x['curve_axis']} {x['curve_margin_Nm']:.6f} |"
                       for x in rows)
    segs="\n".join(f"| {r['parent']} → {r['node']} | {r['previous_G_mm']:.9f} | {r['previous_G_bounds_mm'][0]:.9f} | {r['previous_D_mm']:.9f} | {r['previous_D_bounds_mm'][0]:.9f} |"
                    for r in rows)
    out_text=f"""# Paraxis O7P7–N16 三轮支撑原窗内局部延拓与方向效率 · 三方审核

**R、X 四个规定节点均通过端点几何、主配载和独立复核。建议仅将 X 提交下一次原窗内局部研究。** 在本次同等降足试点上，X 将每毫米降足的机身前移由 **{R["X_per_g"]:.6f}** 降至 **{X["X_per_g"]:.6f} mm/mm**，两个保守区间可区分。X 终点左足负 X 方向留边仅 **{X["foot_window_remaining_mm"][0][0]:.6f} mm**。连续准静态和实体可执行性仍待证。

## A · 签批回归及共用目标

签批原稿 14,811 字节，SHA-256 为 {SEAL}。七处引用及执行实际读取和传递依赖共 **{len(book["read_fingerprints"])} 项**，完成字节数和指纹核验。归档 Q 固定参考 s=17/1024，左足净空 **{a["Q_g_mm"]:.9f} mm**，相对纵向偏差 **{a["Q_d_mm"]:.9f} mm**，机身 +X 留边 **{a["Q_X_margin_mm"]:.6f} mm**。两份归档原向量与同点矩阵对齐，三轮正载和十二轴容量按原名义模型复核。

| 方向 | X身、Z身、β左，每单位进度 | 降足率 mm | 收差率 mm | 预测 X／降足 mm/mm | 预计首个有据上限 | 状态 |
|---|---|---:|---:|---:|---|---|
{dirs}

Q 同点解析微分验证共同 X 列为 (0,0,1)，以轮地约束及各腿闭式雅可比回代，保留原 24 列速度、曲柄率和各胎带相位率。P 将 R 的收差率减半，并将两足 X 偏差均值的变化限制为零。P 的预测机身窗口消耗小于 R、大于 X，按既定排程保留同点对照。载荷与实体包络沿方向的裕量只按规定节点评价。

共同标称降足量 **H={a["H_mm"]:.12f} mm**，等于 X 左足负 X 有据线性限制的保守可降足量 **{a["predicted_limiting_selected"]["H_limit_mm"]:.12f} mm** 的一半。R、X 降足导数相同，两条路线的半程和终点进度分别为 **{a["targets_t"]["R"]["Half"]:.12f}／{a["targets_t"]["R"]["End"]:.12f}**，全从 Q 计算。线性边界的次序用于选步，四个节点均未实际达到窗口边缘。

[执行前冻结的路线与输入指纹](A_签批回归与路线冻结.json)

## B · 实际改善、代价及相位

下表以 Q 为共同基准。X 与 R 的独立输入只在共同平移 X 的比例上有差别。在冻结平面模型中，这一差别改变足与轮的世界 X 位置，足高及两足纵向差保持一致。两条路线终点左足净空均为 **{geom["X_End"]["g"]:.9f} mm**，相对偏差均为 **{geom["X_End"]["d"]:.9f} mm**。

| 节点 | 累计降足 mm | 累计收差 mm | 机身前移 mm | 实际 X／降足 mm/mm | X／降足保守区间 | B／C／D |
|---|---:|---:|---:|---:|---|---|
{pairs}

| 相邻段 | 降足 mm | 降足下界 mm | 收差 mm | 收差下界 mm |
|---|---:|---:|---:|---:|
{segs}

净空以 8 mm A 板完整材料下表面计算。两个端值用 50 位有向标量传播，覆盖同支闭式运算和冻结输入误差。效率以分子和正分母的四个商取保守上下界。R、X 已查最大机身前移分别为 **{R["X_cost_mm"]:.6f}／{X["X_cost_mm"]:.6f} mm**，均在终点。

同一 Q 独立输入和两圆符号根给出割线。受检段内两圆及 N16 各自的判别式有正下界。双主轮轮心高度保持原值，右 CPE 方向固定，右辅轮在理想平面保持接触。各轮位移与其有向轴、宿主转角以及各胎带共用转子相位相容，最大逐带无滑关系残量为 **{max(max(x["material_error_max_m"] for x in g["roll"]) for g in geom.values()):.3e} m**。WA-L 维持正隙并沿用自由相位。所有窗口、十二轴静力及禁碰代理按采样节点查验。横桥／CPE 的 **−0.343750 mm** 保守包络未分离在四点均保留，实际止挡、热容量和三维承力待证。

[逐节点窗口、相邻段与效率](逐节点窗口载荷与效率.csv) · [R 终点几何和相位](R_End_B几何.json) · [X 终点几何和相位](X_End_B几何.json)

## C／D · 同帧载荷与关口

各路线均先验本路线半程的 B、C（HiGHS IPM）、D（HiGHS DS），随后才生成终点。每点两次同姿配载均通过。两脚各 720 格及 WA-L 各胎带三向力均为零。三保留轮使用冻结自由轮零切向边界。有质量长杆两端反力、浮基平衡及四接口世界系扳手均随原解保留。

| 节点 | 机身 +X 余 mm | 左足 X 余 mm | 右足 X 余 mm | WM-L／WM-R／WA-R 正载下界 N | 臀八轴最紧与余量 N·m | N16 最紧与余量 N·m |
|---|---:|---:|---:|---|---|---|
{borders}

Q 起点的腿轴最小余量 6.341741 N·m，四个新增节点的腿轴最小值在半程。N16 四曲柄最紧余量在两个终点，约 9.985836 N·m。X 与 R 相比在同等降足下节省机身前移约 **{R["X_cost_mm"]-X["X_cost_mm"]:.6f} mm**。X 的终点左足 X 余量降至 **{X["foot_window_remaining_mm"][0][0]:.6f} mm**，右足 X 余量增加。建议后续原窗内沿 X 研究时将左足负 X 作为单独关口。R 保留基准，P 仍缺有限步见证。

[路线决策矩阵](方向决策矩阵.csv) · [十二轴](八组十二轴同帧.csv) · [接口六维扳手](八组接口六维扳手.csv) · [原向量和关口独立核验](原始向量和关口独立验收.json)

## 调用与停点

A／B／C／D 新增求解 **0／0／4／4 次**。B 使用闭式复原，新增物理姿态 **4 个**，严格区间盒 **0 次**。累计 **{book["cumulative"]:,}／24,000 次**，原冻结模型完整区间证书 **1 项**，整机 **0 晋级**。三方审核前停在这四个节点。全段准静态、左足共触、同姿零至正载及整机正逆切换仍待验证。

[调用与返回汇总](执行账与原件终检.json) · [复现说明](复现说明.md)
"""
    (OUT/"三方审核报告.md").write_text(out_text,encoding="utf8")
    (OUT/"复现说明.md").write_text("""# 复现说明

使用原项目 Python 3.12、NumPy、SciPy 和 mpmath。在本目录以 UTF-8 启动 Python 并用 -B 禁止缓存写入，历史导入需要同时指定 -X pycache_prefix 指向本目录未使用的缓存位置。

execute.py 重查 A 的输入和方向。load_node.py 是已签批的顺序执行入口，已完成节点按永久日志和原矩阵回读。publish.py 读取工作目录及已验上游文件，检查调用顺序、原始向量、矩阵残差及交付指纹。该入口新增求解与新增姿态均为零。

B 的标量范围使用固定端点或原物理关系的解析界。C、D 的模型采用冻结三轮自由轴、有质量长杆、零足载以及十二轴名义容量。
""",encoding="utf8")

if __name__=="__main__":
    review()

