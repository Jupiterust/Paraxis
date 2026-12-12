# CPE 指定安装区 · G0 只读核对与优先记录键

配套研究提案 v1.0。供三方讨论和正式任务书编制，未签发 G0 放行。以下数据来自原有 E0 和归档工况，无新增传动评估。提案原件不作改动。

## 左母 E0 的坐标校验

原生记录为 C-L-balanced-2/L/000，物理左足，reduced 副本。CPE 零件原点与 C 点组件原点重合，世界坐标约 (−256.723, −125.000, 518.079) mm；零件局部正 z 的世界方向约 (+0.480882, 0, −0.876785)，由 C 指向 E。提案纵坐标 s 的零点在 E，正向指向 C。因此对同一中心线点有 s≈533.858−z零件（mm）。原生零件横向正 x 沿世界 −Y，也须核对物理侧和两输出的外向号。旧 cross_geometry.py 的 stock_cylinders 使用 E 基准并沿 E→C 放置棒料局部 z；同一棒料直接代入这两个映射会产生不同位置。旧 CPE 空间数据保留历史标签。传动学结果按其独立输入核对。

绿笔迹 s≈299.6～315.7 mm，在这个原生零件坐标下对应 z≈218.2～234.3 mm。旧 B05 轴线的纵向投影 s≈364.418 mm，对应 z≈169.440 mm。绿标范围来自截图估读。它可以帮助在原件上选面，两端、周向禁区、安装脚覆盖及有关限位仍待确认。

G0 记录应锁定原生装配及零件版本、组件变换、棒料起点／方向／半径、C／E／W 三点及双平行杆左右侧对应。登记分叉处单杆面和相邻活动件。核实夹持面后，取能容纳整个安装脚接触斑的纵向中心范围；在连续可用区取低、中、高三站。如可用集合不连续，分段登记后再选点。若为统一口径需要重评 G08 或旧 B05 的空间指标，先在执行稿明确专用额度；未配置额度时仅引用历史值。

## 每套新几何的 16 个优先工况

下表 local_eval、source_call 都是历史索引。新研究须另发计算编号，同时保留源版本、方向、物理侧、载荷键和归档来源行。两条旧版悬足只作对照。轮式索引中的长路径按原字符串保留。

|历史 local_eval|source_call|方向|物理侧|帧|版本|载荷键|
|---|---|---|---|---|---|---|
|G2-explicit_B-0065|B-explicit-385|L|L|C-L-balanced-2/L/064|归档起步节点_v1.0|064_L_A_replay|
|G2-explicit_B-0066|B-explicit-386|L|R|C-L-balanced-2/L/064|归档起步节点_v1.0|064_L_A_replay|
|G2-explicit_B-0067|B-explicit-387|R|L|C-L-balanced-2/L/064/strict_reflect|归档起步节点_v1.0|064_R_A_replay|
|G2-explicit_B-0068|B-explicit-388|R|R|C-L-balanced-2/L/064/strict_reflect|归档起步节点_v1.0|064_R_A_replay|
|G2-explicit_B-0069|B-explicit-389|L|L|C-L-balanced-2/L/000|归档起步节点_v1.0|000_L_A_replay|
|G2-explicit_B-0070|B-explicit-390|L|R|C-L-balanced-2/L/000|归档起步节点_v1.0|000_L_A_replay|
|G2-explicit_B-0071|B-explicit-391|R|L|C-L-balanced-2/L/000/strict_reflect|归档起步节点_v1.0|000_R_A_replay|
|G2-explicit_B-0072|B-explicit-392|R|R|C-L-balanced-2/L/000/strict_reflect|归档起步节点_v1.0|000_R_A_replay|
|G2-explicit_B-0073|B-explicit-641|L|L|C-L-balanced-2/L/063|归档起步节点_v1.0|063_L_IPM|
|G2-explicit_B-0074|B-explicit-642|L|R|C-L-balanced-2/L/063|归档起步节点_v1.0|063_L_IPM|
|G2-explicit_B-0075|B-explicit-643|R|L|C-L-balanced-2/L/063/strict_reflect|归档起步节点_v1.0|063_R_IPM|
|G2-explicit_B-0076|B-explicit-644|R|R|C-L-balanced-2/L/063/strict_reflect|归档起步节点_v1.0|063_R_IPM|
|G2-explicit_B-0077|B-explicit-211|L|R|L/lift/8/5mm短段末|原布置AA2原足板|L_archive_warp_lift_linear/8/None/highs-ipm|
|G2-explicit_B-0078|B-explicit-214|R|L|R/lift/8/5mm短段末|原布置AA2原足板|R_archive_warp_lift_linear/8/None/highs-ipm|
|G2-explicit_B-0079|B-explicit-215|—|L|O7P7-AA2-JM-v1.0/wheel/0|450 mm A板孤立配载|E:\Paraxis\first_stage_Spherical_5R_mechanism\足轮双构型联合优化\方案B\第六轮_O7P7水平足板_第二阶段配载诊断\轮式孤立端点载荷矩阵.csv|
|G2-explicit_B-0080|B-explicit-216|—|R|O7P7-AA2-JM-v1.0/wheel/0|450 mm A板孤立配载|E:\Paraxis\first_stage_Spherical_5R_mechanism\足轮双构型联合优化\方案B\第六轮_O7P7水平足板_第二阶段配载诊断\轮式孤立端点载荷矩阵.csv|

## 拟议 5 个耦合种子规则（待签）

参照中心站位、2b=120 mm、h=12 mm、r=24 mm、γ₀=135°。每一项须有已查单变量结果表明对相应限制有改善，同时在另一项上形成取舍，并保留两条单变量父记录。建议按以下预编号执行；触发不成立、重复或已有决定性禁入证据时跳过并留账，额度不替换、组合不追加。

|种子|两个变动量；其余保持参照值|触发时要核对的两项取舍|
|---|---|---|
|12|2b=96 mm，h=24 mm|较窄布置有利于横向壳体占位，但须由法向移位改善曲柄或杆对 CPE 的净距|
|13|2b=96 mm，r=18 mm|较窄布置与短曲柄分别缓解外侧包络和曲柄扫掠，须合查杆力与轮侧通道|
|14|h=24 mm，γ₀=90°|法向移位有空间收益，初相改变可改善相应闭环支或有效力臂|
|15|r=32 mm，γ₀=165°|增大半径改善控制工况杆力，换相可缓解其空间或奇异性代价|
|16|低站位，h=24 mm|低站位改善压杆长度或支承负担，法向移位缓解该站位的空间代价|

单变量父记录的指标和比较阈值在正式任务书封版时锁定；有限结果只覆盖实际受检组合。新增候选最多 16 套，总账及各包拟议上限仍按提案。当前仅作只读索引与规则拟定。
