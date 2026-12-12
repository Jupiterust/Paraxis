
# Paraxis O7P7＋AA2 SolidWorks 实体边界复核

输入为 O7P7-AA2-JM-v1.0，研究副本为 AA2-Frozen-Research-SW2026-v1。所有布置都使用同一 O7P7 杆长、轮心、两组球面分支和左右同帧坐标。数学双侧路径为 C-L-balanced-2 与 C-R-balanced-2。研究副本按同一轴序实现 Roll-first、Pitch、锁定 Yaw 的局部几何，名义轴间距 14 mm。冻结足板在原局部坐标的范围为 X −150…+30、Y ±50、Z −50…−42 mm。

同帧包络筛查覆盖 171 个交换姿态，包括 162 个主数组姿态与 9 个附加区间姿态。原生定姿已测 32 份，有限样点的重点对象对已记 10164 条结果，其中 612 条使用 SolidWorks 实体内核，其余为保守包围盒排除。三种驱动均保留为研究占位，左右腿下部的加工公差、实物安装和持续负载未验。


## 足式路径与三类驱动

E0、触地零载、0.625／2.5／5 mm 抬升及最小裕量帧按同一交接 ID 取值。交接无独立绝对零位。主动角与 θ／ϕ 在接地和支承 JSON 中按各自单位保留。附加节点与相邻范围另列；双轴使用同帧姿态。

| 物理腿 | Roll 取样范围 ° | Pitch 取样范围 ° |
| --- | --- | --- |
| L | -10.526 … 10.486 | -1.361 … -0.378 |
| R | -10.486 … 10.526 | -1.396 … -0.378 |

| 概念 | Roll 驱动主体 | Pitch 驱动主体 | 额外轴向占位 | 容量依据 |
| --- | --- | --- | --- | --- |
| 轻量闭环 | Ø44×24 | Ø64×27 | 接口自 Roll 支承中心外 30 mm、自 Pitch 支承中心外 38.5 mm 起 | 假定外壳 |
| 高力矩直装 | Ø50×30 | Ø96×45 | 同轴连接，另留线束圆柱 | 假定外壳 |
| 附加减速 | Ø42×34 | Ø60×44 | Roll Ø30×10、Pitch Ø46×14 减速器，线束分别 Ø6×15 和 Ø8×17 | 20:1、30:1 及 0.80／0.70 是数学假设 |

Roll 销轴 Ø10，轴承耳孔 Ø10.16，中心跨距 48 mm。Pitch 销轴 Ø12，耳孔 Ø12.16，中心跨距 64 mm。图中轴承耳用于占位，输出法兰、紧固孔、肩部夹紧和线束最小弯曲半径尚待制造定义。Roll 向后抽轴外侧名义从轴心起需至少 33 mm，Pitch 向外侧至少 42 mm；还需轴承拆装工具、退出空间和防转。

足板经支柱和 Roll 销传至中间架，随后通过 Pitch 支承和抗 Yaw 键向 CPE 传力。支座占位与 CPE 的刚性共体只预留连接空间。驱动外壳与独立旋转体的正体积交体列为失败；各支座的强度、轴承寿命、过约束、侧向力锁定和散热尚未验证。

足式原生定姿中记录 26 条禁止阳性交体。同一零件对可在不同帧反复出现。下表每份装配保留一个首要见证，完整 CSV 保留最近点和交体位置。

| 数学帧 | 物理腿 | 概念 | 成对 Roll／Pitch ° | 最大交体或最小已测净距 | 原生图 |
| --- | --- | --- | --- | --- | --- |
| C-L-balanced-2/L/000 | L | reduced | 0.000 / -0.378 | carrier／CPE 811.760 mm³ 交体 | [查看](AA2_Frozen_C_L_balanced_2_L_000_L_reduced.png) |
| C-L-balanced-2/L/000 | R | reduced | 0.000 / -0.378 | carrier／CPE 811.760 mm³ 交体 | [查看](AA2_Frozen_C_L_balanced_2_L_000_R_reduced.png) |
| C-L-balanced-2/L/000 | L | direct | 0.000 / -0.378 | footplate／pitch_case 2166.126 mm³ 交体 | [查看](AA2_Frozen_C_L_balanced_2_L_000_L_direct.png) |
| C-L-balanced-2/L/000 | L | light | 0.000 / -0.378 | carrier／CPE 811.760 mm³ 交体 | [查看](AA2_Frozen_C_L_balanced_2_L_000_L_light.png) |
| C-R-balanced-2/R/000 | R | reduced | 0.000 / -0.378 | carrier／CPE 811.760 mm³ 交体 | [查看](AA2_Frozen_C_R_balanced_2_R_000_R_reduced.png) |
| C-R-balanced-2/R/000 | L | reduced | 0.000 / -0.378 | carrier／CPE 811.760 mm³ 交体 | [查看](AA2_Frozen_C_R_balanced_2_R_000_L_reduced.png) |
| C-L-balanced-2/L/064 | L | reduced | 10.485 / -1.135 | carrier／CPE 832.704 mm³ 交体 | [查看](AA2_Frozen_C_L_balanced_2_L_064_L_reduced.png) |
| C-L-balanced-2/L/064 | R | reduced | 10.461 / -0.581 | carrier／CPE 817.259 mm³ 交体 | [查看](AA2_Frozen_C_L_balanced_2_L_064_R_reduced.png) |
| C-R-balanced-2/R/064 | R | reduced | -10.485 / -1.133 | carrier／CPE 832.645 mm³ 交体 | [查看](AA2_Frozen_C_R_balanced_2_R_064_R_reduced.png) |
| C-R-balanced-2/R/064 | L | reduced | -10.461 / -0.579 | carrier／CPE 817.203 mm³ 交体 | [查看](AA2_Frozen_C_R_balanced_2_R_064_L_reduced.png) |
| C-L-balanced-2/L/066 | L | reduced | 10.485 / -1.071 | carrier／CPE 830.888 mm³ 交体 | [查看](AA2_Frozen_C_L_balanced_2_L_066_L_reduced.png) |
| C-L-balanced-2/L/066 | R | reduced | 10.469 / -0.597 | carrier／CPE 817.701 mm³ 交体 | [查看](AA2_Frozen_C_L_balanced_2_L_066_R_reduced.png) |
| C-R-balanced-2/R/066 | R | reduced | -10.483 / -1.078 | carrier／CPE 831.072 mm³ 交体 | [查看](AA2_Frozen_C_R_balanced_2_R_066_R_reduced.png) |
| C-R-balanced-2/R/066 | L | reduced | -10.466 / -0.602 | carrier／CPE 817.833 mm³ 交体 | [查看](AA2_Frozen_C_R_balanced_2_R_066_L_reduced.png) |
| C-L-balanced-2/L/070 | L | reduced | 10.459 / -0.855 | carrier／CPE 824.794 mm³ 交体 | [查看](AA2_Frozen_C_L_balanced_2_L_070_L_reduced.png) |
| C-R-balanced-2/R/071 | R | reduced | -10.485 / -0.917 | carrier／CPE 826.524 mm³ 交体 | [查看](AA2_Frozen_C_R_balanced_2_R_071_R_reduced.png) |
| C-L-balanced-2/L/072 | L | reduced | 10.452 / -0.777 | carrier／CPE 822.642 mm³ 交体 | [查看](AA2_Frozen_C_L_balanced_2_L_072_L_reduced.png) |
| C-L-balanced-2/L/072 | R | reduced | 10.452 / -0.482 | carrier／CPE 814.593 mm³ 交体 | [查看](AA2_Frozen_C_L_balanced_2_L_072_R_reduced.png) |
| C-R-balanced-2/R/072 | R | reduced | -10.485 / -0.884 | carrier／CPE 825.625 mm³ 交体 | [查看](AA2_Frozen_C_R_balanced_2_R_072_R_reduced.png) |
| C-R-balanced-2/R/072 | L | reduced | -10.493 / -0.651 | carrier／CPE 819.161 mm³ 交体 | [查看](AA2_Frozen_C_R_balanced_2_R_072_L_reduced.png) |
| C-L-balanced-2/L/080 | L | reduced | 10.485 / -0.635 | carrier／CPE 818.725 mm³ 交体 | [查看](AA2_Frozen_C_L_balanced_2_L_080_L_reduced.png) |
| C-L-balanced-2/L/080 | R | reduced | 10.526 / -0.723 | carrier／CPE 821.142 mm³ 交体 | [查看](AA2_Frozen_C_L_balanced_2_L_080_R_reduced.png) |
| C-R-balanced-2/R/080 | R | reduced | -10.485 / -0.635 | carrier／CPE 818.723 mm³ 交体 | [查看](AA2_Frozen_C_R_balanced_2_R_080_R_reduced.png) |
| C-R-balanced-2/R/080 | L | reduced | -10.526 / -0.723 | carrier／CPE 821.140 mm³ 交体 | [查看](AA2_Frozen_C_R_balanced_2_R_080_L_reduced.png) |
| C-L-balanced-2/L/000 | L | reduced | 0.000 / -0.378 | carrier／CPE 811.760 mm³ 交体 | [查看](AA2_Installation_C_L_balanced_2_L_000.png) |

| 共同 E0 左足概念 | 足板／Pitch 驱动外壳 | 中间架／CPE | Roll 驱动／CPE |
| --- | --- | --- | --- |
| reduced | 12.258 mm | 811.760 mm³ 交体 | 12.241 mm |
| direct | 2166.126 mm³ 交体 | 811.760 mm³ 交体 | 1.549 mm |
| light | 10.000 mm | 811.760 mm³ 交体 | 2.992 mm |

轻量闭环和附加减速占位在 E0 清出 Pitch 外壳与足板之间的空间。高力矩直接安装的外壳在该帧相交。三种概念共用中间架，尚未解决该架与 CPE 的干涉。

| 足式附加减速研究的实体阳性对 | 姿态-腿出现次数 | 最大体积 mm³ | 该帧 | 物理腿 |
| --- | --- | --- | --- | --- |
| carrier／CPE | 342 | 840.161 | C-L-balanced-2/L/038 | R |

| 共同 E0 左足安装见证 | 正侧 | 负侧或第二接口 |
| --- | --- | --- |
| Roll 轴／双侧耳孔 | 0.080 mm | 0.080 mm |
| Pitch 轴／双侧耳孔 | 0.080 mm | 0.080 mm |
| Roll 轴承耳／中间架 | 1.414 mm | 1.000 mm |
| 减速外壳／CPE | 6.358 mm | 32.500 mm |

共同 E0 的 Roll 两耳与中间架仍分别隔开 1.414 和 1.000 mm，原型没有闭合的 Roll 承力桥。Pitch 环座与 CPE 座存在预期刚接共体，仍缺座体通孔与挡肩的完整定义。现阶段可保留轴点与轴承跨距作为布置依据，承载大小由同帧扳手提供设计输入。

[安装面与轴承跨距示意](AA2_安装面与轴承跨距.png)


## 同帧扳手与支承载荷

作用端为足板与附加件对上游 CPE，反作用为上游对下游。按 $M_P=M_E+(E-P)\times F$ 移点，保持 N、m 与 N·m。支承坐标 Z 沿各数学正轴，X 取 CPE X 的轴面投影，必要时用 CPE Y，Y 取右手方向。将 E 总扳手移点后的力和力偶、轴下游直接合力与实际输出需求分别保留。

当量轴承径向反力按 48／64 mm 的对称跨距，用 $F_\perp/2 \pm (u\times M_\perp)/L$ 估算成对径向分量，轴向载荷在定位端分配前保留有符号合量。更换轴承跨距需重新计算力偶反力。该分解没有替代支承自由体图、静态保持台架、效率或寿命数据。

| 轴 | 量 | 峰值幅值 | 有符号读数 | 实际同帧 | 物理腿 |
| --- | --- | --- | --- | --- | --- |
| Roll | distal_axis_radial_N | 144.889 | 144.889 | C-L-balanced-2/L/069-mid | L |
| Roll | distal_axis_axial_signed_N | 0.120 | -0.120 | C-L-balanced-2/L/062 | R |
| Roll | overturning_Nm | 16.128 | 16.128 | C-L-balanced-2/L/064 | L |
| Roll | math_required_axis_Nm | 3.128 | -3.128 | C-L-balanced-2/L/071 | L |
| Pitch | distal_axis_radial_N | 139.383 | 139.383 | C-L-balanced-2/L/072 | L |
| Pitch | distal_axis_axial_signed_N | 25.795 | 25.795 | C-L-balanced-2/L/065 | L |
| Pitch | overturning_Nm | 4.026 | 4.026 | C-L-balanced-2/L/064 | L |
| Pitch | math_required_axis_Nm | 15.831 | -15.831 | C-L-balanced-2/L/064 | L |
| Yaw | distal_axis_radial_N | 25.940 | 25.940 | C-L-balanced-2/L/064 | L |
| Yaw | distal_axis_axial_signed_N | 139.370 | 139.370 | C-L-balanced-2/L/073 | L |
| Yaw | overturning_Nm | 16.086 | 16.086 | C-L-balanced-2/L/064 | L |
| Yaw | math_required_axis_Nm | 2.984 | 2.984 | C-L-balanced-2/L/064 | L |

| 轴 | 同帧驱动输出包络 N·m | 数学电机侧峰值 N·m | 等效轴承径向反力上界见证 N | 对应侧与帧 |
| --- | --- | --- | --- | --- |
| Roll | 3.128 | 0.195 | 404.424 | L C-L-balanced-2/L/064 |
| Pitch | 15.831 | 0.660 | 119.482 | L C-L-balanced-2/L/064 |

归档 AA2 单侧附加质量 0.870 kg，双侧 1.740 kg 已从原 15 kg 机身账抵销。SolidWorks 占位默认密度读数保留在逐件差异表，实物质量及效率留空。研究外壳位置按独立轴承站布置，其质心相对冻结数学值的差异列入 CSV，未向数学模型回写。


## 450 mm 固定轮组收纳

| 档位 | 相对水平 Pitch 增量 ° | 左右足板最低点 mm | 归档底面角点 mm | 归档主轮代理 mm | 左足板／主轮 CAD | 右足板／主轮 CAD | 数学静态 Pitch 输出 N·m |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 0.000 | 21.779 / 21.779 | 21.779 | -13.664 | 3501.286 mm³ 交体 | 3501.286 mm³ 交体 | 0.044145 |
| 20 | 144.186 | 18.064 / 18.064 | 24.552 | 115.406 | 115.406 mm | 115.406 mm | -0.050095 |
| 39 | 150.186 | 33.642 / 33.642 | 40.583 | 110.069 | 110.069 mm | 110.069 mm | -0.050449 |

水平档足板／主轮胎环在左右均有 3501.286 mm³ 的实体交体。同一对的正体积样点及邻接无阳性样点列于下表。

归档的 24.552／40.583 mm 对应原底面角点。翻转后 8 mm 板厚的另一面更低，20 档整板为 18.064 mm、39 档为 33.642 mm，分别少于目标 1.936 mm 和 5.358 mm。这两档仍需修改收纳结构后复核。

[轮式三档足板净空](AA2_轮式三档足板净空.png) · [固定轮组 Pitch 扫掠](AA2_固定轮组Pitch扫掠.png)

沿保持四轮接地的直接转动，在相对水平 Pitch 71.141° 处，足板最低点为 -86.331 mm；有穿地的采样角从 9.881° 到 136.353°。单纯更换轴锁止状态无法消除这段几何穿地。

左右主辅轮均保持几何接地。水平到 39 档的相对 Pitch 行程为 150.185986°，归档内禀 Pitch 从 −58.186° 到 +92.000°。三档既有数学轮支承均为静态解。完整实体扫掠需在支座、止挡和锁止结构定义后重核。

| 左侧对象对 | 首个有交体样点 ° | 最后有交体样点 ° | 前一个无阳性样点 ° | 后一个无阳性样点 ° |
| --- | --- | --- | --- | --- |
| carrier／CPE | 0.000 | 150.186 | — | — |
| footplate／wheel | 0.000 | 3.952 | — | 5.928 |
| roll_case／CPE | 0.000 | 43.475 | — | 45.451 |
| roll_wire／CPE | 0.000 | 13.833 | — | 15.809 |

固定 O7P7 腿部时采样 Pitch，最大角步长 1.976°。左右几何分别取样。记录以采样姿态及相邻区间括住交体边界，净距不足处不能据此宣布连续穿过。原轴系如需释放、脱开或更换止挡，首先需有卸载保证、受控限位、机械防坠、锁销同轴导向及锁定位状态回读。现有占位无可实测的止挡、制动或复位锁销。


## 结论与交付

本轮验收截止于同帧几何及传力边界。净距表在 SolidWorks 装配中调用最近距离并保留两侧见证点。阳性交体记录实体布尔体积，包围盒投影正间隙用于保守排除。两组球面 5R 的闭环姿态和八轴角度来自原数学交换。研究件集中在足踝及近邻杆和轮，整机跨腿互碰、上部法兰全行程及线束动态弯曲仍未覆盖。三种包络均未证明存在可用且连续承载的同一套硬件。保留所有失败见证。硬件采购、原 CAD 修改、完整足轮切换及数学回代均留待后续批准。

原生装配和零件只引用本目录 Parts。源指纹、关键帧、同帧扳手、逐件差异、轮式姿态与失败区间见机读文件。制造商连续容量、轴向限位、控制器行程、编码器零位和承载寿命字段留空。

