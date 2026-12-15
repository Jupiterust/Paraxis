# N16 自研关节电机机械接口需求规格书 V1.0

[七页规格书](N16_V1.0.pdf) · [单文件 HTML](N16_V1.0.html) · [安装图](datum.svg) · [完整尺寸表](data/dimensions.csv) · [未决参数](data/pending.csv) · [每足预算](data/mass.csv)

A1 于 2026-12-15 按 [JP 调整后的范围](JP.md) 提取。自研电机输出端以 O 为基准。仅使用 Paraxis 自身证据。前次商业调研不纳入本版。无新 CAD、仿真、LP、求根、姿态搜索及数学额度支出。此包保留提取结果和复核入口，未复制原工程。

## 查阅与复核

- [G2 / S](data/G2_S_68.csv) 由 17 叶 × 4 通道组成。与 [J 轴端](data/J_O_96.csv) 按 case、axis 联表。[J 桥座](data/J_F_48.csv) 按 case 与足别联表。移动段各 case 表示整个闭区间，端点条目不重复计为研究调用。J 的近远支反力为解析模型分配，电机内部的实际支承未知。弯矩和轴力不可脱离作用点与载荷端。
- [历史角度](data/H_angle_460.csv) 的 foot、grid、stow、wheel、lift 分别表示足式、复合角、踝内收纳、轮式孤立和旧离地参考。原始同版样点与轮式并集排除 lift。[历史扳手](data/H_wrench_792.csv) 及 [两站反力](data/H_bearing_528.csv) 使用各物理足原生系。历史字段 source 的绝对路径省略，其余保留，按 post_id 联表。历史空间控制记录 [H_zone](data/H_zone.csv) 选 standard_plus_wheel，半径已经扣过离散误差。附 [速度](data/H_speed.csv) 与 [基准](data/H_datum.csv)。
- [坐标表](data/CAD_237.csv) 按组件 x、y、z 轴在 E 系的三元向量顺序，最后三元为原点 m。CPE 行给出 Q 的三列和 C 点。点换算 p原生 = Qᵀ(p计算−C)，单位统一，矢量只乘 Qᵀ。两坐标系均右手。对同一点力与力矩分别换基，另移点时才加入力臂项。转动按各物理外向轴右手取正，不重复乘轴号。
- [STEP 核对](data/STEP_16.csv) 显示原件的局部坐标，顶点列是各维取值集合，不能笛卡尔拼合。E_case 局部 z 减 16 得 w，E_crank 原点在 U，E_shaft 原点在 O，E_support 原点在各座内端。旧代理到实际外形仍须重新核对。壳底与轴肩名义间距 0.22 mm。常温轴和轮毂总窜量分别为 0.16、0.22 mm。近座对垫圈名义空隙 0.04，远座对端盖 0.10 mm。孔 Ø3.02 对杆 Ø3 的径向余量 0.01 小于侧壁单侧 0.015 mm，螺钉可能先受剪。以上均为计算得到。真实螺纹、防松、轴向配合、承载及寿命待 JP 确认。
- [来源表](data/sources.csv) 共 410 文件。396 与归档或前序记录 SHA-256 一致（F3 系列 298、历史 39、G0 1、G2 17、S 17、J 24），14 为本版定位。对照 3 × 79 个归档位姿、两份 AP203 文本及建模源码，未打开 SolidWorks 重新计算。原记录含复开警告 32。原生装配、零件仅做身份核对，实体参数来自 STEP、源码和日志。F3S 已有三姿态零干涉结果没有扩大适用范围。

## 速度换算复核

计算得到。查 F0F1_G2_01/core.py 的 prove 及 drive.py 的 transmission。原根盒内 H(u(s),s)=0，Hᵤ u′=−Hₛ。记 d=anchor_du，Y=preconditioner，DF=path_derivative=Hᵤd+Hₛ，q=contraction。以无穷范数取上界。

    u′−d = (I−YHᵤ)(u′−d) − Y DF
    (1−q) ‖u′−d‖∞ ≤ maxᵢ Σₖ |Yᵢₖ| maxabs(DFₖ)
    b = 右端 / (1−q)
    |n| ≤ (30/π) |ds/dt| Σⱼ maxabs(transmissionⱼ) (|dⱼ|+b)

求和只取 r、p 两列（0 起索引 4、5），输出物理轴号已在传动行内。归档区间字段按二进制浮点值转高精度向上计算，分母下调保护，π 用下界。另用有理数逐项检查 68 行上界，最高系数约 0.5338742422。固定左侧因输入静止且同支局部唯一而角速度为零，表中约 10⁻³²² 的非零量来自区间端点外扩。右侧只给当前几何路径条件上界，不能反推实际时标或电机额定。

## 在工程根目录复查

使用 Python 3.12 标准库。check.py 不带路径只检查表与图，带路径同时校验来源。extract.py 只读工程，需指定一个尚不存在的输出目录。step_check.py 输出新 CSV，目标须不存在。build.py 固化本版版式和人工复核结论，在包副本中使用，不作为自动更新批准参数的工具。

```powershell
python -X utf8 E:/Paraxis/M4G_20261215/check.py E:/Paraxis
```

SHA256.txt 覆盖本目录除自身及压缩包外的交付文件。PDF 由本地浏览器打印自同版 HTML。
