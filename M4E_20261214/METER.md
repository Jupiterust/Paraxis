# M4-E 工程计量与复现说明

2026-12-14。JP 批准本项工程设计，未另定计数上限。独立登记，原显式 78/96、另留 10 待核、原只读 CAD 88/88 沿用前序口径。机器人实案 LP、数值求根、姿态搜索、制造、FEA 和试载均 0。数学 12,530/24,000，整机 0 晋级。A1 在本会话执行和复核，交叉算术不增加独立审核人数。

* [机器计量](meter.json)按两份 CAD 事件流水提取。两个独占 SolidWorks 2026 进程 PID 51088、37540，退出调用完成，复查未残留。16+18 种实体、11+11 个有 SHA-256 的复制件、6 套固定装配、474 次插入和逐件变换回读、168 次叶件分组属性、6 次整套质量、6 次重开、6 次干涉及 4 次 STEP 导出。STEP 核对 77/81 条实例引用，未二次导入。控制台出现 saview.msg 和 FRU_delta_close 提示。COM 返回及警告见各版事件。首版输入准备 CSV BOM 导致一次 path 键读取失败，改用 utf-8-sig 后启动，失败未进入 CAD。
* [载荷](loads.py)核 J 24 项原件指纹，48 组支承、96 组通道。另以 [verify.py](verify.py) 对照支点反力和截面，复查 48 组、每组 64 个角点。另 [腹板](websection.py) 192 个支承截面，[沉孔](contact_check.py) 在五份端点原向量检查每足 32 格，共 320 行，面积数值积分，未重做静力。前者用 y 轴正负侧符号和壳体固定基，后者依赖 J 的 forces_sources.json 所列向量，未核全部历史附件。轴、立柱和连接按原载荷盒做一阶估算，体重、热、装配误差和摩擦未闭环。
* [网格](screen.py) 需 numpy、python-fcl 0.7.0.11。首版 screen_v0.py 检查至 S1_R 端点因 Pitch 空心圆轴的绕自身角度不同而停，前 37 组 FCL 由同序复查推得 6282 次。修正仅对该轴核轴向与原点，保留转动对称；其他件仍核完整姿态。重跑 38 组实记 6451 次 FCL，另 96339 个 AABB 排除、19874 个同装组、456 个配合，共 123120 对。合计推算 12733 次 FCL，计数不含另行的间隙算术 57 行和同副复核 7 行。resolve.py 和 fork7.py 末行 next V 是全部报警中初筛正值最小项，非修正结果。派生脚本 sweepgen.py 保存初版生成过程，只重算正式结果时使用 screen.py。
* 材料卡读取本机 SOLIDWORKS/lang/english/sldmaterials/solidworks materials.sldmat，SHA-256 为 636EF75FFB10E8ABF7529C910A50DC2CB0D73CE5112C9721E7E4DE1824CF57C5。铝 6061-T6 (SS) 与 AISI 1045 Steel, cold drawn 密度 2700/7850 kg/m³，屈服 275/530 MPa，钢弹模卡值 205 GPa，挠度试取 200。两种衬套按 1460 kg/m³ 试算，供货待定。保留管、胶及球面副质量覆盖。与 M4-D 同类零件不作独立随机量。
* 完整原件从工程根目录的 M4D_20261214、M4C_20261214、F0F1_resume04、F0F1_J_01、F0F1_S_01 和原静力区定位。复制工程后在实验副本依次运行 python -B audit.py、loads.py、verify.py、websection.py、contact_check.py、screen.py CAD_223704、resolve.py、fork7.py，各文件分别用 python -B 调用。Windows Python 3.12、NumPy、SciPy、python-fcl。审阅模型可直接打开 M4E.html 或各 CAD 目录下的 SLDASM。源代码留作审计，勿在已发布目录重新生成结果。交付包不含其他阶段原件、环境或 CAD 软件。

* 打包预检首次误用旧目录尾号，源码关联断言拦截，未创建包。修正目录映射后再核两组原字节。
