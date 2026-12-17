# L02 证据与复现

解包后在本目录用 python -B -X utf8 gate.py 可离线检查交付指纹、表行和断言。直接打开 [L02.html](L02.html) 可转动和隐藏组，中央接头视图只留 L3 座与一侧接头和横梁，邻孔刻意露出。七项按钮用 Node 模拟画布执行，复核了驱动和接头图片。未遍测浏览器。几何用 mm，质量 g，力 N，矩 N·mm，名义应力 MPa。

本轮使用 Windows、Python、NumPy、SciPy、Gmsh、scikit-fem、OCP / Open CASCADE、FCL 和 Node。重算须有 E:/Paraxis 完整依赖，改根需重映射脚本内路径。只在独立副本重算，原件保持只读。将 M4L_20261216 与 M4K2R11_20261216 至 M4K2R2_20261216 顺次加入 PYTHONPATH，OPENBLAS_NUM_THREADS=1。上游 [环境与依赖](../M4L_20261216/REPRO.md)。sources.json 继承 L01 的外置电机原件定位，未重复设计电机内构。

1. 三个分目录按各自报告执行。主目录运行 form.py、assemble.py、merge.py 和 finalcad.py。L02H、L02C 骨架 STEP 各 106 体，未装 32 片外垫。L02M 与两套 E0 总成均带钢垫，质量比较统一用 mass?W.csv。初次 merge.log 中钢垫误套铝密度，几何不受影响。已在 assemble.py 改正并由 finalcad.py 对三种方案逐件重算。整机上部回读顺序见 readM_E0.csv，质量表只含骨架。上舱的 11 体均为空间代理。
2. fit2.py、touch.py、slide.py。slide 首稿曾将座体质心误作对称面，断言拦截后改用 motors.json 的 −41.1 基准。轴退时同侧 16 支衬管需先取出或可靠限位，未模拟临时限位工具。touch 对销头外侧行程和未弹开的卡簧平移盒查邻件，排除本销组件。间隔超 5 的包围盒先筛去。止退操作须另核。
3. python -B flex.py H3.2 C3.2 H2.5 C2.5 生成 16 份凝聚矩阵。solver.py 继承上轮 railsB.py 的梁和载荷入口。static2.py 组装。首版近自由切向串联时刚体检验失败，改为先分离六刚体模态，在正谱子空间内加柔度后求逆，原断言保留。refine.py 增加四件 1.85 档。第 4 及第 2 件原表面网格报 PLC 相交，见 refine.log 和 refine2.log。改用 Gmsh 表面算法 5，保留已生成的另两件。重复运行该脚本会复用已存档矩阵。参数是网格尺寸上限，孔面耦合节点随网格改变。
4. audit.py 复核三档主结果，含上一轮 175 项清单和 ZIP 逐件回读。各 sol.npz 的 ear 轴依次为八机、两梁、内外两列、负正两耳、n/y/t、832 组。wall 仅含 n/y。compare 的 rel 为比较点取第二座，hip 才是共同髋心。id 是 disp 峰的组号。Mstation 的 wall_id 对应壁孔峰。首档粗细之差用于提示可信范围，未给出误差证书。
5. viewer.py、viewbuild.py、node test.js 和 node png.js L02joint.rgba joint.png 等生成视图。模型预览坐标按 0.01 mm 量化。RGBA 和 Lmesh.txt 不归档，不能拿显示精度代替几何核验。
