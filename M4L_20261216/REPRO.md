# M4-L 第一次交付复核

在解包目录内执行 python -B -X utf8 gate.py，仅用标准库，检查记录、引用与本批文件 SHA-256。ZIP 内的相对链接指向工程上游时，需放在 E:/Paraxis/M4L_20261216 或连同对应目录恢复。浏览器直接打开 L01.html，无外部资源。六个显示模式用 Node 模拟画布运行，已目视复核总成和骨架截图，未遍测浏览器交互。

## 证据层级

1. [JP](JP.md) 决定 M4-K2 阶段冻结。仅 K12S 属于现行模型，L01A 与 B 为比较候选。冻结清单保留各章历史证据，未独立重跑十二轮历史。
2. [安装](loc.py) 和 [实体](makeL.py) 从 K12S_local 第 16 件取搭片，替换上游 merge12 中的占位读取，行 1～15 为共用件，其中前 14 件随原安装变换，原第 15 件后板由 K09 同源件定位。R 版维修凸台未混入。K03 等上游模块读取工程引用，需原目录。A 文件名省略 A，B 的明细带 B 前缀或后缀。early.py 与 early.log 保留原始错误，仅作追踪。
3. [梁](railsB.py) 与 [单件有限元](seatB.py) 各 16 份凝聚矩阵按四工位、两边界、两网格分别生成，A 另有 16 份。每方案 18 种组装对照×832 组初始载荷，不是新机器人姿态数。Bsol.npz 与 sol.npz 为主档，D/R/F 单位 mm、rad、N、N·mm，前八点按 motors.json 顺序，两个梁各九站。Bcompare.csv 的 rel 是同一对的刚体运动投影至第二台后端的差，Bhip.csv 才是共同髋心的差。首表的 id 对应端口位移峰，其他峰可能来自其他行。Bjoint.csv 的 shear 按平均剪力加极惯性矩线性扭剪代理，cover 是保持全面受压的夹力试算，无实测认证。
4. [反力独立检查](jointL.py) 和 [A1 核验](audit.py) 使用主档原量，区分位移控制与接头控制。外载功项为 FᵀD，等于两倍线弹性应变能。计算保留双精度，不是严格区间证书。安装头代理为原 S 片的六头，机架接头另行设计。
5. [维护](service/REPORT.md) 只对原片有效。新机架以 withdraw、Bwithdraw、longwithdraw、backtool2 及 clear2.log 为准。v64、v94 仅中央对做轴退实体交叠，其余对应列零是程序占位，不能作实测无碰撞证据。L4/R3 无后向对置，backtool2 的 outside 映射只作远处参照。release.py 只查 E0 宿主对两条梁的径向外退，0 表示包围盒已全部排除，未含接头、外设或装拆工装。两梁中心距 72，横截面包围圆半径约 17.03，沿各自径向外移时可互相分离。

## 在独立副本重建

保留 [上游清单](freeze.csv)、[原件索引](sources.json)、M3、M4J 及原生依赖。源程序沿用 E 盘与 D 盘位置，迁移时需映射。Python 3.12，NumPy、SciPy、cadquery-ocp-novtk 8.0.1.1.0、python-fcl 0.7.0.11，有限元另用 gmsh 4.15.2、scikit-fem 12.0.2，预览需 Node。此机临时安装的 gmsh 包未自动放入 DLL，从相同 wheel 的 data/lib 取 gmsh-4.15.dll 置于同目录。库未打包。原件不要就地重跑。

- 将 K12 至 K03 的工程脚本目录依次放入 PYTHONPATH，即 E:/Paraxis/M4K2R11_20261216 至 M4K2R2_20261216。OPENBLAS_NUM_THREADS 本次设为 1。
- 顺序为 freeze.py、loc.py、baseL.py，再分别在 load、mass、service 中按各报告运行。cloud.npz 为选址用的网格中间量，不参与交付复核。
- 在本目录按 makeL.py、rib.py、readL.py、fitL.py、auditCAD.py、accessL.py、long.py、release.py、clear.py、clear2.py 建立实体与筛查。OCP 同体布尔曾有误差，边界贴合另需异核或样件核对。
- 执行 python -B -X utf8 seatFE.py 3.2 2.2 及 python -B -X utf8 seatB.py 3.2 2.2，然后运行 rails.py、railsB.py、jointL.py、audit.py。audit.py 会读原件及重写副本索引。可只读已存 NPZ 和 CSV，无需重跑。
- 预览依次执行 viewer.py、viewbuild.py、node test.js。png.js 接收上一级目录的 L01whole.rgba 等及输出路径。Lmesh.txt 为临时转换缓存。渲染网格按 0.01 mm 量化、与工程距离计算网格分开。

