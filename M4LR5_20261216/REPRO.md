# L05 复核与重建

接收后先在解压目录运行 python -B -X utf8 gate.py。仅需标准库，会检查交付指纹、件数、主要数据关系和内部引用。外部相对链接须有完整 E 盘项目。直接打开 [L05 离线视图](L05.html) 看 V3，对照 [按钮检查](display.log)。这里为 Node 画布模拟，未遍测浏览器。

数值重建须另建副本。保持 E:/Paraxis 路径或在副本中重映射。沿 [第四轮](../M4LR4_20261216/REPRO.md) 配置 NumPy、SciPy、OCP、Gmsh、FCL、scikit-fem 等。PYTHONPATH 在第四轮依赖之前加入 M4LR4_20261216，OPENBLAS_NUM_THREADS=1。脚本在各自所在目录以 python -B -X utf8 加下列文件名运行。sources.json 登记外部电机原件，审核包未含全部历轮输入。

1. 依 [后板](motor/REPORT.md)、[止退片](lock/REPORT.md)、[托架](tray/REPORT.md) 的本地顺序生成三项。初次库加载失败、托架旧版相交等记录保留。子表早期数值口径的更正见 [主报告](REPORT.md)。
2. seat5.py、stiff5.py V2.5 V1.85、kit.py、build5.py、original5.py。kit 用三四号同时增材组筛查，交付的两款 CAD 为原座和仅三号增材。travel.py 早期读取 B 组，eye5.py 更正为 A 组后生成最终 travel.csv，见 eye.log。init_build.log、earlyseat.log、earlyparts.log 为依赖加载、命名及原座尚缺回读文件等早期故障。
3. chain.py、float5.py、audit5.py、stop5.py、contactreview.py、parts5.py、press5.py、trade.py。I、V3、Ip、V3p 的 npz 为硬约束未触挡，p 代表 L1/R2 换板。Ifree 与 V3free 为无约束。工况序号从零起。early_stop.log 记录初次仅加止挡力、未回算约束反力的失败，已改为重新投影并用增广方程复核。press 表 p_adj 与 vm_adj 为厚度换算。按相同 tag、mask、pose、gap 关联 stops 和 contact。
4. viewer5.py、viewbuild.py、node test.js，再用 node png.js L05joint.rgba joint.png 等输出三幅视图。中间显示文件 Lmesh.txt、RGBA 未归档。生成、重算、解压和指纹检查分别处理。已发布目录禁止原位重算。

