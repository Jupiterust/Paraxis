# M01 文件说明和复核

[总报告](REPORT.md) · [主输入摘要](inputs.json) · [授权](JP.md)

在工程副本根 M4M_20261217 内运行 `python -B -X utf8 gate.py`，需 NumPy。检查文件指纹、读回表、键、两条质量路径、质心与惯量坐标变换、交叠定位及补称合成样例。检查不重跑 CAD。SHA256.txt 不含自身和外层 ZIP。

## 复算

- 工程根 E:/Paraxis，PowerShell 执行 `. ./env.ps1`。完整重算依赖历史目录、OCP、SciPy、python-fcl、NumPy、原环境的 L09libs / L10libs 与 Paraxis_L05_restart。先保留原件，仅在独立可写副本内重算。子目录脚本见各自报告。输入清单汇总 72 个来源，其他传递依赖沿历史归档。姿态来自 M4J_20261216/host/inputs.json 登记的 B 原生索引和 C 逐实例表。
- 用 `python -B -X utf8 文件名.py` 顺序运行 sources、link、merge、scan、boolean、expand、verifyCAD、recheck、section、massM、view。再用 `node check.js` 与 `node png.js result.rgba preview.png` 生成预览，已进行脚本渲染检查，未验证所有浏览器。[可旋转视图](M01.html)为离线网格，局部半剖按三角形裁切，不能量测。screen.html 是构建模板。
- [姿态](poses.json)各 T 从来源实体坐标到当姿机身系，world 从机身到世界。上部原始为 E0 机身系，下部原始为 F0 左腿 CPE 系。若在整机 STEP 上切换，使用 T目标 乘 T初始 的逆，不能直接再乘目标 T。局部 STEP 依次取 18、19、82 到 89、91、104、105、109、110。对应低位编号查 [单侧映射](lower/map.csv)。[积分](integrals.csv)的 i 为单位质量惯量，mm²。
- [近邻](near.csv)以 uid 对接 [第一批布尔](booleans.csv)及 [扩展](expanded.csv)。首批为网格距小于 0.17 mm 或混合对盒隙不大于 0.005 mm，扩展覆盖余项。[全量盒检查](bounds.csv)独立检验网格预筛未漏原几何盒相交对。布尔体积只作诊断，不能代替实装。
- 留存故障及更正。recheck 初次因本机 Bnd_Box.Get 绑定错误退出，改用双角点。首版右侧回放误以 F0 右为 STEP 源，得到 [已撤回结果](audit_bad_anchor.csv)，仅作错误追溯。修正为 F0 左源后与主链相符，采用 witness.csv。verifyCAD 首次误取第一个同半径面，触发偏移断言，现以轴线最接近的同半径面配对。所有调试均为工程复核。

## 补称

复制 weigh_template.csv 为 measured.csv。只在实称项填写正数克重和来源，未称留空。用 `python -B -X utf8 weigh.py measured.csv updated.csv` 输出新的两档 44 行结果。脚本拒绝错号、重复号和覆盖既存输出。已测空表和单行合成称量。仅处理所列 16 个已建包络。[单位质量系数](unweighed.csv)相对各坐标原点，kg·m²/g。每件按同一实称值跨姿态更新。补称不会自动改变几何分布或把未知附件改为已知。[E0 贡献](E0_contributions.csv)可追到单件。额外未建件、总成重分配、非均质材料需回到实例账及真实一阶、二阶矩输入。
