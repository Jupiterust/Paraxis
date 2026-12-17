# 第十一轮复算与归档边界

[审核报告](REPORT.md) · [交互查看](L11.html) · [上部预览](overview.png) · [C 组](arm.png) · [套唇](slide.png) · [开槽螺母](nut.png) · [压盖](cap.png)

在解压目录运行 python -B -X utf8 gate.py，使用标准库核对现有数据与清单。保留断言。L11.html 自含三角网格，按 0.01 mm 量化绘制，分解只显示左 D 轴，点选开关、旋转、缩放仅供辨认。Node 模拟画布已生成各视图，未逐浏览器验收。

## 重建顺序

只在副本运行。需要[前轮](../M4LR10_20261217/REPRO.md)及更早各阶段 E 盘研究树、[版本](versions.txt)、env.ps1 中外部依赖目录。Python 使用 -B -X utf8。沿用历史电机 [来源表](sources.json)，未将其当作本轮新增实测。审核包只含本轮增量。

1. 根目录点加载 . ./env.ps1。三个子目录分别按[眼孔](arm/REPORT.md)、[套唇](hub/REPORT.md)、[止退片](frame/REPORT.md)复算。套唇依次运行 hub11.py、short11.py、assembly11.py、screen11.py。眼孔另有 sign11.py。子目录的共同上游为第十轮，局部输入见 [input11.csv](arm/input11.csv)。
2. 主目录 assemble11.py、scan11.py M 输出 L11M。nut11.py 生成 [J11N 四套](J11N.step)和[退件清单](nutRemoved.csv)。cap11.py 用 [J11P 八件](J11P.step)取代 N 的 nut、lock，保留 monobloc、sleeve。access11.py 生成 J11N_fitted 和 J11P_fitted 两份装配 STEP，各含原臂及衬套。同名 CSV 与实体顺序对应。用 [toolPairs.csv](toolPairs.csv) 查 P 铆销轴向工具占位，端部铆头只给成形后形状。
3. audit11.py、fit11.py、mass11.py 分别独立回算载荷、尺寸、质量。fit.csv 的 vm2mid 和 vm1outer 是名义弯曲应力，非实体等效峰。tol 同时用于孔、销直径和端距的对称偏差，忽略对孔中心偏差。质量按 L10R 原位去重，铝与钢分别取 2.70、7.85 g/cm³，N、P 的螺纹环界采用 Ø11/11.02 圆柱占位，无螺纹啮合能力证明。对位后才可能装销。闭孔同心时 P 的名义 0.035 只计两孔和销，装配误差、冲击、预紧不可直接套用。
4. viewer11.py、viewbuild.py、node test.js 依赖第十一轮全部装配及旧版光栅代码。node png.js L11cap.rgba cap.png 等生成预览。Lmesh.txt、rgba 是中间件，不计入归档。

## 失败保留及修订

- nut_initial 下第一次 Ø12 轴段越入螺母 0.10 mm，且 LC 轴与套筒交体积 640.277 mm³。nut_try2 修正轴段并改用后切孔，nut_try3 改为局部先切孔，LC 异常均保留。最终在轴局部坐标用方体完全切除到 s=83，检查剩段首点后端面接合，再整体变换。四轴复查，LC 与 LD 的质量变化一致，RC 与 RD 也一致。未确证初版内核异常原因。前述三目录仅作失败存档。
- cap_initial 的早期铆销名称与既有杆端 rivet 重名，字典合并会漏掉旧件。改用 safetyPin，并在合并前断言标识不相交，重做四组检查。早期结果不作放行依据。
- 退出方向以压盖沿负 s 移动为正，留在轴上的销相对盖向正 s 即槽底移动。最初口头判断方向有误，已按 [84 条结果](withdraw.csv)更正。每个样点几何只表示该位置，末态分离不能证明沿途通过。N 直销横移缺挡，P 的两头不能穿过闭孔。未试折损、成形或磨耗后真实保持。
- 临时中断后检查存量文件和合装日志接续。旧模型与历史故障均保留，失败输出不得与主交付混用。
