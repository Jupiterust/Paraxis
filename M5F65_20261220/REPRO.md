# M5-F65 复查与增量归档

## 只读复核

工作目录 E:/Paraxis_Work/M5F65_20261220，正式目录 E:/Paraxis/M5F65_20261220。审核包解压后单独运行 python -I -B -X utf8 gate.py 即可核包内 SHA256 和关键汇总。此检查不导入工程模型。node test.js 在 Node 的模拟 DOM 切换九页并定位极值，不含真实浏览器渲染性能。输入 439 项按原工程相对路径记录，已消去 14 个带 .. 的重复位置。包内不含祖代全部工程与软件环境。

## 研究重建顺序

限获准工作副本。Windows PowerShell，Python、SciPy、NumPy，BLAS 单线程，禁字节缓存。历史代码依赖 E:/Paraxis。每个 ps1 后恢复工作目录。下列是来源关系，重复运行会产生新调用，勿在归档上执行。

- baseline、touch、center 各自见 REPORT.md。center 原报告止于 99 个双邻。分析 Agent 1 后续用 extend65.py 产生 supplement.ps1，X17 和 X19 各 4 进程，用原 V 输入补齐。最终读数优先 R，其次 V，最后 X，按索引读取，不把不同批次相加为新位置。原 final.py 的计数仅适用于扩展前。continuity.py 输出 whole 两表，check65.py 还需下述 physical.csv。
- setup65.py 生成双位置输入，solve.ps1 stat 3。aligned.py 产生独立对照，aligned.ps1 A 2。fill.py 及 sparse.ps1 B 3 留下首次补算。direct.py 和 dyn.ps1 L17、L19 各 2。newton.py 生成 C 输入，实际 full.py 的替换条件已根据 F63 包含 e61 的字符串修订，复演应保留包内 full.py，首版断言失败留在 *.first。full.ps1 C 4。重用索引 221 的 B/C 为无横移原钟 1732 拍，勿与 stat/221 混淆。
- ladder.py 产生 D 输入，ladder.ps1 D 4、next.ps1 E 4、sweep.ps1 F 4。regular.py 构建 G 输入及数值阻尼，regular.ps1 G 4。收敛标准未放宽。slower65.py 重建参考输入与 H/I 的 26/39 间隔，regular.ps1 H、I 各 4。neighbors.py 对应 full.ps1 N 4，local65.py 产生 J、K，再以 full.ps1 分别 4 进程。J 是 39 间隔四邻，K 是 26 间隔前两邻换初值。audit65.py 产出 physical.csv。check65.py 合并中心与邻拍。
- feedback65.py 排列 4 组各 5 拍，tan.ps1 T 4 仅取内拍响应。iterate65.py、full.ps1 U 4、recheck65.py 为名义转子。highiterate65.py、full.ps1 V 4、highrecheck65.py 为 1.1 倍转子。joint/V 与 center/V17、V19 按目录独立计量。两种试算共用固定边界，单独复算内拍，不能拼接外段。
- book.py 汇集 poses 和 calls，26 个异常用原始日志 START 对应，dx 只计打印次数。早期脚本替换断言、编码名及工作目录命令错误均在相应工作进程启动前，未加正式计数。touch 早期中断见其专表。sources65.py 核来源，view65.py 生成图。prepare_release.py 依据上轮发布器生成一次性本地发布入口，反复执行会因版本检查或同名保护停止。D 盘增量含输入、更新前知识文件、更新后索引与审核包，未验证脱离历史工程独立执行求解器。没有推送 Git。
