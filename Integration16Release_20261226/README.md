# Paraxis · Integration16

[审核报告](REPORT.md) · [三方接口](handoff.md) · [样件验证](validation.csv) · [交互图](Integration16.html)

本目录为 I16-C 离线集成摘录。主机接收和队列核心用于软件在环研究。五组长会话完成排空，六组整机新增闭环仅两组通过，四组反号横扰超压，三组伴随 RN2 限幅。联调接口、轴端实测和承载保护仍有开放项，不放行实机。

运行 python -B check.py 核验发布摘要，python -B audit16.py 复算控制与整机关键表，node check16.cjs 复核页面。子报告中的完整复现脚本、原始波形及外部来源单独存档，完整包及交接包指纹见 ledger.json。
