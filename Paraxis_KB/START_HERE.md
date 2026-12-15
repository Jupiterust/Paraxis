# Paraxis 知识入口

更新时间为 2026-12-15，维护者身份为分析 Agent 1。

JP 的长期目标是让双足轮腿机器人按指定目的地自主移动约 1 km，根据环境选择足式、轮式或主动连续切换。来源为 JP 项目初始化协议 §1（会话交接，工程目标尚未实现）。

**阶段收尾** 由分析 Agent 1 负责根仓库 Git 提交、授权范围内的推送核对和 D 盘独立备份。按 [维护规程](WORKFLOW.md) 的 Git 章节执行。

## 首读顺序

1. [CURRENT_STATE.md](CURRENT_STATE.md) 查看当前主线、停点、预算和下一动作。
2. [BASELINE.md](BASELINE.md) 查看冻结模型、质量口径、坐标和证据分级。
3. [WORKFLOW.md](WORKFLOW.md) 查看维护、接续、冲突和交付规则。
4. 按 `index/evidence.jsonl` 中的相对路径打开必要原件。

## 项目位置

- 工程根目录 `E:/Paraxis`。
- 主要数学研究目录 `first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B`。
- 本知识入口 `E:/Paraxis/Paraxis_KB`。
- 全项目元数据清单为 [index/files.csv](index/files.csv)。本轮只对选定证据直接计算 SHA-256，其余文件记录元数据。
- 历史研究目录索引为 [index/study_index.jsonl](index/study_index.jsonl)。它只定位研究目录和状态，不替代目录内原件。

## 当前身份与权限

本入口服务于分析 Agent 1 的独立审核和知识维护。JP 是最终技术决策与研究授权人。数学 Agent 只执行已签批任务书。分析 Agent 2 的记录保持独立引用关系。SolidWorks Agent 只在已授权 CAD 范围内工作。

知识维护授权包含只读盘点、选定原件指纹、索引、摘要、合成检查和接续包导出。知识维护本身不产生数学调用、LP、求根、姿态搜索、CAD 修改或研究授权。

## 当前主线提示

迁移后使用本文件父目录的上一级作为工程根。治理进度见 [GOVERNANCE_STATE.md](GOVERNANCE_STATE.md)，实案停点优先核对 CURRENT_STATE 首段。

当前主线为 O7P7–N16–W0 的[机械工程化与质量闭环](../M4F_followup_20261215/REPORT.md)。M4-F 续研 F2 已复核三套固定姿态。四耳单杆含预留 28.510 g，支座、压配、防脱和含轴质量口径仍待解决。暂缓制造。

前序 F0→F1 研究沿革如下。[JP 已批准指定直线的 ±51° 数学窗](plans/JP_F0-F1_指定路径角窗批准_20261213.md)，首批任务书 v1.0 获 A1 技术同意与 A2 附条件同意。[JP 已选 N-A](reviews/F0_F1_batch01_20261213/JP_N-A裁定与分析Agent2任务书审核意见_20261213.md)，JP 已接受 03 纯空行为，批准正式净等待双钟同步排除、离线准备单列和监督器独立立项。JP 认可 78 项规划。v3.2.1 工程 V1.1 单次授权已消耗，E0 通过、P01 清册首错、P02 封存，禁止重放。v3.2.2 V1.2 退回后已由 v3.2.3 V1.3 补正。v3.2.3 两项正向验证通过。恢复批 G0 已通过，JP 已批准 G1 九点有限成果归档。[G2 指定直线连续区间证书](../F0F1_G2_01/REPORT.md) 已由 JP 正式批准结项。[S 全路径准静态承载](../F0F1_S_01/REPORT.md) 已由 JP 正式结项。[J 完整格力连续接续](../F0F1_J_01/REPORT.md) 已由 JP 正式结项。[九点结果与证据](reviews/F0F1_resume_20261214.md)。前序定姿键为 A/F1/+16mm/W0/51。F1 独立几何已通过。C-Z、D-Z、C-P 及 D-P 定姿静力端点已有审核证据。D-P 右足保守正载下界约 0.99999998 N，低于 1.0 N。零载至正载的同姿态格力凸组合已由分析 Agent 1 在各自后端内审核。旧脚本下界保护有误，详见 CURRENT_STATE。JP 已[正式批准 F1 双后端专项结项](reviews/F1_BCD_20261213/JP_F1双后端正式结项裁定_20261213.md)，接受 A 包签批时序例外。首批同版资料及放行条件见 [当前状态](CURRENT_STATE.md)。足轮完整切换及机械安全仍待另行研究。

当前数学总账为 12,530／24,000 次，剩余 11,470 次。此前封存额度不自动转入新任务。

## 维护命令

```powershell
python -X utf8 E:/Paraxis/Paraxis_KB/tools/kb.py scan
python -X utf8 E:/Paraxis/Paraxis_KB/tools/kb.py check
python -X utf8 E:/Paraxis/Paraxis_KB/tools/kb.py selftest
python -X utf8 E:/Paraxis/Paraxis_KB/tools/kb.py coldstart
python -X utf8 E:/Paraxis/Paraxis_KB/tools/kb.py handoff
```

这些命令已在本环境运行。它们只读研究原件，生成物写入 `Paraxis_KB`。

## 重要识别规则

摘要、指纹清单和审核报告分别保留其证据身份。文件已索引不等于内容已读。哈希确认字节身份，不单独证明数学正确性、授权真实性或审核独立性。旧失败、替代槽、未知和未决均长期保留。
