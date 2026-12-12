# Paraxis_KB 治理状态 · V1.1

2026-12-13 已纳入 Git 版本管理。F1 专项结项与后续计划分开登记。监督角色为分析 Agent 2，未代签。下表中 A1 指分析 Agent 1。治理状态与 [数学状态](CURRENT_STATE.md) 分账。

|事项|优先级、负责人、版本|已完成与依据|余项及下一步|JP 授权|
|---|---|---|---|---|
|Git 版本管理|持续 A1 2026-12-13|根 main，见 GIT_SCOPE.md、WORKFLOW.md、tools/stage_backup.py|阶段提交、远端核对和独立备份，保留 D 盘回执|JP 已指定本次目标及长期维护职责|
|四入口|持续 A1 V1.1|START_HERE → CURRENT_STATE → BASELINE → WORKFLOW，已纠正零载侧|重要事件更新，保留原签批|治理已授权|
|来源与授权|持续 A1 V1.1|index/evidence、authorizations、events 三份 JSONL 与 last_check.json|缺失的 A2 记录按原件增补，不能以身份猜测|新实案须 JP|
|冷启动|P0 A1 V1.1|tests/接续访谈与逐题评分.md、任务包访谈.md，真实独立会话复测通过|新角色或变更后按需重抽，未做跨机实测|本地演练已授权|
|独立备份|P0 A1 V1.1|D 盘 Disk 0，与 E Disk 1 分离，backup/PLAN.md、backup_200607.json|每次重要发布检查 D 容量及新成功摘要，未做异地备份|D 已授权，新云端需 JP|
|恢复|P0 A1 V1.1|backup/restore_AB.json、restore_AC.json，A+B 及 A+C 文件级通过|迁机时重核环境及 CAD 外链|本地已授权，实案另批|
|工具与测试|P1 A1 V1.1|tools/kb.py、backup.py、verify.py、restore.py，tests/behavior_tests.json 六项通过|更新工具后重测，单发布者操作|已授权|
|F1-static|P1 A1 V1.1|[A 包历史目录](handoff/tasks/F1-static_20261212T201616+0800/manifest.json)，tests/package_portable.json|结项版查 handoff/tasks 下含 evidence:dual-final 的 F1-static 清单，用包内 verify.py 核验|本地已授权|
|扫描历史|P1 A1 V1.1|index/scan_history.jsonl 和 scan.json，快照恢复对见 snapshots|仅元数据，移动及内容变化数未知。若扫描半写，先保留现场再按上一个匹配对恢复|已授权|
|历史全审及工程验证|P2 各交付方 原版本|index/study_index.jsonl 可定位|按后续研究需要核原件，未全面重审或复开 CAD|新研究按原流程|

独立会话的测试答卷属于治理证据，不计入分析 Agent 2 审核。正式研究停点以原始账和后续放行记录判读。