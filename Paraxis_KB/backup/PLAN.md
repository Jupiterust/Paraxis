# 本地异盘保护和恢复规程 · V1.1

JP 在本会话批准 D 盘三层备份和恢复。2026-12-12 Get-Partition 确认 E 为 Disk 1，D 为 Disk 0。初始盘点只见工程根 Paraxis_KB.zip（184497 字节，同盘），未取得其独立恢复验证。未盘查私人存储或推定不存在其他副本。D 盘约 100 GB 可用，按当前版本每次完整快照加 A/B 恢复预留约 3 GB，另做全恢复再留约 3 GB。每次先查实际容量，历史包累积会使 A 层增长。

|层|内容与映射|更新建议|
|---|---|---|
|A_KB|全 KB，含工具、测试、清单和不同版本交接包。保留 Paraxis_KB 目录|重要发布后|
|B_key_research|按最近 F1 包、证据和授权引用取当前原件，目录引用展开。sources 下为原工程相对路径|关键节点后，先更新任务包|
|C_full_engineering|全工程文件，KB 由 A 覆盖，排除 .git 和 __pycache__，保留研究 .writing 与 CAD|阶段归档和环境迁移前|

当前脚本一次生成三层，不自动调度。Windows、PowerShell、Python 3.12。先从 E:/Paraxis 执行 WORKFLOW 的 check、任务导出、backup.py。新时间戳和进程号独立目录，逐文件对比源、复制件 SHA-256 和字节，A、B 还原后再核，运行恢复目录内的 check、selftest、coldstart。各层 backup_manifest.json 按原相对路径定位。不可把分时复制当作卷快照，应选交付稳定窗口，并对照任务包截止和各层时间。运行失败查 failed.json、started.json 或缺少成功 summary 的目录。保留旧版与故障现场，修正后用新目录重跑。脚本首次创建目录前的失败查控制台记录。

## 恢复

先比对外存交付摘要与 backup_summary.json 和三层清单。仅使用 passed=true 的版本。若原工程丢失，从该版 A_KB/Paraxis_KB/tools 取 restore.py。以下为已验全恢复示例，后续换成目标快照。省略 --scope full 可作 A+B 快速恢复。脚本只写 D:/Paraxis_Backups/drill_时间/Paraxis 新目录，失败保留 restore.json。切勿将演练目录作为正式项目。

```powershell
python -X utf8 Paraxis_KB/tools/restore.py D:/Paraxis_Backups/20261212T200607+0800_28652 --scope full
```

逐件复核原标识和恢复件，检查 restore.json。进新根后从本地 Paraxis_KB/START_HERE.md 读起，运行相对路径 python -B -X utf8 Paraxis_KB/tools/kb.py check。研究源码的 E 盘路径按旧根映射，迁机后先核版本、运行库、CAD 外部引用与授权，未经放行不启动研究。对比恢复时间后的增量、待写文件和原生流水，单独裁定正式切换。

## 实测及保留

- 20261212T185006+0800 首轮复制完成，恢复 check 缺 D-P 回验 JP 摘录，失败。详见该目录 restore_test/restore_test.json。
- 20261212T192030+0800 第二次在 B 层以文件方式打开完整凸组合验收目录触发 PermissionError。现场只有 A 层清单，未生成成功摘要。依据当次终端和目录回查补记。
- 20261212T200607+0800_28652 修复后 A/B/C 为 1072/920/7725，字节为 91961406/78933469/1839372477。恢复前先核对 A、B 所列全部文件，再跑三项命令均 0。恢复目录访谈另记。独立全恢复 drill_20261212_200727_330055 的 A+C 共 8797 文件均核对通过。
- 以上快照记录文件内容和路径。空目录、NTFS 权限、安装环境、许可证、CAD 装配复开及求解器执行未验。D/E 同机，设备整机故障、勒索和失窃仍有共同风险。异地或云端待 JP 指定和授权，未上传。
- 20261212T201506+0800_14224 发布复验未通过。已复制 A/B/C，恢复时新增的任务依赖检查对 75 条绝对路径未重映射，check 返回 1。该版不得用于正式恢复。后继工具按 Windows 路径解析并重映射到还原根，保留原件字节。

## 2026-12-13 补充

重要阶段从正式根调用 tools/stage_backup.py，联动该文件备份流程和 Git 历史备份。参看 [规程](../WORKFLOW.md)。D 盘 git_ 目录的 receipt.json 关联提交、bundle 摘要、文件快照和恢复结果。早期没有 receipt.json 的手工归档按其原清单核对。GitHub 远端另行维护，不覆盖未提交文件、空目录及旧仓库独立历史。
