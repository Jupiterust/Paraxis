# Paraxis 知识维护与 Agent 接续规程

## 角色责任

- JP 决定冻结基准、研究范围和执行授权。
- 数学 Agent 只执行已签批任务，提交原始返回、调用账和停点。
- 分析 Agent 1 独立检查来源、适用范围、证据等级并发布状态快照。
- 分析 Agent 2 保持独立审核关系。报告级引用不登记为第二次原件独核。
- SolidWorks Agent 只执行已授权 CAD 工作，交付原生文件、配置和复开状态。

新研究按提案、两位独立审核、三方一致、正式任务书、同版指纹核对、JP 原始执行授权、数学 Agent 执行、双审核和 JP 裁定推进。技术同意不授予执行权。版本不符时保留任务书、实际入口和双方指纹，暂停依赖执行，核实更正与授权后再继续。 
   
数学 Agent 先查当前停点、任务书、签批、原始计量和监督限额。审核者从 evidence:dual-deps 相对 51组F1同姿静力接载 定位原矩阵 NPZ、向量与误差、原生控制台、调用账和验收 JSON，区分原始返回、严格验收、具名审核和 JP 裁定。CAD 角色查 study_index、cad-close、单位、物理轴及配置放行。
   
## 更新顺序

1. 先保留原始输出、失败记录、替代槽和授权原文。
2. 读取现有状态版本和相关来源指纹。
3. 只在 `Paraxis_KB` 写入索引、事件和摘要。
4. 用临时 `.writing` 文件写入，完成检查后原子替换。
5. 运行 `kb.py check`，再更新 `CURRENT_STATE.md` 或交接包。
6. 在 `events.jsonl` 追加事件，注明时间、来源、影响和未决。

原始研究目录、矩阵、向量、源代码、日志、CAD 和授权文件不得由知识维护脚本改写。

## 来源与证据规则

`index/evidence.jsonl` 是选定来源的索引，不是证据替代物。记录 `id`、相对路径、用途、字节数、SHA-256、直接核验或继承引用状态。文件索引、报告阅读、原件复算和正式验收分开表述。

预算以原研究调用账为准。LP、求根、显式几何、算术校正、静力回验、合成测试和 CAD 不互相折算。失败、重试和替代调用保留原计数。知识维护不写入数学总账。

## 启动模板

```text
角色与实例
我作为 [角色]，可访问 [工程根目录／交接包]。

当前依据
已读 START_HERE、CURRENT_STATE、BASELINE。当前状态版本为 [时间／事件]。

已确认
模型 [ ]，当前停点 [ ]，证据等级 [ ]，预算 [ ]。

下一动作
允许动作 [ ]。仍需 JP 授权或三方审核的动作 [ ]。

未取得原件
[路径、影响、是否阻塞当前工作]。
```

## 结束与交接模板

```text
完成事项与原件
[相对路径、调用 ID、审核范围]

未完成事项
[失败、未落盘风险、未知、冲突]

预算
[实测、失败、替代、封存和余额，按原类别]

当前状态
[状态版本、待审、待授权、下一允许动作]

运行进程
[无，或进程标识、监督和接管方法]
```

## 冲突和恢复

同名异指纹、旧快照与新状态、缺失原件、角色署名和计量差异都追加到 `events.jsonl`。涉及冻结基准、授权、计量或实质技术裁定的冲突交 JP。知识维护者不能把摘要自动升级为授权或验收。

已有状态发生变化时，旧快照只作为历史事件保留。不能用复制进来的旧文件回滚当前状态。缺失关键原件只影响依赖它的结论，无关工作继续进行。

## 检查、备份与接任

```powershell
python -X utf8 E:/Paraxis/Paraxis_KB/tools/kb.py scan
python -X utf8 E:/Paraxis/Paraxis_KB/tools/kb.py check
python -X utf8 E:/Paraxis/Paraxis_KB/tools/kb.py selftest
python -X utf8 E:/Paraxis/Paraxis_KB/tools/kb.py coldstart
python -X utf8 E:/Paraxis/Paraxis_KB/tools/kb.py handoff
```

治理验收与本地异盘快照见 GOVERNANCE_STATE.md。`Paraxis_KB` 入口和索引可以恢复治理流程，不能替代未复制的矩阵、向量、CAD 或完整历史原件。

## 外部 Agent 交接

交接包由 `handoff/current_minimal_package.json` 描述。接收方先读四份核心文档，再按 `evidence.jsonl` 打开任务相关原件。包外原件缺失时，交接方只能继承引用范围，不能声称完成独立核验。

## V1.1 本地交付

Python 3.12 标准库。单一发布者维护。以正式入口原 SHA-256 为底稿，使用 tools/kb.py 的 publish_if_unchanged 发布，append_jsonl 按唯一事件 ID 追加。同一 ID 内容冲突时停该项，先核实来源。若 .writing 存留，确认进程已退出，保留文件和原入口，比较前版快照再恢复。历史研究的 .writing 只读保留。scan 采元数据，check 查选定路径与摘要，selftest 和 coldstart 只作本地自检。

从工程根运行下列命令。handoff 单独运行仅生成导航清单。带任务参数才生成可携目录，须同时交付其 manifest.json 原摘要。目录可搬迁，长路径建议短根。备份只从正式 E 盘工程运行。恢复步骤见 backup/PLAN.md。

```powershell
python -B -X utf8 Paraxis_KB/tools/kb.py handoff --task F1-static
python -B -X utf8 Paraxis_KB/tools/backup.py
```

dual-deps 的 346 个键中 75 个以 E:/Paraxis 为根，另 271 个以 51组F1同姿静力接载 为根。工具 mapped_source 在当前副本中重定位，两种键均保留原件原字节。恢复时遇到其他盘根或越界路径停止并检查。 
