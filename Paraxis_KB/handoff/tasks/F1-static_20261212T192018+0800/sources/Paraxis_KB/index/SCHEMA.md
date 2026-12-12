# Paraxis_KB 结构化字段约定

## evidence.jsonl

每行对应一个稳定原件标识。`id` 使用 `evidence:<name>` 命名空间。`relative_path` 相对于 `E:/Paraxis`。`purpose` 说明用途。`digest_status` 区分本轮直接核验和继承索引。`available` 表示当前路径可读。存在时记录 `bytes` 和 `sha256`。原件内容和正式证据等级仍由原研究文件决定。

## study_index.jsonl

每行对应一个研究目录或任务入口。`id` 使用 `current:`、`history:` 等命名空间。`purpose` 说明研究对象。`status` 是定位摘要，不能替代正式结项或授权记录。

## events.jsonl

事件追加记录使用 `event_id`、`time`、`kind`、`status`、`scope`、`result` 和 `sources`。冲突使用 `kind=conflict`，登记影响和最终裁定者。事件不删除旧记录，也不自动改变授权。

## authorizations.jsonl

授权记录使用 `id`、`status`、`type`、`scope`、`relative_path` 和 `limits`。技术同意和研究建议不能填成 `execution_authorization`。新槽、替代槽和新研究范围需要明确的新授权。

## 生成物

`files.csv` 是全项目元数据盘点。`scan.json` 是最近一次盘点。`scan_history.jsonl` 保留不同时间的盘点观察。`last_check.json` 是选定证据指纹检查结果。它们都不能替代原始调用账。
