# Paraxis 根 Git 仓库

2026-12-12 于 `E:\Paraxis` 初始化，主分支为 `main`。从 [Paraxis_KB/START_HERE.md](Paraxis_KB/START_HERE.md) 进入知识库。

## 范围

根仓库记录工程工作文件、CAD、矩阵、向量、日志、研究源码、授权资料、知识库和交接包。保留原始失败证据和研究目录的 `.writing` 残件。按 `.gitignore` 排除 Python 缓存、编译产物和系统噪声。Git 不记录空目录。根目录 `.gitattributes` 禁用自动换行转换，维护历史指纹所对应的字节。

## 旧仓库

根仓库按普通文件收录以下目录的现有工作树，包含初始化时未在旧仓库跟踪的工作文件。未添加子模块。两个旧仓库的内部元数据保留在原位，历史各自独立。

|目录|初始化时的旧仓库 HEAD|
|---|---|
|`plan`|`90c275e892a2c9e20c2ef4a6225bb970a9a9d8ee`|
|`plan/example1/RM2024_Reborn_LegWheel_Chassis`|`77e8b66d3628571b45879f5c3c9e49f3f593096e`|

从上述目录内部直接调用 Git 会选中相应旧仓库。维护主工程时从根目录操作，提交前检查 `git status --short` 和 `git diff --cached --stat`。根仓库的克隆包含旧仓库工作文件。需要旧版提交史时，另保留两个旧仓库各自的 Git 历史。

## 迁移

为长中文路径选择短的目标根目录。Windows 初次克隆可使用 `git clone -c core.longpaths=true <仓库或主工程.bundle> <新目录>`。保留独立备份及原件 SHA-256 清单，迁机后按知识库规程核查环境和路径。现有 KB 分层备份排除 `.git`，后续版本变更后须另存更新的 Git 历史。初始化时根仓库未设远程，未上传。提交不会改变技术验收、研究授权或数学计量。

## 2026-12-13 起的维护约定

JP 指定 GitHub 远端 [Jupiterust/Paraxis](https://github.com/Jupiterust/Paraxis)，主分支 main。首次推送时仓库公开。维护者为在任分析 Agent 1，按 [阶段提交和备份规程](Paraxis_KB/WORKFLOW.md) 在重要阶段归档稳定文件、核对发布版本并独立备份。D 盘回执关联根提交与两套旧历史。旧快照的 SHA256SUMS.txt 只对应其发布时点。请勿把历史清单用于判断后续合法修改是否损坏。
