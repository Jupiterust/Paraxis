# SolidWorks 子 Agent M0-M2 回执

- SolidWorks 版本：2026，revision 34.0.0，server 0.2.0。
- MCP workspace：`E:\MCP\solidworks-mcp\workspace`。
- 当前打开文档：`3D_PCB1_2026-12-14.step.SLDASM`，与 Paraxis 无关。
- Paraxis 目标装配在 `E:\Paraxis\...\Paraxis_O7P7_N16_W0_11配置.SLDASM`。

## 结果

1. 当前服务根目录不允许打开 E:\Paraxis 下的 Paraxis 装配。
2. `top_level_only:true` 会返回无关 PCB 装配，不能用于 Paraxis BOM。
3. 目标装配的材料映射、去重 BOM 和各配置质量属性未能在本次子任务中取得有效结果。
4. 未修改、未保存任何 CAD 原件。
5. 已登记目标目录下的 SLDASM 候选清单，但它只是文件盘点。

## 需要恢复的执行条件

- 重新启动 SolidWorks MCP 服务，并将允许根目录设置为 `E:\Paraxis`。
- 以只读方式显式打开目标装配。
- 读取直接子装配 BOM，再单独读取展开零件，禁止把父装配和子零件相加。
- 对 11 个构型逐一读取质量、质心和惯量。
- 逐项核对材料赋值和默认密度。

本回执不提供任何真实质量结论。
