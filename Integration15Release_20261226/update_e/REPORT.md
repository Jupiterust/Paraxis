# Integration15 电气增量核对 · SYS20 与 RevQ 工作截面

**截至 2026-12-26 10:37，独立驱动包仍为 C19，供电正式包为 RevP。另有整合评审包 Paraxis_SYS20.zip。** 供电 RevQ 目录已建立，未见同名正式 ZIP。现有结论保持 OPEN，valid 和 enable 均为 0。无实测签收、接线、烧录或控制命令。

[SYS20 摘要](sys_package.csv) 已核 445 个载荷，清单集合、摘要与解压均通过。SYS20 保留原 C19 和 RevP，无固件变更。新板为合板评审候选，不能作为现场装配证明。

- [十二轴](sys_axes.csv) 与 I14 物理映射一致，R1、R2、R3 的逻辑口与物理口交叉，极性均未证。四髋改为 H20，反查其网表中 JNET、JFB8A/B 等仍与 C19 对应。H20 将 BR16 并入，FD_PRE 与 FD_POST 改走板内，JFS、ZBJ3 禁装。旧表的四对 X108/109、133/134、158/159、183/184 外线仅属原板，不可用于 H20。PA20、AB20 的 16 个双路许可触点对应四块 H20 的 ZBJ5，A 至 1/2、B 至 3/4。123 条配电芯线的防错键仍 TBD。R1、R3 未重画且未验证驱动对端，两踝独立切断仍缺证。
- [四个网络变化](sys_delta.csv) 仍存在。SYS20 以 CX19 对比 RevP 内保留的 External18，并采用八条 150 mΩ 馈线候选。RevP 新增的 PX19 同样采用这八条候选，但 SYS20 控制线束仍从 FXIN 直至四个 FX 首脚，PX19 定义为经 FX19 后的 AFTER_R。两张表须指定互斥配置并分别验收，不能拼接。另须区分 JFS 内线变更与这四个辅助支路差异。
- H20 的 ZBJ7.3、ZBU8.12 和 ZBRC2.1 同属 BR_EFT。ZBRC2 仍为 4K7 上拉至 BR_V5，未见断线误报已消除的证据。不能凭合板免除 C19 的 767、2815 低读回归，未声称在 H20 硬件复现此逻辑。
- [RevQ 工作截面](q_preview.csv) 所取七份主板和 External19 表与正式 P 对应件字节相同。新 18 表列有 Cell20、Cut20、Brake20、Guard20、冷板、FX19 和人工复归，阈值及时序均未作为控制定值。已有工作文件可变，正式归档发布后必须另核，不能把草稿视作 Q 定版。

用 python -B check.py 作独立表内校验。保持同级 electric/cases.csv，在原工作站执行 python -B audit_update.py 可从三份 ZIP 复查。脚本还会检查 RevQ 工作表，若上游已经修订，原始截面摘要仍保留，差异需单列。另设环境变量 I15_DRIVE 和 I15_SUPPLY 可定位到驱动 outputs 和供电工作根。
