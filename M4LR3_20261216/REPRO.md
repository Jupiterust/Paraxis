# L03 复核与复现

解压后在本目录运行 python -B -X utf8 gate.py 即可用标准库只读核查 SHA-256、行数与一致性。直接打开 [L03.html](L03.html)，无需网络。预览渲染按 0.01 mm 量化，模型切换替换梁、衬管及内衬，显示质量含骨架连接件，不含托架。[十项按钮测试](display.log) 使用 Node 模拟画布，未遍测浏览器。

重算只在独立工作副本内进行，需 E:/Paraxis 工程树。沿用 [L02 原环境](../M4LR2_20261216/REPRO.md)，依序将 M4LR2_20261216、M4L_20261216、M4K2R11_20261216 至 M4K2R2_20261216 加入 PYTHONPATH，装好 NumPy、SciPy、OCP、FCL、Gmsh 与 scikit-fem。OPENBLAS_NUM_THREADS=1。上游路径与 SHA 校验依赖原机盘符，迁移时另映射。sources.json 仅继承上轮外部原件索引。

1. 分目录 joint、service、tray 依各自报告。上舱定稿为 split 的 23 体，tray 21 体仅为早期记录。旧口初版 body.py、A、B 及 body.log 保留，严禁用于定稿。早期 531 体 B_E0 输出路径被 533 体复用，前一总成文件未保留，初次件数与体积差见日志。后一次改名为 S_E0，body3.py 已同步。原 L02M 原件未动。
2. 运行 seats.py 生成 2、3 号左右共用座及 stiff.py，再用 python -B stiff.py D2.5 D1.85。1、4 号沿用上轮 C1、H4 凝聚块。body3.py 生成 S 与 T，integral.py 生成 I，S、I 均带上舱及宿主。fit3.py、touch3.py、checking.py、check3.py 分别做宿主筛查、S 与 I 的内部相交及工具、总成方向与体积核对。fit 与 clear 是两类不同试验。
3. calc3.py 生成四种梁的同步载荷分析。各 6 档×3 工况组，compare.csv 的 id 只对应位移峰，hip 是两端口外推至同一髋心的位移差，rel 是外推至第二安装点的差。原量 ?sol.npz 命名同 L02M，主档 1.85。U 只作刚度对照。review.py 复核平衡、功、分壁载荷与质量。早期对无贴板 I 汇总空情形失败见 earlyreview.log，现跳过无对应工况的汇总，保留 I 的 bare 行。transfer.csv 的 left_open、right_open 指 −t、+t 壁贴板不分载。section.py 单独计算 I 梁侧及耳根截面。工程结果沿用主假设，budget.csv 最后一列仅为按八机均分余额的等效数，不代表重新称重。
4. viewer3.py、viewbuild.py、node test.js、node png.js L03drive.rgba drive.png 等生成离线视图。临时 Lmesh.txt、RGBA 未纳入归档。结构反力结果、分项资料及源码独立于显示。
