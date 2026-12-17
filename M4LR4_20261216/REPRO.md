# L04 复核顺序

本目录解压后，用 Python 标准库运行 python -B -X utf8 gate.py。检查归档指纹、件数、关键计量与内部引用。直接打开 [离线模型](L04.html)，先看中央接头，再点后板细节切换原板、P3、P4。显示量化至 0.01 mm。[按钮记录](display.log) 为 Node 画布模拟，未遍测浏览器。E0 上部 STEP 只含原后板。mesh 前缀 STEP 仅作网格输入。后板预览不替换受载结果。

数值复现须另建副本，保留 E:/Paraxis 完整依赖或重映射。沿 [上一轮](../M4LR3_20261216/REPRO.md) 安装 Python、NumPy、SciPy、OCP、FCL、Gmsh、scikit-fem。PYTHONPATH 依次含 M4LR3_20261216、M4LR2_20261216、M4L_20261216、M4K2R11_20261216 顺至 M4K2R2_20261216。OPENBLAS_NUM_THREADS=1。以下 Python 文件用 python -B -X utf8 运行。sources.json 是外部电机文件的继承索引。

1. tray 内 lock.py、check.py、load.py。motor 内 pocket.py、split.py、auditrear.py、flexrear.py，见各自报告。保留 motor/early.log 的体积误差和两次闭合面网格失败，网格重导有效性另见 motor/auditrear.log。precision/early.log 保留旧角度核查断言失败，按原轴线校正 C/D 对照后重算。import.log 为早期 OCP 数组导入失败，make4.py 已用当前绑定。
2. 主目录 make4.py、join4.py、fit4.py、contact4.py，分别生成独立骨架、宿主总成、分组宿主与内部及工具检查。托架和原件顺序按 readR_E0.csv 关联。再运行 manufacture.py 和 coupon.py。
3. global4.py 仅作更换坡形而保留旧座的对照。用当次 Rsol.npz 运行 precision/estimate.py Rsol.npz L04 和 hole.py，初次双孔日志为 firsthole.log。已将该版 Rsol、Psol、compare、Rstation、Pstation 另存 control 子目录。precision/L04_source.csv 的 Rsol 按 control 定位。precision/estimate.py 无参数输出 I，使用 L03I 原解。
4. stiff4.py R2.5 R1.85，solve4.py、audit.py、section4.py、precision/estimate.py Rsol.npz L04R、hole.py、verify4.py。主目录 Rsol 和 precision/L04R_* 对应新座，Psol 是每坡两段的同座对照。主解与旧座对照各七档，每档 832 组，compare.csv 的 id 仅对应位移峰。两次孔边各 12 档各自控制点相同；主目录 hole.csv 为新座结果。截面与孔边为不同局部模型。verify4.py 直接读 CAD 原支并同时列出反支误差，不以拟合误差选支。
5. weigh.py、independent.py 检查质量、上轮 SHA、后板实体及托架。viewer4.py、viewbuild.py、node test.js、node png.js L04joint.rgba joint.png 等生成视图。Lmesh.txt 与 RGBA 仅为显示中间量。所有自检应在未重写任何结果前先跑 gate.py。非线性接触、加工精度、动态、机器人求解均未验证。
