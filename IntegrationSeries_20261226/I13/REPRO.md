# Integration13 复核与复演

请在完整审核包的独立副本操作，禁用 Python 优化模式。两份压缩包各有内部 SHA256.txt。完整包使用 Windows x64、Python 3.12.6、NumPy 2.2.6、Numba 0.65.0、MuJoCo 4.2.0、Node。入口验证不需要连接设备。

* python -B verify13.py 核查本包所有登记件。完整包加 --tables，重算离线逻辑、344 条曲线全分辨率指标和图表，运行 Node 的选项与视图测试及合成时钟异常测试。交接包无 DLL 和大曲线，执行普通校验。
* 可在副本用 Zig cc -std=c11 -Wall -Wextra -Werror -O2 -shared guard13.c -o guard13.dll 重建主机观察器。重建后 DLL 散列可能因工具路径与版本变化，先核验原包，再用 python -B audit13.py 比较结果。无 MCU 烧录、硬件和外网入口。
* 回放另需 D 盘 Integration11、12 原归档解压至同级目录或设置 I11_HOME、I12_HOME。使用 physics/branch13.py、hips13.py、bound13.py、corners13.py、split13.py 依次只读比较曲线，另在副本加 --write 才重建表和数组。branch13 中先检验 I12 的清单摘要。逐轴复演使用同一个积分器，把控制掩码从 6 列改为 12 列并以 R1 双轴对照回归。所有数组前 12 列的含义见 physics/REPORT.md。split.npz 后 12 列顺序同 mapping.csv 当前方案。余表后 6 列为 F1、F2、F3、R1、R2、R3，1 为保留入口净矩，0 为移除。重建后 python -B audit13.py --write、python -B view13.py --write 及 node check13.cjs。完整包自检无需重新积分。
* 外部原件核查依次在副本运行 electric/audit13.py、audit13.py --external、sync13.py、delta13.py、pack_check.py --N。前两项对应 C17/C18、RevM 和 I11，后三项对应 MJ16、C19 和 RevN 的增量。源位置见脚本。delta13 的工作树截面以 extra_packages.csv 核过的包内文件为准，源版本变化应独立登记。各团队正式原包不随本包分发。
* 回填接口和保护范围见 handoff.md。控制序列全程使用离线标记。无实测记录，不能据此开展实机测试。清理记录和恢复方法见 CLEANUP.md。
