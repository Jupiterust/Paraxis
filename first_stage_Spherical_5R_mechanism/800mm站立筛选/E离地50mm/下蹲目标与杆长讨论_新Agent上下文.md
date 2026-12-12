# 给新 Agent 的上下文 · Paraxis 下蹲目标与杆长讨论

我在做 Paraxis 的双球面 5R 并联腿。目前已完成固定倾角的平面仿真和共面 CAD 装配。我想和你独立讨论下蹲目标、五杆比例和输入行程，再把结论带回原线程继续数值优化。原 CAD Agent 负责 SolidWorks 实体和复测，本轮先讨论几何、运动和需要确认的指标。

这是一份独立的交接。所需的设计条件、数据和计算示例都在本文中，可以整篇复制到新对话。

## 机构与现有基准

- 两组球面 5R 共用球心 O 和公共主动轴 X。α 为从各侧中间被动轴 J2／J4 到中央输出轴 J3 的轴间锐角，β 为同侧主动轴 J1／J5 到 J2／J4 的轴间锐角。第一组 B 版两侧 α=60°、β=50°，已冻结。第二组现用两侧 α=65°、β=45° 的同向分支，6 mm 输出法兰朝内装在外侧 M3／M4 上。两台内侧电机相向端面相距 32 mm，外侧与内侧每边相距 19 mm。电机仿真包络为 Ø106×40 mm。第二组已完成本轮仿真实体。
- 平面阶段固定 θ₁=θ₂=90°。第一组 J3 的物理输出方向沿 OC，第二组 J3 的物理输出方向沿 OD。OC、OD 是下部五杆的两根输入杆，均通过 O。下文使用点对来表示杆长，以免与球面机构中同名的 L1、L2 混淆。
- C–P–E 为一根刚性连续杆。DP 在 P 与 C–P–E 铰接。DP 与 C–P–E 主体中心线以及 C、D、P、E 铰心共面，在 CAD 中为 X=0。所有下部横销轴平行公共 +X。D 用居中叉耳，P 用 DP 双耳夹住 CPE 单耳。当前共面装配中的下部尺寸由铰心参数驱动。
- 正常站立目标是 **O 离地 800 mm**。E 是脚掌铰心，暂定离地 **50 mm**，且在 O 正下方，因此站立 **OE=750 mm**。平面坐标以 O 为原点，前向和竖直向上为正，站立 E=(0, −750) mm。平面前向与 CAD 公共 X 是两个不同的方向，X 是平面法向。
- 物理输出方位 γ 从竖直向下量起，向前为正。110 mm 方案的站立 γ₁=−70°、γ₂=+65°。当前计算把第一组站立对齐到 B 版已验证的 CAD 方位中位。该中位的 B 版 J1、J5 CAD 主动角分别为 47.139785°、11.633210°。B 的 CAD 运动学 w 符号与实体 P₃ 朝向相反，计算 OC／OD 时用从 O 向外的物理射线。该符号转换改变绝对相位，方位角增量保持同号。固定 θ=90° 时，同组两主动角按公共 +X 正向各增加 Δγ。

## 当前杆长和下蹲复算

| 站立候选 | OC／OD（mm） | CP／PD／PE（mm） | 站立物理方位 γ₁／γ₂ | C、D 的水平跨度（mm） | 原地下蹲行程（mm） |
|---|---|---|---|---:|---:|
| 已装配的短输入杆 | 110／110 | 359.92／378.88／359.92 | −70°／+65° | 203.06 | 约 38.60 |
| 较长输入杆候选 | 175／175 | 354.73／378.99／354.73 | −70°／+55° | 307.80 | 约 62.45 |

原选型先满足站立 800 mm，并选一个短输入杆方案验证整腿干涉。当时尚未设最小下蹲深度。110 mm 方案的 CE=CP+PE≈719.84 mm。它在站立时只把 C 放到 O 下方约 37.6 mm，因此站立腿长主要由下部杆件承担。此前试算把 P 取在 CE 中点。P 的位置和各杆长可继续优化。

当前第一组 β、α 固定。两组方位筛选都采用相对各自站立中位的 ±20°。第一组已有相对 B CAD 中位的 ±20° 几何验证。第二组的 ±20° 为初轮假设。两者的实机限位及安装相位仍须另查。若改变站立方位，要核对它相对 B 已验证绝对行程的位置再计算可用的正反向余量。

以 0.05 mm 的位移步长细扫原地下蹲，110 mm 方案在约 38.60 mm 处第一组方位变化已达 −19.99°。到 38.65 mm 时约为 −20.02°，越过当前筛选边界。下一点的平面闭环仍有解，杆身中心线简化间隙仍为正。175 mm 候选在约 62.45 mm 处也先触及第一组 −20°。它尚未做实体扫查。早期 CSV 以 0.25 mm 步长导出的相应结果为 38.50、62.25 mm。

| 两组方位窗口 | 110 mm 候选原地下蹲 | 175 mm 候选原地下蹲 |
|---|---:|---:|
| ±20°，当前计算口径 | 38.60 mm | 62.45 mm |
| ±30°，仅数值敏感性 | 57.45 mm | 92.15 mm |
| ±40°，仅数值敏感性 | 75.20 mm | 119.70 mm |

较宽窗口只改变方位限角，保留各自站立相位和杆长。数值筛选使用半径 53 mm 的电机投影加 5 mm 试算余量，对 C–E、D–P 两段杆的中心线检查。原地下蹲时暂按 E 铰心距地面始终 50 mm。较宽行程是否可用于实机，要看两组实际配合、相对扫掠和电机限位。

110 mm 方案站立的平面铰心坐标单位为 mm，分别为 C=(−103.366, −37.622)、D=(99.694, −46.488)、P=(−51.683, −393.811)、E=(0, −750)。在站立高度附近，当前筛选得到前移约 153.75 mm、后移约 164.75 mm。前移 100 mm、后移 100 mm、下蹲 30 mm 时，两组相对站立方位变化分别为 (+11.12°, +4.76°)、(−4.07°, −10.43°)、(−15.53°, +13.43°)。175 mm 候选的站立高度单向行程约为前移 177.25 mm、后移 195.00 mm。这些是各自单向路径的几何结果。

作为理想静力对照，当站立 E 点受 100 N 竖直向上载荷时，两个候选的每组方位广义力矩幅值约为 5.99、10.60 N·m。这是单组两台同步主动输出的合计，当前载荷对照只计 E 点外力。

## 已验证的范围

- 共面版已在 SolidWorks 回读 C、D、P、E 位置及 DP、CPE 主体圆柱轴线。按当前 110 mm 尺寸，在 1,636 个路径位置做了包络扫查，并对站立、伸展 35 mm、下蹲 38 mm 做原生实体复测。新版 D／P 接头未见新增交体。原 B 两处已知轴向微交体保留在历史记录。
- 当前 D 居中叉到 DP 单耳的最小间隙为 0.320 mm，P 双耳到 CPE 最小 1.200 mm，全腿最小非配合净距 0.080 mm，位于第一组 J3 销头与 C 转接叉。三项为现行 110 mm 版本的 CAD 读数。
- 共面改版保留了现行铰心和轨迹，所以当前平面雅可比、单位载荷和速度换算可以沿用。质量和惯量采集模板已准备，计划在下蹲目标和候选杆长明确后再推进动力学。
- 110 mm 是 O 到 C 或 D 的铰心半径。CAD 里看到的 `FL_OC_fork`、`FL_OD_fork` 只负责输出面到 C 或 D 的连接。两组输出面距 O 约 84.562 mm，当前连接段约 25.438 mm。若改变 OC 或 OD，需一起更新下部杆长、站立方位和扫掠，原 CAD 间隙只适用于原几何。

## 请先与我讨论的决策

1. **目标下蹲高度。** 先明确希望 O 从 800 mm 降到多少，并确认是原地下蹲还是允许 E 相对 O 前后偏移。现在 700 mm、即下蹲 100 mm 只是讨论例子。若 E 仍在 O 正下方且鞋底姿态一样，O 降到 H 时，平面模型中 E=(0, 50−H) mm。
2. **保留多少前后行程、可容许多大跨度。** 我希望看清延长 OC／OD 对 C、D 的水平跨度、传动角和静力的影响。前后各 100 mm 是当前样件已用的姿态目标，可以作为比较基准。实际最低要求请与我确认。
3. **怎样筛杆长。** 在当前 ±20° 行程下，比较调整 OC、OD、P 在 CE 上的位置及站立方位能满足多深的下蹲。把扩大输出方位范围单列成假设方案，说明它需要补哪段 CAD 行程验证。优先反算数值，选出少量候选后再交原 CAD Agent。

可从下面的约束起步。给定站立 C、D、E 后，设 P=C+t(E−C)，其中 0<t<1。于是 CP=t·CE、PE=(1−t)·CE、PD=|D−P|。每组候选用同一个装配分支验证站立到目标下蹲的连续路径，并比较两组角度需求、站立水平跨度、与电机包络的间隙、闭环死点或传动角，以及同一载荷下的方位力矩。现有搜索取 OC／OD 90～300 mm 的 11 个离散尺寸，站立方向距竖直向下 40°～70°，t=0.50～0.95。这些范围是初次搜索设置，可以按讨论结果扩展或收紧。

希望你先给出对当前浅蹲原因的独立判断，再与我确定目标和比较方法。后续数值方案请给我一张可带回原线程的表，至少列杆长、站立相位、最小 O 离地高度、各组角范围和主要代价。

## 可直接运行的平面复算示例

下面用 Python 标准库重建杆长、站立分支和下蹲极限。修改最后的候选参数即可试其他摆角、杆长或 P 的位置。站立前向为 x，向上为 z。对目标 E 先求圆 (OC\) 与 (CE\) 的交点 C，再按站立时相同的 CP／CE 比求 P。最后求圆 (OD\) 与 (PD\) 的交点 D。三个符号保持与站立一致，以便沿原分支分析。

```python
from math import atan2, cos, degrees, hypot, radians, sin, sqrt

STANDING_E = (0.0, -750.0)
FOOT_JOINT_HEIGHT = 50.0
MOTOR_SCREEN_RADIUS = 58.0


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def sub(a, b):
    return a[0] - b[0], a[1] - b[1]


def scale(a, s):
    return a[0] * s, a[1] * s


def cross(a, b):
    return a[0] * b[1] - a[1] * b[0]


def output_endpoint(length, gamma_deg):
    g = radians(gamma_deg)
    return length * sin(g), -length * cos(g)


def circle_point(aim, radius, aim_radius, side):
    length = hypot(*aim)
    if length < 1e-9:
        return None
    u = scale(aim, 1 / length)
    along = (radius**2 + length**2 - aim_radius**2) / (2 * length)
    off_sq = radius**2 - along**2
    if off_sq <= 1e-8:
        return None
    off = sqrt(off_sq) if side > 0 else -sqrt(off_sq)
    return add(scale(u, along), scale((-u[1], u[0]), off))


def segment_radius(a, b):
    v = sub(b, a)
    t = -(a[0] * v[0] + a[1] * v[1]) / (v[0]**2 + v[1]**2)
    return hypot(*add(a, scale(v, min(1.0, max(0.0, t)))))


def run_candidate(oc, od, gamma1, gamma2, t, angle_limit):
    c0 = output_endpoint(oc, gamma1)
    d0 = output_endpoint(od, gamma2)
    p0 = add(c0, scale(sub(STANDING_E, c0), t))
    ce = hypot(*sub(STANDING_E, c0))
    pd = hypot(*sub(p0, d0))
    c_side = cross(STANDING_E, c0)
    d_side = cross(p0, d0)
    p_side = cross(sub(d0, c0), sub(p0, c0))
    if min(abs(c_side), abs(d_side), abs(p_side)) < 1e-8:
        raise ValueError("Standing branch is degenerate")

    last = None
    for i in range(6001):
        squat = i / 20
        e = (0.0, STANDING_E[1] + squat)
        c = circle_point(e, oc, ce, c_side)
        if c is None:
            break
        p = add(c, scale(sub(e, c), t))
        d = circle_point(p, od, pd, d_side)
        if d is None or cross(sub(d, c), sub(p, c)) * p_side <= 1e-8:
            break
        angles = (degrees(atan2(c[0], -c[1])), degrees(atan2(d[0], -d[1])))
        delta = tuple((a - a0 + 180) % 360 - 180 for a, a0 in zip(angles, (gamma1, gamma2)))
        floor = e[1] - FOOT_JOINT_HEIGHT
        clear = min(segment_radius(c, e), segment_radius(d, p)) - MOTOR_SCREEN_RADIUS
        if max(map(abs, delta)) > angle_limit or min(c[1], d[1], p[1]) < floor or clear < 0:
            break
        last = (squat, -floor, delta)
    lengths = (oc, od, t * ce, pd, (1 - t) * ce)
    return lengths, last


for candidate in ((110, 110, -70, 65, 0.5), (175, 175, -70, 55, 0.5)):
    for limit in (20, 30, 40):
        lengths, result = run_candidate(*candidate, limit)
        print(f"杆长 {tuple(round(v, 2) for v in lengths)}；方位 ±{limit}°；(下蹲, O离地, 角增量) = {result}")
```
