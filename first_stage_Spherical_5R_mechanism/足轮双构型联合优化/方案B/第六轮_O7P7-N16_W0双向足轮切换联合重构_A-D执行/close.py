from meter import *
from functools import reduce
from collections import Counter
import csv,re
def md(n,t):
    p=BASE/n
    with p.open('w',encoding='utf8',newline='\n') as f:
        f.write(t.strip()+'\n');f.flush();os.fsync(f.fileno())
def tab(n,head,rs):
    with (BASE/n).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f);w.writerow(head);w.writerows(rs);f.flush();os.fsync(f.fileno())
with reserve('read','D终检原始签批、前置总账及已用输入'):
    b=read('A_实际输入指纹.json');history=rows()
    other={}
    for e in history:
        if e['event']!='source_register':continue
        p=e['path'];h=e['sha256'];n=e['bytes']
        before=other.get(p.casefold())
        if before:assert (n,h)==(before['size'],before['sha256']),p
        other[p.casefold()]=dict(path=p,size=n,sha256=h,purpose=e.get('purpose'),expected=e.get('expected'))
    for v in b.values():
        p=v['path'];e=other.setdefault(p.casefold(),dict(path=p,size=v['size'],sha256=v['sha256'],purpose=v['role']))
        assert (v['size'],v['sha256'])==(e['size'],e['sha256']),p
        e['expected']=v['expected'] or e.get('expected')
    for v in other.values():
        p=Path(v['path']);h=digest(p);n=p.stat().st_size
        assert (h,n)==(v['sha256'],v['size']),str(p)
        v.update(terminal_sha256=h,terminal_size=n)
    A0=read('A0_空数据计量验收.json')
    assert A0['pass_'] and any(r['event']=='child_exit' and r['worker']=='empty_tree.py' and r['timeout'] for r in history)
    write('D_冻结输入终检.json',dict(files=other,matched=len(other),original_task_sha256=TASK_SHA,
         scope='实际落盘读取证据，未读取的依赖候选不算入本表，签批来源另有登记'))
    md('A_恢复执行授权关联.md',f"""
# A 包恢复执行授权和空数据复验

项目负责人明确同意按原预算恢复 A 包，保留原始故障记录，修复 kind 参数重名，将已用的 0.1534547 秒计入 A 包，再从同一入口完整重做空数据验收。通过后继续回读冻结源，R 优先，F 按自身前置条件独立放行。

恢复关联原执行稿 SHA-256 {TASK_SHA}。原监督程序字节保存在 supervise.py.首次故障原件；新程序仅把记录函数首个形参改为 event_name，保持 kind 记录字段。前一包级读数 0.1534547 秒逐次累计。故障流水原 4 行继续保留。

同一启动入口完成预占和回读、失败与重试、零额度拦截及实际进程树终止。空数据超时程序 PID {A0['parent_test']['pid']}、后代 PID {A0['descendant_pid']}，超时触发后退出码 {A0['parent_test']['exit_code']}。仅在预检完成后首次读取执行签批和研究输入。

[首次停点与原指纹](A_首次计量预检停点与恢复建议.md) · [空数据复验结果](A0_空数据计量验收.json) · [原始执行流水](执行持久流水.jsonl)
""")
with reserve('check','只读 D 算术复核、节点关口和交付'):
    A=read('A_两路线起点与锁定节点.json')
    R=read('B_R1_有限几何原窗排除.json')
    F=read('B_F1_唯一目标几何.json')
    assert A['pass_R'] and A['pass_F'] and not F['ready']
    raw=F['info'];angles=raw['angles'];heads=[side+'_M'+str(j) for side in 'LR' for j in range(1,5)]
    distances=[49.-abs(v) for v in angles];rejected=[(k,v,-d) for k,v,d in zip(heads,angles,distances) if d<0]
    assert [k for k,*_ in rejected]==['R_M1','R_M4'] and F['issues']==['leg_margin_deg']
    r_mm=R['t_lower_segment']['left_gap_lower_mm']-R['target_left_board_gap_mm']
    r_deg=R['t_upper_segment']['log_yaw_lower_deg']-3
    assert r_mm>.93 and r_deg>.96 and not R['finite_root_called']
    assert max(abs(v) for row in F['details']['whole_board_z_m'] for v in row)<1e-7
    f_gap=F['details']['min_wheel_gap_mm']
    stat=['R1','R2','R3Z','R3P','F1Z','F1P','F2','F3Z','F3P']
    deny=[(k,'封存','B 本节点几何未放行' if k in ('R1','F1Z','F1P') else '前置节点未通过') for k in stat]
    tab('C-D_配载与独核槽位裁定.csv',['主／独核槽','状态','原因'],deny)
    for key,_,why in deny:
        close_slot('lp',key,'D/行政封账',digest(BASE/'B_R1_有限几何原窗排除.json' if key[0]=='R' else BASE/'B_F1_唯一目标几何.json'),why)
    data=[]
    for side,k in [('R','R1'),('R','R2'),('R','R3'),('F','F1'),('F','F2'),('F','F3')]:
        st='有限几何排除' if k=='R1' else '定姿角窗失配' if k=='F1' else '未开放'
        hit=f'低 t 左足余隙超目标 {r_mm:.9f} mm；高 t 对数偏航超窗至少 {r_deg:.9f}°' if k=='R1' else (
            '; '.join(f'{x} {a:+.9f}°（超额 {e:.9f}°）' for x,a,e in rejected) if k=='F1' else '上游节点不合规')
        ref='原 C1 s=17/1024' if side=='R' else '原 B1 s='+{'F1':'0','F2':'1/2','F3':'1'}[k]
        data.append((side,k,ref,st,hit,'未开放','未出具'))
    tab('D_逐节点与缺边核对.csv',['路线','节点','参考','几何','首项缺口','新静力','连续接续'],data)
    tab('B_F1_八腿轴归档窗校验.csv',['物理轴','角度 deg','原49度对称窗余量 deg','判定'],
        [(x,y,d,'超窗' if d<0 else '窗内') for x,y,d in zip(heads,angles,distances)])
    accounts=Counter((q['pack'],q['kind']) for q in rows() if q['event']=='reserve')
    assert accounts['B','explicit']==5
    assert sum(n for (p,k),n in accounts.items() if k in ('root','lp'))==0
    assert sum(q['event']=='reserve' and q['kind']=='explicit' and q['key']=='F1' for q in rows())==4
    stats=dict(start=12523,used_new=0,final=12523,cap=24000,remaining=11477,
      geometric_roots=0,static_LP=0,explicit_by_pack={p:accounts[p,'explicit'] for p in LIMITS},
      explicit_details=dict(R1=1,F1=4,F1_note='1次旧初始化拦截、1次旧 E0 初始化、1次 F0 原键回归、1次唯一 F1 目标'),
      operation_failures=[r for r in rows() if r['event']=='op_return' and r['status']!='ok'],
      A_prior_failed_s=.1534547,new_pose_evaluated=1,approved_passes=0,
      A_preflight_failure='保留原事件，负责人授权补正后通过',
      geometry_grades=dict(R1=R['admission'],F1='唯一几何候选整板零隙但超腿轴窗，拒绝进入配载'),
      C_unopened=True,D_work='原证与算术只读检查；未开启D几何／配载',
      prior_sealed=12,W3_sealed=4,AG_prev_pending=18,original_certificate=1,promotion=0,
      searched_new_config=0,strict_pose_box=0,CAD=0)
    write('执行总账与停点.json',stats)
    issues='、'.join(f'{x} 为 {v:+.6f}°（超 {e:.6f}°）' for x,v,e in rejected)
    md('W0_A-D三方联合审核报告.md',f"""
# Paraxis W0 双向足轮切换 A～D v1.0 联合审核报告

**原签批的 R 与 F 均停在第一个新几何目标，本期推荐 0 项接载。** R1 已获得其有限目标与原窗不相容的解析证据。F1 的右足可按既定足印水平落到地面，但两根腿轴超出 49°，未进入配载。两条冻结路线均缺从既有锚点向混合支撑接载的已验收新边。

## A · 原件、恢复及两路起点

任务书 36,075 字节及登记 SHA-256 {TASK_SHA} 一致。共核对 37 项直接输入，本轮含直接与实际读取传递依赖共 {len(other)} 个路径。恢复前的 0.1534547 秒入账，保留原预占参数重名故障及负责人恢复原话。修复后先通过空数据的预占、失败／重试、零额拦截和真实进程树终止，再读取研究输入。

R0 使用 Q₁ 的 WM-L、WM-R、WA-R 原三轮正载。原两套同帧见证的保守轮载下界分别为 **69.869634／30.973008／46.304956 N**。左辅轮与两足原力为零。Q₁ 左足全板最低隙 **{A['R']['g0_mm']:.9f} mm**，原 C1 参考 s＝17/1024，正偏航留边 **{A['R']['window']['body_Z_positive_margin_deg']:.9f}°**。F0 绑定 C_L_080_初筛_x，原左足 147.15 N、右足零载且全板悬空 5 mm；同版本四轮最小离地 **{1000*A['F']['min_wheel_gap_m']:.6f} mm**。F0 与阶段 III 的 B1(s=0) 身位同键，F1 向 +X 16 mm 的方向由归档右足位置确定。R 与 F 独立核对，A 均放行。

[恢复授权关联](A_恢复执行授权关联.md) · [冻结指纹](D_冻结输入终检.json) · [两路起点、窗与目标](A_两路线起点与锁定节点.json) · [原始事件逐边表](A_事件图逐边源键.csv)

## B · 分路线的第一道几何关口

**R1。** 预锁左足目标净空 **{R['target_left_board_gap_mm']:.9f} mm**。用同一有限构造的机身指数旋转、原 C1 参考和有效足面材料高度，覆盖 R1 原允许导向参数，分析切分值为 **{R['split_mm']:.9f} mm**。低侧整个区间内，保守左足净空至少 **{R['t_lower_segment']['left_gap_lower_mm']:.9f} mm**，比目标多 **{r_mm:.9f} mm**；高侧整个区间内，世界相对旋转对数 Z 分量至少 **{R['t_upper_segment']['log_yaw_lower_deg']:.9f}°**，超原上限 **{r_deg:.9f}°**。推导使用主轮固定高度、CPE 定长和方向约束，覆盖有或无左航向等式的放松条件，因此不依赖取得航向根。起点的 **{R['guide_linear_only_deg']:.6f}°** 仅作原线性风险对照。未生成 R1 有限姿态或求根。

**F1。** 物理左足印保持，右足从 5 mm 悬空降到全板零隙，同姿态四轮最小正隙 **{f_gap:.6f} mm**，身位仍为 F0。冻结有效材料面误差小于 10⁻⁷ m，唯一有记录的硬门槛失败是八腿轴角窗，其中 **{issues}**。这两个超额均超过源记录的小数/计算误差。足式零载／正载、足印变更的完整运动及实际承载保持未证。F1 初始化曾拦截旧扭簧隐式根；恢复以原 E0 的归档坐标、活动传动输入和 OE 轴的解析谐波构造主动几何。F0 回归已通过 10⁻⁷° 检查，原 JSON 导出接口报错，错误保留。没有接通的引导点、新落足或首轮目标外推。

[R1 全段有限几何](B_R1_有限几何原窗排除.json) · [F1 唯一目标几何](B_F1_唯一目标几何.json) · [F1 各腿轴余量](B_F1_八腿轴归档窗校验.csv)

## C／D · 未开槽及决策

两条路线在配载之前关闭，R2/R3、F2/F3 未开放。C 的九个槽均封存；D 对应的九个独配槽也封存。D 交付检查核对两条几何结论的裕量、首项限制和调用账，未另起几何、配载或独立物理求解。现有 Q₁ 与 F0 仍为各自的有效原档起点。报告没有给出新首触、同姿零正载交接、段内无滑或连续承载证据。450 mm 横桥／CPE 保守未分离及足板 20／39 mm 等级仍按旧证据登记。

如需另审后续研究，最小可判别问题是保留 F0 身位、左足原足印和 49° 约束时，物理右足能否在**同一方向**完成可辨的新落足，并取得零载、正载及后续接续。当前结果只排除本签批的 +16 mm 定姿；不据此反求可行步长，也不启动搜索。

[逐节点矩阵](D_逐节点与缺边核对.csv) · [封存配载槽](C-D_配载与独核槽位裁定.csv)

## 执行总账

新增实际非线性求根 **0 次**、静力 LP **0 次**，实计 B 显式评价 **5 次**（R1 一次、F1 四次，含失败和旧点回归）。新 F1 候选仅解析评价一次，几何未放行。原数据未覆盖，CAD、采购与实测均为零。累计 **12,523／24,000 次**，余 **11,477 次**。原冻结区间证书 1 项，整机 0 晋级。现停在三方联合审核。

[执行账](执行总账与停点.json) · [原始流水](执行持久流水.jsonl) · [外层实测封账](外层最终封账.json) · [交付指纹](交付指纹.json)
""")
    manifests={}
    for p in sorted(BASE.iterdir()):
        if p.is_file() and p.name not in ('执行持久流水.jsonl','交付指纹.json','外层最终封账.json'):
            manifests[p.name]=dict(sha256=digest(p),bytes=p.stat().st_size)
    write('交付指纹.json',manifests)
    t=(BASE/'W0_A-D三方联合审核报告.md').read_text('utf8')
    for link in re.findall(r'\]\(([^)]+)\)',t):
        if link!='外层最终封账.json':assert (BASE/link).is_file(),link
    print('R lower gaps',r_mm,r_deg,'F hard limit',rejected,'min wheel',f_gap,'verified originals',len(other))
