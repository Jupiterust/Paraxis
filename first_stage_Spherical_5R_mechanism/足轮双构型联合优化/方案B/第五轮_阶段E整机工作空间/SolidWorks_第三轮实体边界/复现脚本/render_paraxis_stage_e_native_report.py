"""Summarize native boundaries and generate the cross-agent handoff."""

from pathlib import Path
import shutil
import zipfile

import numpy as np

from paraxis_stage_e_native import OUT, STAGE, WORK, read, write, read_csv


def f(v, decimals=3):
    return '—' if v is None else f'{float(v):.{decimals}f}'


def pget(r,a,b):
    return next((v for v in r['pairs'] if set(v['pair'])=={a,b}),None)


def display(v):
    if v is None:
        return '—'
    if v['volume_mm3']>1e-6:
        return f'{v["volume_mm3"]:.3f} mm³'
    return f'{v["distance_mm"]:.3f} mm' if v['distance_mm'] is not None else '—'


def get_sweep(filename):
    fl=WORK/(filename+'.json')
    return read(fl) if fl.is_file() else []


def categorised(r):
    return [h for h in r['hits'] if h['classification'] in ('横梁占位相交','跨腿交体','非配合交体') and h['volume_mm3']>1e-6]


def angle_values(r):
    return '<br>'.join(f'{x["leg"]}{x["group"]} {f(x["native_rel_deg"],6)}°'
                       for x in r['actuators'] if x['joint']=='J1')


def plot():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    foot=get_sweep('SweepSegment')
    upper=get_sweep('SweepTrack')
    if not foot or not upper:
        return False
    data=[(int(r['id'][5:]),pget(r,'L.sole','L.main_wheel')['volume_mm3']) for r in foot]
    track=[(float(r['id'][5:]),pget(r,'body_track','L.G2_L1')['volume_mm3']) for r in upper if 38.<=float(r['id'][5:])<=41.]
    fig,axes=plt.subplots(1,2,figsize=(11.2,4.0),layout='constrained')
    for ax,points,mark,xlabel,title in (
        (axes[0],data,233,'E2 sample (zero-based)','Left foot vs. central main wheel'),
        (axes[1],track,39.6,'G2 relative drive angle (deg)','Crossbeam envelope vs. left G2 L1')):
        x,y=np.asarray(points).T
        ax.plot(x,y,color='#29606f',lw=2,marker='o',markersize=3)
        ax.axvline(mark,color='#b86d4d',linestyle='--',lw=1.3,label=f'First positive sample {mark:g}')
        ax.set(xlabel=xlabel,ylabel='Intersection volume (mm³)',title=title)
        ax.legend(fontsize=8)
        ax.grid(alpha=.22,lw=.7)
    fig.savefig(OUT/'E5_收纳与横梁原生布尔边界.png',dpi=150)
    plt.close(fig)
    return True


def main(package=False):
    spec=read(OUT/'E5_结构化实体回读_v1.json')
    all_model=spec['models']
    models=[r for r in all_model if r['variant']=='current' and r['category']=='E2_horizontal']
    indexed={r['step']:r for r in models}
    foot=read(OUT/'E5_脚掌轴序与OC_CE安装候选.json')
    local=read(OUT/'E5_脚掌与参考支链原生测量.json')
    first_block=[]
    for x in models:
        if not categorised(x):
            continue
        first_block.append(x['step'])
    g=lambda r,key:f(r['ground'][key]['native_lowest_mm'])
    report=[
        '# Paraxis · 第三轮 SolidWorks 实体边界研究',
        '',
        '采用 450 mm 水平机身路径、N0372 原杆长和两组既有球面参数。原生副本复用居中主轮、分带辅助轮及贯通轴局部见证的载体。'
        '已有数学目录和 CAD 只读，回传时重新计算源装配及零件 SHA-256。所有角度均为绕指定坐标轴的角度。'
        '世界坐标 +X 向前、+Y 横向、+Z 向上。路径步号为 394 样点文件的零基索引。',
        '',
        f'完成 {len(models)} 个水平主路径整机原生姿态，全部研究实例 {len(all_model)} 个。交体由 SolidWorks 装配干涉管理器及选定件对的原生实体布尔计算。'
        f'所测水平主路中，{len(first_block)} 帧包含阻断占位或非配合交体。原始轨迹保持原状。', 
        '',
        '## 水平主路径同帧回读',
        '',
        '| 零基帧 | 左／右主轮 mm | 左／右辅轮 mm | 左／右足底 mm | 左 G2 L1／横梁 | 交体对数 | 原生 |',
        '|---:|---:|---:|---:|---:|---:|---|']
    for r in models:
        png=OUT/(r['id']+'.png')
        links=f'[{r["id"]}]({r["id"]}.SLDASM)'
        if png.exists():
            links+=f' · [图]({png.name})'
        report.append(f'| {r["step"]} | {g(r,"L.main_wheel")} / {g(r,"R.main_wheel")} | '
                      f'{g(r,"L.aux_tire")} / {g(r,"R.aux_tire")} | {g(r,"L.sole")} / {g(r,"R.sole")} | '
                      f'{display(pget(r,"body_track","L.G2_L1"))} | {r["new_blocking_interferences"]} | {links} |')
    if 254 in indexed:
        r=indexed[254]
        q=[x['native_rel_deg'] for x in r['actuators']]
        b=pget(r,'L.main_wheel','L.sole')
        report.extend(['',f'第 254 帧左 G1 两主动角为 {f(q[0],6)}°，左 G2 两主动角为 {f(q[2],6)}°。'
                     f'左侧分带辅轮是零载数学接地点，左侧脚底离地 {g(r,"L.sole")} mm。'
                     f'同帧脚掌板与居中主轮外形发生 {f(b["volume_mm3"])} mm³ 交体。'
                     '这是当前足底占位和刚性轮外形的空间冲突。'])
    if 393 in indexed:
        row=indexed[393]
        r=[x for x in row['actuators'] if x['joint']=='J1']
        summary='，'.join(f'{a["leg"]} {a["group"]} {f(a["native_rel_deg"],6)}°' for a in r)
        report.extend(['',f'第 393 帧的相对主动角为 {summary}。四只轮的最低值及双足净空见表。'
                     f'该帧整机所测仍有 {row["new_blocking_interferences"]} 对阻断交体；接地高度回读与装配可达性应分别使用。'])
    report.extend(['','接地采用刚性外圆和足底实体最低点，分带副轮每侧轴向 −20…−12 mm 及 +12…+20 mm。'
                   '几何接地值可用于数学复核。负载、轮胎接触斑、制动及实机同步没有输入依据。'
                   'H393 的理想四点切换保留为数学基线。',
                   '',
                   '## 下部折叠与轮组传力占位','',
                   '| 几何试样 | 侧 | OD／DP | OC／CPE | DP／CPE | 主轮／CPE | 轮毂／CPE | 辅轮轴／载体 |',
                   '|---|---|---:|---:|---:|---:|---:|---:|'])
    for r in all_model:
        if r['step'] not in (159,254,264,295,393,794):
            continue
        for s in 'LR':
            keys=(('input2','DP'),('input1','CPE'),('DP','CPE'),('main_wheel','CPE'),('main_hub','CPE'),('aux_axle','aux_carrier'))
            vals=' | '.join(display(pget(r,f'{s}.{a}',f'{s}.{b}')) for a,b in keys)
            report.append(f'| {r["id"]} | {s} | {vals} |')
    if 264 in indexed:
        r=indexed[264]
        folds=r['pose']['folds'][1]
        v=[pget(r,'R.'+a,'R.'+b)['volume_mm3'] for a,b in (('input2','DP'),('input1','CPE'),('DP','CPE'))]
        report.extend(['',f'第 264 帧右腿同时出现 ODP {f(folds[0])}°、OCP {f(folds[1])}° 的主路径折叠极值。'
                       f'在原回接轨和双侧 CPE 试样仍有 {f(v[0])}、{f(v[1])}、{f(v[2])} mm³ 三处交体。'
                       'DP 的 +29 mm 通道和 CPE 的 +28 mm 侧轨在该帧竞争。双轨给主轮和轮毂释放了空间，'
                       '该帧余下的 D 回接、C 端和 P 两侧承力连续性仍待明确。'])
    report.extend(['','贯通辅轮以 Ø10 × 61 mm 轴、孔 Ø10.18 mm 转子和两耳孔 Ø10.16 mm 的载体见证。'
                   '各止推环完好模式的实际轴向净距见逐对表。最初 254 帧装配误用既有短孔载体，独立保留为失败对照，'
                   '完整测量与主表采用贯通孔载体。',
                   '',
                   '## 上部联合角域',
                   '',
                   'G1 原有 CAD 角以 +X 右手方向、历史 J1 47.139785°／J5 11.633210° 参考中心换算。'
                   'G2 用数学站立相位为 0°，同时提供原生被动销孔相对 CAD +Y 的绝对方位见证。'
                   'CAD +X 对应数学体坐标 −Y。编码器零位、设备硬止挡和软件限位仍空置。'
                   '理论扩大到 ±45°／±50° 的假设与 CAD 本体空间分开。',
                   '',
                   '| 样点 | 四组 J1 相对角 | 左横梁／G2 L1 |',
                   '|---|---|---:|'])
    for k in (100,213,254,264,295,377,393):
        if k in indexed:
            r=indexed[k]
            report.append(f'| {k} | {angle_values(r)} | {display(pget(r,"body_track","L.G2_L1"))} |')
    track=get_sweep('SweepTrack')
    if track:
        valid=[]
        collision=[]
        for a in track:
            angle=float(a['id'].split('_')[-1])
            if 36<=angle<=42 and a['pairs']:
                to=collision if a['pairs'][0]['volume_mm3']>1e-6 else valid
                to.append(angle)
        if valid and collision and any(x<min(collision) for x in valid):
            onset=min(collision)
            low=max(x for x in valid if x<onset)
            report.extend(['',f'θ=90°、沿左 G2 的正向扫动中，横梁占位与 L1 的首次阳性交体位于 {low:.1f}° 至 {onset:.1f}° 的 0.1° 本体复核区间。'
                           '起始姿态由同一原生几何确定。该区间随横梁外形和装配相位变化。'])
        report.extend(['',f'横梁对本体单对共检查 {len(track)} 个原生测点。'])
    up=get_sweep('SweepUpper')
    if up:
        rows=list(filter(lambda a:a['id'].startswith(('E5_U','E5_V')),up))
        b=sum(any(v['volume_mm3']>1e-6 for v in x['pairs']) for x in rows)
        report.extend(['',f'上部原生件对抽查包含 {len(rows)} 个 θ=90°有符号边界及 θ=85°/95°组合，'
                        f'{b} 个测试组合有到达交体。覆盖到表列输入，其中 φ、θ均同帧。'
                        '未测连续组合之间的区间须后续评估，不用于实机限位。'])
    segment=get_sweep('SweepSegment')
    if segment:
        report.extend(['',f'关键下部和足掌件对直接 SolidWorks 实体布尔，覆盖 {len(segment)} 个 213–255 样点。'
                       '这是有限帧、有限件对的本体扫掠。'])
    right=get_sweep('SweepRight')
    if right:
        report.extend(['',f'从右主轮首触至四轮终点的附加下部及足端原生件对覆盖 {len(right)} 个连续离散帧。'])
    horizontal_upper=get_sweep('SweepHorizontalUpper')
    if horizontal_upper:
        contact=[a for a in horizontal_upper if any(q['volume_mm3']>1e-6 for q in a['pairs'])]
        report.extend(['',f'水平路径 {len(horizontal_upper)} 帧均检查了横梁占位与上下法兰附近指定件对。'
                       f'其中 {len(contact)} 帧有阳性交体，最早是 {contact[0]["id"]}。'
                       '其余近邻件对的覆盖由各装配和本体试样附表限定。' if contact else
                       f'水平路径 {len(horizontal_upper)} 帧的横梁指定件对未检出阳性交体。'])
    if not up or not segment:
        report.extend(['','当前结构化表包含已经完成的整机或原生件对范围。其余角窗组合和间隔几何在覆盖表中保留待验。'])
    angles=[x['relative_readback_error_deg'] for r in all_model for x in r['actuators'] if x['relative_readback_error_deg'] is not None]
    if angles:
        report.extend(['',f'已读主动回转角相对数学输入的最大差值 {max(map(abs,angles)):.6f}°。'
                       '就位读回只证明圆柱方向达到了设定值。'])
    measured_outputs=[p for r in all_model for p in r['native_spherical_outputs']
                      if p['native_phi_theta_deg'] is not None]
    if measured_outputs:
        diff=max(np.max(abs(np.asarray(r['native_phi_theta_deg'])-r['math_phi_theta_deg'])) for r in measured_outputs)
        error=max(r['ball_center_axis_residual_mm'] for r in measured_outputs)
        report.extend(['',f'经实体中部铰孔回读的 {len(measured_outputs)} 个球面输出，其 φ／θ 差值最大 {diff:.7f}°，'
                       f'轴线到球心最大残差 {error:.6f} mm。其他定姿未取中部孔曲面时，字段明确留空。'])
    report.extend(['','## 脚掌轴、收纳和参考接口','',
                   '水平主路径足底尺寸仍为 180 × 100 mm，E 后 150 mm、前 30 mm；E 至平足底 50 mm。'
                   '在第 213–255 帧，左侧需求 Pitch 相对于 CE 约 −12.184° 至 −0.571°，'
                   '右侧约 −51.266°。这些数据使用数学世界坐标，Roll 在该区间的平面基准为 0°。'
                   '共点与 14 mm 偏置的参考轴点、轴向、姿态、中立位和轴序单独在 JSON 列出。',
                   '',
                   '第 254 帧及终点，150 mm 后跟足底板与主轮包络径向冲突约 13.642 mm。'
                   '保持同一 E 点、轴位和足底矩形时，二维筛选要求脚掌转至距水平约 +49.7°，'
                   '才可同时达到 39 mm 净空和 0.50 mm 的主／辅轮实体外形间距。'
                   '仅要求 20 mm 时靠近水平的候选约 −6.4°。此表没有叠加支链或叉架限制。',
                   '若坚持脚掌水平，末端几何给出的后跟长度上界约 133.74 mm，保留当前 150 mm 后跟则需另做收纳。'
                   '水平脚掌在原路径第 128 帧用到 E 后 147 mm 的左脚 CoP，单独缩短后跟需要重算承载路径。',
                   '',
                   'OC、CE 和 E 端各用一组侧向 34 mm 的候选安装站点。E 端候选作用点的 Pitch 力臂约 26.08 mm。'
                   '第 254 帧若以此点承担理想右脚 Pitch 矩，切向力下界约 249 N。实际需从足底、Pitch 枢轴'
                   '进入安装座，再经参考支链回到 OC 或 CE，并承担相应的反作用。参考凸轮、止挡、传动刚度、预紧位和硬件强度尚无载荷证明。',
                   '',
                   f'共点／偏置足掌局部已完成 {len(local)} 个原生装配样点。模型用于轴和包装核查，'
                   '未使用实机材料、轴承、加工止挡或构型相关 C² 凸轮。',
                   '',
                   '| 局部原生样点 | Roll／Pitch 中心距 | 足底／主轮 | 足底／CPE | 叉架／主轮 | 原生 |',
                   '|---|---:|---:|---:|---:|---|'])
    for a in local:
        line=a.get('axis_readback',[])
        try:
            p1,p2=[np.asarray(x['center_mm']) for x in line]
            gap=np.linalg.norm(p1-p2)
        except ValueError:
            gap=np.nan
        report.append(f'| {a["id"]} | {gap:.3f} mm | {display(pget(a,"sole","main_tire"))} | '
                      f'{display(pget(a,"sole","CPE"))} | {display(pget(a,"roll_yoke","main_tire"))} | '
                      f'[{a["id"]}]({a["id"]}.SLDASM) |')
    sample=next((r for r in local if r['id']=='E5_F_213_R_common'),None)
    if sample is not None:
        yoke=pget(sample,'roll_yoke','pitch_yoke')
        lever=pget(sample,'reference_Foot_lever','CPE')
        report.extend(['',f'第 213 帧右脚约 −51.27° 的支撑姿态使当前共点 Roll／Pitch 叉架相交 {f(yoke["volume_mm3"])} mm³，'
                       f'足端参考杆占位与 CPE 相交 {f(lever["volume_mm3"])} mm³。'
                       '这两处属于活动区域，需独立避让。刚性固定的叉架与底板、参考杆安装端的占位另列。'])
    ankle=get_sweep('SweepAnkle')
    if ankle:
        stats={}
        for row in ankle:
            _,_,variant,roll,pitch=row['id'].split('_')
            key=(variant,float(roll))
            stats.setdefault(key,[])
            stats[key].append((float(pitch),max((a['volume_mm3'] for a in row['pairs']),default=0.0)))
        report.extend(['',f'局部中立几何补测 {len(ankle)} 个 Roll／Pitch 同帧组合。Roll 固定取 −18°、0°、+18°，'
                       'Pitch 以 2° 采样并插入 −51.26565° 见证。仅测两级叉架和十字件等活动体。',
                       '',
                       '| 构型 | Roll | 所测正体积交体点 | 测得无阳性交体点 |',
                       '|---|---:|---:|---:|'])
        for (kind,roll),frames in stats.items():
            a=sum(y>1e-6 for x,y in frames)
            report.append(f'| {kind} | {roll:+.0f}° | {a} | {len(frames)-a} |')
        report.extend(['','区间内未测样点和真实结构止挡仍待验证。偏置方案的 Roll 按 14 mm 轴偏导出 E 点位移。'])
    report.extend(['','## 独立空间见证及 394 mm 回归',''])
    for r in all_model:
        if r['category']=='E2_horizontal':
            continue
        report.append(f'- {r["id"]}，{r["category"]}，{r["new_blocking_interferences"]} 对阻断交体。'
                      f'原生坐标、角度和接地见 [装配]({r["id"]}.SLDASM)。')
    report.extend(['','19.299 N·m 共点自由 Roll＋C² 端点与 18.864 N·m 理想脚掌卸载使用独立的 E3 数据 ID。'
                   '它们保留为空间或传力见证，只有装配原生输出存在的样点才加入本轮 CAD 读回。'
                   '旧 394 mm 样点的阶段 C 证据完整保留，索引区分旧见证和本轮回放。',
                   '',
                   '## 验收、限制与回传','',
                   f'源 SHA-256 复对 {spec["source_sha256_verified"]} 项。圆柱线和中心按 0.05 mm／0.05°、'
                   '接地点按 0.10 mm 核对。0.50 mm 为非配合概念净距判据；轴承、销孔、止推配合单列。'
                   '公布的惯量归于 SolidWorks 占位质量和有效密度。材料字段留空意为未分配。实际整机称重仍按既有分布式数学基准。',
                   '',
                   '现有水平路径需要同时解决下部回接、机身横梁占位和脚掌收纳碰轮。本轮输出供数学 Agent 复判，'
                   '没有修改上部 α、β、N0372 杆长、轮心、轨距和历史 CAD，也没有冻结机构。',
                   '',
                   '## 数据文件','',
                   '- [结构化实体回读](E5_结构化实体回读_v1.json)',
                   '- [净距、最近点、布尔体积与质心](E5_逐对净距最近点与交体.csv)',
                   '- [八主动角与安装轴](E5_八主动角与轴线.csv)',
                   '- [四组球面原生 J3 输出](E5_同帧球面输出原生读回.csv)',
                   '- [C/D/P/E/W/A 坐标和轴向](E5_关节点轮心与方向.csv)',
                   '- [接地和足底误差](E5_实体净空与数学差.csv)',
                   '- [质量、质心、材料、惯量](E5_零件质量与惯性.csv)',
                   '- [原骨架完整组件质量](E5_原骨架组件完整质量.csv)',
                   '- [数学回传摘要](E5_回传数学约束摘要.json)',
                   '- [脚掌、轴序与 OC/CE 参考接口](E5_脚掌轴序与OC_CE安装候选.json)',
                   '- [脚掌和参考支链原生读数](E5_脚掌与参考支链原生测量.json)',
                   '- [历史 394 mm 回归测量索引](E5_历史394回归证据索引.json)'])
    regression=get_sweep('SweepRegress')
    if regression:
        report.extend(['',f'394 mm C² 路径本轮新增 {len(regression)} 个指定帧的原生件对数据，'
                       '包含 158–160 及 792–796。采用同一回接／双轨、贯通轴和原居中足底形状。'
                       '原生报告中的折叠界值由结构化逐点输出复核。'])
    report.extend(['','阶段 D 方案 13 保留原始序列与第 349 帧几何反例分类。H4008／H2624 局部避让结果继续可查阶段 C，未加入本轮已接通载荷等级。'])
    aliases=spec['same_geometry_disparate_contact_state']
    if aliases:
        report.extend(['','接触切换的同几何姿态配对包括 '+ '、'.join(
            f'{a["steps"][0]}/{a["steps"][1]}' for a in aliases)+'。这些配对的中心、关节角、足底相对位姿在数值容差相同，'
            '因此一帧的静态实体可以见证另一帧的几何。载荷仍按各帧独立处理。'])
    if (OUT/'E5_原生本体扫掠.csv').exists():
        report.append('- [原生件对扫掠](E5_原生本体扫掠.csv)')
    if plot():
        report.append('- [左脚收纳和横梁干涉边界](E5_收纳与横梁原生布尔边界.png)')
    report.extend(['','局部装配由 SOLIDWORKS 2026 批量插入组件并逐个回读变换。'
                   '惯量的分量定义和插入接口参考 [质量惯量 API](https://help.solidworks.com/2026/english/api/sldworksapi/SolidWorks.Interop.sldworks~SolidWorks.Interop.sldworks.IMassProperty~GetMomentOfInertia.html) '
                   '及 [多组件原生插入 API](https://help.solidworks.com/2017/english/api/sldworksapi/SolidWorks.Interop.sldworks~SolidWorks.Interop.sldworks.IAssemblyDoc~AddComponents3.html)。'])
    (OUT/'第三轮SolidWorks实体边界报告.md').write_text('\n'.join(report)+'\n',encoding='utf8')
    if package:
        package_study(all_model,local)


def package_study(all_model,local):
    files=set()
    for r in all_model+local:
        file=Path(r['filename'] if 'filename' in r else r['file'])
        files.add(file)
        files.update(Path(a) for a in (r['references'] if 'references' in r else r['refs']))
        image=file.with_suffix('.png')
        if image.exists():
            files.add(image)
    files.update(OUT.glob('*.csv'))
    files.update(OUT.glob('*.json'))
    files.update(OUT.glob('E5_*.png'))
    files.add(OUT/'第三轮SolidWorks实体边界报告.md')
    scripts=OUT/'复现脚本'
    scripts.mkdir(exist_ok=True)
    for n in ('Cad.cs','run.ps1','locations.txt','ModelMap.json','Stock.tsv','Plan.json','Sweep.tsv','FootSweep.tsv','FastMaps.json'):
        if (WORK/n).is_file():
            shutil.copy2(WORK/n,scripts/n)
    for r in all_model+local:
        tag=r['id']
        if (WORK/(tag+'.tsv')).is_file():
            shutil.copy2(WORK/(tag+'.tsv'),scripts/(tag+'.tsv'))
    for src in sorted(OUT.parent.parent.parent.parent.glob('*stage_e_native*')):
        if src.is_file():
            shutil.copy2(src,scripts/src.name)
    for fn in ('E5_seed_254_aux_short.SLDASM',):
        if (OUT/fn).is_file():
            files.add(OUT/fn)
    probe=OUT/'Parts'/'E5_C3_Aux_outboard_carrier.SLDPRT'
    if probe.exists():
        files.add(probe)
    (scripts/'复现说明.md').write_text(
        '# SolidWorks 2026 复现\n\n'
        '原生装配和 Parts 保持相对目录。可直接用 SolidWorks 打开定姿 SLDASM。'
        '重新执行时从独立副本运行 PowerShell 5.1，修改 locations.txt 第四行指向该副本。'
        '将 run.ps1、Cad.cs 与当前静态姿态的 TSV 放同目录。脚本使用本机 SolidWorks 互操作库。'
        '需根据当前盘符调整 TSV 首行 source 的副本路径，历史基准文件只参与读取。'
        '机读输出同时保存 COM 数据与源文件哈希。\n',encoding='utf8')
    packed=set(files)|set(scripts.glob('*'))|set((OUT/'原生测量数据').glob('*.json'))
    with zipfile.ZipFile(OUT/'Paraxis_E5_SolidWorks第三轮原生研究包.zip','w',zipfile.ZIP_DEFLATED,compresslevel=5) as w:
        for path in sorted(packed):
            w.write(path,path.relative_to(OUT))


if __name__=='__main__':
    import sys
    main('--package' in sys.argv)
