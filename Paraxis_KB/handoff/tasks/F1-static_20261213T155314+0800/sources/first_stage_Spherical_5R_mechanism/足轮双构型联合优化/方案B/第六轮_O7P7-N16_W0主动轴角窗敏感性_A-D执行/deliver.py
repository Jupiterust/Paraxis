from meter import *
from pathlib import Path
import re,csv
with op('report','停点合卷，只读核证，无几何、LP或求根'):
    A=read('A_物理键与窗口.json');source=read('A_冻结直接原件.json');direct=source['direct']
    allrows=ledger();ops=[r for r in allrows if r['event']=='reserve']
    gs=[r for r in ops if r['kind']=='geom']
    assert len(gs)==11 and all(r['pack']=='B' for r in gs)
    assert not any(r['kind'] in ('root','LP') for r in ops)
    detail=read('B_49_网格排名及八区段.json');assert detail['selected'] is None
    sample=[read(f'B_49-{i}_主几何.json') for i in range(9)]
    best=max(sample,key=lambda x:x['arches']['49']['min_interval'][1])
    f1=read('B_F1_主几何.json');f0=read('B_F0_主几何.json')
    lin=source['actual']
    indexed=read('A_允许依赖预期索引.json')
    actual={}
    for s in allrows:
        if s['event']!='source':continue
        b=Path(s['path']);p=str(b.resolve()).casefold();v=dict(path=str(b),sha256=s['sha256'],bytes=s['size'])
        if p in actual:assert actual[p]['sha256']==v['sha256'] and actual[p]['bytes']==v['bytes']
        actual[p]=v
    for v in actual.values():
        p=Path(v['path']);assert hx(p)==v['sha256'] and p.stat().st_size==v['bytes'],p
    qpaths=[]
    for fn,marker,why in [
       ('r62_detailed.py','st=m.geo.state(design,g,sc)','每个已完成主几何进入历史状态构造'),
       ('paraxis_stage_b_geometry.py','return support.static_state(g,scenario)','历史包装转交 static_state'),
       ('paraxis_round4_support.py','for i in range(4):','四列每列正负两次下部腿级 leg_geometry；不涵盖整个新足印或新接触事件')]:
        w=next(v for v in actual.values() if Path(v['path']).name==fn)
        lines=Path(w['path']).read_text('utf8-sig').splitlines() if False else Path(w['path']).read_text('utf-8-sig').splitlines()
        j=next(i for i,l in enumerate(lines) if marker in l)
        qpaths.append(dict(path=w['path'],line=j+1,source=w['sha256'],reason=why,snippet=lines[j:j+(9 if fn.endswith('support.py') else 2)]))
    assert 'stp=1e-6' in Path(qpaths[2]['path']).read_text('utf-8-sig')
    assert 'now[:,i//2,i%2]+=stp' in '\n'.join(qpaths[2]['snippet']) and 'prev[:,i//2,i%2]-=stp' in '\n'.join(qpaths[2]['snippet'])
    write('停点_调用链与账.json',dict(pass_A_identity=True,approved_groups_run_certified=0,recommendation=0,
         diagnostic_only=True,route_B_nominal=11,B_approved_limit=12,D_geom=0,C_LP=0,D_LP=0,nonlinear=0,CAD=0,
         inner_unreserved_source_inference=88,method='11个已完成主回放 × 历史四列正负各1次；具体未逐次记录',
         path_chain=qpaths,prefix=12523,suffix=12523,remaining=11477,old_cert=1,promoted=0,
         fix_required='独立语义注册的解析闭环雅可比；监测腿级子调用并阻止历史差分路径；待原三方裁定已用显式槽及是否准许复跑。'))
    write('冻结输入终检.json',dict(files=actual,verified=len(actual),task=SHA))
    f=(BASE/'落点名义诊断.csv')
    with f.open('w',encoding='utf-8-sig',newline='') as fh:
        wr=csv.writer(fh);wr.writerow(['键','d_mm','右M1_度','右M4_度','原49窗最小名义余量_度','证据等级'])
        for r in sample:wr.writerow([r['key'],r['source_key']['d_mm'],r['original_angles'][4],r['original_angles'][7],
                                     min(r['arches']['49']['nom']),'技术停点留存的名义诊断'])
        fh.flush();os.fsync(fh.fileno())
    pref=read('A0_空数据启动验收.json')
    def path(x):return x.replace('\\','/')
    tr='\n'.join(f"- [{Path(q['path']).name}](<{path(q['path'])}:{q['line']}>) · {q['reason']}" for q in qpaths)
    doc=f"""# Paraxis W0 主动轴角窗敏感性 · 计量停点与三方审核

**本专项停在 D 独立几何启动之前。** 签批稿 v1.0 的 A 空数据验收、原稿与 43 项直接指纹均通过。B 已产生 F0、+16 mm F1 及九个 49 组落点的主回放。审计 D 入口时，确认 B 的历史状态构造内部执行了未预占的差分腿级几何。本次实算结果保留为名义诊断，B 几何验收待裁定，D 几何及两组配载均未启动。

## A 及签批关联

执行稿 32,610 字节，SHA-256 为 {SHA}。三方同一指纹及 JP 原始授权通过回读，终检核对 {len(actual)} 个实际登记路径。空数据完成预占与回读、失败与重试、错槽拦截、真实进程树退出，以及写盘复开和尾段回执；模拟后代 PID {pref['descendant']}。角窗源卡区分历史 50° 及 49° 数学筛查、独立的 51° F1 数学判定和待核实实际机械、实体及控制边界。

[空数据验收](A0_空数据启动验收.json) · [角窗来源卡](A_角窗来源.json) · [源终检](冻结输入终检.json)

## 已留存的诊断

- **49 组。** 九个预定位置的名义最小角窗余量均为负。最佳样点约在 +5 mm，名义最小余量 {min(best['arches']['49']['nom']):+.6f}°。八个相邻区段没有完整解析覆盖，保留未决。未开启入选点独核或接载。
- **51 组。** 仅对 +16 mm 的 F1 判读。R_M1 为 {f1['original_angles'][4]:+.9f}°，R_M4 为 {f1['original_angles'][7]:+.9f}°。历史 50° 先筛对 R_M1 的名义余量为 {f1['arches']['50']['nom'][4]:+.6f}°，51° 名义最小余量为 {min(f1['arches']['51']['nom']):.6f}°。该角窗变化及其余主几何读数保留为名义诊断，D 独核及双足接载均未验收。B 通用导出在网格点也保存了 51 度算术列，仅以 49 对这些点排名；51 组的受检键始终为 F1。

[落点名义诊断](落点名义诊断.csv) · [F1 主回放](B_F1_主几何.json) · [网格及区段状态](B_49_网格排名及八区段.json)

## 最先失效的计量要求

数学 Agent 本次沿用了已归档的主动几何入口，封住了历史扭簧求根，未识别其后部状态构造仍会用差分填充雅可比。源码调用链如下。

{tr}

差分宽度为每列 ±10⁻⁶ rad。由完成的 11 个主回放与逐回放的四列正负调用推得 88 次双侧腿级子评估。原日志没有这些子调用的逐次预占和时标，不能追记为已有效计量。差分发生在主姿态闭式构造之后，用于组装传力微分；原主位姿和未裁剪轴值可保留作诊断。此前输出的关节角误差垫未完成独立来源与放大率证明，沿用其名义边界值作工程通过依据亦缺证。停止后开展的是原代码定位、原输入指纹检查和行政封存，无新增几何。

要恢复，最小补正是对原闭环等式组装解析雅可比，禁止走历史差分入口，用空数据测试底层调用预占与上限。现有 B 显式额度已实用 11／12，剩下的一槽只用于同键技术恢复；原有效成果、需复跑的槽位及恢复预算由三方裁定。当前停止不授权扩大角窗或追加落点。

## 总账

B 外层显式评价 **11 次**，其中 F0、F1 及九个锁定落点；D 显式 **0 次**。任何数值求根、静力 LP、CAD **0 次**，累计 **12,523／24,000 次**，剩余 **11,477 次**。两个组的 C/D 物理槽未开启，推荐 **0**，整机 **0 晋级**。原冻结完整区间证书 **1 项**。

[停点机读与调用链](停点_调用链与账.json) · [持久流水](执行持久流水.jsonl) · [尾段持久回执](尾段持久回执.json) · [交付指纹](交付指纹.json)
"""
    f=BASE/'联合审核报告.md'
    with f.open('w',encoding='utf8',newline='\n') as fh:
        fh.write(doc);fh.flush();os.fsync(fh.fileno())
    mf={}
    for x in sorted(BASE.iterdir()):
        if x.is_file() and x.name not in ('执行持久流水.jsonl','交付指纹.json','尾段持久回执.json'):
            mf[x.name]=dict(bytes=x.stat().st_size,sha256=hx(x))
    write('交付指纹.json',mf)
    print('A direct 43, terminal files',len(actual),'B 11, D/C physical 0; best49',best['source_key']['d_mm'],
          min(best['arches']['49']['nom']),'F1 nominal 51',min(f1['arches']['51']['nom']))
