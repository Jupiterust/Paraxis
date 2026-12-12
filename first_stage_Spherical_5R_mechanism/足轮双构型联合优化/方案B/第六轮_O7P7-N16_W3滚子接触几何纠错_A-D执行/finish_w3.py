from meter import *
import csv
from collections import Counter
def md(name,s):
    with (O/name).open('w',encoding='utf8',newline='\n') as f:
        f.write(s.strip()+'\n');f.flush();os.fsync(f.fileno())
def card(name,headers,rows):
    with (O/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f);w.writerow(headers);w.writerows(rows);f.flush();os.fsync(f.fileno())
p0=read(O/'A_授权及冻结源原件.json');links=p0['index']
with op('read','输入终检及上游归档指纹复核'):
    expected={}
    upstream=Path(links['physical.py']['path']).parent/'交付_SHA256.json'
    manifest=read(upstream)
    h0=digest(upstream)
    emit0('source_read',path=str(upstream),digest=h0,bytes=upstream.stat().st_size,source='原A～D归档签发指纹')
    def find_values(x):
        if isinstance(x,dict):
            for k,v in x.items():
                if isinstance(v,str) and k.lower() in ('sha256','sha'): yield v.upper()
                else:yield from find_values(v)
        elif isinstance(x,list):
            for y in x:yield from find_values(y)
    authorised=set(find_values(manifest))
    dep=read(O/'B_传递源指纹.json')
    for n,j in dep.items():
        if j['sha256'] in authorised:j['expected_matches'].append(str(upstream))
        if j['expected_matches']:j['expected_status']='上游文档匹配'
    final={}
    for name,v in (links|dep).items():
        p=Path(v['path']);h=digest(p);nn=p.stat().st_size
        assert (h,nn)==(v['sha256'],v['size']),p
        final[name]=dict(v,measured_final_sha256=h,measured_final_bytes=nn)
    write('D_输入终检及授权关联.json',dict(approval=p0['original_confirmation'],task=p0['tasks'],
        team=p0['team'],JP=p0['jp'],expected_task_sha=p0['sha256'],direct_count=18,
        signatures=final,prior_manifest=dict(path=str(upstream),sha256=h0,size=upstream.stat().st_size),
        signed_envelope_note='上游发布矩阵源已登记。其余未执行历史求解器导入、CAD重新打开或新工况。'))
with op('check','四项交付和额度终检'):
    g=read(O/'A_接触关口.json');right=read(O/'A2_右八滚子直接构造.json')['rows']
    left=read(O/'A4_左侧正隙与镜像.json')['rows']
    b=read(O/'B2_独立速度与旧证书逐项.json');w=read(O/'D2_独立见证与有据下界.json')
    t=read(O/'D1_几何与传递独核.json')
    c=read(O/'C3_结果.json');d=read(O/'D-LP3_结果.json')
    h=read(O/'B3_原向量与纠正后端点力.json');i=read(O/'B4_原向量与纠正后端点力.json')
    def rcos(v):return json.dumps(v,ensure_ascii=False,separators=(',',':'))
    card('交付1_八滚子接触几何.csv',['源键','物理侧','滚子','轴心 mm','有向几何轴','s=-10 mm世界点','s=+10 mm世界点','端点高 mm','中点高 mm','端差 mm','端差误差 mm','最低高度 mm','最低高度误差 mm','最低高度下界 mm','接触证据'],
         [(g['Q1'],side,k,*[rcos(x[f]) for f in ('C_mm','e')],*[rcos(p) for p in x['ends_mm']],
          rcos(x['ends_z_mm']),x['mid_z_mm'],x['delta_z_mm'],x['delta_z_err_mm'],x['min_gap_mm'],
          x['height_error_mm'],x['min_gap_lower_mm'],'冻结结构恒等，整线 z=0' if side=='R' and k==0 else '严格正隙')
          for side,v in [('R',right),('L',left)] for k,x in enumerate(v)])
    card('交付2_同帧配载核对表.csv',['后端','归档中心承载槽','旧外点零载槽','旧中心法向力 N','新负端法向力 N',
         '新正端法向力 N','腿轴最小余量 N·m','踝轴最小余量 N·m','最大被动轴平衡残差 N·m','摩擦系数'],
       [(v['backend'],v['original_loaded_slot'],v['historical_zero_outside_slot'],
         v['original_load']['WA-R'],*[a[2] for a in v['new_ground_on_roller_world_N']],
         min(v['axes12_margins_Nm'][:8]),min(v['axes12_margins_Nm'][8:]),
         max(abs(x) for x in v['passive_residual_Nm']),v['friction_mu']) for v in (h,i)])
    labels=['L_M1','L_M2','L_M3','L_M4','R_M1','R_M2','R_M3','R_M4',
            'L_N16_1','L_N16_2','R_N16_1','R_N16_2','WM-L','WM-R']
    card('交付3_十四端口与任务回放.csv',['端口','主算 rad/mm','独核 rad/mm','容量绝对值 rad/mm','主算换算 rpm/(mm/s)'],
      [(k,x,y,.05,x*60/(2*3.141592653589793))
         for k,x,y in zip(labels,*(r['port14_rad_per_mm'] for r in w['both']))])
    bounds=w['W3_provenance_lower'];lam=bounds['kappa_conservative_lower_deg_per_mm']
    heading=t['zero_world_yaw_max_abs_kappa'];oldb=t['old_yaw_029_b_upper_rederived_mm_per_mm']
    row=dict(b11_old=digest(O/'B2_独立速度与旧证书逐项.json'),B11_pass=True,
      fixed_rho=2.7166487106598143,b11_k_cap=.29,b11_rho_upper=oldb,zero_omega_k_bound=heading,
      nominal_W3=[c['raw']['objective'],d['raw']['objective']],kappa_W3_lower=lam,
      W0_lower_valid=b['W0']['w0_new_C4_certified_interval'][0],W0_upper_conditional=w['W0_upper_conditional'],
      conditional_gap=w['conditional_cost_gap_at_least_deg_per_mm'],recommendation_count=0,
      slots=[dict(pair='C1/D-LP1',status='解析封存',proof='κ=0 和 ρ≥0 不相容'),
        dict(pair='C2/D-LP2',status='解析封存',proof='κ>0.29°/mm；世界 ωz=0 同样排除'),
        dict(pair='C3/D-LP3',status='名义已走',proof='主、独后端各一次，保守下界单列')],
      label_correction='B1 tasks 最后字段原写 omega_z_deg，物理行 I[5] 实为世界偏航角速率 rad/mm。D2同时记录两种单位；矩阵和结果不受影响。')
    write('交付3_槽位与比较裁定.json',row)
    md('W3_Q1_A-D联合审核报告.md',fr"""
# Paraxis W3 滚子接触几何纠错与 Q₁ 同点比较

**建议保留 W0 为主基准，本专项推荐 0 个 W3 方向。** Q₁ 的右侧 0 号滚子名义下母线整线贴地。双端几何纠错后，原 DS、IPM 两套配载均可按同帧转移。保持双端接触时，原证书的 κ≤0.29°/mm 排除条件仍适用。固定收差任务的 W3 名义最小偏航消耗为 **{d['raw']['objective']:.9f}°/mm**，在原几何及旋转对数误差下的独立保守下界为 **{lam:.9f}°/mm**。W0 的 {w['W0_upper_conditional']:.10f}°/mm 仍按上轮裁定为条件性上界。若补足该上界的严格可行性，W3 同任务偏航消耗至少多 **{w['conditional_cost_gap_at_least_deg_per_mm']:.6f}°/mm**。

签批原稿 18,893 字节，SHA-256 为 **{SHA}**。JP 原始执行授权为签批消息末尾的“我也同意”，紧随的指纹消息标明版本。运行核对 18 项直接输入及实际采用的派生证明和程序文本。冻结模型、Q₁ 装配支、原位姿窗及额定参考沿用原档。对仅现场记录且未具单独签批预期值的传递文件，终检按上游发布清单与实际指纹分别登记。[签批及源指纹](D_输入终检及授权关联.json)

## 1. 接触身份及纠错

Q₁ 对应 X_End 等收差净恢复、K012、λ＝0.1，C1 参考 s＝17/1024。世界地面 z＝0，长度表使用 mm。W3 自带滚子相位 η＝0，W0 源档右辅轮相位 −0.17271286430113844 rad 仅用于旧域溯源。右侧轮毂正向是世界 −Y，滚子 0 几何轴与正向被动轴同为 `(−√3/2, −1/2, 0)`。左侧反射行列式为 −1，角速度轴带奇偶因子。右轮原 h＝−16.04141303105273 mm，来源是 `engine.py::pair` 对同一冻结右轮心的接地标定。名义几何中的右宿主注册是同一旋转与其转置相乘，且 0 相位使 \(e_z=0\)。冻结高度保留生成关系 \(h=R-O_z\)，整线贴地由该关系和 0 相位确定。

| 项目 | 证据 |
|---|---|
| 旧端点沿 e | −20／0 mm。浮点 `e_z≈{read(O/'A1_旧接触两点.json')['z_axis']:.4g}` 先触发符号半长移位，随后近水平分支再展开半长。 |
| 新端点沿 e | −10／+10 mm，世界坐标为 {g['ends_mm']} mm。独立局部构造核对长度、端面、半径及地面。 |
| 右侧其他 7 滚子 | 最小保守正隙 **{g['minimum_R_other_mm']:.9f} mm**。 |
| 左辅轮 | 最小保守正隙 **{g['minimum_L_mm']:.9f} mm**，沿用零载。 |
| 实体边界 | 结构恒等只用于冻结数学注册。滚子轴线、安装偏差、胎面接触变形及地面实测误差待证。 |
| Wheel_450 | 已存 DS、IPM 在左右辅轮均含中心加单边外点的旧两槽，登记同类纠错风险。该姿态的几何、接触与载荷维持原证据等级。 |

[两侧八滚子表](交付1_八滚子接触几何.csv) · [右侧独立坐标回代](A3_局部极坐标回代.json) · [左侧镜像及误差](A4_左侧正隙与镜像.json) · [450 mm 只读风险登记](A_450mm仅归档影响.json) · [独立几何纠错实现](roller_geometry.py)

## 2. 同点速度、命令核与力系

旧点到物理两端的速度映射是 `[[0.5,0.5],[-0.5,1.5]]`。行列式为 1，对两端完整三向等式等价。三向回代最大差 **{b['affine_end_velocity_m_per_mm']:.3g} m/mm**。两端共享同一轮毂、滚子轴速。双端的法向平均消去轮毂与滚子项；右主轮至母线中点的纵向间距约 373.012 mm，遂固定右 CPE 的 Pitch。主轮双缘同时锁定横滚。端点差再锁定右辅轮毂自转及右宿主偏航；主轮的侧向行和斜滚子轴消去滚子自转与右主轮滚动，得到右 CPE 瞬时静止。纠正 W3 的活动速度域包含于同约束口径的 W0 速度域。

除去左空轮自转，W3 速度矩阵秩 19，自由速度维数 5。闭环在固定十二主动轴后无任务核，固定十二轴加两主毂亦然。由四组球面驱动与两套 N16 各自的非退化、以及右 CPE 在活动支静止给出解析依据。零载左空轮相位与空转留为自由变量；在输出见证中取零代表。此证据限于同点和原接触活动集。

原 Q₁ DS 中心承载槽编号 1，IPM 为 0，旧外点均零载。按世界点识别，归档中点载荷 **{h['original_load']['WA-R']:.12f} N**。纠错后两端各约 **{h['new_ground_on_roller_world_N'][0][2]:.12f} N**，按原零剪力比较条件验收，合力、合矩、被动轴残差和十二轴原力矩均回归。腿／踝最小容量余量约 **{min(h['axes12_margins_Nm'][:8]):.6f}／{min(h['axes12_margins_Nm'][8:]):.6f} N·m**。物理作用端为地面对滚子；轮组对 CPE 的地面载荷增量移矩后同原档，完整安装载荷还包括冻结的轮组自重。单边开离分支、载荷连续性和实物摩擦未获本次证据。

[双端物理速度矩阵](B1_纠正W3物理矩阵.json) · [独立速度及证书前提](B2_独立速度与旧证书逐项.json) · [同帧配载表](交付2_同帧配载核对表.csv) · [DS 原／新数据](B3_原向量与纠正后端点力.json) · [IPM 原／新数据](B4_原向量与纠正后端点力.json)

## 3. 排除证书与同任务结果

| 查询 | 结果及证据等级 |
|---|---|
| C1／D-LP1，κ=0、ρ≥0 | 解析排除、封存。 |
| C2／D-LP2，最小 κ、ρ≥0 | **κ>0.29°/mm** 为受检域必要条件。在 κ≤0.29 下，保守收差率上界 **{oldb:.10f} mm/mm**。世界 ωz=0 则原旋转对数交叉项使 `abs(κ)<{heading:.9g}°/mm`，同样触发排除。 |
| C3／D-LP3，ρ={row['fixed_rho']:.12f}、两项 X≥0.60、abs(Roll)≤0.010 | 原 14 端口 0.050 rad/mm 及六观测界保持。两个后端的名义目标差 **{w['raw_objective_abs_diff']:.3g}°/mm**。世界偏航率约 **{w['both'][1]['world_yaw_rad_per_mm']:.9f} rad/mm**。 |
| C3 证据 | 名义见证在机身 X 恢复、Roll 和世界 Pitch 率三项贴界。独核以右 C 点静止与 OC 定长消去机身竖向速度，在原误差范围内推出 **κ≥{lam:.9f}°/mm**。名义原向量可复现；工程可执行上界待实物和轨迹验证。 |
| W0 同任务比较 | 新共同域 W0 有效下界 **{row['W0_lower_valid']:.10f}°/mm**；条件性上界仍为 **{row['W0_upper_conditional']:.10f}°/mm**。名义与条件性比较均未显示 W3 收益。严格的跨轮型定量排序仍依赖 W0 上界的十四端口合成误差与可行性补证。 |

十四端口表以左足实际降足速度乘相应 rad/mm，可换算 rad/s。速度矩阵最后一项直接读的是世界 ωz（rad/mm）。B1 内的 `omega_z_deg` 标签勘误已单独登记，未改变矩阵或求解结果。静力使用原姿态、等效力系和同一 15 kg 质量口径。连续接触、真实安装、滚子变形、机械避让、足轮切换和足底接载仍各需独立证据。

[主算矩阵及原向量](C3_矩阵.json) · [主算结果](C3_结果.json) · [独核矩阵及原向量](D-LP3_矩阵.json) · [独核结果](D-LP3_结果.json) · [有据下界及双端复算](D2_独立见证与有据下界.json) · [十四端口](交付3_十四端口与任务回放.csv) · [槽位裁定及单位勘误](交付3_槽位与比较裁定.json)

## 4. 联合审核停点

完成 A～D，累计新增切向 LP **2 次**、显式同点评价 **10 次**、固定阶分解 **7 次**，总账 **12,523／24,000 次**，余 **11,477 次**。新姿态、配载、实体改动均为 **0**。冻结模型完整区间证书仍为 **1 项**，整机 **0 晋级**。本轮剩余 4 个 LP 槽已解析封存；此前封存 12 次和 A～G 待裁定 18 次均未转入。空数据真实超时及失败保存在流水。A 包一条字段查看脚本的末项把列表按字典打印，后续用受监督读取修正，未消耗显式或 LP 槽。工作中查看签批文本和部分已登记源文本存在受监督运行外的重复只读查看，未单列实测；计时表只报告持久流水实测时段，不补估。资料与执行口径一并提交 JP、分析 Agent 1 和原项目分析 Agent 2 联合审核。

[执行账](交付4_计量与预算.json) · [末次外层封账](交付4_外层最终封账.json) · [持久流水](执行持久流水.jsonl) · [交付指纹](交付_SHA256.json)
""")
    all_log=list(map(json.loads,LOG.read_text('utf8').splitlines()))
    kinds=Counter((e['pack'],e['kind']) for e in all_log if e['event']=='op_reserve')
    assert sum(v for (p,k),v in kinds.items() if k=='lp')==2
    assert sum(v for (p,k),v in kinds.items() if k=='explicit')==10
    assert sum(v for (p,k),v in kinds.items() if k=='decomposition')==7
    write('交付4_计量与预算.json',dict(
        package_usage={p:{k:kinds[p,k] for k in ('explicit','decomposition','lp')} for p in 'ABCD'},
        signed_caps={'A':[4,0,0,1200],'B':[4,12,0,1800],'C':[0,0,3,900],'D':[2,6,3,1200]},
        seals=[{k:v for k,v in e.items() if k!='task_sha'} for e in all_log if e['event']=='slot_sealed'],
        previous=12521,current=12523,budget=24000,remaining=11477,old_sealed=12,pending_unused=18,
        new_load_solve=0,new_pose=0,cad=0,certificate_original=1,promoted=0,route_recommendations=0,
        execution_notes=['A 包资料字段展示末项曾退出一次，后续单独核查。','部分已经受监督读回的文本另作只读重复显示，未记录相应墙钟。'],
        actual_outer_wall='见外层最终封账及原始流水。'))
    manifest={}
    for f in sorted(O.iterdir()):
        if f.is_file() and f.name not in ('执行持久流水.jsonl','交付_SHA256.json','交付4_外层最终封账.json'):
            manifest[f.name]=dict(path=str(f),sha256=digest(f),bytes=f.stat().st_size)
    write('交付_SHA256.json',manifest)
print('Five key numbers:',row['nominal_W3'],row['kappa_W3_lower'],row['W0_upper_conditional'],row['conditional_gap'],12523)

with op('check','交付文件、相对链接与摘要一致性'):
    import re
    fn=O/'W3_Q1_A-D联合审核报告.md'
    links=re.findall(r'\]\(([^)]+)\)',fn.read_text('utf8'))
    for path in links:
        if path!='交付4_外层最终封账.json':
            assert (O/path).is_file(),path
    manifest=read(O/'交付_SHA256.json')
    for path,v in manifest.items():
        assert (O/path).stat().st_size==v['bytes'] and digest(O/path)==v['sha256'],path
    for path,count in [('交付1_八滚子接触几何.csv',16),('交付2_同帧配载核对表.csv',2),('交付3_十四端口与任务回放.csv',14)]:
        with (O/path).open(encoding='utf-8-sig',newline='') as f:
            assert len(list(csv.DictReader(f)))==count,path
    print('Verified report links and individual artifacts:',len(links),len(manifest))
