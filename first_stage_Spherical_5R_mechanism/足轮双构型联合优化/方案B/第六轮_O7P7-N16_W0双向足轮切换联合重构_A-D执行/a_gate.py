from source_map import *
import csv,math
import numpy as np
ar=np.asarray
def mx(x):return float(np.max(np.abs(np.asarray(x)),initial=0.))
def open_manifest(p,why):
    return json.loads(sealed(p,why).decode('utf-8-sig'))
def historical(p,man,why):
    p=Path(p)
    key=str(p.relative_to(man.parent)).replace('\\','/')
    v=manifests[man][key]
    return json.loads(sealed(p,why,v['sha256'],v['bytes']))
def clean(q):
    if isinstance(q,dict):return {k:clean(v) for k,v in q.items()}
    if isinstance(q,(list,tuple)):return [clean(v) for v in q]
    if isinstance(q,(np.generic,np.ndarray)):return q.tolist()
    return q
def graph():
    rows=[
     ('R','450 四轮','左辅轮卸至零','同姿换载见证','BCD_三轮降足有限接续与复核.json／D3_WA-L始端零载独立复配'),
     ('R','左辅轮卸至零','Q1','多批有限段与若干独立端点；全边仍缺','逐节点足轮间隙与状态.csv／B_唯一端点四项改善与滚动.json'),
     ('R','Q1','R1','待 B 有限几何','本轮锁定 R1'),
     ('R','R1','R2','依赖 R1 正载与独核','本轮锁定 R2'),
     ('R','R2','R3','依赖 R2 正载与独核','本轮锁定 R3'),
     ('F','800 共同 E0','063.5','有限姿态接续；原 063.5 同姿凸组合','A_063点5跨版本全格力及凸组合.json'),
     ('F','063.5','L064→L065→L080','原有限卸载样点；跨步连续性待证','阶段 II 同帧见证'),
     ('F','L080','F1','待 B 新右足印','C_L_080_初筛_x；冻结物理 L'),
     ('F','F1','F2','依赖 F1 双端零正载与独核','B1 s=1/2'),
     ('F','F2','F3','依赖 F2 双足承载与独核','B1 s=1，首轮身份待全表判定'),
     ('F','F3','450 四轮','后续缺边','本期不开放'),
     ('R','R3','800 共同 E0','后续缺边','本期不开放'),
     ('对照','右承载 064→065→080','800 体系','有限对照，未借入 F','阶段 II 右承载档')]
    return rows
with reserve('read','前置账、既有力学和路线依赖清单最终注册'):
    phase1=root/'第六轮_O7P7-N16十二轴整机与双侧卸载'
    phase2=root/'第六轮_O7P7-N16单足支撑十二轴力矩可行域_阶段II'
    phase3=fn('phase3.py').parent
    co=fn('逐节点足轮间隙与状态.csv').parent
    w3=fn('交付4_计量与预算.json').parent
    mp=[u/'交付_SHA256.json' for u in (phase1,phase2,phase3)]
    manifests={m:open_manifest(m,'阶段发布指纹清单') for m in mp}
    p3audit=historical(phase3/'A0_输入指纹与前置调用账.json',mp[2],'冻结调用账与依赖清单')
    p3final=historical(phase3/'原件回验与实际依赖补充.json',mp[2],'阶段 III 实际读取索引')
    assert p3audit['prior']==12317 and p3final['all_unchanged']
    wledger=j('交付4_计量与预算.json');assert (wledger['current'],wledger['budget'],wledger['remaining'])==(12523,24000,11477)
    prior_seal=historical(phase1/'A0_签批附录34项指纹.json',mp[0],'主模型34项批准附件的索引')
    candidates={}
    for k in ('actual','prior_inventory'):
        for v in p3audit[k]:
            candidates[v['path'].casefold()]=v
    for v in p3final['current_actual']:
        candidates[v['path'].casefold()]=v
    for v in prior_seal['appendix']:
        candidates[v['path'].casefold()]=v
    for m,vv in manifests.items():
        for k,v in vv.items():
            p=m.parent/k
            candidates.setdefault(str(p).casefold(),dict(path=str(p),actual=v['sha256'],bytes=v['bytes'],expected_from=str(m)))
    for v in cache.values():
        candidates[v['path'].casefold()]=dict(path=v['path'],actual=v['sha256'],bytes=v['size'],expected_from='本轮执行稿或用到的依赖索引')
    for k in ('phase3_check.py','phase3_a.py','phase3_cont.py'):
        historical_p=phase3/k;v=manifests[mp[2]][k]
        sealed(historical_p,'旧验收实现仅公式审计',v['sha256'],v['bytes'])
    for s in ('L','R'):
        for f in (64,65,80):
            x=phase2/'同帧见证'/f'A_{s}_{f:03}.json'
            a=historical(x,mp[1],'历史两侧单足端点，仅回读')
            assert a['pass_']
    cfiles=[p for p in co.glob('同帧/D3_*独立复配.json')]
    for p in cfiles:
        sealed(p,'此前轮式侧卸辅轮及三轮独立见证仅回读')
    write('A_现有依赖候选索引.json',candidates)
with reserve('check','两路线原窗、原支与前置载荷 A 放行'):
    q=j('B_唯一端点四项改善与滚动.json')
    ref=j('A_签批回归与路线冻结.json')
    qc=j('C_唯一端点主配载.json');qd=j('D_独立配载.json')
    assert q['pass_'] and qc['pass_'] and qd['pass_'] and q['s']==17/1024
    Rpose=ar(q['body']);Rref=ar(q['body_world_ref_m']);Rfeet=ar(q['feet_world_m'])
    Rp=ar(ref['Q_pose_reference']);Rf=ar(ref['Q_sole_ref'])
    assert mx(Rp-Rref)<1e-14 and mx(1e3*(Rfeet-Rf)-q['window']['foot_offset_world_mm'])<1e-9
    assert min(qc['three_wheel_lower_N'])>30. and min(qd['three_wheel_lower_N'])>30.
    assert qc['WA_L_each_zero'] and qd['WA_L_each_zero']
    zmat=ar([v['new_world_m'] for v in q['material']])[:,:,2]
    assert mx(zmat-zmat[:,0,None])<1e-12
    g0=1000*min(zmat[0])
    Rpos=aR=q['window']
    assert min(aR['body_xyz_margin_mm'])>0 and min(aR['body_rotation_margin_deg'])>0 and np.min(aR['foot_margin_mm'])>0
    # Input chart quantity, computed from the archived linear maps only.
    w=j('B_W0_物理矩阵.json');k=j('B_W0_观测商与提升.json');v0=j('C_W0_4_原双向量.json'); req=j('C_W0_4_矩阵.json')
    assert v0['success']
    xx=np.empty(len(v0['x']));xx[req['permutation']]=v0['x']
    v=ar(k['K'])@xx;taskout=ar(w['task'])@v;obs=ar(w['obs'])@v
    assert mx(ar(w['eq'])@v)<1e-12 and abs(taskout[0]-1.)<1e-12
    vel=v/taskout[0]
    phi=obs[2]/taskout[0]
    legs0=q['model_points'];gap45=j('A_450端点原键重建.json')
    card=j('A_四轮物理卡.json')
    assert tuple(p['wheel'] for p in card)==('WM-L','WA-L','WM-R','WA-R')
    C_R_rigid=(q['contacts'][2]['center'][0]-q['contacts'][3]['center'][0],q['contacts'][2]['axis'],q['contacts'][3]['axis'])
    assert C_R_rigid[0]>.37 and mx(ar(C_R_rigid[1])-[0,-1,0])<1e-12 and mx(ar(C_R_rigid[2])-[0,-1,0])<1e-12
    assert q['arc']['pass_']
    f=j('同帧见证/C_L_080_初筛_x.json');f_replay=j('同帧见证/C_L_接续_80.json')
    f_selected=next(v for k,v in stamp['files'].items() if k.endswith('/C_L_080_初筛_x.json') and '/同帧见证/' not in k)
    p=Path(f_selected['path']);basef=read(p)
    assert basef['key']=='C_L_080_初筛_x' and f['side']=='L' and f['frame']==80
    B1=j('BC_首选两向粗扫_零偏差.json')['B1'][0]
    assert f['pass_'] and f['axis_capacity_pass'] and f_replay['pass_']
    assert mx(ar(f['x_world_m_rad'])-f_replay['x_world_m_rad'])<1e-12
    assert mx(ar(B1['body'])-f['x_world_m_rad'])<1e-12
    fs=ar(f['contact']['grid']); fr=f['result']
    assert fs.shape==(1440,3) and mx(fs[720:])<1e-12 and abs(sum(fs[:720,2])-147.15)<1e-8
    assert np.min(fr['wheel_gaps_m'])>.133 and fr['foot_gaps_m'][1]>.004999 and max(abs(ar(fr['torque'])[:8]))<11.16 and max(abs(ar(fr['torque'])[8:]))<10
    assert f['geometry']['foot_R']==B1['sole_R']
    sc=ar(B1['stance']);fl=sc.copy();fl[1,0]+=math.copysign(.016,gap45['stance'][1][0]-sc[1,0]);fl[1,2]-=fr['foot_gaps_m'][1]
    assert mx((fl-sc)[1])<.020 and abs(fl[1,2]-.05)<1e-12 and abs(gap45['stance'][1][0]-sc[1,0])>.37
    fit=dict(pass_R=True,pass_F=True,
        R=dict(key=q['key'],ref_s=17/1024,body=Rpose,body_ref=Rref,world_ref_feet=Rf,foot_start=Rfeet,real_body=Rpose,
            contacts=q['contacts'],end_wheels=q['end_wheels'],nominal_phases=q['nominal_phases'],
            window=q['window'],g0_mm=g0,targets_mm=[2*g0/3,g0/3,0.],velocity=vel,gamma_rate=phi,source_guards=q['proof'],
            root_bounds=q['root_bounds'],model_points=legs0,quaternion_source_key='body/xyz Euler [roll,-pitch,yaw]',
            yaw_guide_deg_linear_R1=g0/3*taskout[4],load_lower_N=qc['three_wheel_lower_N'],body_sources=['B_唯一端点四项改善与滚动.json','B_W0_物理矩阵.json','C_W0_4_原双向量.json']),
        F=dict(key=basef['key'],start=f['x_world_m_rad'],body_reference_B1_start=B1['body'],
            end_body=gap45['pose'],start_foot=sc,F1_target_foot=fl,sole_rot=f['geometry']['foot_R'],
            source_wheel_geometry=B1['wheels'],anchor_offset=f['offset_world_mm_deg'],original_footprint_rail_mm=20,
            route_progress=[0,.5,1],first_contact_foot='R',load_N=sum(fs[:720,2]),start_foot_gap_m=fr['foot_gaps_m'],
            min_wheel_gap_m=min(np.ravel(fr['wheel_gaps_m'])),stance_geometry_source='BC_首选两向粗扫_零偏差.json::B1[0]',
            physical_left_foot_R_fixed=True,phase_evidence='两主轮与两辅轮 F0 处离地，真实绝对相位未知'),
        geometry_scope='只读原件，A 新姿态／求根／配载／显式评价均为零。')
    write('A_两路线起点与锁定节点.json',clean(fit))
    write('A_实际输入指纹.json',cache)
    with (BASE/'A_事件图逐边源键.csv').open('w',encoding='utf-8-sig',newline='') as handle:
        c=csv.writer(handle);c.writerow(('路线','起点','终点','证据','原键'));c.writerows(graph())
    print('A pass',g0,q['window']['body_Z_positive_margin_deg'],fit['R']['yaw_guide_deg_linear_R1'],fit['F']['min_wheel_gap_m'])
