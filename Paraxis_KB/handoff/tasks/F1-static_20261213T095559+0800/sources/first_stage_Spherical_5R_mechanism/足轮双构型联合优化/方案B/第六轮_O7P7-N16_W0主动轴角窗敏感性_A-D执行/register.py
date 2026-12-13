from meter import *
import re,math
parent=BASE.parent
sign=parent/'第六轮_任务书待联合审核'
src=sign/'Paraxis_O7P7-N16_W0主动轴角窗敏感性_右足纵向落点可行域与准静态接载联合研究_A-D正式执行任务书_v1.0_待三方签批.md'
auth=sign/'Paraxis_W0主动轴角窗敏感性_A-D_v1.0_分析Agent1签批与三方执行授权关联.md'
old=parent/'第六轮_O7P7-N16_W0双向足轮切换联合重构_A-D执行'
reg={};direct={}
def rb(p,id,use,expected=None):
    p=p.resolve(); b=p.read_bytes();h=hashlib.sha256(b).hexdigest().upper()
    if expected is not None:assert expected==(len(b),h),p
    reg[str(p).casefold()]=dict(path=str(p),sha256=h,size=len(b),id=id,use=use,expected=None if expected is None else expected[1])
    log('source',path=str(p),size=len(b),sha256=h,expected=None if expected is None else expected[1],use=use,id=id)
    return b
def jr(p,id,use,expected=None):return json.loads(rb(p,id,use,expected).decode('utf-8-sig'))
def by(key):return obj(Path(direct[key]))
with op('read','SHA及实际冻结源读取'):
    assert read('A0_空数据启动验收.json')['pass_']
    ss=rb(src,'executed','签批执行稿',(32610,SHA)).decode('utf8')
    sig=rb(auth,'approvals','同指纹三方执行授权').decode('utf-8-sig')
    assert SHA in sig and 'JP' in sig and 'Agent 1' in sig and 'Agent 2' in sig and '我同意' in sig
    print(sig[:4000])
    for k,path,size,h in re.findall(r'^\| ((?:P|S|T)\d\d) \| \[[^\]]+\]\(<([^>]+)>\) \| [^|]+ \| (\d+) \| [\x60]([A-F0-9]{64})[\x60] \|$',ss,re.M):
        p=(sign/path).resolve();rb(p,k,'执行稿附录',(int(size),h));direct[k]=str(p)
    assert len(direct)==43
    hist=by('S11')
    assert (hist['final'],hist['cap'],hist['remaining'],hist['geometric_roots'],hist['static_LP'])==(12523,24000,11477,0,0)
    prev=by('T05')['files'];ix=jr(old/'A_现有依赖候选索引.json','prior index','原阶段依赖来源索引')
    expected={}
    for k,v in ix.items():
        expected[k]=dict(path=v['path'],sha256=v.get('actual'),size=v.get('bytes',v.get('nbytes')))
    for k,q in prev.items():
        v=expected.get(k,{})
        assert v.get('sha256',q['sha256']) in (None,q['sha256'])
        expected[k]=dict(path=q['path'],sha256=q['sha256'],size=q['size'])
    for k,v in reg.items():expected[k]=v
    write('A_冻结直接原件.json',dict(direct=direct,actual=reg,authorization=str(auth),prior=12523))
    write('A_允许依赖预期索引.json',expected)
with op('arithmetic','锚点同键、角窗和落点锁定'):
    olda=by('S04')['F'];f0=by('S13');f1=by('S06');b0=by('T02')['B1'][0]
    p0=f0['x_world_m_rad'];pos=olda['start_foot'];pose_window=olda['body_reference_B1_start']
    assert olda['key']=='C_L_080_初筛_x' and f0['side']=='L' and f0['frame']==80 and f0['pass_']
    assert pos==b0['stance']==[[0.,-.125,.05],[0.,.125,.055]]
    assert max(abs(a-b) for a,b in zip(p0,b0['body']))<1e-12 and b0['issues']==[]
    assert f1['pose_attempted_m_rad']==p0 and f1['target_foot_world_m']==olda['F1_target_foot']
    assert f1['issues']==['leg_margin_deg']
    x0=1000*(0-pos[1][0])
    # E0 and B1 are exact mathematical prescribed anchor values; the
    # finite physical checks still apply their independently carried residuals.
    e=16*math.ulp(20.)
    U=math.nextafter(min(20.,20.-x0-e),-math.inf)
    assert 0<U<=20 and abs(f1['target_foot_world_m'][1][0]*1000-x0)+e<20
    assert abs(1000*(.05-pos[1][2]))+e<20
    f0_grid=f0['contact']['grid']
    assert len(f0_grid)==1440 and abs(sum(r[2] for r in f0_grid[:720])-147.15)<1e-8
    assert not any(abs(q)>0 for r in f0_grid[720:] for q in r)
    assert min(y for x in f0['result']['wheel_gaps_m'] for y in x)>.133
    # Use archived d=0 column and exact previous mass; no newly evaluated pose in A.
    keys={k:dict(sole=[pos[0],s],kind=k) for k,s in [('F0',pos[1]),('F1',olda['F1_target_foot'][1])]}
    for k in range(9):
        d=k*U/8
        keys[f'49-{k}']=dict(kind=f'49-{k}',sole=[pos[0],[d*.001,.125,.05]],d_mm=d,d_hex=d.hex())
    notes=dict(pose=p0,anchor_body=pose_window,footorient=olda['sole_rot'],history=dict(R1='原有限排除只涵盖签批R1',W0_450='横桥CPE和20/39不升级'),
        origin='phaseIII B1[0]; C_L_080_初筛_x',U_mm=U,x0_mm=x0,e_x_mm=e,
        e_note='两源为相同零足印位置的冻结数学输入，模型双表角及几何误差在几何包独核；此栏仅数值传递及生成舍入。',
        kinds=keys,pass49=True,pass51=True,axis=['L_M1','L_M2','L_M3','L_M4','R_M1','R_M2','R_M3','R_M4'],
        baseline=dict(F0foot=[0,5],F0load=[147.15,0],original_angles_F1=f1['info']['angles'],shape='HPT_slot32'),
        pre_front_50='unload_model.geom -> single_core.strict -> geometry_margin.active_deg；然后active49；当前从原解析回归读未裁剪角，另按历史顺序复判。',
        historical_hardware_50='未核实',controls='硬止挡、实体扫掠和控制器限位资料未核实；49/51决策只在冻结数学约束下。')
    write('A_物理键与窗口.json',notes)
    write('A_角窗来源.json',dict(
        why49=['S18：旧数学±50°','S19：双端各留1°','S20：不含N16曲柄的八腿轴绝对窗'],
        raw='paraxis_round4_lateral.spherical/geometry中reg是闭合判别，error第一组theta、第二组drive判退，独立于原始角。',
        early='single_core.geometry_margin.active_deg；由unload_model.geom在active49前调用。',
        combined='r62_detailed.clean_geometry可能合并数学主动窗与theta，禁止把通用错误自动移除。',
        late='phase3_route.controls leg_margin_deg，原±49°；51组仅调整该已分离数学裁定。',
        mechanisms='机械止挡、实物干涉、控制器限位分别待核，不将角区间代作实机可用。'))
    print('Passed A, direct',len(direct),'U',U,'F0/F1 freeze',olda['key'],f1['info']['angles'][4],f1['info']['angles'][7])
