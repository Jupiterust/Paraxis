from meter import *
import numpy as np
s=read('A_签批与直接原件.json'); base=BASE.parent
def ffind(path):
    keys=[k for k in s['files'] if k.endswith('/'+path) or k==path]
    assert len(keys)==1,(path,keys)
    p=Path(s['files'][keys[0]]['path'])
    assert digest(p)==s['files'][keys[0]]['sha256']
    return p
def j(k):return json.loads(ffind(k).read_text('utf-8-sig'))
with reserve('read','原节点、基座状态与负例的有限只读定位'):
    o=j('B_唯一端点四项改善与滚动.json');r=j('A_签批回归与路线冻结.json')
    print('Q1 refs',r['Q_pose_reference'],r['Q_sole_ref'],o['feet_world_m'])
    for k in ('material','contacts','leg_closure_max_m','starting_quantities','target_quantities','arc','end_wheels'):
        q=o[k]
        print(k,str(q)[:780])
    for k in ('C_唯一端点主配载.json','D_独立配载.json'):
        q=j(k)
        print(k,q['wheel_f_N'],q['three_wheel_lower_N'],q['leg_strict'],q['crank_strict'],q['float_and_part_residual'])
    w=j('B_W0_物理矩阵.json');k=j('B_W0_观测商与提升.json');z=j('C_W0_4_原双向量.json');req=j('C_W0_4_矩阵.json')
    v0=np.array(z['x']);xx=v0.copy();xx[req['permutation']]=v0
    v=np.array(k['K'])@xx;g=np.array(w['task'])@v;ob=np.array(w['obs'])@v
    print('guide',v.tolist(),g.tolist(),ob.tolist(),np.max(np.abs(np.array(w['eq'])@v)))
    for q in ('同帧见证/C_L_080_初筛_x.json','同帧见证/C_L_接续_80.json'):
        f=j(q)
        r=f['result'];print('F source',q,'window',f['anchor'],f['offset_world_mm_deg'],
             'nominal',r['foot_gaps_m'],r['wheel_gaps_m'],r['floating'],r['checks'],r['pressure_peak_kPa'],r['cop'],
             'grid len',len(f['contact']['grid']))
        print('world load',r['force_world_by_contact_role'])
        print('group',str(r['group'])[:200],'contact XYZ',str(r['contact_xyz_m'])[:350])
        print('foot source',f['geometry']['foot_R'],f['geometry']['foot_xy_m'])
    b=j('A_450端点原键重建.json')
    print('450',b['pose'],b['stance'],b['lift_mm'])
    print('e0 extra',j('A_C_000.json')['geometry'].keys())
    print('first stage sign')
    auth=s['approval']
    man=Path(auth).parent/'Paraxis_O7P7-N16_W0双向足轮切换_A-D正式执行任务书_v1.0_分析Agent1签批意见.md'
    h=digest(man);assert h=='CD5166F5E48F90812D784EDF089679E4260342C3D49AE0422658BFD6CC27BE92'
    log('source_register',path=str(man),purpose='分析 Agent 1 签批原件',bytes=man.stat().st_size,sha256=h)
    write('A_分析Agent1原件回验.json',dict(path=str(man),size=man.stat().st_size,sha256=h))
    for pp in ('phase3.py','phase3_edge.py'):
        q=ffind(pp)
        st=q.read_text('utf-8-sig').splitlines()
        print(pp,'head',st[:28])
        if pp=='phase3.py':print('context',st[125:144])
        else:print('definitions',[(i+1,l) for i,l in enumerate(st) if l.startswith('def ')])
