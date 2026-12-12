"""Pinned Q1 checks and scalar signed velocity coefficients."""
import csv
import hashlib
import json
import re
import sys
import time
import types
from pathlib import Path

import numpy as np
from mpmath import iv

OUT=Path(__file__).resolve().parent
BASE=OUT.parent
TASKS=BASE/'第六轮_任务书待联合审核'
P=BASE/'第六轮_O7P7-N16三轮支撑空间多目标效率边界与杆轴代理'
PREFIX='Paraxis_O7P7-N16三轮支撑完整有界空间切向降足能力与多窗口效率极限'
SHA='C62259F91DAEC53BB5A4C39E5FF1089621B9BDA4D3A0F1D1D7E8D2AFA2280C02'
CAP=np.array([2.,2.,.010,.002,.002,.050])
RECT=[[.75,1.],[0.,.03125]]
iv.dps=50

def sha(b):
    return hashlib.sha256(b).hexdigest().upper()

def j(p):
    return json.loads(p.read_text(encoding='utf-8-sig'))

def enc(x):
    if isinstance(x,(np.ndarray,np.generic)):
        return x.tolist()
    if isinstance(x,Path):
        return str(x)
    raise TypeError(type(x))

def out(n,x):
    (OUT/n).write_text(json.dumps(x,ensure_ascii=False,indent=2,default=enc,allow_nan=False)+'\n',encoding='utf8')

def tab(n,rows):
    with (OUT/n).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for x in rows for k in x)))
        w.writeheader()
        for x in rows:
            w.writerow({k:json.dumps(v,ensure_ascii=False,default=enc) if isinstance(v,(list,tuple,dict,np.ndarray)) else v for k,v in x.items()})

def printed(m):
    return [np.nextafter(float(m.a),-np.inf),np.nextafter(float(m.b),np.inf)]

def load():
    t=time.perf_counter()
    task=TASKS/(PREFIX+'_正式执行任务书_v1.0_待三方签批.md')
    sig=TASKS/(PREFIX+'_正式执行任务书_v1.0_三方签批与负责人执行授权关联.md')
    prop=TASKS/(PREFIX+'_正式研究提案_v1.0_待三方联合审核.md')
    pins=[(task,SHA,16280),(sig,'B8B5121AFCA8CE5552A45178B8BC0E1FAFD40E7C168F769B78A2F1EC3FF2F93A',1838),
        (prop,'80E9560CBD592DF4AD678538658EA3BA1791989E29F9B27C8814820A477F1FDD',8045)]
    for p,h,n in pins:
        raw=p.read_bytes()
        assert sha(raw)==h and len(raw)==n,p
    assert SHA in sig.read_text(encoding='utf8')
    manifest=P/'交付_SHA256.json'
    mf=j(manifest)
    assert len(mf)==25
    def module(n):
        p=P/(n+'.py')
        b=p.read_bytes()
        assert sha(b)==mf[p.name]['sha256'] and len(b)==mf[p.name]['bytes']
        m=types.ModuleType(n);m.__file__=str(p)
        sys.modules[n]=m
        exec(compile(b,str(p),'exec'),m.__dict__)
        return m
    prev=module('a_family')
    # Frozen read-only functions are used for the original geometry and
    # independently assembled direct tangency. No upstream writer runs.
    r,old,tang,mg,plan,q,x,k,ref,ap,prev_archive=prev.bootstrap()
    for p,h,n in pins:
        r.pin(p,h,n,sig)
        r.b(p,'本轮签批和授权')
    r.b(manifest,'前专项25项原交付')
    for f,rec in mf.items():
        r.pin(P/f,rec['sha256'],rec['bytes'],manifest)
        r.b(P/f,'前专项原交付逐份')
    log=r.j(P/'执行与输入终检.json','前专项输入及总账')
    assert log['current']==12377 and log['packs']==dict(A=0,B=0,C=0)
    for rec in log['input_files']:
        r.pin(rec['path'],rec['sha256'],rec['bytes'],P/'执行与输入终检.json')
        r.b(rec['path'],'前专项实际传递依赖')
    assert len(r.refs(task,'签批稿引用'))==10 and len(r.refs(prop,'提案引用'))==5
    r.b(P/'三方正式结项与勘误归档_v1.0.md','正式归档与额度')
    annex=P/'三方结项勘误'
    seal=annex/'勘误附件_SHA256.json'
    for f,v in r.j(seal,'八行独立附件指纹').items():
        path=annex/f if (annex/f).exists() else P/f
        r.pin(path,v['sha256'],v['bytes'],seal)
        r.b(path,'八行勘误附件')
    def getcsv(p):
        return list(csv.DictReader(r.t(p,'正式表及八行对照').splitlines()))
    ori=getcsv(P/'C_四项对照新旧逐窗.csv')
    new=getcsv(annex/'C_四项对照新旧逐窗_八行修正版.csv')
    p0=r.j(P/'A_Q1仿射映射与误差.json','冻结D0系数、误差、四历史方向')
    dif=[]
    for a,b in zip(ori,new,strict=True):
        delta=[z for z in a if a[z]!=b[z]]
        if delta:
            assert delta==['new_consumption_upper'] and a['direction']=='原路线延续'
            assert float(a[delta[0]])<0 and float(b[delta[0]])<0 and 'L/中心线代理/' in a['row']
            dif.append(dict(row=a['row'],before=float(a[delta[0]]),after=float(b[delta[0]])))
    assert sorted(int(v['row'].split('/')[2]) for v in dif)==[0,1,2,5,66,67,71,72]
    assert len(new)==1652
    cH=min(float(z['margin_lower'])/(4*float(z['new_consumption_upper'])) for z in new if z['direction']=='原路线延续' and z['category']=='内部' and float(z['new_consumption_upper'])>0)
    assert abs(cH-.3143752536587578)<2e-15
    p=old.start(q,k,ref)
    assert q['key']==p0['point_key'] and q['only_mode']==p0['contact']=='K012'
    wk,wr=tang.fixed_wrenches(r,q)
    derivative=tang.old_series(r,p,k,q,x,plan)
    M,_,Q=old.columns(p,k,q)
    obj,rows,G,scale=tang.geometry(p,k,q)
    back=tang.recovery(G,scale,M,rows,obj,p,q,k)
    U=back['augmented_input_rows']
    B=back['rank_upper_basis']
    I=np.eye(7)
    assert np.max(abs(U@B-I))<=1e-12 and np.max(abs(B[:,:6]-M))<1e-11
    assert np.max(abs(B[:,6]-np.eye(24)[21]))<1e-13
    nmap=[mg.n16_map(r,ap,p,q,k,i) for i in (0,1)]
    rate=[]
    phase=[]
    material=[]
    for i,o in enumerate(obj):
        twice=np.zeros((4,6))
        for g,(gain,*_) in enumerate(o['upper']):
            twice[2*g:2*g+2]=M[6+4*i+2*g]+np.outer(gain,M[7+4*i+2*g])
        rate.append(twice)
        phase.append(nmap[i]['gain'][:,None]*M[15+3*i])
        # Angular velocity is constrained to world Z for each sole.
        # Therefore its Z-rate equals the corresponding origin Z-rate
        # for every material point, including a nonzero plate thickness.
        material.append(dict(side='LR'[i],sole_world_linear_coeff=o['S']@M,
           sole_heading_rate_coeff=M[16+3*i],sole_pitch_roll_world_rate='0,0',
           min_max_reference_vertical_rate_same=True))
    motor=np.concatenate(rate+phase)
    C=np.array(p0['u_coeff'])
    family_inputs=[C@np.array([1,a,b]) for a,b in ((.75,0),(.75,1/32),(1,0))]
    u0=np.asarray(plan['fixed_full_input'][:6]);u0=u0/(Q[0]@u0)
    cases=[u0,*family_inputs]
    source=getcsv(P/'A_四项归档回归.csv')
    check=[]
    for uc,oldrow in zip(cases,source):
        before=np.array(json.loads(oldrow['input']))
        a0,b,rb,rl,ka=Q@uc
        assert np.max(abs(before-uc))<1e-12 and max(abs(a0-1),abs(b-float(oldrow['rho'])),abs(rb-float(oldrow['rB'])),abs(rl-float(oldrow['rL'])),abs(ka-float(oldrow['kappa'])))<2e-12
        check.append(dict(case=oldrow['case'],u=uc,a=a0,b=b,r_B=rb,r_L=rl,kappa=ka,
                          twelve_axis_rad_per_mm=motor@uc,rate24=M@uc,delta_u=uc-before,
                          delta_output=[b-float(oldrow['rho']),rb-float(oldrow['rB']),rl-float(oldrow['rL']),ka-float(oldrow['kappa'])]))
    scalar_cols=[mg.scalars(p,k,q,[mg.I(i==j) for i in range(6)]) for j in range(6)]
    ai=list(zip(*[z[0] for z in scalar_cols]))
    roll=list(zip(*[z[3] for z in scalar_cols]))[0]
    names=['a','b','rB','rL','k','roll']
    Ki=dict(zip(names,[*ai,roll]))
    Kn=dict(zip(names,[*Q,np.rad2deg(old.jlog(p[-1])[0])@np.eye(6)[3:]]))
    # Original rho is a same-point ratio from the source unnormalized direction.
    ui=list(map(mg.I,plan['fixed_full_input'][:6]))
    rho=mg.dot(Ki['b'],ui)/mg.dot(Ki['a'],ui)
    assert printed(rho)[0]<float(Q[1]@u0)<printed(rho)[1]
    out('A_原件与八行勘误.json',dict(task_sha256=SHA,lock=q['key'],changes=dif,original_corrected_H_mm=cH,
          items=r.finish()))
    out('A_Q1速度和三域.json',dict(key=q['key'],signatures=SHA,reference_progress=17/1024,Q1=q['body'],headings=p[3],
         phases=q['nominal_phases'],branches=q['old_leg_root_key'],wheels=wk,Q1_static=wr,original_endpoint_derivative=derivative,
         row_keys=rows,closed_basis=M,inverse_map=U,forward_basis_with_air_free_rotor=B,rank=back,
         input_caps=CAP,zero_descent_boundary='a=0 不参与归一化；例如零构型速度与空中转子支路',
         rank_argument='主轮双缘钉住两侧倾角，K012右主辅轮纵向悬臂分开决定CPE朝向/俯仰，左悬臂非零决定转向，闭环固定根。独立输入加空中转子恢复全部24列。',
         null_argument='只有第21号空中转子在指定六输入全零后的核内。轮胎/轮毂轴对称，无接触力且没有实体相位代理。',
         coordinate_convention='世界m/rad；第一至三列机身线速，4-6列世界角速，随后八输出极方位、左右三踝/足姿、四轴相位；归档秩使用0.1m特征尺度。',
         material=material,actuator_coeff_rad=motor,
         metric_coeff=Kn,metric_coeff_enclosure={p:[printed(v) for v in rr] for p,rr in Ki.items()},
         b_fixed=list(printed(rho)),D0_box=RECT,D0_coeff=C,
         inclusion='D0 逐列满足 a=1、b=rho、rB=rL，且六输入全域界内；D1 等分为 D2 同一底层多胞体的超平面截面；D1 施回 α、β 构造及固定 b 恢复 D0。',
         max_matrix_closure=np.max(abs(G@M)),max_inverse_roundtrip=np.max(abs(U@B-I)),fixed_angular_sign='物理外向N16两端以杆长导数回读；上腿轴按原B分支 dq/dθ',
         algebra_budget='四历史方向、六独立列加仿射常数；显式分解/秩/逆映射保守计45次'))
    tab('A_四项历史回归.csv',check)
    return dict(r=r,old=old,tang=tang,mg=mg,q=q,p=p,k=k,reference=ref,ap=ap,nmap=nmap,obj=obj,rows=rows,M=M,
           motor=motor,Ki=Ki,Kn=Kn,rho=rho,rho0=float(Q[1]@u0),D0=p0,case=check,prev=prev,prev_new=new,
           A_wall_s=time.perf_counter()-t)
