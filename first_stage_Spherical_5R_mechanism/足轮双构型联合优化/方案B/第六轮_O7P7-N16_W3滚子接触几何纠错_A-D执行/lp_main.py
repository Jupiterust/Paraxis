from meter import *
import numpy as np
a=np.asarray
CAP=a([2,2,.01,.002,.002,.05]);RHO=2.7166487106598143
def mx(x):return float(np.max(abs(x),initial=0.))
seal_names={'C':('C1','C2'),'D':('D-LP1','D-LP2')}
def one():
 assert PACK in 'CD'
 gate=read(O/'B_放行及输入指纹.json')
 assert gate['pass_loads']
 for k,v in gate['sources'].items():assert digest(O/k)==v,k
 core=(O/('B1_纠正W3物理矩阵.json' if PACK=='C' else 'D1_独立矩阵.json'))
 z=read(core);cert=read(O/'B2_独立速度与旧证书逐项.json')
 assert cert['strict_certificate']
 for key in seal_names[PACK]:
    ev=(O/'B2_独立速度与旧证书逐项.json') if PACK=='C' else (O/'D1_几何与传递独核.json')
    seal(key,'名义双端支解析下界严格高于0.29°/mm；世界零偏航仍在排除区域。',digest(ev))
 key='C3' if PACK=='C' else 'D-LP3'
 if PACK=='D':assert read(O/'C3_结果.json')['launched']
 K=a(z['K']);oo=a(z['obs'])@K;U=np.vstack((z['U'],z['H']))@K;t=a(z['task'])@K
 X=np.vstack((U,-U,oo,-oo,-t[1],-t[2],-t[3],t[5],-t[5]))
 Y=np.r_[[.05]*28,CAP,CAP,0.,-.6,-.6,.010,.010]
 G=a([t[0],t[1]]);f=[1.,RHO]
 items=list(range(K.shape[1])) if PACK=='C' else list(range(K.shape[1]-1,-1,-1))
 request=dict(c=t[4,items].tolist(),A=X[:,items].tolist(),b=Y.tolist(),E=G[:,items].tolist(),f=f,
  column_recovery=items,method='highs-ds' if PACK=='C' else 'highs-ipm',
  physical_source_sha=digest(core),original_ineq=['±14端口','±六观测','rho≥0','两X恢复≥.6','±roll≤.010'])
 name=f'{key}_矩阵.json';rec=f'{key}_原求解向量.json';write(name,request);required=digest(O/name)
 emit0('slot_decision',key=key,source=required,disposition='launch',parent='B3/B4',
       branch='Q1 K012 W3/R/roller0 both exact nominal ends',remaining_slot=1,
       remaining_wall_s=(DEAD-now())/1e9)
 with op('lp',key,required) as p:
    watch=child(PACK,RUN,p,'w3_lp_worker.py',[str(O/name),rec],min(25.,(DEAD-now())/1e9))
    if watch.get('timeout'):
        raw=dict(status=-25,success=False,message='外层超时退出',watch=watch)
        write(rec,raw)
    else:
        assert watch['code']==0,watch
        raw=read(O/rec)
    out=dict(launched=True,raw=raw,raw_sha=digest(O/rec),nominal_status=raw['message'],
       task_scope='Q1 纠正后两端等式的固定 rho 名义问题；求解器状态不能替代有界证书')
    if raw['success']:
      x=np.empty(len(items));x[items]=raw['x'];v=K@x
      c=t[4];lm=a(raw['ub']);em=a(raw['eq'])
      out.update(v=v.tolist(),x=x.tolist(),eq_error=mx(G@x-f),ineq_excess=max(0.,float(max(X@x-Y))),
        stat_error=mx(c-X.T@lm-G.T@em),dual_value=float(Y@lm+a(f)@em),dual_sign_error=max(0.,max(lm)),
        capacity=dict(port12=(a(z['U'])@v).tolist(),main_hubs=(a(z['H'])@v).tolist(),
        WA_R_hub_and_roller=v[23:].tolist(),left_air=v[21],
        observed=(a(z['obs'])@v).tolist(),task=(a(z['task'])@v).tolist(),
        rim=(a(z['rim'])@v).tolist(),velocities=(a(z['E'])@v).tolist()))
    write(f'{key}_结果.json',out)
    print(key,raw['status'],out.get('capacity'))
one()