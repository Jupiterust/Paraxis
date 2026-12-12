"""Approved same-pose affine study. Read signed materials through one ledger."""
import csv
import hashlib
import json
import re
import sys
import types
from pathlib import Path

import numpy as np
from mpmath import iv

OUT=Path(__file__).resolve().parent
BASE=OUT.parent
TASKS=BASE/'第六轮_任务书待联合审核'
PRIOR=BASE/'第六轮_O7P7-N16三轮支撑空间协调降足与偏航窗口效率'
PREFIX='Paraxis_O7P7-N16三轮支撑空间连续多目标效率边界与杆轴几何代理灵敏度'
TASK_SHA='7D829D962B752158AF70F8954709266C8A0B6787318F684CB1F141EBC39EBBFD'
PROP_SHA='DE7F599168DF8937E02683FBA3BF2F2921207604FEECE296AB4A74C0C4AFA4E3'
SIGN_SHA='E40EC8F4F2C7DF6FA873A1E1644F8ED631908CECAF45F03A18B18B1F2C73037F'
DOMAIN=[[.75,1.],[0.,1/32]]
A=np.asarray

def sha(data):
    return hashlib.sha256(data).hexdigest().upper()

def encode(x):
    if isinstance(x,(np.ndarray,np.generic)):
        return x.tolist()
    if isinstance(x,Path):
        return str(x)
    raise TypeError(type(x))

def save(name,d):
    (OUT/name).write_text(json.dumps(d,ensure_ascii=False,indent=2,default=encode,allow_nan=False)+'\n',encoding='utf8')

def tab(name,rows):
    with (OUT/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
        w.writeheader()
        for row in rows:
            w.writerow({k:json.dumps(v,ensure_ascii=False,default=encode) if isinstance(v,(list,dict,tuple,np.ndarray)) else v for k,v in row.items()})

def get(p):
    return json.loads(p.read_text(encoding='utf-8-sig'))

def bootstrap():
    task=TASKS/(PREFIX+'_正式执行任务书_v1.0_待三方签批.md')
    sign=TASKS/(PREFIX+'_正式执行任务书_v1.0_三方签批与负责人执行授权关联.md')
    prop=TASKS/(PREFIX+'_正式研究提案_v1.0_待三方联合审核.md')
    for p,h,size in ((task,TASK_SHA,12974),(sign,SIGN_SHA,1905),(prop,PROP_SHA,6994)):
        raw=p.read_bytes()
        assert len(raw)==size and sha(raw)==h,p
    assert TASK_SHA in sign.read_text(encoding='utf-8-sig')
    manifest=PRIOR/'交付_SHA256.json'
    raw=manifest.read_bytes()
    frozen=json.loads(raw.decode('utf-8-sig'))
    def mod(n):
        path=PRIOR/(n+'.py')
        content=path.read_bytes()
        assert sha(content)==frozen[path.name]['sha256'] and len(content)==frozen[path.name]['bytes']
        m=types.ModuleType(n)
        m.__file__=str(path)
        sys.modules[n]=m
        exec(compile(content,str(path),'exec'),m.__dict__)
        return m
    old=mod('a_check')
    tang=mod('tangent')
    mg=mod('margins')
    # Freeze the manifest snapshot used to load verified upstream pure functions.
    assert sha(manifest.read_bytes())==sha(raw)
    r=old.Inputs()
    for p,h,size in ((task,TASK_SHA,12974),(sign,SIGN_SHA,1905),(prop,PROP_SHA,6994)):
        r.pin(p,h,size,sign)
    r.b(sign,'本轮三方及负责人授权')
    assert len(r.refs(task,'本轮正式任务书'))==7
    r.refs(prop,'本轮提案')
    r.b(manifest,'前专项原交付指纹')
    for name,v in frozen.items():
        r.pin(PRIOR/name,v['sha256'],v['bytes'],manifest)
        r.b(PRIOR/name,'上一专项交付')
    prior=r.j(PRIOR/'执行与终检.json','前置总账、旧复算实际依赖')
    assert prior['cumulative']==12377 and sum(prior['used'].values())==0 and not prior['physical_targets']
    for item in prior['source_files']:
        r.pin(item['path'],item['sha256'],item['bytes'],PRIOR/'执行与终检.json')
        r.b(item['path'],'前专项执行期间读取的传递依赖')
    pre=r.t(PRIOR/'三方正式结项与额度封存_v1.0.md','12次余额已封存')
    assert '12 次未用额度全部封存' in pre
    oo,book,plan,q,x,k,ref,ap=old.load_inputs()
    for rec in oo.data.values():
        p=rec['path']
        r.pin(p,rec['sha256'],rec['bytes'],'独立恢复冻结旧解析族')
        r.b(p,'同点回归的冻结底层依赖')
    br=r.j(PRIOR/'A_Q1同点核验.json','上一专项Q1秩及行键')
    assert br['root_key']==q['key'] and br['contact']==q['only_mode']=='K012' and br['s']==17/1024
    return r,old,tang,mg,plan,q,x,k,ref,ap,br

def fit():
    r,old,tang,mg,plan,q,x,k,ref,ap,archive=bootstrap()
    t=old.start(q,k,ref)
    _,witness=tang.fixed_wrenches(r,q)
    raw=tang.old_series(r,t,k,q,x,plan)
    M,_,Q=old.columns(t,k,q)
    obj,eq,G,scales=tang.geometry(t,k,q)
    recovery=tang.recovery(G,scales,M,eq,obj,t,q,k)
    assert np.max(abs(A(archive['closed_form_basis'])-M))<1e-11
    assert np.max(abs(A(archive['primary_metrics_coefficient'])-Q))<1e-10
    assert archive['rank']['point_geometry_rank']==recovery['point_geometry_rank']==17
    U0=A(plan['fixed_full_input'][:6],dtype=float)
    U0/=Q[0]@U0
    rho=(Q@U0)[1]
    # Matrix is built once and all coefficients are obtained by three
    # right-hand sides of the same exactly specified algebraic problem.
    j,kf=[0,2,5],[1,3,4]
    F=np.vstack((Q[:2],Q[2]-Q[3]))
    C=np.zeros((6,3))
    C[3,0],C[4,0]=U0[3],U0[4]
    C[1,1]=U0[1]
    C[3,2]=-U0[5]
    D=np.array([[1,0,0],[rho,0,0],[0,0,0]])
    C[j]=np.linalg.solve(F[:,j],D-F[:,kf]@C[kf])
    assert np.max(abs(F@C-D))<2e-14
    assert np.max(abs((G@M)@C))<1e-12
    physical=M@C
    assert np.max(abs(physical[[14,17,21]]))<1e-13
    pivot=F[:,j]
    scaled=pivot*np.array([1,.01,.05])[None,:]
    # Interval-valued scalar coefficients are carried from the same Q1
    # archived root/rotation guards. No configuration interval is generated.
    I=mg.I
    sel=[mg.scalars(t,k,q,[I(i==c) for c in range(6)]) for i in range(6)]
    rows=list(zip(*(w[0] for w in sel)))
    Rroll=list(zip(*(w[3] for w in sel)))
    fi=[rows[0],rows[1],[a-b for a,b in zip(rows[2],rows[3])]]
    pj=[[w[i] for i in j] for w in fi]
    det=mg.det(pj)
    assert float(det.a)*float(det.b)>0
    u0=list(map(I,plan['fixed_full_input'][:6]))
    base_n=mg.dot(rows[0],u0)
    u0=[c/base_n for c in u0]
    rhoi=mg.dot(rows[1],u0)
    ci=[[I(0) for h in range(3)] for m in range(6)]
    ci[3][0],ci[4][0]=u0[3],u0[4]
    ci[1][1]=u0[1]
    ci[3][2]=-u0[5]
    for ell,d in enumerate(([I(1),rhoi,I(0)],[I(0)]*3,[I(0)]*3)):
        rhs=[term-sum(row[i]*ci[i][ell] for i in kf) for row,term in zip(fi,d)]
        for c,i in enumerate(j):
            ci[i][ell]=mg.det([[rhs[l] if h==c else pj[l][h] for h in range(3)] for l in range(3)])/det
    signs={name:v for name,v in [('a',rows[0]),('b',rows[1]),('rB',rows[2]),('rL',rows[3]),('kappa',rows[4]),('roll',Rroll[0]),('pitch',Rroll[1])]}
    nL=np.rad2deg(old.jlog(t[-1]))
    means=dict(a=Q[0]@C,b=Q[1]@C,rB=Q[2]@C,rL=Q[3]@C,kappa=Q[4]@C,roll=nL[0]@C[3:],pitch=nL[1]@C[3:])
    bounds={key:[mg.span(mg.dot(row,col)) for col in zip(*ci)] for key,row in signs.items()}
    iv_ab=[I(1),iv.mpf(DOMAIN[0]),iv.mpf(DOMAIN[1])]
    spanC=[mg.span(mg.dot(row,iv_ab)) for row in ci]
    assert all(max(abs(v[0]),abs(v[1]))<lim for v,lim in zip(spanC,[2.,2.,.01,.002,.002,.05]))
    positive={key:mg.span(mg.dot([iv.mpf(v) for v in bounds[key]],iv_ab)) for key in ('rB','rL')}
    assert min(v[0] for v in positive.values())>0
    base_metrics=mg.scalars(t,k,q,u0)
    k0=mg.span(base_metrics[0][4])
    base_record=archive['case_values'][0]
    cs={'原路线延续':U0,'升降偏航协调':C@A([1,.75,0]),
        '横滚协同':C@A([1,.75,1/32]),'等分恢复(1,0)':C@A([1,1,0])}
    archives=r.j(PRIOR/'A_Q1同点核验.json','原路线和旧两候选全精度值')['case_values']
    cases=[]
    for name,u in cs.items():
        vv,p=old.explicit(t,k,q,u)
        a,b,rb,rl,kap=Q@u
        sigma=abs(nL[0]@u[3:])
        if name!='等分恢复(1,0)':
            prior=next(c for c in archives if c['direction']==name)
            assert np.max(abs(u-[prior[key] for key in ('p','z','beta','omX','omY','omZ')]))<2e-12
            assert np.max(abs(A([a,b,rb,rl,kap,sigma])-A([prior[key] for key in ('a','rho','rB','rL','kappa')]+[abs(prior['log_rate_deg'][0])])))<2e-12
        cases.append(dict(case=name,input=u,delta_from_original=u-U0,a=a,rho=b/a,rB=rb,rL=rl,kappa=kap,sigma=sigma,
            delta_rB=rb-base_record['rB'],delta_rL=rl-base_record['rL'],delta_kappa=kap-base_record['kappa'],
            max_active_residual=float(np.max(abs(G@vv))),root=q['key']))
    for row in eq:
        if row['kind']!='严格内点':
            row['affine_coefficient_residual']=row['row']@physical
            assert np.max(abs(row['affine_coefficient_residual']))<2e-12
    nmap=[mg.n16_map(r,ap,t,q,k,j) for j in (0,1)]
    results=dict(point_key=q['key'],contact=q['only_mode'],source_phase=q['nominal_phases'],
           world_body=q['body'],headings_rad=t[3],archive_static=witness,old_tangent=raw,rank=recovery,physical_rows=eq,
           rectangle=DOMAIN,certified_inner=DOMAIN,possible_outer=DOMAIN,u_coeff=C,u_scalar_bounds=[list(map(mg.span,row)) for row in ci],
           u_full_component_range=spanC,physical_24_coeff=physical,F=F,F_residual=F@C-D,
           pivot_determinant_bounds=mg.span(det),scaled_pivot_sigma_min=np.linalg.svd(scaled,compute_uv=False)[-1],
           max_inverse_coefficient_error=[max(abs(b0-c),abs(b1-c)) for row,rr in zip(C,ci) for c,x in zip(row,rr) for b0,b1 in [mg.span(x)]],
           metric_names='a,b共用等式，rB=rL精确等分；分列独立数值界；roll表示对数横滚有号率，sigma=abs(roll)',
           metric_coeff=means,metric_bounds=bounds,normalized_baseline=U0,baseline_kappa_bounds=k0,baseline_rho_bounds=mg.span(rhoi),
           baseline_roll_bounds=mg.span(base_metrics[3][0]),recovery_rate_positive_bounds=positive,
           left_material='完整板上下表面及E点的速度Z均为−1 mm/mm。两足世界角速度仅有世界偏航，踝相对Yaw锁定，所有材料点Z速度沿同一刚体恒等式。',
           structural_scope='原几何及K012。两组主轮轮缘活动单边通过水平轴恒等式相容。右轮胎带共相位。代数域不确认不同方向的静力与有限步。')
    save('A_Q1仿射映射与误差.json',results)
    tab('A_四项归档回归.csv',cases)
    return dict(r=r,old=old,tang=tang,mg=mg,ap=ap,point=t,q=q,k=k,reference=ref,fit=results,
                coeff=C,ci=ci,obj=obj,eq=eq,nmap=nmap,case_rows=cases,cs=cs)
if __name__=='__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    fit()
