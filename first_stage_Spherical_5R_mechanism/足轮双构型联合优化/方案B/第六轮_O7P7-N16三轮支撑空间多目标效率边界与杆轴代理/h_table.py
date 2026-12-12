"""All-window H reconstruction with algebraic subregions, no new geometry."""
from c_proxy import *

def interval_env(env,u,u_iv):
    mg=env['mg']
    vals,feet,body,log=mg.scalars(env['point'],env['k'],env['q'],u_iv)
    return dict(metrics_bounds=list(map(mg.span,vals)),feet_rate_bounds_m=[list(map(mg.span,foot)) for foot in feet],
                body_rate_bounds_m=list(map(mg.span,body)),log_rate_bounds_deg=list(map(mg.span,log)))

def column_points(env):
    cols=env['coeff'].T
    m=[env['old'].explicit(env['point'],env['k'],env['q'],u) for u in cols]
    h=[]
    for side in (0,1):
        h.append(dict(line={key:vs([d[side][key] for _,d in m]).T for key in 'OCDPEWA'},
                     omega=vs([d[side]['omega'] for _,d in m]).T,
                     ankle=vs([v[15+3*side] for v,_ in m]),
                     steer=vs([v[16+3*side] for v,_ in m]),
                     crank_coeff=max(abs(env['nmap'][side]['gain']))*.024))
    return h

def scalar(co,rect):
    coef=vs(co)
    ab=np.stack([np.ones(2),*rect])
    terms=coef[:,None]*ab
    return [sum(np.min(terms,axis=1)),sum(np.max(terms,axis=1))]

def coeff_spread(bounds,rect):
    return [scalar([q[h] for q in bounds],rect)[h] for h in (0,1)]

def norm_bounds(Mat,rect):
    Mat=vs(Mat)
    x,y=rect
    center=vs([1.,sum(x)/2,sum(y)/2])
    radius=vs([0.,(x[1]-x[0])/2,(y[1]-y[0])/2])
    s=float(np.linalg.norm(Mat@center))
    e=float(np.linalg.norm(Mat,axis=0)@radius)
    return [max(0,s-e),s+e]

def proxy_h_bounds(BC,rect):
    result=[]
    for side in BC:
        line=np.amax([norm_bounds(co,rect) for co in side['line'].values()],axis=0)
        om=norm_bounds(side['omega'],rect)
        angle=norm_bounds(side['ankle'][None,:],rect)
        steer=norm_bounds(side['steer'][None,:],rect)
        result.append(line+1.5*(vs(om)+vs(steer))+side['crank_coeff']*vs(angle))
    g=np.amax(result,axis=0)
    # All of the archived common proxy rates share this same component
    # formula from margins.py. Reserve arithmetic and archived Q1 map
    # uncertainty on the rate after computing the coherent parameters.
    return [1000*(v+g)+GUARD_MM+vs([-1e-9,1e-9]) for v in result]

RATEGUARD={'mm':3e-4,'deg':5e-5,'rad':1e-6,'unit':5e-6,'m2':2e-8,'m4':2e-9,'m/rad':5e-8}
# Rows whose prior bound includes outer scalar enclosures, as distinct
# from rates evaluated at the central exact signed coefficients.
def source_error(row):
    key=row['row']
    if key.startswith('机身旋转对数/'): return 1.1e-6
    if '足参考点' in key or key=='相对纵向偏差正支':return 1.5e-5
    if key.startswith('机身平移/'):return 4e-6
    return 2e-11

def h_table(env,lookup):
    mg=env['mg']
    cases={n:(u,key) for n,u,key in ((key,uv,{'横滚协同':(.75,1/32),'升降偏航协调':(.75,0.),'等分恢复(1,0)':(1.,0.)}.get(key)) for key,uv in env['cs'].items())}

    # The script's archived three case evaluation used one correlated
    # Cramer's RHS per direction, so replay both the exact readback and
    # the previous stored intervals for those three rows.
    ag=env['r'].j(PRIOR/'A_Q1同点核验.json','逐窗H的三旧方向实际误差')
    va=dict(ag['case_bounds'])
    vv=env['mg']
    p,c=cases['等分恢复(1,0)']
    ui=[vv.dot(row,[vv.I(1),vv.I(1),vv.I(0)]) for row in env['ci']]
    va['等分恢复(1,0)']=interval_env(env,p,ui)
    ref_rows,ref=h_eval(env,lookup,cases,va)
    old_ref=env['r'].j(PRIOR/'A_目标选择与停点.json','三方向H全精度回归')['results']
    for n in old_ref:
        assert abs(ref[n][0]['H']-old_ref[n]['scale_mm'])<2e-15,(n,ref[n][0],old_ref[n])
    tab('C_四项对照新旧逐窗.csv',ref_rows)
    # Materialize all old affine formulas and norm bounds. This
    # evaluates coefficient columns at Q1, not physical trial states.
    nominal_cols={str(j):(u,None) for j,u in enumerate(env['coeff'].T)}
    crows=raw_rows(env,nominal_cols,{n:center_bounds(env,u) for n,(u,_) in nominal_cols.items()})
    groups={}
    for row in crows:
        if row['category']=='内部':
            groups.setdefault(row['row'],[]).append(row)
    cols={}
    for key,group in groups.items():
        assert len(group)==3 and all(x['margin_lower']==group[0]['margin_lower'] for x in group)
        row=group[0]
        c=vs([x['consumption_upper'] for x in group])-RATEGUARD[row['unit']]
        half=(row['row'].startswith(('L/','R/')) and ('中心线代理' in key or '整杆分侧代理' in key))
        typ='common' if half else ('norm' if '最小奇异值' in key or 'N16输出雅可比σ最小' in key else 'affine')
        cols[key]=dict(template=row,coeff=c,type=typ)
    BC=column_points(env)

    def certificate(rect):
        ph=proxy_h_bounds(BC,rect)
        keys={}
        for key,z in cols.items():
            row=z['template']
            source=source_error(row)
            unit=row['unit']
            g=RATEGUARD[unit]
            if z['type']=='common':
                old=list(ph['LR'.index(key[0])])
            elif z['type']=='norm':
                # Upper-norm rate from the triangle inequality.
                old=[g,g+max(scalar(z['coeff'],rect)[1],0)+source]
            else:
                old=vs(scalar(z['coeff'],rect))+g+vs([-source,source])
                old=list(old)
            change=lookup.get(key)
            if change:
                ne=scalar([v[1] for v in change['approach_affine_coeff_bounds']],rect)
                new=list(np.minimum(old,ne))
            else:
                new=list(old)
            keys[key]=dict(m=row['margin_lower'],old=old,new=new,typ=z['type'],
                          group=None if z['type']!='common' else ('old_'+key[0]))
        return keys
    def bounds(keys,label):
        checked=[]
        for key,z in keys.items():
            c0,c1=z[label]
            low=min(.5,z['m']/(4*c1)) if c1>0 else .5
            high=min(.5,z['m']/(4*c0)) if c0>0 else .5

            retained=(z['group'] if label=='old' or key not in lookup else None)
            checked.append((low,high,key,retained,z['m']))
        checked.append((.5,.5,'0.500 mm封顶',None,0.))
        lo=min(z[0] for z in checked)
        hi=min(z[1] for z in checked)
        # For rows sharing the old denominator, exact numerator order is
        # conserved even when independent scalar intervals overlap.
        potential=[]
        for x in checked:
            if x[0]>hi+1e-10:
                continue
            if x[3] and any(y[3]==x[3] and y[4]<x[4]-1e-10 for y in checked):
                continue
            potential.append(x[2])
        ti=[x for x in checked if x[2] not in potential]
        second_lo=min(x[0] for x in ti)
        second_hi=min(x[1] for x in ti)
        second=[]
        for x in ti:
            if x[0]>second_hi+1e-10:
                continue
            if x[3] and any(y[3]==x[3] and y[4]<x[4]-1e-10 for y in ti):
                continue
            second.append(x[2])
        return dict(H=[max(0,float(np.nextafter(lo,-np.inf))),float(np.nextafter(hi,np.inf))],
                    possible_control=potential,possible_second=second,second_scale=[second_lo,second_hi])
    tiles=[]
    # Recover one H row formula per original physical key, plus the
    # piecewise bounds on the whole parameter rectangle. A tile indexes
    # coefficients only, so it never requests a geometry/solver evaluation.
    al=np.linspace(.75,1.,9)
    be=np.linspace(0.,1/32,9)
    for i in range(8):
        for j in range(8):
            p=[[float(al[i]),float(al[i+1])],[float(be[j]),float(be[j+1])]]
            z=certificate(p)
            bo,bn=bounds(z,'old'),bounds(z,'new')
            tiles.append(dict(tile=f'{i}.{j}',domain=p,old=bo,new=bn,
                          delta_H=[max(0,bn['H'][0]-bo['H'][1]),bn['H'][1]-bo['H'][0]]))
    domain=certificate(DOMAIN)
    rout=[]
    for key,rec in domain.items():
        row=cols[key]['template']
        rout.append(dict(row=key,category=row['category'],unit=row['unit'],margin_lower=rec['m'],
                         old_consumption_bound_formula=cols[key]['type'],old_affine_or_triangle_coeff=cols[key]['coeff'],
                         nominal_rate_source_guard=source_error(row),old_c_upper_range=rec['old'],new_c_upper_range=rec['new'],
                         replaced=key in lookup,new_affine_bound=lookup.get(key,{}).get('approach_affine_coeff_bounds')))
    for row in ref_rows:
        if row['direction']=='原路线延续' and row['category']!='内部':
            rout.append(dict(row=row['row'],category=row['category'],unit=row['unit'],margin_lower=None,old_c_upper_range=None,new_c_upper_range=None,replaced=False))
    tab('C_全表可复算新旧界.csv',rout)
    z=dict(four_cases=ref,tiles=tiles,full_closed_rectangle=DOMAIN,
           full_old_H=[min(q['old']['H'][0] for q in tiles),max(q['old']['H'][1] for q in tiles)],
           full_new_H=[min(q['new']['H'][0] for q in tiles),max(q['new']['H'][1] for q in tiles)],
           min_delta_H=min(q['delta_H'][0] for q in tiles),max_delta_H=max(q['delta_H'][1] for q in tiles),
           rows=len(rout),replacements=len(lookup),proxy_velocity_affine_inputs=BC,rate_guard=RATEGUARD,
           notes='旧代理相对速度范数以原公式逐分片复算。原物理行余量下界恒定。新旧上界取min使同参数H新逐项单调。H以分片上下界用于符号阈值，跨界未决。')
    if all(len(t['old']['possible_control'])==2 and len(t['new']['possible_control'])==2 for t in tiles):
        mo=min(v['margin_lower'] for v in rout if v['row'] in tiles[0]['old']['possible_control'])
        mn=min(v['margin_lower'] for v in rout if v['row'] in tiles[0]['new']['possible_control'])
        z['control_ratio_shared_denominator']=mn/mo
    save('C_全域尺度与控制集合.json',z)
    tab('C_分片控制项.csv',tiles)
    return z
