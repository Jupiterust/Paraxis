"""Exact rational active-set algebra over certified affine coefficient bounds."""
from fractions import Fraction as F
from itertools import combinations
from a_family import *

def frac(x):
    return F(str(x))

def coef(row):
    return tuple(map(frac,row))

def evaluate(row,point):
    return row[0]+row[1]*point[0]+row[2]*point[1]

def sub(row,threshold):
    return row[0]-frac(threshold),*row[1:]

def neg(row):
    return tuple(-x for x in row)

def region(rect,rows):
    # All input half-planes are closed. A bounded intersection has a
    # vertex even if its affine hull is a line or a point. Parallel or
    # coincident lines need no determinant division, and their independent
    # endpoint lines still appear among the retained pairs.
    al,ah=coef(rect[0])
    bl,bh=coef(rect[1])
    H=[(-al,F(1),F(0)),(ah,F(-1),F(0)),(-bl,F(0),F(1)),(bh,F(0),F(-1))]+list(rows)
    V=set()
    for x,y in combinations(H,2):
        det=x[1]*y[2]-x[2]*y[1]
        if det==0:
            continue
        p=((x[2]*y[0]-x[0]*y[2])/det,(x[0]*y[1]-x[1]*y[0])/det)
        if all(evaluate(g,p)>=0 for g in H):
            V.add(p)
    return sorted(V)

def bounds(FIT,name):
    q=FIT['metric_bounds'][name]
    return [coef([c[i] for c in q]) for i in (0,1)]

def candidate_constraints(FIT,args,kind):
    t=max(args[0],args[1])
    roll=args[2]
    rl,ru=bounds(FIT,'rB')
    ll,lu=bounds(FIT,'roll')
    b='inner'==kind
    if roll is None:
        return [sub(rl if b else ru,t)]
    return [sub(rl if b else ru,t),sub(neg(lu if b else ll),-roll),sub(ll if b else lu,-roll)]

def tiles_for(H,h,kind):
    if h is None or h<=0:
        yield 'whole',DOMAIN
    elif h<=.5:
        for tile in H['tiles']:
            check=tile['new']['H'][0 if kind=='inner' else 1]
            if frac(check)>=frac(h):
                yield tile['tile'],tile['domain']

def clean(p):
    return [float(x) for x in p]

def hull_shape(V):
    if len(V)<=1:
        return ['empty','point'][len(V)]
    X=V[0];Y=V[1]
    ux,uy=Y[0]-X[0],Y[1]-X[1]
    return 'area' if any(ux*(v[1]-X[1])-uy*(v[0]-X[0])!=0 for v in V[2:]) else 'segment'

def exact_zero_roll(FIT,H,args):
    """Use the exact line ℓ=0 and scalar coefficient enclosures."""
    h=args[3]
    if h is not None and frac(h)>frac(H['full_new_H'][0]):
        return None
    from mpmath import iv
    l=[iv.mpf(q) for q in FIT['metric_bounds']['roll']]
    r=[iv.mpf(q) for q in FIT['metric_bounds']['rB']]
    k=[iv.mpf(q) for q in FIT['metric_bounds']['kappa']]
    b0,b1=-l[0]/l[2],-l[1]/l[2]
    bb=b0+b1*iv.mpf(DOMAIN[0])
    assert float(bb.a)>0 and float(bb.b)<1/32
    rx,ry=r[0]+r[2]*b0,r[1]+r[2]*b1
    kx,ky=k[0]+k[2]*b0,k[1]+k[2]*b1
    assert float(ry.a)>0 and float(ky.a)>0
    target=iv.mpf(str(max(args[0],args[1])))
    req=(target-rx)/ry
    ae=[max(.75,np.nextafter(float(req.a),-np.inf)),max(.75,np.nextafter(float(req.b),np.inf))]
    if ae[0]>1:
        return dict(status='空集（严格排除）',reason='零Roll线在α≤1处的最大X恢复上界仍不满足')
    if ae[1]>1:
        return dict(status='边界未决',reason='零Roll线的α阈值误差跨过 α=1',alpha_required=ae)
    opt=kx+ky*iv.mpf(ae)
    poss=b0+b1*iv.mpf(ae)
    return dict(status='最小值取到，数值外包',method='精确零Roll线 β=(−ℓ₀−ℓαα)/ℓβ；两项 X 共用r，κ和r沿线均严格递增',
      exact_minimum_alpha_formula='max(3/4,(max(t_B,t_L)-r_on_line_const)/r_on_line_alpha)',
      alpha_opt_bounds=ae,beta_opt_bounds=[float(poss.a),float(poss.b)],
      kappa_bounds=[np.nextafter(float(opt.a),-np.inf),np.nextafter(float(opt.b),np.inf)],
      attaining_parameter='用真实同源系数代入公式；有据的确定X余量见上界α，β按精确零Roll公式恢复',
      possible_point_or_segment=True)

def query(FIT,H,tB,tL,tR=None,h=None):
    args=(tB,tL,tR,h)
    if tR is not None and frac(tR)<0 or h is not None and frac(h)>frac(.5):
        return dict(status='空集（严格排除）',reason='σ≥0；H≤0.500 mm',threshold=args)
    if tR==0:
        ans=exact_zero_roll(FIT,H,args)
        if ans:
            ans['threshold']=args
            return ans
    kl,ku=bounds(FIT,'kappa')
    lim={}
    cert=[]
    for kind,ob in (('outer',kl),('inner',ku)):
        constr=candidate_constraints(FIT,args,kind)
        solutions=[]
        for tile,rect in tiles_for(H,h,kind):
            points=region(rect,constr)
            if points:
                vmin=min(evaluate(ob,p) for p in points)
                arg=[p for p in points if evaluate(ob,p)==vmin]
                solutions.append((vmin,arg[0],tile))
                cert.append(dict(kind=kind,tile=tile,dimension=hull_shape(points),vertices=list(map(clean,points)),
                                 bound=float(vmin),minimizers=list(map(clean,arg)),minimizer_is_entire_segment=len(arg)>1))
        lim[kind]=min(solutions) if solutions else None
    if lim['outer'] is None:
        return dict(threshold=args,status='空集（严格排除）',reason='外域所有闭分片均无点，含低维边与点',
                    parsed_constraints={k:[list(map(str,c)) for c in candidate_constraints(FIT,args,k)] for k in lim})
    L=np.nextafter(float(lim['outer'][0]),-np.inf)
    if lim['inner'] is None:
        return dict(threshold=args,status='边界未决',kappa_bounds=[L,None],
          reason='外域可行，内域暂无可行见证；H位于分片包络时也可能触发',pieces=cert)
    U=np.nextafter(float(lim['inner'][0]),np.inf)
    assert L<=U
    # For a nonempty exact feasible domain, all predicates are closed on
    # the compact rectangle. The strict X constraints already have a
    # global positive lower bound, so they introduce no open sides here.
    return dict(threshold=args,status='最小值取到，数值外包',kappa_bounds=[L,U],
                feasible_upper_parameter=clean(lim['inner'][1]),witness_tile=lim['inner'][2],pieces=cert,
                reason='内域见证证明非空；紧致性保证真实最小值取到。两条界分别来自可能外域和确定内域。')

def correlated(BC,rect,ref):
    diff=[[rect[k][0]-ref[k],rect[k][1]-ref[k]] for k in range(2)]
    ivs=[iv.mpf(arm)*iv.mpf(rng) for arm,rng in zip(BC[1:],diff)]
    y=sum(ivs)
    return [np.nextafter(float(y.a),-np.inf),np.nextafter(float(y.b),np.inf)]

def sign_abs(bounds_):
    x,y=bounds_
    return [0 if x<=0<=y else min(abs(x),abs(y)),max(abs(x),abs(y))]

def sminus(BC,rect,ref):
    lg=iv.mpf(BC[0])+iv.mpf(BC[1])*iv.mpf(ref[0])+iv.mpf(BC[2])*iv.mpf(ref[1])
    ref_lo,ref_hi=float(lg.a),float(lg.b)
    d=correlated(BC,rect,ref)
    lo,hi=ref_lo+d[0],ref_hi+d[1]
    if ref_lo>=0 and lo>=0:
        return d
    if ref_hi<=0 and hi<=0:
        return [-d[1],-d[0]]
    a0=sign_abs([lo,hi])
    b0=sign_abs([ref_lo,ref_hi])
    return [a0[0]-b0[1],a0[1]-b0[0]]

def compare(FIT,calc,rect,H,refs):
    out=[]
    for name,p in refs.items():
        h=calc['four_cases'][name][1]['H']
        r=correlated(FIT['metric_bounds']['rB'],rect,p)
        k=correlated(FIT['metric_bounds']['kappa'],rect,p)
        s=sminus(FIT['metric_bounds']['roll'],rect,p)
        hl=[H[0]-h-1e-12,H[1]-h+1e-12]
        orient=[[-k[1],-k[0]],r,r,[-s[1],-s[0]],hl]
        def reverse(x):return [-x[1],-x[0]]
        def dominates(x):return all(v[0]>=0 for v in x) and any(v[0]>0 for v in x)
        if rect==[[p[0],p[0]],[p[1],p[1]]]:
            status='同一参数，并列'
            orient=[[0,0]]*5
        elif dominates(orient):
            status='该分片支配旧候选'
        elif dominates([reverse(x) for x in orient]):
            status='旧候选支配该分片'
        elif any(v[0]>0 for v in orient) and any(v[1]<0 for v in orient):
            status='互不支配'
        else:
            status='未决，系数界或H包络跨过比较边界'
        out.append(dict(reference=name,ref_params=p,segment=rect,larger_is_better_intervals=orient,status=status))
    return out

def deliver(FIT,H):
    kll,kuu=bounds(FIT,'kappa')
    k0l,k0h=FIT['baseline_kappa_bounds']
    saving=dict(
        certain_strict_halfplane=list(map(str,sub(neg(kuu),-k0l))),
        could_be_strict_halfplane=list(map(str,sub(neg(kll),-k0h))),
        definition='给定系数c的半平面 c0+c1α+c2β>0。内域用κ上界、基线下界；外域反之。等号带不得升级为严格改善。')
    # These are illustrative exact threshold combinations, not defaults.
    demos=[(.57,.57,None,None),(.58,.58,.01,None),(.60,.60,.01,None),(.70,.70,.01,None),
           (.80,.80,.01,None),(.79,.81,.005,None),(.60,.60,0.,None),
           (.60,.60,.01,.313),(.60,.60,.01,.319),(.825,.825,None,None),(.824079,.824079,None,None),(.70,.70,0.,.319)]
    rows=[query(FIT,H,*t) for t in demos]
    save('B_示例阈值与活动边机读.json',rows)
    tab('B_条件式阈值示例.csv',[{k:v for k,v in row.items() if k not in ('pieces','parsed_constraints')} for row in rows])
    comparisons=[]
    refs={'升降偏航协调':[.75,0.],'横滚协同':[.75,1/32]}
    for cell in H['tiles']:
        ds=compare(FIT,H,cell['domain'],cell['new']['H'],refs)
        for row in ds:
            row['tile']=cell['tile']
        comparisons.extend(ds)
    for name,p in refs.items():
        exact=compare(FIT,H,[[x,x] for x in p],[H['four_cases'][name][1]['H']]*2,refs)
        for row in exact:
            row['tile']=name+'精确同点'
        comparisons.extend(exact)
    tab('B_与两旧候选的支配分片.csv',comparisons)
    z=dict(domain=DOMAIN,threshold_domain='tB、tL 任意有限实数，tR 任意有限实数或省略，h 任意有限实数或省略，采用H新。超出设计矩形的方向无本次证据。',
      formula='对相应闭分片的所有活动边两两精确相交。内域 rB下界≥max(tB,tL)，ℓ上界≤tR 且 ℓ下界≥−tR；外域 rB上界≥max(tB,tL)，ℓ下界≤tR 且 ℓ上界≥−tR。rB=rL来自同源等式。',
      result='κ仿射。有限个闭半平面交的紧集，在非空时最小值取到。相交、平行、重合、退化点及等值边均保留；H额外约束使用64个闭分片的内外包络。区间跨界保留未决。等号优先按闭域处理。κ严格改善判据单独用开半平面。',
      input_coefficients=FIT['metric_bounds'],same_point_kappa_baseline=FIT['baseline_kappa_bounds'],
      improvement_regions=saving,decision_metrics=['κ更小','rB更大','rL更大','σ更小','H更大'],
      pointwise_dominance_test='用两旧候选同样的H新。给定αβ，比较 κ−κref≤0、r−rref≥0、同号或异号片中的 |ℓ|−|ℓref|≤0，以及左代理速度上界 V_L−V_Lref≤0，至少一项严格。H新与H旧共享左代理分母时两套尺度给出相同方向排序。全部相等单列并列。系数或V_L差跨零则保留未决。',
      H_threshold_method='单片H下界≥h进入确定内域，H上界≥h进入可能外域。实际H是同点速度范数公式，未将H视作仿射。')
    save('B_连续条件式边界定义.json',z)
    return rows
