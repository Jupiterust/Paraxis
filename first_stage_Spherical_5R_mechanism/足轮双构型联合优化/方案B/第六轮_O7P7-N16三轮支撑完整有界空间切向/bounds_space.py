"""Signed threshold algebra, exact clipped vertices with an attempt ledger."""
from collections import Counter,defaultdict
from decimal import Decimal
from fractions import Fraction as F
from itertools import combinations,product
from audit_domains import *

SCALE=10**12
class Ledger:
    def __init__(self):
        self.attempt=Counter()
        self.queries=Counter()
        self.calls=[]
        self.started=time.perf_counter()
        self.log=(OUT/'B_活动基逐次.jsonl').open('w',encoding='utf8')
    def book(self,domain,name,kind):
        if self.attempt[domain]>=40000 or time.perf_counter()-self.started>3600:
            raise Exhausted(domain)
        self.attempt[domain]+=1
        self.log.write(json.dumps([domain,name,kind,self.attempt[domain]],ensure_ascii=False)+'\n')
    def query(self,domain,qid):
        assert self.queries[domain]<12
        self.queries[domain]+=1
        self.calls.append([domain,qid])
class Exhausted(Exception):
    pass

def fi(x):
    return F(str(x))

def quant(v,upper):
    if upper:
        return F(int(np.ceil(np.nextafter(v*SCALE,np.inf))),SCALE)
    return F(int(np.floor(np.nextafter(v*SCALE,-np.inf))),SCALE)

def row_value(g,v):
    return g[0]+sum(c*x for c,x in zip(g[1:],v))

def ind_rows(a):
    mat=[list(x) for x in a]
    if not mat:
        return True
    for j in range(len(mat[0])):
        for i,r in enumerate(mat):
            if r[j]:
                break
        else:
            continue
        p=mat.pop(i)
        if not mat:return True
        mat=[[x*p[j]-u[j]*y for x,y in zip(u,p)] for u in mat]
    return False

def clip(dim,half,log,dom,name,kind,init=None):
    if init is None:
        V={tuple(F(x) for x in y) for y in product((-1,1),repeat=dim)}
        facets=[(F(1),*[F(s*(j==i)) for j in range(dim)]) for i in range(dim) for s in (-1,1)]
        for v in V:
            log.book(dom,name,kind+'_box_vertex')
    else:
        V,facets=init
        V=set(V);facets=list(facets)
    for key,g in half:
        vals={p:row_value(g,p) for p in V}
        pos=[p for p in V if vals[p]>0]
        neg=[p for p in V if vals[p]<0]
        if not neg:
            continue
        keep={p for p in V if vals[p]>=0}
        if not pos:
            V=keep
            if not V:break
            facets.append(g)
            continue
        # Every vertex of a clipped polytope is an old vertex or the
        # intersection with an old edge. Edges share dim−1 independent
        # active normals, including any affine-hull equalities.
        tf={p:frozenset(i for i,f in enumerate(facets) if row_value(f,p)==0) for p in pos+neg}
        for p,n in product(pos,neg):
            log.book(dom,name,kind+'_'+key+'_pair')
            common=sorted(tf[p]&tf[n])
            if len(common)<dim-1:continue
            if not any(ind_rows([facets[i][1:] for i in index]) for index in combinations(common,dim-1)):
                continue
            wp,wn=vals[p],-vals[n]
            cut=tuple((wn*a+wp*b)/(wp+wn) for a,b in zip(p,n))
            assert row_value(g,cut)==0
            keep.add(cut)
        V=keep
        facets.append(g)
    return V,facets

def clip2_exact_selfcheck():
    # Test known degenerate and parallel cuts and distinguish empty.
    class Sink:
        def book(self,*a):pass
    base=Sink()
    H=[('x+',tuple(map(F,[0,1,0]))),('x-',tuple(map(F,[0,-1,0])))]
    V,_=clip(2,H,base,'self','line','bench')
    assert V=={(F(0),F(-1)),(F(0),F(1))}
    V,_=clip(2,H+[('y+',tuple(map(F,[0,0,1]))),('y-',tuple(map(F,[0,0,-1])))],base,'self','point','bench')
    assert V=={(F(0),F(0))}
    V,_=clip(2,H+[('x strict removal',tuple(map(F,[-1,1,0])))],base,'self','empty','bench')
    assert not V

def transpose(A):
    return list(map(list,zip(*A)))

def exact_shape(e,dom,fixed_b,zero_roll):
    Z=e['mg'].I
    fixed=[]
    # Six original rates scaled by the signed unit-descent caps. Carry
    # uncertainty through exact equalities before defining inequalities.
    if dom=='D0':
        c=[[iv.mpf(rr) for rr in row] for row in e['D0']['u_scalar_bounds']]
        n=np.array(e['D0']['u_coeff'])
        return c,n,False,True
    nrows=[]
    irows=[]
    def cons(key,vals,nom,rhs,rhs0,pivot):
        irows.append([v*Z(c) for v,c in zip(vals,CAP)]+[rhs])
        nrows.append([v*c for v,c in zip(nom,CAP)]+[rhs0])
        fixed.append((key,pivot))
    A=e['Ki'];N=e['Kn']
    cons('下降率1',A['a'],N['a'],Z(1),1,2)
    if fixed_b:
        cons('同源固定收差',A['b'],N['b'],e['rho'],e['rho0'],5)
    if dom=='D1':
        cons('两项X恢复相等',[x-y for x,y in zip(A['rB'],A['rL'])],N['rB']-N['rL'],Z(0),0,0)
    if zero_roll:
        cons('零Roll',A['roll'],N['roll'],Z(0),0,3)
    piv=[]
    for j,(_,c) in enumerate(fixed):
        for K in (irows,nrows):
            div=K[j][c]
            if K is irows:
                assert float(div.a)*float(div.b)>0
                piv.append(printed(div))
            K[j]=[v/div if u!=c else (Z(1) if K is irows else 1.) for u,v in enumerate(K[j])]
            for k in range(len(K)):
                if k==j:continue
                x=K[k][c]
                K[k]=[h-x*g if l!=c else (Z(0) if K is irows else 0.) for l,(h,g) in enumerate(zip(K[k],K[j]))]
    free=[i for i in range(6) if i not in dict(fixed).values()]
    N0=[];I0=[]
    for i,c in enumerate(CAP):
        if i in free:
            co=[0.]+[1. if j==i else 0. for j in free]
            ci=list(map(Z,co))
        else:
            a=list(dict(fixed).values()).index(i)
            co=[nrows[a][-1]]+[-nrows[a][j] for j in free]
            ci=[irows[a][-1]]+[-irows[a][j] for j in free]
        N0.append(np.asarray(co)*c)
        I0.append([v*Z(c) for v in ci])
    return I0,np.array(N0),piv,free

def normalize_D0(c,n):
    # Convert raw alpha, beta to the same [-1,1]^2 box. Scalar arithmetic
    # is outward on each coefficient and no additional direction is created.
    return [[row[0]+.875*row[1]+.015625*row[2],.125*row[1],.015625*row[2]] for row in c],n@np.array([[1.,0,0],[.875,.125,0],[.015625,0,.015625]])

def func(e,c,name):
    return [sum(x*y for x,y in zip(e['Ki'][name],col)) for col in zip(*c)]

def envelope(v,upper):
    # Uncertain variables share the same physical source. The symmetric
    # guaranteed error bound loses correlation only in inequalities;
    # equality recovery preserves it. The exact LP is bracketed.
    m=np.array([(float(x.a)+float(x.b))/2 for x in v])
    eps=sum(max(abs(float(x.a)-y),abs(float(x.b)-y)) for x,y in zip(v,m))+5e-11
    coef=[fi(round(y,12)) for y in m]
    plus=quant(eps,True)
    coef[0]+=plus if upper else -plus
    return tuple(coef)

def change(g,d):
    return (g[0]+fi(d),*g[1:])

def minus(g):
    return tuple(-c for c in g)

def inequality(rows,kind):
    return [(key,envelope(g,kind=='out')) for key,g in rows]

def compile_query(e,dom,case):
    bfix=case.get('fixed',False)
    zero=case.get('roll')==0 and dom!='D0'
    if case.get('rho_min') is not None and bfix:
        raise ValueError('two b constraints')
    c,n,pivot,free=exact_shape(e,dom,bfix,zero)
    Z=e['mg'].I
    if dom=='D0':
        # Structural zero roll line in D0 reduces dimension to one.
        # Avoid requiring a positive-width robust inner set for equality.
        if case.get('roll')==0:
            l=[iv.mpf(v) for v in e['D0']['metric_bounds']['roll']]
            d0,d1=-l[0]/l[2],-l[1]/l[2]
            nom=e['D0']['metric_coeff']['roll']
            nd0,nd1=-nom[0]/nom[2],-nom[1]/nom[2]
            n=np.column_stack((n[:,0]+nd0*n[:,2],n[:,1]+nd1*n[:,2]))
            c=[[v[0]+d0*v[2],v[1]+d1*v[2]] for v in c]
            beta=d0+d1*iv.mpf(RECT[0])
            assert float(beta.a)>0 and float(beta.b)<1/32
            c=[[v[0]+.875*v[1],.125*v[1]] for v in c]
            n=n@np.array([[1.,0],[.875,.125]])
            free=['alpha']
        else:
            c,n=normalize_D0(c,n)
            free=['alpha','beta']
    constraints=[]
    def scaled(x,s=1.,d=0.):
        y=[v*Z(s) for v in x]
        y[0]+=Z(d)
        return y
    metrics={key:func(e,c,key) for key in ('b','rB','rL','k','roll')}
    if dom in ('D0','D1'):
        # Equal physical rates by construction, not independent error
        # boxes; use the same recovered coefficients.
        metrics['rL']=metrics['rB']
    if dom=='D0' or bfix:
        metrics['b']=[e['rho']]+[Z(0)]*len(free)
    if zero or dom=='D0' and case.get('roll')==0:
        metrics['roll']=[Z(0)]*(len(free)+1)
    if dom!='D0':
        for i,y in enumerate(c):
            if i not in free:
                constraints.extend([(f'u{i}+',scaled(y,-1.,CAP[i])),(f'u{i}-',scaled(y,1.,CAP[i]))])
    for i,k in enumerate(('rB','rL')):
        lower=max(case['tB'],case['tL']) if dom!='D2' else case['tB' if i==0 else 'tL']
        if i==1 and dom!='D2':continue
        # Default query thresholds are all positive. For a symbolic
        # threshold t≤0, use a strict positive inner epsilon and retain
        # the exact open-boundary statement separately.
        constraints.append((k,scaled(metrics[k],1.,-max(0.,lower))))
    roll=case.get('roll')
    if roll is not None and roll>0:
        constraints.extend([('roll+',scaled(metrics['roll'],-1.,roll)),('roll-',scaled(metrics['roll'],1.,roll))])
    if case.get('rho_min') is not None:
        constraints.append(('rho_min',scaled(metrics['b'],1.,-case['rho_min'])))
    if case.get('k_limit') is not None:
        constraints.append(('signed_yaw',scaled(metrics['k'],-1.,case['k_limit'])))
    return c,n,free,metrics,constraints,pivot

def pack_vertex(n,f):
    return n@np.r_[1.,list(map(float,f))]

def opt(e,ledger,dom,case,stash):
    name=case['id']
    ledger.query(dom,name)
    c,n,free,metric,half,pivot=compile_query(e,dom,case)
    obj='b' if case['goal']=='max_b' else 'k'
    levels={}
    serial=[]
    for kind in ['out','in']:
        cond=inequality(half,kind)
        key=(dom,tuple((x,r) for x,r in cond),len(free))
        if key not in stash:
            v,fac=clip(len(free),cond,ledger,dom,name,kind)
            stash[key]=(v,fac)
        else:
            v,fac=stash[key]
        g0,g1=[envelope(metric[obj],s) for s in (False,True)]
        levels[kind]=None
        serial.append(dict(side=kind,halfplanes=[(x,list(map(str,y))) for x,y in cond],dimension=len(free),
           vertices=[list(map(str,f)) for f in sorted(v)],objective_lower_coeff=list(map(str,g0)),objective_upper_coeff=list(map(str,g1))))
        if not v:continue
        target=g0 if (kind=='out')==(obj=='k') else g1
        if obj=='k':
            f=min(v,key=lambda f:(row_value(target,f),f))
        else:
            f=max(v,key=lambda f:(row_value(target,f),f))
        levels[kind]=dict(val=float(row_value(target,f)),vertex=f,u=pack_vertex(n,f),
           objective_min_bounds=[float(min(row_value(g,f) for f in v)) for g in (g0,g1)],
           objective_max_bounds=[float(max(row_value(g,f) for f in v)) for g in (g0,g1)],
           argmin_upper=min(v,key=lambda f:row_value(g1,f)),argmax_lower=max(v,key=lambda f:row_value(g0,f)))
    if levels['out'] is None:
        status='空集（可能外域无点）'
        limits=None
    elif levels['in'] is None:
        status='未决（可能外域有点，确定内域暂无见证）'
        limits=[levels['out']['val'],None] if obj=='k' else [None,levels['out']['val']]
    else:
        status='有同点见证与全域边界'
        limits=[levels['out']['val'],levels['in']['val']] if obj=='k' else [levels['in']['val'],levels['out']['val']]
        assert limits[0]<=limits[1]
    rec=dict(domain=dom,case=case,status=status,range=limits,coordinates=free,pivot_scalar_bounds=pivot,
         exact_input_affine_intervals=[[printed(v) for v in row] for row in c],nominal_input_affine=n,
         comparison='所有等式按同源消元。可能外域与确定内域的系数误差均覆盖[-1,1]自由坐标，寄存有理多面体顶点。',
         certificates=serial)
    inner=levels['in']
    if inner is not None:
        u=inner['u']
        rec['nominal_witness_u']=u
        rec['attaining_free_coords']=list(map(str,inner['vertex']))
        rec['metrics_enclosure']={k:[float(row_value(envelope(v,s),inner['vertex'])) for s in (False,True)] for k,v in metric.items()}
        rec['all_axis_rates_rad_per_mm']=e['motor']@u
        rec['physical_rates24']=e['M']@u
    if case['goal']=='min_k':
        if levels['out'] is None or levels['out']['objective_min_bounds'][0]>0. or levels['out']['objective_max_bounds'][1]<0.:
            rec['yaw_zero']='排除'
        elif inner and inner['objective_min_bounds'][1]<0 and inner['objective_max_bounds'][0]>0:
            neg=inner['argmin_upper'];pos=inner['argmax_lower']
            rec['yaw_zero']='同一凸内域中有严格正负点。按同源仿射偏航等式在连线内插唯一零点。'
            rec['zero_bracket_free']=[list(map(str,neg)),list(map(str,pos))]
            rec['zero_witness_formula']='v=neg + (-κ(neg)/(κ(pos)-κ(neg)))(pos-neg)，κ使用同源实际系数。'
        else:
            rec['yaw_zero']='未决'
        if levels['out'] is None or (levels['out']['objective_min_bounds'][0]>0.):
            rec['yaw_negative']='排除'
            rec['yaw_nonpositive']='排除'
        elif inner and inner['objective_min_bounds'][1]<0:
            rec['yaw_negative']='有严格见证'
            rec['yaw_nonpositive']='有严格负见证'
        else:
            rec['yaw_negative']='未决'
            rec['yaw_nonpositive']='未决'
    return rec

def execute(e,ledger):
    # Twelve query slots in each domain, including the symbolic family
    # (one) and the late H-specific query (one).
    clip2_exact_selfcheck()
    stash={}
    res=[]
    cases=[
      dict(id='B01',goal='min_k',tB=.6,tL=.6,roll=0.,fixed=True),
      dict(id='B02',goal='min_k',tB=.6,tL=.6,roll=.01,fixed=True),
      dict(id='B03',goal='max_b',tB=.6,tL=.6,roll=.01,k_limit=0.),
      dict(id='B04',goal='max_b',tB=.6,tL=.6,roll=.01,k_limit=1.4342620950689653),
      dict(id='B05',goal='max_b',tB=.6,tL=.6,roll=.01,k_limit=1.415704688866202),
      dict(id='B06',goal='min_k',tB=.65,tL=.45,roll=.01,fixed=True),
      dict(id='B07',goal='min_k',tB=.45,tL=.65,roll=.01,fixed=True),
      dict(id='B08',goal='min_k',tB=.6,tL=.6,roll=.01,rho_min=.5),
      dict(id='B09',goal='min_k',tB=.10,tL=.10,roll=.06,fixed=True),
      dict(id='B10',goal='max_b',tB=.6,tL=.6,roll=0.,k_limit=0.)]
    for case in cases:
        for d in ('D0','D1','D2'):
            try:
                r=opt(e,ledger,d,case,stash)
            except Exhausted:
                r=dict(domain=d,case=case,status='预算停点，本查询未决')
            res.append(r)
            print(case['id'],d,r['status'],r.get('range'),ledger.attempt[d],flush=True)
    return res,stash
