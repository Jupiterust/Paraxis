"""J independent review. Historical endpoint guards and contact constraints only.
Uses exactly the nominal archived 4320 force entries. No adjustment.
Historical capacity rows include the old t and old pose matrix; they do not
certify the exact root or a transferred t. F0 has no old work matrix/t.
"""
from fractions import Fraction as Q
import numpy as np, math, hashlib,json,time,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from forces import HERE,MAN,source,load,xyz,check,area,record,KEYS,top
U=Q(1,2**52); TOL=Q('1e-7'); PT=Q('2e-12')
def q(n):return Q(float(n))
def read_e(k):
    if k=='F0': return [Q(0)]*4320
    m=MAN['keys'][k]
    return [q(v) for v in json.loads(source(m['vector']).read_bytes())[m['guard']]]
def source_wrench(k,X,E,side=None):
    # Absolute errors for the nominal rational wrench at the ideal cell centers,
    # with a point-displacement guard. Add gravity and accumulation guards separately.
    out=[Q(0)]*6
    for i in range(1440):
        if side is not None and i//720!=side:continue
        p=xyz(k,i)
        for j in range(3):
            off=3*i+j
            a=E[off];v=abs(X[off])
            if a==v==0:continue
            out[j]+=a
            for b in range(3):
                if b!=j:out[6-b-j]+=abs(p[b])*a+PT*(v+a)
    return list(map(record,out))
def work(k,X,E,m):
    isD=m.startswith('D')
    with np.load(source(MAN['keys'][m]['matrix']),allow_pickle=False) as z:
        ptr,cols,val,rhs=z['ub_rows'],z['ub_columns'],z['ub_values'],z['u']
        work={};audit={}
        for i in range(11528 if k=='F0' else len(rhs)):
            raw=mag=err=Q(0);b=q(rhs[i])
            for h in range(ptr[i],ptr[i+1]):
                j=cols[h]
                if X[j]==E[j]==0:continue
                a=q(val[h]);v=a*X[j]
                raw+=v;mag+=abs(v);err+=abs(a)*E[j]
            rg=(32*U*(mag+abs(b)) if isD else 64*U*(mag+err+abs(b)))
            work[i]=raw-b+rg+err
            if i in (11541,11552):
                audit[str(i)]=dict(nominal=record(raw-b),component=record(err),rounding=record(rg),guarded=record(work[i]))
        lo={};hi={};lb=z["lower"];ub=z["upper"]
        for j,xi in enumerate(X):
            g=E[j]+32*U*(abs(xi)+(0 if isD else E[j]))
            if math.isfinite(lb[j]):lo[j]=q(lb[j])+g-xi
            if math.isfinite(ub[j]):hi[j]=xi+g-q(ub[j])
        excess=max(max(work.values()),max(lo.values()),max(hi.values()))
        return dict(group=m,rows=top(work),cop=top({i:work[i] for i in range(11520,11528)}),
           friction=top({i:work[i] for i in range(11520)}),lower=top(lo),upper=top(hi),
           historical_t_watch=audit,cols={str(i):record(hi[i]) for i in [14,77]},
           all_within_1e_7=(excess<=TOL),tolerance_slack=record(TOL-excess))
def ideal(k,X,E):
    # Ideal 8 facet half-spaces. Bound algebraic components from above.
    # x,y tangential sum guard by triangle inequality. sqrt(2)/2 and beta
    # below use certified rational enclosures via integer square comparisons.
    rt=Q('0.7071067811865476');beta=Q('0.4157457896300789')
    check(2*rt**2>1 and (2*(beta/Q('.45'))**2-1)**2<Q(1,2),'facet constants')
    pressure={};pressure_work={};cone={};cone_work={};normal={};cop={};cop_work={};peak={}
    sel=[]
    for i in range(1440):
        a,b,v=X[3*i:3*i+3];ea,eb,e=E[3*i:3*i+3]
        if (not area(i)) or (i>=720 and not k.endswith('P')):
            check(a==b==v==ea==eb==e==0,'zero slot')
        T=max(abs(a)+ea,abs(b)+eb,rt*(abs(a)+abs(b)+ea+eb))
        F=v-e-32*U*(abs(v)+e)
        G=T+64*U*(T+beta*(abs(v)+e))
        normal[i]=-F;cone[i]=G-beta*F
        cone_work[i]=G-beta*Q(19999,20000)*F
        cap=Q(area(i)*8,100)
        z=v+e+32*U*(abs(v)+e+cap)
        pressure[i]=z-cap;pressure_work[i]=z-cap*Q(49999,50000)
        if area(i) and v:
            sel.append(i);peak[i]=z*1000/area(i)
    Fn=[]
    for side in [0,1]:
        ids=range(720*side,720*(side+1))
        total=sum(X[3*i+2] for i in ids)
        g=sum(E[3*i+2] for i in ids)
        g+=32*U*(total+g)
        Fn.append([record(total-g),record(total+g)])
        for j in range(4):
            gp=gw=Q(0)
            for i in ids:
                v=X[3*i+2];e=E[3*i+2]
                if not (v or e):continue
                x,y,_=xyz(k,i)
                if side:x-=Q(16,1000)*(k!='F0')
                y-=Q(125*(2*side-1),1000)
                coef=(x-Q('.025'),-Q('.145')-x,y-Q('.045'),-Q('.045')-y)[j]
                gp+=coef*v+abs(coef)*(e+64*U*(abs(v)+e))+PT*(abs(v)+e)
                gw+=Q('2e-8')*(v+e+64*U*(abs(v)+e))
            cop[4*side+j]=gp;cop_work[4*side+j]=gp+gw
    wmax=max(max(x.values()) for x in [normal,cone_work,pressure_work,cop_work])
    pmax=max(max(x.values()) for x in [normal,cone,pressure,cop])
    test=(Fn[1][0]['interval'][0]>0 and Fn[1][1]['interval'][1]<=1) if k.endswith('P') else Fn[1][0]['interval']==Fn[1][1]['interval']==[0,0]
    return dict(normal=top(normal),pressure=top(pressure),pressure_work=top(pressure_work),peak_kPa=top(peak),
         facets=top(cone),facets_work=top(cone_work),cop=top(cop),cop_work=top(cop_work),totals=Fn,
         right_physical=test,physical_nonpositive=(pmax<=0),contact_work_within_tol=wmax<=TOL,
         positive_physical_slack=record(-max(max(normal[i],cone[i],pressure[i]) for i in sel)))
def run(k):
    F,t=load(k)
    X=[v for row in F for v in row]
    if t is not None:X.append(t)
    E=read_e(k)
    check(len(E)==len(X) and min(E)>=0,'e')
    return dict(key=k,work=[work(k,X,E,m) for m in (['C-Z','D-Z'] if k=='F0' else [k])],
        ideal=ideal(k,X,E),wrench_guard=[source_wrench(k,X,E,s) for s in (0,1,None)],
        abs_sum=record(sum(map(abs,X[:4320]))+sum(E[:4320])),sum_e=record(sum(E[:4320])))
if __name__=='__main__':
    t=time.perf_counter_ns()
    with (HERE/'forces_guard.jsonl').open('x',encoding='utf-8') as fp:
        def emit(o):
            o['ns']=time.perf_counter_ns()-t
            fp.write(json.dumps(o,ensure_ascii=False)+'\n');fp.flush()
        emit(dict(start='Original work + nominal ideal grid guarded values',
               sha={n:hashlib.sha256((HERE/n).read_bytes()).hexdigest() for n in ['forces_sources.json','forces.py','forces_guard.py']}))
        for k in KEYS:
            emit(dict(start_key=k));emit(run(k))
        emit(dict(end=len(KEYS)))
