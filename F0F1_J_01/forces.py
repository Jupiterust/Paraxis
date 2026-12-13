"""J audit only. Exact binary64 rational loads against ideal metric cell centers.
All comparisons for old LP matrices use the original binary64 values exactly.
F0 has no t or F1 torque matrix identity, hence only the zero load contact
working constraints are compared to the earlier C-Z and D-Z data for F0.
"""
from pathlib import Path
from fractions import Fraction as Q
from hashlib import sha256
from functools import lru_cache
import math,time,json,numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
KEYS=('F0','C-Z','C-P','D-Z','D-P')
MAN=json.loads((HERE/'forces_sources.json').read_bytes())

def check(ok,why):
    if not ok:raise ValueError(why)
@lru_cache(None)
def source(name):
    rec=MAN['inputs'][name]
    p=ROOT/name;buf=p.read_bytes()
    check(len(buf)==rec['bytes'] and sha256(buf).hexdigest()==rec['sha256'],name)
    return p
def area(idx):
    ix,iy=divmod(idx%720,20)
    return (20 if iy in (6,13) else 0) if ix<4 and 6<=iy<=13 else 25

@lru_cache(None)
def xyz(k,idx):
    """World origin, m, F0 right foot at +5 mm. Empty slot centers never loaded."""
    side,n=divmod(idx,720)
    ix,iy=divmod(n,20)
    y=(36 if iy==13 else -36) if area(idx)==20 else 10*iy-95
    return (Q(10*ix-295+32*side*(k!='F0'),2000),Q(y+250*(2*side-1),2000),Q(5*side*(k=='F0'),1000))
def load(k):
    rec=MAN['keys'][k]
    data=json.loads(source(rec['vector']).read_bytes())
    if k=='F0':
        x=data['contact']['grid']
        check(x==data['result']['slot_contact_force'] and len(x)==1440,'F0 slot disagreement')
        check(all(abs(area(h)-data['contact']['area_mm2'][h])<1e-9 for h in range(1440)),'area')
        check(all(math.dist(list(map(float,xyz(k,h))),data['result']['contact_xyz_m'][h])<1e-12 for h in range(720)),'F0 xyz')
        t=None
    else:
        vec=np.array(data[rec['field']],dtype='<f8')
        err=np.array(data[rec['guard']],dtype='<f8')
        with np.load(source(rec['closed']),allow_pickle=False) as z:
            check(vec.shape==err.shape==(4321,) and vec.tobytes()==z[k[-1]].tobytes()
                  and err.tobytes()==z['e'+k[-1]].tobytes() and np.all(z['wheel']==0),'wrong endpoint')
        t=Q(float(vec[-1]))
        x=vec[:-1].reshape(1440,3)
    F=[tuple(Q(float(v)) for v in a) for a in x]
    check(all(not any(a) for h,a in enumerate(F) if not area(h) or (h>=720 and not k.endswith('P'))),'zero')
    return F,t

def wrench(k,F,side=None):
    acc=[Q(0)]*6
    for h,(a,b,c) in enumerate(F):
        if side is not None and h//720!=side:continue
        if a==b==c==0:continue
        x,y,z=xyz(k,h)
        for i,t in enumerate((a,b,c,y*c-z*b,z*a-x*c,x*b-y*a)):
            acc[i]+=t
    return tuple(acc)

def bounds(v):
    if v==0:return [0,0]
    return [math.nextafter(float(v),-math.inf),math.nextafter(float(v),math.inf)]

def record(v):return dict(rational=str(v),interval=bounds(v))

def top(values):
    i=max(values,key=values.get)
    return dict(maximum=record(values[i]),arg0=i,n=len(values),positive=sum(x>0 for x in values.values()))

def work(k,F,t,matrix_key):
    with np.load(source(MAN['keys'][matrix_key]['matrix']),allow_pickle=False) as z:
        nr,nc=z['ub_shape']
        check(nr==11552+int(k.endswith('P')) and nc==4321,'dimensions')
        check(np.array_equal(z['side'],np.arange(1440)//720),'order')
        check(max(abs(area(i)*1e-6-a) for i,a in enumerate(z['area']))<1e-16,'area')
        check(all(math.dist(list(map(float,xyz(matrix_key,i))),w)<1e-14 for i,w in enumerate(z['world'])),'world')
        rows,cols,vals=z['ub_rows'],z['ub_columns'],z['ub_values']
        x=[v for row in F for v in row]
        if t is not None:x.append(t)
        lower={i:Q(float(v))-x[i] for i,v in enumerate(z['lower'][:len(x)]) if math.isfinite(v)}
        upper={i:x[i]-Q(float(v)) for i,v in enumerate(z['upper'][:len(x)]) if math.isfinite(v)}
        rhs=z['u']
        residual={}
        for i in range(nr if t is not None else 11528):
            acc=-Q(float(rhs[i]))
            for h in range(rows[i],rows[i+1]):
                a=x[cols[h]]
                if a:acc+=Q(float(vals[h]))*a
            residual[i]=acc
        result=dict(rows=top(residual),lower=top(lower),upper=top(upper),variables=len(x),
                    facets=top({i:v for i,v in residual.items() if i<11520}),
                    cop=top({i:residual[i] for i in range(11520,11528)}),
                    excess={str(i):record(v) for i,v in residual.items() if v>0})
        if t is not None:
            eq=z['eq']
            result['historical_eq']= [record(sum((Q(float(a))*b for a,b in zip(row,x) if b and a),-Q(float(v)))) for row,v in zip(eq,z['b'])]
            result['capacity']=top({i:residual[i] for i in range(11528,11552)})
            if k.endswith('P'):result['query']=record(residual[11552])
        return result

def diagnostics(k):
    F,t=load(k)
    left=wrench(k,F,0);right=wrench(k,F,1);both=wrench(k,F)
    check(tuple(a+b for a,b in zip(left,right))==both,'wrench')
    nz=[sum(v[2]>0 for v in part) for part in (F[:720],F[720:])]
    tang=[sum(any(v[:2]) for v in part) for part in (F[:720],F[720:])]
    checks={m:work(k,F,t,m) for m in (('C-Z','D-Z') if k=='F0' else [k])}
    physical_slack=[Q(area(i)*8,100)-f[2] for i,f in enumerate(F) if area(i)]
    work_slack=[Q(area(i)*8,100)*Q(49999,50000)-f[2] for i,f in enumerate(F) if area(i)]
    return dict(key=k,t=record(t) if t is not None else None,positive=nz,tangent=tang,empty=[24,24],
        left=list(map(record,left)),right=list(map(record,right)),total=list(map(record,both)),
        delta_force=list(map(record,[both[0],both[1],both[2]-Q(14715,100)])),yaw=record(both[5]),
        implied_moment_kgm=list(map(record,[-both[4]*100/981,both[3]*100/981])),
        ideal_pressure_slack_N=record(min(physical_slack)),ideal_work_pressure_slack_N=record(min(work_slack)),
        archive_comparison=checks)

if __name__=='__main__':
    t0=time.perf_counter_ns()
    with (HERE/'forces_exact.jsonl').open('x',encoding='utf-8') as fp:
        def emit(obj):
            obj['ns']=time.perf_counter_ns()-t0
            fp.write(json.dumps(obj,ensure_ascii=False,allow_nan=False)+'\n');fp.flush()
        emit(dict(start='J rational historical diagnostic only',program=sha256(Path(__file__).read_bytes()).hexdigest(),
                  manifest=sha256((HERE/'forces_sources.json').read_bytes()).hexdigest()))
        for k in KEYS:
            emit(dict(start_key=k));emit(diagnostics(k))
        emit(dict(end=len(KEYS)))
