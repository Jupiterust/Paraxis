"""Audited import-only access to the signed archived model."""
from meter import *
import importlib.util,sys
APP=read('A_冻结直接原件.json')
D=APP['direct'];IDX=read('A_允许依赖预期索引.json')
ROOT=BASE.parents[3].resolve()
TRACE={};busy=False;armed=False
def verify(path):
    global busy
    p=Path(path).resolve();k=str(p).casefold()
    if k in TRACE:return
    rec=IDX.get(k)
    if rec is None:raise RuntimeError('未登记依赖 '+str(p))
    busy=True
    try:
        h=hx(p);n=p.stat().st_size
        if rec.get('sha256')!=h or (rec.get('size') is not None and rec['size']!=n):
            raise RuntimeError('指纹不符 '+str(p))
        TRACE[k]=dict(path=str(p),sha256=h,size=n,expected=rec['sha256'])
        log('source',**TRACE[k],use='实际历史依赖')
    finally:busy=False
def hook(e,a):
    if busy or e!='open' or not isinstance(a[0],(str,bytes)):return
    p=Path(os.fsdecode(a[0])).resolve()
    if not p.is_relative_to(ROOT) or p.is_relative_to(BASE) or not p.is_file():return
    if any(c in (a[1] or '') for c in 'wax+'):
        raise PermissionError('历史原件只读 '+str(p))
    if p.suffix=='.pyc':raise OSError('从源加载')
    verify(p)
def blocked(*a,**kw):
    raise RuntimeError('未预占的物理求根、配载或优化已拦截')
def module():
    global armed
    import numpy,scipy,scipy.optimize as so
    for n in ('root','root_scalar','fsolve','least_squares','leastsq','minimize','minimize_scalar','linprog','milp','brentq',
       'brenth','bisect','ridder','newton','differential_evolution','shgo','dual_annealing'):
        if hasattr(so,n):setattr(so,n,blocked)
    sys.dont_write_bytecode=True
    if not armed:sys.addaudithook(hook);armed=True
    sys.path.insert(0,str(Path(D['T03']).parent))
    import phase3 as p
    import phase3_route as r
    return p,r,dict(python=sys.version.split()[0],numpy=numpy.__version__,scipy=scipy.__version__)
def load_named(name,path):
    p=Path(path);verify(p);s=importlib.util.spec_from_file_location(name,p)
    v=importlib.util.module_from_spec(s);sys.modules[name]=v
    s.loader.exec_module(v)
    return v
def recovery():
    active=load_named('active_geometry',D['S09'])
    f=load_named('old_f_ctx',D['T04'])
    return f.recovery()
def save_bound_usage(name):write(name,TRACE)
