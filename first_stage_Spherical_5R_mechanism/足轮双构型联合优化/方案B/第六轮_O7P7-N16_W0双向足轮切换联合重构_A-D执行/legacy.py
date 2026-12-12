"""Read-only use of the previously published closed-form geometry and statics."""
from meter import *
import io,sys,hashlib,importlib,ctypes
from pathlib import Path
indexed=read('A_现有依赖候选索引.json')
a_inputs=read('A_实际输入指纹.json')
for v in a_inputs.values():
    indexed[v['path'].casefold()]=dict(path=v['path'],actual=v['sha256'],bytes=v['size'],expected_from='A输入终检')
phase_iter='第六轮_O7P7-N16整机800_450双向足轮切换_阶段III'
phase=BASE.parent/phase_iter
project=BASE.parents[3].resolve()
seen={}
unknown=[]
checking=False
def probe(p):
    global checking
    key=str(p).casefold()
    if key in seen:return
    src=indexed.get(key)
    if src is None:
        raise RuntimeError('未登记实际读取依赖 '+str(p))
    checking=True
    try:
        raw=p.read_bytes()
        h=hashlib.sha256(raw).hexdigest().upper()
        if src.get('actual')!=h or ('bytes'in src and src['bytes']!=len(raw)) or ('nbytes'in src and src['nbytes']!=len(raw)):
            raise RuntimeError('实际依赖指纹失配 '+str(p))
        seen[key]=dict(path=str(p),sha256=h,expected=src.get('actual'),bytes=len(raw),upstream=src.get('expected_from'))
        log('source_register',**seen[key],purpose='经过执行前授权的历史公式和指纹依赖；只读')
    finally:checking=False
def audit(event,args):
    if checking or event!='open' or not isinstance(args[0],(str,bytes)):return
    path=Path(os.fsdecode(args[0])).resolve()
    if not path.is_relative_to(project) or path.is_relative_to(BASE) or not path.is_file():return
    if any(c in (args[1] or '') for c in 'wax+'):
        raise PermissionError(f'历史原件写入 {path}')
    if path.suffix=='.pyc':
        raise OSError('强制读取上游源码')
    probe(path)
def module():
    import numpy
    import scipy
    import scipy.optimize as so
    def blocked(*args,**kwargs):
        raise RuntimeError('只读几何复核拦截了未预占的物理调用')
    for n in ('root','root_scalar','fsolve','least_squares','leastsq','minimize','minimize_scalar','linprog','milp',
              'brentq','brenth','bisect','ridder','newton','differential_evolution','shgo','dual_annealing'):
        if hasattr(so,n):setattr(so,n,blocked)
    # The data-only implementation can be inspected without invoking archived main.
    sys.dont_write_bytecode=True
    sys.addaudithook(audit)
    sys.path.insert(0,str(phase))
    import phase3 as p3
    import phase3_route as r3
    return p3,r3,dict(python=sys.version.split()[0],numpy=numpy.__version__,scipy=scipy.__version__)
def save_bound_usage(name):
    write(name,seen)
