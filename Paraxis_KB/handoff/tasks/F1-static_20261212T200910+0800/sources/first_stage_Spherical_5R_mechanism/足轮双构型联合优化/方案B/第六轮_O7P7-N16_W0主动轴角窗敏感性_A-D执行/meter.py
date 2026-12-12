from supervisor import *
from contextlib import contextmanager
P=os.environ['P'];S=os.environ['S'];R=os.environ['R'];DL=int(os.environ['LIMIT_NS'])
STACK=[]
def log(e,**q):append(e,P,S,R,**q)
def read(n):return obj(BASE/n)
def write(n,v):store(BASE/n,v)
def cap(kind,key):
    if kind=='test': return (2 if key=='retry' and P=='A' and S=='common' else 0)
    if kind in ('read','arithmetic','report'):return 1
    if kind=='geom' and P=='B' and S=='common':
        return int(key in ('F0','F1','retry') or key in tuple(f'49-{k}' for k in range(9)))
    if kind=='geom' and P=='D':
        return int((S=='common' and key in ('F0','F1')) or (S=='49' and key=='49-pick'))
    if kind=='LP':return int(P in ('C','D') and S in ('49','51') and key in ('Z','P'))
    return 0
def cnt(kind,key):
    rs=ledger()
    return sum(r['event']=='reserve' and (r['pack'],r['sub'],r.get('kind'),r.get('key'))==(P,S,kind,key) for r in rs)
def hold(kind,key,reason,parent=None,branch=None,source=SHA):
    log('seal',kind=kind,key=key,reason=reason,parent_id=parent,branch=branch,input_sha=source,
        cap=cap(kind,key),used=cnt(kind,key),remaining_wall_s=(DL-tick())/1e9)
@contextmanager
def op(kind,key,source=SHA,parent=None,branch=None):
    n=cap(kind,key);i=cnt(kind,key)
    q=(P,S,kind,key)
    sealed=any(r['event']=='seal' and (r['pack'],r['sub'],r.get('kind'),r.get('key'))==q for r in ledger())
    if sealed or i>=n or tick()>=DL:
        log('reject',kind=kind,key=key,cap=n,already=i,sealed=sealed)
        raise PermissionError(q)
    id=uuid.uuid4().hex
    log('reserve',kind=kind,key=key,id=id,input_sha=source,parent_id=STACK[-1] if STACK else parent,
        branch=branch,remaining_slot=n-i-1,remaining_wall_s=(DL-tick())/1e9)
    assert ledger()[-1]['id']==id
    STACK.append(id);e='success'
    try:yield id
    except BaseException as err:
        e=type(err).__name__+': '+str(err);raise
    finally:
        assert STACK.pop()==id
        log('return',id=id,kind=kind,key=key,status=e)
