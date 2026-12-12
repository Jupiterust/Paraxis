from supervise import *
from contextlib import contextmanager
import hashlib
PACK=os.environ['CODEX_W0_PACK']
RUN=os.environ['CODEX_W0_RUN']
DEAD=int(os.environ['CODEX_W0_DEADLINE'])
STACK=[]
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest().upper()
def write(name,x):
    p=BASE/name
    tmp=p.with_suffix(p.suffix+'.writing')
    with tmp.open('w',encoding='utf8',newline='\n') as f:
        json.dump(x,f,ensure_ascii=False,indent=2,allow_nan=False);f.write('\n');f.flush();os.fsync(f.fileno())
    tmp.replace(p)
def read(p):return json.loads((BASE/p).read_text(encoding='utf-8-sig'))
def log(event,**payload):emit(event,PACK,RUN,**payload)
def limits(kind,key):
    if kind in ('read','check'):return 1
    if kind=='dummy':return 2 if key=='retry' else 0
    if PACK=='B' and key in ('R1','R2','R3','F1','F2','F3'):
        return {'root':2,'explicit':4}.get(kind,0)
    if PACK=='D' and kind=='root':return int(key in ('R2','R3','F1','F3'))
    if PACK=='D' and kind=='explicit':return dict(R1=1,R2=1,R3=2,F1=2,F2=1,F3=1).get(key,0)
    if PACK in ('C','D') and kind=='lp':
        return int(key in ('R1','R2','R3Z','R3P','F1Z','F1P','F2','F3Z','F3P'))
    return 0
@contextmanager
def reserve(kind,key,source=TASK_SHA,branch=None,parent=None):
    assert clock()<DEAD,'package deadline'
    lim=limits(kind,key)
    prior=rows()
    taken=sum(x['event']=='reserve' and x['kind']==kind and x['key']==key and x['pack']==PACK for x in prior)
    sealed=any(x['event']=='seal' and x['kind']==kind and x['key']==key and x['pack']==PACK for x in prior)
    if taken>=lim or sealed:
        log('deny',kind=kind,key=key,taken=taken,cap=lim,reason='sealed/limit')
        raise PermissionError(key)
    token=uuid.uuid4().hex;l=DEAD-clock()
    log('reserve',kind=kind,key=key,id=token,in_sha=source,branch=branch,
        parent=STACK[-1] if STACK else parent,available_after=lim-taken-1,remaining_wall_s=l/1e9)
    STACK.append(token)
    result='ok'
    try:yield token
    except BaseException as e:
        result=type(e).__name__+': '+str(e);raise
    finally:
        assert STACK.pop()==token
        log('op_return',id=token,kind=kind,key=key,status=result,remaining_wall_s=(DEAD-clock())/1e9)
def close_slot(kind,key,parent,source,why):
    log('seal',kind=kind,key=key,parent=parent,in_sha=source,reason=why,remaining_wall_s=(DEAD-clock())/1e9)
