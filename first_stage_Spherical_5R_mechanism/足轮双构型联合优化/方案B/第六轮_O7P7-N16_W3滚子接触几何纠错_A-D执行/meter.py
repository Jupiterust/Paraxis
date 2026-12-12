from outer import *
from contextlib import contextmanager
from collections import Counter
import hashlib
PACK=os.environ.get('W3_PACK')
RUN=os.environ.get('W3_RUN')
DEAD=int(os.environ.get('W3_DEADLINE_NS','0'))
COUNTS=Counter()
STACK=[]

def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest().upper()
def write(path,d):
    with (O/path).open('w',encoding='utf8',newline='\n') as f:
        json.dump(d,f,ensure_ascii=False,allow_nan=False,indent=2);f.write('\n');f.flush();os.fsync(f.fileno())
def read(path):return json.loads(path.read_text(encoding='utf-8-sig'))
def emit0(e,**r):emit(e,PACK,RUN,**r)

@contextmanager
def op(kind,key,source=SHA):
    # Read all real reservations once inside the live package, so an
    # exhausted slot cannot be reused across worker sessions.
    assert PACK and RUN and now()<DEAD
    count=sum(r['event']=='op_reserve' and r['pack']==PACK and r['kind']==kind and r['key']==key
        for r in map(json.loads,LOG.read_text('utf8').splitlines()))
    if kind=='test':cap=1
    elif kind in ('read','check'):cap=100
    elif kind=='explicit':
        assert key in {'A':['A1','A2','A3','A4'],'B':['B1','B2','B3','B4'],'D':['D1','D2']}.get(PACK,[])
        cap=1
    elif kind=='decomposition':
        assert PACK in ('B','D') and key in {'B':['B1','B2','B3','B4'],'D':['D1','D2']}[PACK]
        cap=3
    elif kind=='lp':
        assert PACK in ('C','D') and key in {'C':['C1','C2','C3'],'D':['D-LP1','D-LP2','D-LP3']}[PACK]
        cap=1
    else:cap=0
    if count>=cap:
        emit0('op_reject',kind=kind,key=key,source=source,remaining=0)
        raise PermissionError(key)
    k=uuid.uuid4().hex
    emit0('op_reserve',id=k,parent=STACK[-1] if STACK else None,kind=kind,key=key,source=source,
          remaining=cap-count-1,remaining_wall_s=(DEAD-now())/1e9)
    STACK.append(k);status='success'
    try:yield k
    except BaseException as e:
        status=type(e).__name__+': '+str(e);raise
    finally:
        assert STACK.pop()==k
        emit0('op_end',id=k,key=key,kind=kind,source=source,status=status)

def seal(k,why,source):
    emit0('slot_sealed',key=k,source=source,reason=why,remaining_slot=1,remaining_wall_s=(DEAD-now())/1e9)
