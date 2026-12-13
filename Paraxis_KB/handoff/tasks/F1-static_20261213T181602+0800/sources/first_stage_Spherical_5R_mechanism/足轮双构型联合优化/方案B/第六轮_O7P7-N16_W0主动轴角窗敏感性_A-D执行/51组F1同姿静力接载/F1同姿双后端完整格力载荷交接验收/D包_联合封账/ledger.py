"""Append-only D ledger. No mechanics or optimization imports."""
from pathlib import Path
import hashlib, os, json, time, datetime
D=Path(__file__).resolve().parent
P=D.parent
R=P.parent
key='A/F1/+16mm/W0/51'
log=D/'D包持久流水.jsonl'
auth=D/'D包_JP单独放行记录.md'
task=next(P.glob('Paraxis*正式*md'))
def fp(b):
    return dict(bytes=len(b),sha256=hashlib.sha256(b).hexdigest().upper())
def digest(p):return fp(p.read_bytes())['sha256']
def require(cond,what):
    if not cond:raise ValueError(str(what))
def event(op,**more):
    t=dict(local_time=datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=8))).isoformat(),monotonic_ns=time.monotonic_ns(),
           package='D',key=key,operation=op,release='JP only',LP=0,root=0,pose=0,correction=0,segment=0,snapshot=0,review=0,total=12530,**more)
    with log.open('a',encoding='utf8') as f:
        f.write(json.dumps(t,ensure_ascii=False,allow_nan=False)+'\n')
        f.flush();os.fsync(f.fileno())
    require(json.loads(log.read_bytes().splitlines()[-1])==t,'ledger')
if __name__=='__main__':
    require(digest(auth)=='B63F7605441BFB26FFD13AB4C2933FECA7112574661A47857A9C4D938A6E762B','auth')
    require(digest(task)=='3BA0BD59855FB6FA89B84DA19E0E0AE0ADB0D87C172CBCF57056C18F8092C48C','task')
    with log.open('x'):pass
    event('open',auth=digest(auth),task=digest(task),ledger_code=digest(Path(__file__)),agent1_release=None,agent2_release=None)

