"""Durable package and operation reservations."""
from pathlib import Path
from contextlib import contextmanager
import os, json, hashlib, time, uuid
from collections import Counter
O=Path(__file__).resolve().parent
BASE=O.parent
LOG=O/'执行持久流水.jsonl'
SHA='88606BDB52CD907067C350569902562307C43CEB8BBEAB10D2BE0BF77C22BEA9'
TIME={'A':1200,'B':2400,'C':4800,'D':2400}
NOW=time.perf_counter_ns

def sha(b):return hashlib.sha256(b).hexdigest().upper()
def load(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def save(name,x):
    (O/name).write_text(json.dumps(x,ensure_ascii=False,allow_nan=False,indent=2)+'\n',encoding='utf8')
def events():
    return [json.loads(s) for s in LOG.read_text(encoding='utf8').splitlines()] if LOG.exists() else []
class Meter:
    def __init__(self,p):
        self.p=p;self.older=events();self.session=uuid.uuid4().hex;self.parents=[]
        self.n=Counter((x['pack'],x.get('model'),x.get('slot'),x.get('category')) for x in self.older if x['event']=='start')
        self.old=sum(x['elapsed_s'] for x in self.older if x['event']=='pack_end' and x['pack']==p)
        starts={x['session'] for x in self.older if x['event']=='pack_start'}
        ends={x['session'] for x in self.older if x['event']=='pack_end'}
        assert starts==ends
        assert {x['id'] for x in self.older if x['event']=='start'}=={x['id'] for x in self.older if x['event']=='end'}
    def emit(self,event,**d):
        row=dict(event=event,pack=self.p,session=self.session,t_ns=NOW(),task_sha256=SHA,**d)
        with LOG.open('a',encoding='utf8',newline='\n') as f:
            f.write(json.dumps(row,ensure_ascii=False,allow_nan=False)+'\n');f.flush();os.fsync(f.fileno())
        return row
    def left(self):return TIME[self.p]-self.old-(NOW()-self.start)/1e9
    @contextmanager
    def package(self,label):
        self.start=NOW();assert self.left()>0
        self.emit('pack_start',label=label,origin_ns=self.start,already_elapsed_s=self.old,remaining_s=self.left())
        state='ok'
        try:yield self
        except BaseException as exc:
            state=f'{type(exc).__name__}: {exc}';raise
        finally:
            elapsed=(NOW()-self.start)/1e9
            self.emit('pack_end',elapsed_s=elapsed,cumulative_s=elapsed+self.old,status=state)
    @contextmanager
    def op(self,cat,model,slot,fp=SHA):
        key=(self.p,model,slot,cat)
        cap={'read':100,'test':10,'check':50,'assembly':1,'svd':3 if self.p=='B' else 2,
             'lp':1 if self.p in 'CD' else 0,'physical':0,'basis_optimizer':0,'pose':0,'load':0,'cad':0}.get(cat,0)
        count=self.n[key]
        if self.left()<=0 or count>=cap:
            self.emit('reject',category=cat,model=model,slot=slot,reserve=0,remaining=max(0,cap-count),source=fp)
            raise PermissionError(str(key))
        self.n[key]+=1
        ident=uuid.uuid4().hex
        left=cap-self.n[key]
        self.emit('start',id=ident,parent=self.parents[-1] if self.parents else None,category=cat,model=model,
                  slot=slot,reserve=1,remaining=left,source=fp,seconds_left=self.left())
        self.parents.append(ident);state='ok'
        try:yield ident
        except BaseException as ex:
            state=f'{type(ex).__name__}: {ex}';raise
        finally:
            assert self.parents.pop()==ident
            self.emit('end',id=ident,category=cat,model=model,slot=slot,status=state,remaining=left,source=fp)
