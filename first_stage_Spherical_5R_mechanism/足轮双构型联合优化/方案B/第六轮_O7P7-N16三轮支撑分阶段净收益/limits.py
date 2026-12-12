"""Durable pre-reservation and disjoint per-package clocks."""
from collections import Counter,defaultdict
from contextlib import contextmanager
from pathlib import Path
import _thread
import hashlib
import json
import os
import threading
import time
import uuid

OUT=Path(__file__).resolve().parent
SHA='36B83DBB0C41132788F2B1079FE5AE3AB2BB2743642D5926E8C57A1BBC6602AC'
LIMIT={'A':{'matrix':16},'B':{'query':6,'comparison':12},'C':{'endpoint_comparison':6}}
T={'A':900.,'B':1500.,'C':900.}
ZERO=('physical_solve','active_basis','pose','finite_target','load','finite_difference','geometry_trial','closure_root','optimizer','strict_box')
CLOCK=time.perf_counter_ns
host=uuid.uuid4().hex
class Denied(RuntimeError):pass
class Deadline(RuntimeError):pass

def write(path,rec):
    with path.open('a',encoding='utf8',newline='\n') as f:
        f.write(json.dumps(rec,ensure_ascii=False,separators=(',',':'),allow_nan=False)+'\n')
        f.flush()
        os.fsync(f.fileno())

def read(path):
    return [json.loads(x) for x in path.read_text(encoding='utf8').splitlines()] if path.exists() else []

def write_json(path,data):
    with path.open('w',encoding='utf8',newline='\n') as f:
        json.dump(data,f,indent=2,ensure_ascii=False,allow_nan=False)
        f.write('\n')
        f.flush()
        os.fsync(f.fileno())

class Books:
    def __init__(self,path=OUT/'执行持久流水.jsonl'):
        self.path=path
        self.events=read(path)
        self.ns=Counter()
        self.spent=defaultdict(Counter)
        self.by_query=Counter()
        self.active=None
        self.stack=[]
        self.stop=None
        op={}
        phase={}
        for i,r in enumerate(self.events,1):
            assert r['sequence']==i
            s=r['event']
            if s=='start':
                op[r['id']]=r
                cat=r['category']
                if cat in LIMIT[r['pack']]:
                    self.spent[r['pack']][cat]+=1
                if cat=='comparison':
                    self.by_query[r['query']]+=1
            if s in ('finish','interrupt'):
                assert op.pop(r['id'])['sequence']==r['start_seq']
            if s=='pack_start':
                assert not phase
                phase[r['id']]=r
            if s in ('pack_finish','pack_interrupt'):
                assert phase.pop(r['id'])['start_ns']==r['start_ns']
                self.ns[r['pack']]+=r['spent_ns']
        if op or phase:
            raise RuntimeError('存在未配对预占或计时段。保留原流水，停止续跑。')
        for k,vals in self.spent.items():
            assert all(v<=LIMIT[k][c] for c,v in vals.items())
        assert all(v<=2 for v in self.by_query.values())

    def emit(self,event,**rest):
        data=dict(sequence=len(self.events)+1,event=event,session=host,time_ns=CLOCK(),**rest)
        write(self.path,data)
        self.events.append(data)
        return data

    def lefttime(self,pack):
        sofar=self.ns[pack]
        if self.active and self.active['pack']==pack:
            sofar+=CLOCK()-self.active['start_ns']
        return T[pack]-sofar/1.e9

    @contextmanager
    def pack(self,pack,key):
        assert self.active is None
        left=self.lefttime(pack)
        if left<=0:raise Deadline(pack)
        ns=CLOCK()
        record=self.emit('pack_start',id=uuid.uuid4().hex,pack=pack,key=key,start_ns=ns,
                  sha256=SHA,balance_s=left)
        self.active=record
        expired=threading.Event()
        def alarm():
            expired.set()
            _thread.interrupt_main()
        timer=threading.Timer(left,alarm)
        timer.daemon=True
        timer.start()
        error=None
        try:
            yield
            if expired.is_set() or self.lefttime(pack)<0:raise Deadline(pack)
        except BaseException as ex:
            error=type(ex).__name__+': '+str(ex)
            raise
        finally:
            timer.cancel()
            ns1=CLOCK()
            used=ns1-ns
            self.ns[pack]+=used
            self.active=None
            self.emit('pack_interrupt' if error else 'pack_finish',id=record['id'],pack=pack,key=key,
                  start_ns=ns,end_ns=ns1,spent_ns=used,cumulative_ns=self.ns[pack],
                  balance_s=T[pack]-self.ns[pack]/1.e9,error=error,sha256=SHA)

    @contextmanager
    def operation(self,kind,key,sha=SHA,query=None):
        assert self.active
        pack=self.active['pack']
        parent=self.stack[-1]['id'] if self.stack else self.active['id']
        aid=uuid.uuid4().hex
        cap=LIMIT[pack].get(kind)
        load=self.spent[pack][kind]
        no=kind in ZERO or (cap is not None and load>=cap) or (kind=='comparison' and self.by_query[query]>=2)
        if no or self.lefttime(pack)<=0:
            self.emit('reject',id=aid,pack=pack,category=kind,key=key,parent=parent,sha256=sha,query=query,
                      reserve=0,reason='零额度/计数上限' if no else '累计墙钟上限',remaining=0 if kind in ZERO else (cap-load if cap is not None else None))
            raise Denied(kind)
        if self.stack and kind in LIMIT[pack] and all(x['category']==kind and x['key']==key for x in self.stack):
            raise RuntimeError('重复嵌套操作键')
        if cap is not None:
            self.spent[pack][kind]+=1
        if kind=='comparison':
            assert query is not None
            self.by_query[query]+=1
        rec=self.emit('start',id=aid,parent=parent,category=kind,key=key,pack=pack,sha256=sha,query=query,
                      reserve=int(cap is not None),remaining=None if cap is None else cap-self.spent[pack][kind],
                      package_balance_s=self.lefttime(pack))
        self.stack.append(rec)
        err=None
        try:
            yield rec
        except BaseException as ex:
            err=str(ex) or type(ex).__name__
            raise
        finally:
            assert self.stack.pop() is rec
            self.emit('interrupt' if err else 'finish',id=aid,start_seq=rec['sequence'],pack=pack,category=kind,
                     key=key,parent=parent,sha256=sha,query=query,reserve=rec['reserve'],
                     remaining=rec['remaining'],end_ns=CLOCK(),error=err)

    def cache(self,source,sha256):
        assert self.active
        self.emit('cache',pack=self.active['pack'],parent=self.stack[-1]['id'] if self.stack else self.active['id'],
                   category='只读缓存',key=source,sha256=sha256,reserve=0,package_balance_s=self.lefttime(self.active['pack']))

def preflight(book):
    holder=[]
    flag=OUT/'A_启动计量验收.json'
    if flag.exists():raise RuntimeError('启动验收已完成，不重复触发。')
    with book.pack('A','空输入启动验收'):
        base=[book.lefttime(x) for x in 'ABC']
        with book.operation('control','空输入落盘读回') as rec:
            disk=read(book.path)
            assert disk[-1]['id']==rec['id'] and disk[-1]['parent']==book.active['id']
            with book.operation('control','空输入嵌套计时') as inner:
                disk=read(book.path)
                assert disk[-1]['parent']==rec['id']
                assert inner['reserve']==0
                times=[book.lefttime(x) for x in 'ABC']
                assert times[0]<base[0] and times[1:]==base[1:]==[1500.,900.]
        for kind in ZERO:
            try:
                with book.operation(kind,'空输入拦截预检'):
                    holder.append(kind)
            except Denied:
                continue
            else:raise AssertionError(kind)
        assert not holder and sum(sum(x.values()) for x in book.spent.values())==0
        book.cache('空输入落盘读回',SHA)
    again=Books(book.path)
    assert 0<again.ns['A']<900e9 and again.ns['B']==again.ns['C']==0
    logs=again.events
    assert all(not (z['event']=='start' and z['category'] in ZERO) for z in logs)
    assert sum(z['event']=='reject' and z['category'] in ZERO for z in logs)==len(ZERO)
    write_json(flag,dict(passed=True,persistent_flush_and_fsync=True,reread_and_parent=True,
      reservation_before_callback=True,independent_clock=True,time_charges_ns=dict(again.ns),
      no_physical_callback_invoked=True,zero_rejected=len(ZERO),zero_actual=0,events=len(logs)))
