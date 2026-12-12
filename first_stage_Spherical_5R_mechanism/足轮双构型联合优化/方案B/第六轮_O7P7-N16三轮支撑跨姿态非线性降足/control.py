"""Persistent reservations, independent package clocks, fail-closed watchdog."""
from pathlib import Path
from collections import Counter
from contextlib import contextmanager
import _thread, hashlib, json, os, threading, time, uuid

OUT=Path(__file__).resolve().parent
BASE=OUT.parent
TASKS=BASE/'第六轮_任务书待联合审核'
TITLE='Paraxis_O7P7-N16三轮支撑跨姿态非线性降足效率与调姿成本'
SHA='8F6A45C21BBD15ACCAECEE98A0ACA967EAE49CA8BF930ABC7C69698C7C2E2CAB'
CLOCK=time.perf_counter_ns
TIME={'A':1200,'B':1800,'C':3000,'D':1200}
PHYS={'A':0,'B':12,'C':24,'D':6}
ZERO={'new_probe','difference_pose','direction_optimizer','strict_box','switch_mode','switch_seed','shrink_scan'}
SESSION=uuid.uuid4().hex

def digest(b):return hashlib.sha256(b).hexdigest().upper()
def pjson(path,data):
    with path.open('w',encoding='utf8',newline='\n') as f:
        json.dump(data,f,ensure_ascii=False,allow_nan=False,indent=2)
        f.write('\n');f.flush();os.fsync(f.fileno())
def read(path):
    return [json.loads(x) for x in path.read_text(encoding='utf8').splitlines()] if path.exists() else []
class Rejected(RuntimeError):pass
class Meter:
    def __init__(self, path=OUT/'执行持久流水.jsonl'):
        self.p=path;self.e=read(path);self.ns=Counter();self.count=Counter();self.active=None;self.stack=[]
        pending={};pack={}
        for i,r in enumerate(self.e,1):
            assert r['seq']==i
            if r['event']=='pack_start':
                assert not pack
                pack[r['id']]=r
            if r['event'] in ('pack_end','pack_interrupt'):
                assert pack.pop(r['id'])['start_ns']==r['start_ns']
                self.ns[r['pack']]+=r['used_ns']
            if r['event']=='start':
                pending[r['id']]=r
                if r['reserve']:
                    self.count[r['pack'],r['category']]+=r['reserve']
            if r['event'] in ('end','interrupt'):
                assert pending.pop(r['id'])['seq']==r['start_seq']
        if pending or pack:raise RuntimeError('存在未配对流水。保留原记录并停点。')
    def emit(self,event,**v):
        r=dict(seq=len(self.e)+1,event=event,session=SESSION,clock_ns=CLOCK(),task_sha256=SHA,**v)
        with self.p.open('a',encoding='utf8',newline='\n') as f:
            f.write(json.dumps(r,ensure_ascii=False,allow_nan=False)+'\n');f.flush();os.fsync(f.fileno())
        self.e.append(r);return r
    def left(self,p):
        span=self.ns[p]+(CLOCK()-self.active['start_ns'] if self.active and self.active['pack']==p else 0)
        return TIME[p]-span/1e9
    @contextmanager
    def pack(self,p,key):
        assert not self.active and self.left(p)>0
        start=CLOCK()
        r=self.emit('pack_start',id=uuid.uuid4().hex,pack=p,key=key,start_ns=start,balance_s=self.left(p))
        self.active=r
        expired=threading.Event()
        def alarm():
            expired.set();_thread.interrupt_main()
        worker=threading.Timer(self.left(p),alarm);worker.daemon=True;worker.start()
        failure=None
        try:
            yield
            if expired.is_set() or self.left(p)<=0:raise TimeoutError(p)
        except BaseException as e:
            failure=f'{type(e).__name__}: {e}'
            raise
        finally:
            worker.cancel()
            end=CLOCK()
            self.ns[p]+=end-start
            self.active=None
            self.emit('pack_interrupt' if failure else 'pack_end',id=r['id'],pack=p,key=key,start_ns=start,
                end_ns=end,used_ns=end-start,cumulative_ns=self.ns[p],balance_s=self.left(p),error=failure)
    @contextmanager
    def op(self,cat,key,cap=None,emit_count=0,source=SHA):
        assert self.active
        p=self.active['pack'];parent=self.stack[-1]['id'] if self.stack else self.active['id']
        i=uuid.uuid4().hex
        if cat=='physical':cap=PHYS[p]
        spent=self.count[p,cat]
        if self.left(p)<=0 or cat in ZERO or cap is not None and spent+emit_count>cap:
            self.emit('reject',id=i,parent=parent,pack=p,category=cat,key=key,reserve=0,source=source,balance_s=self.left(p))
            raise Rejected(cat)
        if cat=='physical':raise RuntimeError('物理接口未装载，须由A包放行后按分目标额度建立')
        self.count[p,cat]+=emit_count
        r=self.emit('start',id=i,parent=parent,pack=p,category=cat,key=key,reserve=emit_count,source=source,
                    time_balance_s=self.left(p),remaining=None if cap is None else cap-self.count[p,cat])
        self.stack.append(r);err=None
        try:yield r
        except BaseException as e:
            err=f'{type(e).__name__}: {e}';raise
        finally:
            assert self.stack.pop() is r
            self.emit('interrupt' if err else 'end',id=i,start_seq=r['seq'],parent=parent,pack=p,category=cat,key=key,
                      source=source,used=emit_count,remaining=r['remaining'],balance_s=self.left(p),error=err)
    def cache(self,key,source):
        self.emit('cache',pack=self.active['pack'],key=key,source=source,
                  parent=self.stack[-1]['id'] if self.stack else self.active['id'])

def preflight(m):
    assert not m.e and m.active['pack']=='A' or len(m.e)==1 and m.e[0]['event']=='pack_start'
    t=[m.left(k) for k in ('A','B','C','D')]
    with m.op('meter_dummy','空输入落盘预占验收',cap=1,emit_count=1) as root:
        assert read(m.p)[-1]==root and root['remaining']==0
        with m.op('check','空输入父子关系') as child:
            assert read(m.p)[-1]==child and child['parent']==root['id']
        for cat in sorted(ZERO|{'physical','meter_dummy'}):
            try:
                with m.op(cat,'空输入拒绝验证',cap=1,emit_count=1):
                    raise AssertionError('拒绝未生效')
            except Rejected:
                pass
        b=[m.left(k) for k in ('A','B','C','D')]
        assert b[0]<t[0] and b[1:]==t[1:]
        assert all(v==0 for (p,cat),v in m.count.items() if cat!='meter_dummy')
    result=dict(passed=True,fsync_readback=True,parent_child=True,prior_reservation=True,
                time_resolution_s=time.get_clock_info('perf_counter').resolution,independent_package_clock=True,
                outer_watchdog=True,zero_quota_experiments=len(ZERO)+1,exhaustion_probe=1,physical_started=0)
    pjson(OUT/'A_计量启动验收.json',result)

if __name__=='__main__':
    import sys
    sys.stdout.reconfigure(encoding='utf8')
    m=Meter()
    with m.pack('A','启动计量及签批原稿回读'):
        preflight(m)
        with m.op('read','签批原稿与关联记录'):
            task=TASKS/(TITLE+'_正式执行任务书_v1.0_待三方签批.md')
            sign=TASKS/(TITLE+'_正式执行任务书_v1.0_三方签批与负责人执行授权关联.md')
            raw=task.read_bytes(); signed=sign.read_bytes()
            assert len(raw)==18898 and digest(raw)==SHA and SHA.encode() in signed
            print(signed.decode('utf-8-sig'));print(raw.decode('utf-8-sig'))
