from time import perf_counter_ns as tick
BEGIN=tick()
from pathlib import Path
import subprocess,os,sys,json,uuid,hashlib
from collections import Counter
BASE=Path(__file__).resolve().parent
LOG=BASE/'执行持久流水.jsonl'
SHA='053D66897514EF7E6A06BB7A97CDCF057989857F9A67ACC4810B44FA6DA213FF'
CAP={'A':1200,'B':2700,'C':1800,'D':2700}
SUB={('A','common'):1200,('B','common'):2700,
     ('C','49'):900,('C','51'):900,('D','common'):900,('D','49'):900,('D','51'):900}
HIDE=0x08000000
def hx(p):return hashlib.sha256(p.read_bytes()).hexdigest().upper()
def obj(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def store(p,data):
    q=p.with_suffix(p.suffix+'.writing')
    with q.open('w',encoding='utf8',newline='\n') as f:
        json.dump(data,f,ensure_ascii=False,indent=2,allow_nan=False);f.write('\n');f.flush();os.fsync(f.fileno())
    q.replace(p)
    assert obj(p)==data
def append(event_name,pack,sub,run,**payload):
    with LOG.open('a',encoding='utf8',newline='\n') as f:
        f.write(json.dumps(dict(event=event_name,pack=pack,sub=sub,run=run,at_ns=tick(),signed=SHA,**payload),
                 ensure_ascii=False,allow_nan=False)+'\n')
        f.flush();os.fsync(f.fileno())
def ledger():return [json.loads(x) for x in LOG.read_text('utf8').splitlines()] if LOG.exists() else []
def clocks(rs):
    p=Counter();s=Counter();active={}
    for r in rs:
        if r['event']=='pack_start':
            assert not active;active[r['run']]=r
        if r['event']=='pack_end':
            st=active.pop(r['run']);v=r['end_ns']-st['start_ns']
            p[r['pack']]+=v;s[(r['pack'],r['sub'])]+=v
    assert not active
    return p,s
def child(pack,sub,run,name,args,deadline,parent=None,env=None):
    assert tick()<deadline
    n=tick()
    outp=BASE/(uuid.uuid4().hex+'.stdout.txt');errp=outp.with_suffix('.stderr.txt')
    with outp.open('wb') as out,errp.open('wb') as err:
        p=subprocess.Popen([sys.executable,'-B',str(BASE/name),*args],cwd=BASE,stdout=out,stderr=err,
                           creationflags=HIDE,env={**os.environ,'PYTHONIOENCODING':'utf-8',**(env or {})})
        append('launch',pack,sub,run,worker=name,parent_id=parent,parent_pid=os.getpid(),pid=p.pid,deadline_ns=deadline)
        stop=None
        try:p.wait(timeout=max(0.,(deadline-tick())/1e9-.10))
        except subprocess.TimeoutExpired:
            k=subprocess.run(['taskkill.exe','/PID',str(p.pid),'/T','/F'],creationflags=HIDE,
                                stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=10)
            stop=dict(code=k.returncode,action=k.stdout.decode('mbcs','replace'))
            p.wait(timeout=10)
            if k.returncode!=0:append('meter_fault',pack,sub,run,issue='kill tree unverified',pid=p.pid);raise RuntimeError(stop)
    r=dict(worker=name,parent_id=parent,pid=p.pid,code=p.returncode,termination=stop,
           end_ns=tick(),elapsed_s=(tick()-n)/1e9,stdout=outp.name,stderr=errp.name)
    append('exit',pack,sub,run,**r)
    return r
def main():
    a,b,f,*x=sys.argv[1:];u,v=clocks(ledger());run=uuid.uuid4().hex
    assert not any(q['event']=='meter_fault' for q in ledger())
    deadline=BEGIN+min(int(CAP[a]*1e9)-u[a],int(SUB[a,b]*1e9)-v[a,b])
    append('pack_start',a,b,run,start_ns=BEGIN,deadline_ns=deadline,prior_pack_ns=u[a],prior_sub_ns=v[a,b],worker=f)
    z=child(a,b,run,f,x,deadline,env={'P':a,'S':b,'R':run,'LIMIT_NS':str(deadline)})
    for k in ('stdout','stderr'):
        p=BASE/z[k]
        if p.stat().st_size:print(p.read_text(encoding='utf8',errors='replace').rstrip())
    if f=='deliver.py' and z['code']==0:
        begin_tail=tick()
        append('tail_begin',a,b,run,begin_ns=begin_tail)
        report=BASE/'联合审核报告.md';registry=BASE/'交付指纹.json'
        d=dict(report=hx(report),manifest=hx(registry),ledger_before_receipt=hx(LOG),tail_begin_ns=begin_tail,
               prior_ns=u[a],prior_sub_ns=v[a,b],files=len(obj(registry)),result_code=0)
        store(BASE/'尾段持久回执.json',d)
        assert hx(report)==obj(BASE/'尾段持久回执.json')['report']
        finish_tail=tick()
        append('tail_reopened',a,b,run,begin_ns=begin_tail,finish_ns=finish_tail,receipt=hx(BASE/'尾段持久回执.json'))
    e=tick()
    if e>deadline:append('meter_fault',a,b,run,issue='elapsed exceeded active cap',deadline_ns=deadline,end_ns=e)
    append('pack_end',a,b,run,end_ns=e,duration_ns=e-BEGIN,code=z['code'],cumulative_ns=u[a]+e-BEGIN)
    if f=='deliver.py' and z['code']==0:
        p,ss=clocks(ledger())
        print('墙钟秒',dict(pack={i:p[i]/1e9 for i in CAP},sub={a+'-'+b:ss[a,b]/1e9 for a,b in SUB},
                      tape=hx(LOG)))
    return int(z['code']!=0 or e>deadline)
if __name__=='__main__':raise SystemExit(main())
