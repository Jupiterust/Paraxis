from time import perf_counter_ns as clock
START=clock()
import json,os,sys,subprocess,uuid
from pathlib import Path
from datetime import datetime,timezone,timedelta

BASE=Path(__file__).resolve().parent
LOG=BASE/'执行持久流水.jsonl'
TASK_SHA='021A1CD66F3FCE0152B69FB122364E863D902CF4F45A5B4A14B318554AC6686C'
LIMITS=dict(A=1200,B=3000,C=1800,D=2100)
NO_WINDOW=0x08000000

def emit(event_name,pack,run,**payload):
    with LOG.open('a',encoding='utf8',newline='\n') as f:
        f.write(json.dumps(dict(ts_ns=clock(),ts_Beijing=datetime.now(timezone(timedelta(hours=8))).isoformat(),
                  event=event_name,pack=pack,run=run,task_sha256=TASK_SHA,**payload),ensure_ascii=False,allow_nan=False)+'\n')
        f.flush();os.fsync(f.fileno())

def rows():
    return [json.loads(x) for x in LOG.read_text('utf8').splitlines()] if LOG.exists() else []

def watched(pack,run,worker,args,deadline,parent_key=None,env=None,overhead_guard=.10):
    p=subprocess.Popen([sys.executable,'-B',str(BASE/worker),*args],cwd=BASE,
         env={**os.environ,'PYTHONIOENCODING':'utf-8',**(env or {})},creationflags=NO_WINDOW,
         stdout=subprocess.PIPE,stderr=subprocess.PIPE,encoding='utf8',errors='replace')
    started=clock()
    emit('child_launch',pack,run,worker=worker,parent_pid=os.getpid(),pid=p.pid,parent_key=parent_key,
          deadline_ns=deadline,launch_ns=started)
    timed=False;action=None
    try:
        out,err=p.communicate(timeout=max(0.,(deadline-clock())/1e9-overhead_guard))
    except subprocess.TimeoutExpired:
        timed=True
        k=subprocess.run(['taskkill.exe','/PID',str(p.pid),'/T','/F'],creationflags=NO_WINDOW,
                         stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=8)
        action=dict(code=k.returncode,output=k.stdout.decode('mbcs','replace'))
        out,err=p.communicate(timeout=8)
        if k.returncode or p.poll() is None:
            emit('meter_fault',pack,run,detail='无法确认实际进程树退出',pid=p.pid,action=action)
            raise RuntimeError('kill not verified')
    ended=clock()
    result=dict(pid=p.pid,exit_code=p.returncode,timeout=timed,action=action,elapsed_s=(ended-started)/1e9)
    emit('child_exit',pack,run,worker=worker,parent_pid=os.getpid(),parent_key=parent_key,**result)
    return out,err,result

def clocks(data):
    start={};closed={}
    for r in data:
        if r['event']=='pack_start':
            assert r['run'] not in start and not start,'concurrent packages or unfinished ledger'
            start[r['run']]=r
        if r['event']=='pack_end':
            assert start.pop(r['run'])['pack']==r['pack']
            closed[r['pack']]=closed.get(r['pack'],0)+r['duration_ns']
    assert not start
    return closed

def main():
    pack,worker,*args=sys.argv[1:]
    prior=rows()
    assert not any(r['event']=='meter_fault' for r in prior),'meter fault already saved'
    cumulative=clocks(prior)
    elapsed=cumulative.get(pack,0)
    deadline=START+round(LIMITS[pack]*1e9)-elapsed
    assert deadline>clock()
    run=uuid.uuid4().hex
    emit('pack_start',pack,run,begin_ns=START,prior_ns=elapsed,limit_s=LIMITS[pack],deadline_ns=deadline,worker=worker)
    result=dict(exit_code=-91,timeout=False)
    try:
        out,err,result=watched(pack,run,worker,args,deadline,None,
                         dict(CODEX_W0_PACK=pack,CODEX_W0_RUN=run,CODEX_W0_DEADLINE=str(deadline)))
        if out:print(out.rstrip())
        if err:print(err.rstrip(),file=sys.stderr)
    finally:
        end=clock()
        emit('pack_end',pack,run,begin_ns=START,end_ns=end,duration_ns=end-START,
             cumulative_ns=end-START+elapsed,exit_code=result['exit_code'],timeout=result['timeout'])
    if result['exit_code']==0 and worker=='close.py':
        import hashlib
        out=BASE/'外层最终封账.json'
        def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest().upper()
        merged=rows(); measured=clocks(merged)
        d=dict(pack_wall_s={p:measured.get(p,0)/1e9 for p in LIMITS},
               remaining_s={p:LIMITS[p]-measured.get(p,0)/1e9 for p in LIMITS},
               pack_end_ns=end,external_close_read_ns=clock(),events=len(merged),ledger_sha256=sha(LOG),
               delivered_sha256=sha(BASE/'交付指纹.json'),last_run=run)
        with out.open('w',encoding='utf8',newline='\n') as f:
            json.dump(d,f,ensure_ascii=False,indent=2);f.write('\n');f.flush();os.fsync(f.fileno())
        print(json.dumps(d,ensure_ascii=False))
    return 0 if result['exit_code']==0 else 1

if __name__=='__main__':raise SystemExit(main())