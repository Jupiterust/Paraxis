"""Meter before worker reads, independently terminate whole process tree."""
from pathlib import Path
from collections import defaultdict
import json,os,sys,time,subprocess,uuid
O=Path(__file__).resolve().parent
LOG=O/'执行持久流水.jsonl'
T={'A':1200,'B':1800,'C':900,'D':1200}
now=time.perf_counter_ns
SHA='ACBC55AFD8F4F0C9EA7AC687A253C710A1F37A7266FA03DDE5E6FC5C602F21EA'
HIDE=0x08000000

def emit(e,package,run,**data):
    with LOG.open('a',encoding='utf8',newline='\n') as f:
        f.write(json.dumps(dict(event=e,pack=package,run=run,t_ns=now(),task_sha=SHA,**data),ensure_ascii=False,allow_nan=False)+'\n')
        f.flush();os.fsync(f.fileno())

def child(package,run,parent,script,args,limit,env=None):
    st=now()
    p=subprocess.Popen([sys.executable,'-B',str(O/script),*args],cwd=O,
        stdout=subprocess.PIPE,stderr=subprocess.PIPE,encoding='utf8',errors='replace',
        creationflags=HIDE,env={**os.environ,'PYTHONIOENCODING':'utf8',**(env or {})})
    emit('tree_launch',package,run,parent=parent,pid=p.pid,limit_s=limit)
    try:
        rest=limit-(now()-st)/1e9
        text,err=p.communicate(timeout=max(0.,rest))
        emit('tree_exit',package,run,parent=parent,pid=p.pid,returncode=p.returncode,seconds=(now()-st)/1e9)
        return dict(code=p.returncode,text=text,stderr=err)
    except subprocess.TimeoutExpired:
        k=subprocess.run(['taskkill.exe','/PID',str(p.pid),'/T','/F'],creationflags=HIDE,capture_output=True,timeout=8)
        text,err=p.communicate(timeout=8)
        log=k.stdout.decode('mbcs','replace')
        emit('tree_timeout',package,run,parent=parent,pid=p.pid,exit=p.returncode,elapsed_s=(now()-st)/1e9,
            action='taskkill /T /F',action_status=k.returncode,action_output=log,text=text,stderr=err)
        if k.returncode or p.poll() is None:raise RuntimeError('process-tree exit not verified')
        return dict(code=p.returncode,timeout=True,seconds=(now()-st)/1e9,pid=p.pid,action=log)

def verify_log():
    p={};ops={};times=defaultdict(int)
    if not LOG.exists():return times
    for row in map(json.loads,LOG.read_text(encoding='utf8').splitlines()):
        e=row['event'];r=row['run'];g=row['pack']
        if e=='package_start':
            assert r not in p
            p[r]=g
        elif e=='package_end':
            assert p.pop(r)==g
            times[g]+=row['used_ns']
        elif e=='op_reserve':ops[row['id']]=r
        elif e=='op_end':assert ops.pop(row['id'])==r
    assert not p and not ops,'unpaired ledger'
    return times

def main():
    if len(sys.argv)<3:raise RuntimeError('package and worker')
    package,worker,*args=sys.argv[1:]
    started=now();r=uuid.uuid4().hex
    # The initial monotonic sample deliberately precedes the ledger read.
    used=verify_log()[package]
    lim=T[package]-(used+now()-started)/1e9
    assert lim>0.
    emit('package_start',package,r,origin_ns=started,prior_ns=used,limit_s=lim)
    status='failure'
    try:
        x=child(package,r,None,worker,args,lim,
            dict(W3_PACK=package,W3_RUN=r,W3_DEADLINE_NS=str(started+int(T[package]*1e9)-used)))
        print(x.get('text',''))
        if x.get('stderr'):print(x['stderr'],file=sys.stderr)
        if x['code']!=0 or x.get('timeout'):raise RuntimeError(str(x))
        status='success'
    finally:
        ended=now()
        emit('package_end',package,r,origin_ns=started,end_ns=ended,used_ns=ended-started,
             cumulative_ns=used+ended-started,status=status)
            
if __name__=='__main__':
    main()
    if sys.argv[1:3]==['D','finish_w3.py']:
        # Final raw reading follows the measured package_end, as required.
        rows=[json.loads(v) for v in LOG.read_text('utf8').splitlines()]
        last=rows[-1];assert last['event']=='package_end' and last['status']=='success'
        import hashlib
        finish_read_ns=now()
        summary={p:sum(v['used_ns'] for v in rows if v['event']=='package_end' and v['pack']==p)/1e9 for p in T}
        result=dict(package_wall_s=summary,package_remaining_s={p:T[p]-s for p,s in summary.items()},
                    final_package_end_monotonic_ns=last['end_ns'],post_close_read_monotonic_ns=finish_read_ns,
                    last_run=last['run'],ledger_events=len(rows),ledger_sha256=hashlib.sha256(LOG.read_bytes()).hexdigest().upper(),
                    output_manifest_sha256=hashlib.sha256((O/'交付_SHA256.json').read_bytes()).hexdigest().upper(),
                    package_scope='累计各包不重叠的实际监督时段；重复只读显示与此封账回读分列，未估算。')
        dest=O/'交付4_外层最终封账.json'
        with dest.open('w',encoding='utf8',newline='\n') as f:
            json.dump(result,f,ensure_ascii=False,indent=2);f.write('\n');f.flush();os.fsync(f.fileno())
        print(json.dumps(result,ensure_ascii=False))
