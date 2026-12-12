import os,sys,time,subprocess,json,datetime
from pathlib import Path
P=Path(__file__).resolve().parent;stage=sys.argv[1]; cap=float(sys.argv[2]); start,hz=map(int,(P/(stage+'.origin')).read_text('utf8').split())
def now():return time.perf_counter_ns()/1e9
def emit(kind,**attrs):
 with (P/'guard.jsonl').open('a',encoding='utf8') as f:
  f.write(json.dumps(dict(event=kind,pkg=stage,perf_ns=time.perf_counter_ns(),utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),**attrs))+'\n');f.flush();os.fsync(f.fileno())
def kill(pid):
 p=subprocess.run(['taskkill','/PID',str(pid),'/T','/F'],capture_output=True);emit('timed_process_tree_killed',pid=pid,code=p.returncode)
elapsed=lambda:now()-start/hz
emit('external_guard_start',cap=cap,elapsed_s=elapsed());(P/(stage+'.ready')).touch()
while elapsed()<cap:
 for req in sorted(P.glob(stage+'_*.request')):
  k=req.stem
  if (P/(k+'.done')).exists():continue
  req_data=json.loads(req.read_text('utf-8-sig'));limit=min(req_data['timeout'],cap-elapsed());cmd=[sys.executable,'-X','utf8',str(P/req_data['script']),*req_data.get('args',[])];emit('dispatch',job=k,limit=limit)
  with (P/(k+'.out')).open('wb') as op:
   worker=subprocess.Popen(cmd,stdout=op,stderr=subprocess.STDOUT,cwd=P);t=now()
   try: rc=worker.wait(timeout=max(.01,limit))
   except subprocess.TimeoutExpired:kill(worker.pid);worker.wait(timeout=6);rc=124
  emit('returned',job=k,rc=rc,wall_s=now()-t);(P/(k+'.done')).write_text(str(rc),'utf8')
 if (P/(stage+'.close')).exists():emit('closed',elapsed_s=elapsed());break
 time.sleep(.04)
else:emit('package_timeout',elapsed_s=elapsed());(P/(stage+'.timeout')).touch()
