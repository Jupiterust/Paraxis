import json,time,sys,os,subprocess,datetime
from pathlib import Path
r=Path(__file__).resolve().parent
def now():return time.perf_counter_ns()
def emit(**x):
 with (r/'执行持久流水.jsonl').open('a',encoding='utf8') as f:
  f.write(json.dumps(dict(t_ns=now(),utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),**x),ensure_ascii=False)+'\n');f.flush();os.fsync(f.fileno())
pkg,cap=sys.argv[1],int(sys.argv[2]);start=now()
emit(pkg=pkg,event='package_start',cap_s=cap,origin_ns=start,kernel=0,poses=0,physical=0)
while not (r/(pkg+'.stop')).exists():
 if now()-start>=cap*10**9:
  emit(pkg=pkg,event='external_timeout');(r/(pkg+'.timeout')).touch();sys.exit(1)
 time.sleep(.1)
emit(pkg=pkg,event='package_end',elapsed_s=(now()-start)/1e9)
