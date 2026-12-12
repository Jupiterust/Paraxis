import sys,os,json,time,hashlib,datetime,subprocess,math
from pathlib import Path
ROOT=Path(__file__).resolve().parent; BASE=ROOT.parent
L=ROOT/'执行持久流水.jsonl'
def lines():return [json.loads(x) for x in L.read_text('utf8').splitlines() if x]
def emit(pkg,kind,**kw):
 with L.open('a',encoding='utf8') as f:
  f.write(json.dumps(dict(t_ns=time.perf_counter_ns(),utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),pkg=pkg,event=kind,**kw),ensure_ascii=False)+'\n'); f.flush();os.fsync(f.fileno())
def reserve(pkg,key,count=0,kind='source',cap=0):
 es=lines();ss=[e for e in es if e['pkg']==pkg and e['event']=='package_start']; assert len(ss)==1 and (time.perf_counter_ns()-ss[0]['origin_ns'])/1e9 <ss[0]['cap_s'];assert not (ROOT/(pkg+'.stop')).exists() and not (ROOT/(pkg+'.timeout')).exists()
 total=count+sum(e.get('count',0) for e in es if e['pkg']==pkg and e.get('kind')==kind and e['event']=='reserve')
 assert count>=0 and total<=cap,(kind,total,cap);emit(pkg,'reserve',key=key,count=count,kind=kind,total=total,cap=cap)
def read(p,pkg):
 reserve(pkg,str(p));raw=p.read_bytes();emit(pkg,'read',path=str(p),size=len(raw),sha256=hashlib.sha256(raw).hexdigest().upper());return raw
def doc(p,pkg):return json.loads(read(p,pkg).decode('utf-8-sig'))
def write(p,obj):p.write_text(json.dumps(obj,ensure_ascii=False,indent=1,allow_nan=False),encoding='utf8')
def find(pattern):return next(BASE.glob(pattern))
