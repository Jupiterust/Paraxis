import os,sys,time,hashlib,json,datetime,subprocess,csv,io,re
from pathlib import Path
P=Path(__file__).resolve().parent; BASE=P.parent.parent; L=P/'流水.jsonl'
def events():return [json.loads(x) for x in L.read_text('utf8').splitlines()] if L.exists() else []
def emit(stage,what,**kw):
 with L.open('a',encoding='utf8') as f:
  f.write(json.dumps(dict(stage=stage,event=what,mono_ns=time.perf_counter_ns(),utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),**kw),ensure_ascii=False)+'\n');f.flush();os.fsync(f.fileno())
def reserve(stage,label,typ='io',n=0,cap=0):
 es=events();assert (P/(stage+'.ready')).is_file() and not (P/(stage+'.close')).exists() and not (P/(stage+'.timeout')).exists()
 spent=sum(x.get('qty',0) for x in es if x['stage']==stage and x['event']=='reserve' and x['category']==typ)
 if n<0 or spent+n>cap:
  emit(stage,'blocked',label=label,category=typ,qty=n,spent=spent,cap=cap);raise PermissionError(typ)
 emit(stage,'reserve',label=label,category=typ,qty=n,spent_after=spent+n,cap=cap)
def src(stage,p):
 reserve(stage,str(p));raw=p.read_bytes();emit(stage,'source',path=str(p),bytes=len(raw),sha=hashlib.sha256(raw).hexdigest().upper());return raw
def j(stage,p):return json.loads(src(stage,p).decode('utf-8-sig'))
def txt(stage,p):return src(stage,p).decode('utf-8-sig')
def save(stage,path,obj):
 reserve(stage,'output '+str(path));b=json.dumps(obj,ensure_ascii=False,indent=1,allow_nan=False).encode();path.write_bytes(b);assert src(stage,path)==b
def one(stage,folder,pattern):
 reserve(stage,'path '+str(folder)+' '+pattern);h=list(folder.glob(pattern));assert len(h)==1,h;return h[0]
