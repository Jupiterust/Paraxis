"""Identical checked call front for both payload sources. No undecorated function exported."""
import sys,os,threading,inspect
from protocol import demand,plan,digest,enc,freeze,sha,clock
session=None
target=None
def ask(op,**kw):
 data=enc(dict(op=op,pid=os.getpid(),tid=threading.get_native_id(),**kw))
 sys.stdout.buffer.write(data+b'\n');sys.stdout.buffer.flush()
 ans=sys.stdin.buffer.readline()
 demand(ans,'ack lost')
 import json
 return json.loads(ans)
def save(name,value):
 data=freeze(value);demand(ask('raw',name=name,data=data)==sha(enc(data)),'raw mismatch')
class Session:
 def __init__(self,config,body):
  self.identity=config['binding'];self.due=config['due'];self.i=0
  self.stack=[];self.pending=None;self.poison=False;self.handoff=None
  self.owner=(os.getpid(),threading.get_native_id())
  self.p=plan();self.body=body
 def check(self):
  demand(not self.poison and self.owner==(os.getpid(),threading.get_native_id()),'owner')
  demand(clock()<self.due,'worker due')
 def invoke(self,kind,entry,sig,protected,args,kw):
  self.check()
  demand(self.pending is None and self.i<len(self.p),'pending or exhausted')
  i=self.i;row=self.p[i];tag=str(kw.pop('_slot'))
  demand(kind==row['kind'] and tag==row['tag'],'declared role')
  demand((self.stack[-1] if self.stack else -1)==row['parent_index'],'parent index')
  bound=sig.bind(*args,**kw);bound.apply_defaults()
  vals=list(bound.arguments.values())
  if kind=='lower_closed':
   demand(digest(vals[0])==target and vals[1]==int(tag),'target/iteration')
  if kind in ('n16_inverse','n16_proxy'):
   demand(vals[0]['side']==tag,'side')
   if kind=='n16_proxy':demand(bound.arguments['n']==1025,'resolution')
  if kind in ('planar_inverse','proxy_from_points'):
   demand(self.p[self.stack[-1]]['tag']==tag,'nested round')
  def fingerprint():
   actual=sig.bind(*args,**kw);actual.apply_defaults()
   return digest((entry,kind,tag,dict(actual.arguments)))
  slot=self.identity['slot']
  b=dict(row,**self.identity,op_id=slot+'.'+str(i),parent=slot+'.'+str(self.stack[-1]) if self.stack else slot,input_sha=fingerprint())
  self.pending=i
  ticket=ask('reserve',binding=b)
  demand(type(ticket)==str and len(ticket)==64,'no permit')
  self.check();demand(fingerprint()==b['input_sha'],'changed before start')
  demand(ask('start',binding=b,ticket=ticket)==ticket,'start lost')
  self.check();demand(fingerprint()==b['input_sha'],'changed after start')
  self.pending=None;self.stack.append(i);self.i+=1
  self.handoff=(i,kind,entry,ticket)
  value=self.body(protected,args,kw,self.handoff,tag)
  demand(self.handoff is None and self.stack[-1]==i,'inner guard')
  data=freeze(value);out=sha(enc(data))
  demand(ask('return',binding=b,ticket=ticket,data=data)==out,'return lost')
  demand(ask('ack',binding=b,ticket=ticket,data=out)=='sealed','seal lost')
  self.stack.pop();self.check()
  return value
def consume(kind,entry,marker):
 session.check()
 demand(marker and marker==session.handoff and marker[:3]==(session.stack[-1],kind,entry),'unlicensed body')
 session.handoff=None
def native(kind):
 def decorate(fn):
  raw=inspect.signature(fn)
  demand('_v3_permit' in raw.parameters,'missing internal guard')
  sig=raw.replace(parameters=[x for x in raw.parameters.values() if x.name!='_v3_permit'])
  entry=fn.__module__+'.'+fn.__name__
  def gate(*a,**k):
   try:return session.invoke(kind,entry,sig,fn,a,k)
   except BaseException:
    if session is not None:session.poison=True
    raise
  gate.__name__=fn.__name__
  return gate
 return decorate
def dispatch(protected,args,kw,marker,tag):
 return protected(*args,**kw,_v3_permit=marker)
