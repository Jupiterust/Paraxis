"""Identical checked call front for both payload sources. No undecorated function exported."""
import sys,os,threading,inspect
from protocol import demand,plan,digest,enc,freeze,sha,clock
session=None
target=None
from protocol import request,response
import json
def ask(op,**kw):
 try:
  session.check()
  session.seq+=1
  req=dict(op=op,pid=os.getpid(),tid=threading.get_native_id(),seq=session.seq,
           previous=session.previous,received_ns=session.received,checked=clock(),**kw)
  request(req);data=enc(req)
  session.check();sys.stdout.buffer.write(data+b'\n');sys.stdout.buffer.flush()
  raw=sys.stdin.buffer.readline(4097);session.received=clock()
  session.check()
  ans=json.loads(raw)
  demand(set(ans)=={'value','seq','due','op','request_sha'} and ans['due']==session.due and
         ans['op']==op and ans['seq']==session.seq and ans['request_sha']==sha(data),'wrong response')
  response(op,ans['value']);session.previous=sha(raw)
  session.check();return ans['value']
 except BaseException as exc:
  poison(exc);raise
def poison(exc):
 if session is not None:
  session.poison=True
  # One-way notification only. No permission request and no retransmission.
  if not session.reported.is_set():
   session.reported.set()
   try:os.write(1,enc(dict(op='STOP',reason=type(exc).__name__,ns=clock()))+b'\n')
   except BaseException:pass
def save(name,value):
 try:
  h=ask('raw',name=name,data=value);demand(h==sha(enc(value)),'raw mismatch');return h
 except BaseException as exc:poison(exc);raise
class Session:
 def __init__(self,config,body):
  self.identity=config['binding'];self.due=config['due'];self.i=0
  self.stack=[];self.pending=None;self.poison=False;self.handoff=None
  self.reported=threading.Event();self.seq=0;self.previous=config['cfg_hash'];self.received=config['cfg_received'];self.child=config['child'];self.consumed=None;self.outputs={}
  self.owner=(os.getpid(),threading.get_native_id())
  self.p=plan();self.body=body
 def check(self):
  demand(not self.poison and self.owner==(os.getpid(),threading.get_native_id()),'owner')
  demand(clock()<self.due,'worker due')
 def invoke(self,kind,entry,sig,protected,args,kw):
  try:
   demand(sys._getframe(1).f_code is registry[entry].__code__,'use public gate')
   return self._invoke(kind,entry,sig,protected,args,kw)
  except BaseException as exc:poison(exc);raise
 def _invoke(self,kind,entry,sig,protected,args,kw):
  self.check()
  demand(sys._getframe(1).f_code is Session.invoke.__code__,'private')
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
  self.handoff=(i,kind,entry,ticket,b,fingerprint)
  self.check()
  value=self.body(protected,args,kw,self.handoff,tag)
  demand(self.handoff is None and self.stack[-1]==i,'inner guard')
  data=freeze(value);out=sha(enc(data))
  demand(ask('return',binding=b,ticket=ticket,data=data)==out,'return lost')
  demand(ask('ack',binding=b,ticket=ticket,data=out)=='sealed','seal lost')
  self.outputs[i]=out
  demand(ask('received',binding=b,ticket=ticket),'seal receipt')
  self.stack.pop();self.check()
  return value
def consume(kind,entry,marker):
 try:
  session.check()
  demand(marker is not None and marker is session.handoff and
         marker[:3]==(session.stack[-1],kind,entry),'unlicensed body')
  session.handoff=None;session.consumed=(marker[0],clock())
  b=marker[4]
  demand(marker[5]()==b['input_sha'],'input changed')
  session.check()
 except BaseException as exc:poison(exc);raise
def body_entered(marker):
 try:
  session.check()
  demand(session.handoff is None and marker[0]==session.stack[-1],'entry')
  demand(ask('entered',binding=marker[4],ticket=marker[3]),'entry proof')
  demand(marker[5]()==marker[4]['input_sha'],'mutated')
  session.check()
 except BaseException as exc:poison(exc);raise
registry={}
def native(kind):
 def decorate(fn):
  raw=inspect.signature(fn)
  demand('_v3_permit' in raw.parameters,'missing internal guard')
  sig=raw.replace(parameters=[x for x in raw.parameters.values() if x.name!='_v3_permit'])
  entry=fn.__module__+'.'+fn.__name__
  owner=session
  demand(owner is not None and entry not in registry,'unregistered body')
  def gate(*a,**k):
   try:
    demand(session is owner and registry[entry] is gate and session.bound,'stale gate')
    caller=sys._getframe(1)
    demand(caller.f_code in session.callsites[entry] and caller.f_globals is sys.modules['payload'].__dict__,'unregistered caller')
    return session.invoke(kind,entry,sig,fn,a,k)
   except BaseException as exc:poison(exc);raise
  gate.__name__=fn.__name__
  registry[entry]=gate
  return gate
 return decorate
def dispatch(protected,args,kw,marker,tag):
 try:
  session.check()
  demand(sys._getframe(1).f_code is Session._invoke.__code__,'dispatcher')
  demand(marker is session.handoff and marker[4]['tag']==tag,'dispatch')
  return protected(*args,**kw,_v3_permit=marker)
 except BaseException as exc:poison(exc);raise
