import json,sys,os,hashlib,threading,functools
def encode(x):
 def val(v):
  if hasattr(v,'tolist'):return v.tolist()
  if hasattr(v,'__dict__'):return vars(v)
  raise ValueError(type(v))
 return json.dumps(x,ensure_ascii=True,allow_nan=False,default=val,separators=(',',':'))
def digest(x):return hashlib.sha256(encode(x).encode()).hexdigest()
def ask(op,**kw):
 print(encode(dict(op=op,**kw)),flush=True)
 return json.loads(sys.stdin.readline())

import inspect,time,base64
def save(name,value):
 blobs=[]
 def visit(x,path):
  if hasattr(x,'dtype') and hasattr(x,'tobytes') and not x.dtype.hasobject:
   raw=x.tobytes(order='C')
   blobs.append(dict(path=path,dtype=x.dtype.str,shape=list(x.shape),order='C',sha=hashlib.sha256(raw).hexdigest(),binary=base64.b64encode(raw).decode()))
  elif isinstance(x,dict):
   for k,y in x.items():visit(y,path+[str(k)])
  elif isinstance(x,(list,tuple)):
   for i,y in enumerate(x):visit(y,path+[i])
 if not dry:visit(value,[])
 h=digest(value)
 assert ask('save',name=name,data=value,sha=h,blobs=blobs)==h
def plan():
 return [(k,str(i)) for i in range(8) for k in ('lower_closed','planar_inverse','proxy_from_points')]+[('analytic_state','LR'),('n16_inverse','L'),('n16_inverse','R'),('n16_proxy','L'),('n16_proxy','R'),('assemble','LR'),('bound','LR')]
class Denied(Exception):pass
index=0
stack=[]
bodies=[]

pending=None
class MockReturn(Exception):pass
def enter(params):
 global pending
 if not pending:raise Denied('missing ticket')
 fn,kind,tag,ix,h,ticket=pending
 if (sys._getframe(1).f_code is not fn.__code__ or threading.get_ident()!=tid or os.getpid()!=pid
  or ticket!=stack[-1] or time.perf_counter_ns()>=due or digest([kind,tag,ix,key,{n:params[n] for n in inspect.signature(fn).parameters}])!=h):raise Denied('identity')
 pending=None
 assert ask('entered',ticket=ticket,h=h)==ticket
 bodies.append([kind,tag])
 if dry:raise MockReturn
def native(kind):
 def decorate(fn):
  sig=inspect.signature(fn)
  @functools.wraps(fn)
  def gate(*args,**kw):
   global index,pending
   tag=str(kw.pop('_slot'))
   if pending or threading.get_ident()!=tid or threading.current_thread()!=threading.main_thread():raise Denied('thread')
   if dry:
    args=();kw={x:None for x in sig.parameters}
   elif kind.startswith('n16'):
    assert args[0]['side']==tag
    if kind=='n16_proxy':assert kw.get('n',1025)==1025
   elif kind=='lower_closed':assert digest(args[0])==target and int(tag)==args[1]
   bindings=sig.bind(*args,**kw);bindings.apply_defaults()
   h=digest([kind,tag,index,key,bindings.arguments])
   ticket=ask('reserve',kind=kind,tag=tag,ix=index,physical=key,slot=slot,outer=stack[-1] if stack else slot,h=h)
   if not ticket:raise Denied(kind)
   if ask('start',ticket=ticket,h=h)!=ticket:raise Denied('stale')
   pending=(fn,kind,tag,index,h,ticket)
   index+=1
   stack.append(ticket)
   try:
    res=fn(*args,**kw)
   except MockReturn:
    assert dry and pending is None
    res={}
    if kind=='lower_closed':
     import legacy_terms as lt
     import geometry_ops as go
     go.planar_inverse(_slot=tag)
     lt.distance_components_from_points(_slot=tag)
   assert pending is None and stack.pop()==ticket
   assert ask('return',ticket=ticket,h=digest(res),data=res)==ticket
   return res
  return gate
 return decorate
def startup(info):
 global key,dry,slot,tid,pid,due
 key=info['key']; dry=info['dry'];slot=info['slot'];tid=threading.get_ident();pid=os.getpid();due=info['due']
