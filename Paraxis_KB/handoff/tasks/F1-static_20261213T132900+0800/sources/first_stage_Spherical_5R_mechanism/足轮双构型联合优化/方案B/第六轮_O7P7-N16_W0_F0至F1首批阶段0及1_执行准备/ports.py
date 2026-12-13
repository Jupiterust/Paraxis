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
def save(name,value):
 h=digest(value)
 assert ask("save",name=name,data=value,sha=h)==h
def plan():
 return [(k,str(i)) for i in range(8) for k in ('lower_closed','planar_inverse','proxy_from_points')]+[('analytic_state','LR'),('n16_inverse','L'),('n16_inverse','R'),('n16_proxy','L'),('n16_proxy','R'),('assemble','LR'),('bound','LR')]
class Denied(Exception):pass
index=0
stack=[]
bodies=[]
def native(kind):
 def decorate(fn):
  @functools.wraps(fn)
  def gate(*args,**kw):
   global index
   tag=str(kw.pop('_slot'))
   if threading.get_ident()!=tid or threading.current_thread()!=threading.main_thread():raise Denied('thread')
   if kind.startswith('n16') and not dry:
    assert args[0]['side']==tag
    if kind=='n16_proxy':assert kw.get('n',1025)==1025
   if kind=='lower_closed' and not dry:assert digest(args[0])==target and int(tag)==args[1]
   h=digest([kind,tag,index,key] if dry else [kind,tag,index,key,args,kw])
   ticket=ask('reserve',kind=kind,tag=tag,ix=index,physical=key,slot=slot,outer=stack[-1] if stack else slot,h=h)
   if not ticket:raise Denied(kind)
   if ask('start',ticket=ticket,h=h)!=ticket:raise Denied('stale')
   index+=1
   stack.append(ticket)
   bodies.append([kind,tag])
   if dry:
    res={}
    if kind=='lower_closed':
     import legacy_terms as lt
     import geometry_ops as go
     go.planar_inverse(_slot=tag)
     lt.distance_components_from_points(_slot=tag)
   else:res=fn(*args,**kw)
   stack.pop()
   assert ask('return',ticket=ticket,h=digest(res))==ticket
   return res
  return gate
 return decorate
def startup(info):
 global key,dry,slot,tid
 key=info['key']; dry=info['dry'];slot=info['slot'];tid=threading.get_ident()
