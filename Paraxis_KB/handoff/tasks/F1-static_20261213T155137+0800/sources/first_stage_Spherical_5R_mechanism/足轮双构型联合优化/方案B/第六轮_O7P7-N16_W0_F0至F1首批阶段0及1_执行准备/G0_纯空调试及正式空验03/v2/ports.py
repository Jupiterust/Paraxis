import json,sys,os,hashlib,threading
def enc(x):return json.dumps(x,ensure_ascii=True,allow_nan=False,separators=(',',':')).encode()
def digest(x):return hashlib.sha256(enc(x)).hexdigest()
def ask(op,**data):
 sys.stdout.buffer.write(enc(dict(op=op,pid=os.getpid(),tid=threading.get_native_id(),**data))+b'\n')
 sys.stdout.buffer.flush()
 reply=sys.stdin.buffer.readline()
 if not reply:raise EOFError('disconnected')
 return json.loads(reply)
def plan():
 return [(k,str(i)) for i in range(8) for k in ('lower_closed','planar_inverse','proxy_from_points')]+[('analytic_state','LR'),('n16_inverse','L'),('n16_inverse','R'),('n16_proxy','L'),('n16_proxy','R'),('assemble','LR'),('bound','LR')]
def request(kind,tag,idx,key,slot,parent):
 return dict(kind=kind,tag=tag,ix=idx,key=key,slot=slot,parent=parent,h=digest([kind,tag,idx,key,slot,parent,[]]))
class Denied(Exception):pass
index=0
bodies=[]
stack=[]
def startup(cfg):
 global key,slot,tid
 assert cfg['dry'] and cfg['key'].startswith('EMPTY/')
 key=cfg['key'];slot=cfg['slot'];tid=threading.get_native_id()
def native(kind):
 def decorate(fn):
  def gate(*args,**kw):
   global index
   if args or set(kw)!={'_slot'} or tid!=threading.get_native_id():raise Denied('payload/thread')
   tag=str(kw['_slot'])
   data=request(kind,tag,index,key,slot,stack[-1] if stack else slot)
   ticket=ask('reserve',**data)
   if not ticket:raise Denied(kind)
   if ask('start',ticket=ticket,h=data['h'])!=ticket:raise Denied('start')
   stack.append(ticket);index+=1;bodies.append((kind,tag))
   if kind=='lower_closed':
    import geometry_ops,legacy_terms
    geometry_ops.planar_inverse(_slot=tag)
    legacy_terms.distance_components_from_points(_slot=tag)
   stack.pop()
   if ask('return',ticket=ticket,h=digest([ticket,kind,tag,{}]))!=ticket:raise Denied('return')
   return {}
  gate.__name__=fn.__name__
  return gate
 return decorate
