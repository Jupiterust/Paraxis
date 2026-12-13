"""v3. Static review candidate. Single writer, no free-form job admission."""
import hashlib,json,os,time,math,threading,types,inspect,struct,sys
from pathlib import Path
from collections import Counter
clock=time.perf_counter_ns
GUARD=7_000_000_000
def demand(b,msg):
 if not b:raise ValueError(msg)
def enc(x):return json.dumps(x,ensure_ascii=True,sort_keys=True,allow_nan=False,separators=(',',':')).encode()
def sha(b):return hashlib.sha256(b).hexdigest()
def freeze(x):
 t=type(x)
 if x is None or t in (str,bool,int):return x
 if t is float:
  demand(math.isfinite(x),'nonfinite')
  return ['float64',struct.pack('>d',x).hex()]
 if t in (list,tuple):return [t.__name__,[freeze(y) for y in x]]
 if t is types.SimpleNamespace:return ['namespace',freeze(vars(x))]
 if t is dict:
  demand(all(type(k)==str for k in x),'key type')
  return ['dict',[[k,freeze(x[k])] for k in sorted(x)]]
 np=sys.modules.get('numpy')
 if np and (t is np.ndarray or isinstance(x,np.generic)):
  a=np.asarray(x)
  demand(a.dtype.kind in 'biuf' and not a.dtype.hasobject and bool(np.isfinite(a).all()),'unsupported array')
  return ['array' if t is np.ndarray else 'scalar',a.dtype.str,list(a.shape),a.tobytes(order='C').hex()]
 raise TypeError(t.__name__)
def digest(x):return sha(enc(freeze(x)))
def plan():
 p=[]
 def add(k,tag,parent):
  i=len(p);tag=str(tag)
  p.append(dict(i=i,kind=k,tag=tag,side=tag if tag in ('L','R') else 'LR',
     turn=int(tag)//2+1 if tag.isdigit() else None,parent_index=parent,
     parent_type=p[parent]['kind'] if parent>=0 else 'ROOT'))
 for j in range(8):
  i=len(p);add('lower_closed',j,-1);add('planar_inverse',j,i);add('proxy_from_points',j,i)
 for k in ['analytic_state','n16_inverse','n16_proxy','assemble','bound']:
  for tag in (('L','R') if k.startswith('n16') else ('LR',)):add(k,tag,-1)
 return p
def store(path,data):
 with path.open('xb') as f:
  demand(f.write(data)==len(data),'short write');f.flush();os.fsync(f.fileno())
 demand(path.read_bytes()==data,'readback')
class Journal:
 def __init__(self,folder,identity,deadline,previous='0'*64):
  self.dir=folder;self.identity=identity;self.deadline=deadline;self.head=previous
  self.seq=0;self.lock=threading.Lock();self.bad=False
  self.path=folder/'journal.jsonl'
  store(self.path,b'')
 def emit(self,event,**kw):
  with self.lock:
   demand(not self.bad,'journal poisoned')
   try:
    row=dict(kind='control',parent=self.identity['slot'],op_id='ctl-'+str(self.seq+1),side='-',turn=None,
             input_sha=self.identity['input_sha'],output_sha=None,before=None,after=None,code=event)
    row.update(kw);row.update(self.identity | {'input_sha':row['input_sha']})
    row.update(deadline=self.deadline,event=event,seq=self.seq+1,previous=self.head,ns=clock())
    b=enc(row)+b'\n'
    with self.path.open('ab+') as f:
     at=f.tell();demand(f.write(b)==len(b),'append');f.flush();os.fsync(f.fileno())
     f.seek(at);demand(f.read()==b,'journal readback')
    self.seq+=1;self.head=sha(b)
    return clock()
   except BaseException:
    self.bad=True;raise
class Kernel:
 def __init__(self,j,identity,abort,guard,rootquota):
  self.j=j;self.ident=identity;self.abort=abort;self.guard=guard
  self.p=plan();self.stack=[];self.nodes={};self.used=Counter();self.limits=Counter(x['kind'] for x in self.p)
  self.pos=0;self.pending=None;self.closing=None;self.dead=False;self.rootquota=rootquota
  self.stage='UNUSED';self.faults=[];self.raw=set();self.owner=threading.get_ident()
 def check(self):
  demand(threading.get_ident()==self.owner and not self.dead and not self.j.bad,'stopped/foreign')
  demand(clock()+self.guard<self.j.deadline,'deadline')
 def fail(self,why):
  self.dead=True;self.stage='SEALED_FAILED'
  self.faults.append(('protocol',repr(why)))
  try:self.abort('protocol')
  except BaseException as ex:self.faults.append(('cleanup',repr(ex)))
  for i,n in list(self.nodes.items())[::-1]:
   if n['state']=='SEALED':continue
   s=n['state']
   n['state']={'RESERVING':'RESERVATION_FAILED','RESERVED':'START_FAILED',
     'STARTED':'INTERRUPTED','RETURNING':'RETURN_FAILED','RETURNED_DURABLE':'ACK_LOST',
     'ACKNOWLEDGED':'SEALED_FAILED'}[s]
   try:self.j.emit(n['state'],**n['bind'],faults=list(self.faults))
   except BaseException as ex:self.faults.append(('log',repr(ex)))
  try:self.j.emit('SEALED_FAILED',states={i:n['state'] for i,n in self.nodes.items()},faults=list(self.faults))
  except BaseException as ex:self.faults.append(('log',repr(ex)))
 def top(self):return self.stack[-1] if self.stack else -1
 def binding(self,i,h):
  demand(type(i)==int and 0<=i<len(self.p) and type(h)==str and len(h)==64 and bytes.fromhex(h).hex()==h,'index/hash')
  item=self.p[i];pa=item['parent_index']
  return dict(item,**self.ident,op_id=self.ident['slot']+'.'+str(i),
   parent=self.nodes[pa]['bind']['op_id'] if pa>=0 else self.ident['slot'],input_sha=h)
 def sequence(self,i):
  demand(i==self.pos and self.closing is None,'cursor/ack')
  p=self.p[i];pa=p['parent_index']
  demand(self.top()==pa,'wrong parent')
  if pa>=0:
   ancestor=self.nodes[pa]
   demand(ancestor['state']=='STARTED' and ancestor['bind']['tag']==p['tag']
     and ancestor['bind']['kind']==p['parent_type'],'ancestor')
  for k in range(i):
   demand(self.nodes[k]['state']==('STARTED' if k in self.stack else 'SEALED'),'sibling order')
 def transition(self,op,b,ticket=None,data=None):
  try:
   self.check()
   demand(self.stage=='STARTED' and self.rootquota==0,'root inactive')
   i=b['i'];expected=self.binding(i,b['input_sha'])
   demand(enc(expected)==enc(b),'identity')
   if op=='reserve':
    demand(self.pending is None and i not in self.nodes and data is None and ticket is None,'occupied')
    self.sequence(i);k=b['kind'];before=self.limits[k]-self.used[k];demand(before>0,'quota')
    self.used[k]+=1;self.pending=i
    n=self.nodes[i]=dict(bind=b.copy(),state='RESERVING',ticket=None)
    token=sha(enc([b,os.urandom(32).hex()]))
    n['ticket']=token
    self.j.emit('RESERVED',**b,before=before,after=before-1,ticket_hash=sha(token.encode()))
    n['state']='RESERVED';self.check()
    return token
   n=self.nodes[i];demand(n['ticket']==ticket and enc(n['bind'])==enc(b),'stale or changed')
   if op=='start':
    demand(n['state']=='RESERVED' and self.pending==i,'not sole pending')
    self.sequence(i);self.check()
    self.j.emit('STARTED',**b);self.check()
    n['state']='STARTED';self.stack.append(i);self.pos+=1;self.pending=None
    return ticket
   demand(self.top()==i and self.pending is None,'wrong stack')
   if op=='return':
    demand(n['state']=='STARTED' and self.closing is None,'return order')
    demand(all(k in self.nodes and self.nodes[k]['state']=='SEALED' for k,p in enumerate(self.p) if p['parent_index']==i),'missing child')
    self.closing=i;n['state']='RETURNING'
    payload=enc(data);o=sha(payload)
    store(self.j.dir/('return_%02d.json'%i),payload)
    self.j.emit('RETURNED_DURABLE',**b,output_sha=o)
    n.update(state='RETURNED_DURABLE',out=o);self.check()
    return o
   demand(op=='ack' and n['state']=='RETURNED_DURABLE' and self.closing==i and data==n['out'],'ack digest')
   self.j.emit('ACKNOWLEDGED',**b,output_sha=data);n['state']='ACKNOWLEDGED'
   self.check();self.j.emit('SEALED',**b,output_sha=data)
   self.check();self.j.emit('after_child_flush',**b,output_sha=data)
   n['state']='SEALED';n['ticket']=None;self.stack.pop();self.closing=None;self.check()
   return 'sealed'
  except BaseException as ex:
   self.fail(ex);raise
 def begin(self):
  self.check();demand(self.stage=='UNUSED' and self.rootquota==1,'root quota')
  self.rootquota=0;self.stage='RESERVED'
  self.j.emit('root_reserved',before=1,after=0);self.check()
  self.j.emit('root_started');self.check();self.stage='STARTED'
 def save(self,name,data):
  self.check()
  demand(self.stage=='STARTED' and name.isidentifier() and name not in self.raw,'raw')
  b=enc(data);store(self.j.dir/('raw_'+name+'.json'),b);self.raw.add(name)
  self.j.emit('raw_durable',name=name,output_sha=sha(b));self.check()
  return sha(b)
 def complete(self):
  self.check()
  demand(self.pos==len(self.nodes)==31 and self.used==self.limits and not self.stack and self.pending is None and self.closing is None,'incomplete')
  demand('original' in self.raw and all(n['state']=='SEALED' for n in self.nodes.values()),'raw or open')
  self.stage='CALLS_SEALED';self.j.emit(self.stage,used=dict(self.used))
