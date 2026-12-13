"""v3.1. Static review candidate. Single writer, no free-form job admission."""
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
# Closed request vocabulary. No application object crosses this boundary.
FIELDS={'loaded':'files','child':'child argv parent','raw':'name data','end':'count',
 'reserve':'binding','start':'binding ticket','entered':'binding ticket',
 'return':'binding ticket data','ack':'binding ticket data','received':'binding ticket'}
def request(msg):
 op=msg['op']
 demand(set(msg)==set(FIELDS[op].split())|{'op','pid','tid','seq','previous','checked','received_ns'},'request shape')
 demand(all(type(msg[k]) is int for k in ('pid','tid','seq','checked','received_ns')),'request type')
 return op
def response(op,v):
 if op in ('raw','reserve','start','return'):
  demand(type(v) is str and len(v)==64 and bytes.fromhex(v).hex()==v,'digest reply')
 elif op=='ack':demand(v=='sealed','seal reply')
 else:demand(op in ('loaded','child','entered','received','end') and v is True,'reply type')
def capsule(key,hashes):
 return dict(schema='EMPTY31',key=key,adjudicated=False,sides=['L','R'],sources=hashes,
             rounds=4,fixture='bilateral',plate=['empty-L','empty-R'])
def fixture_input(row):
 kind=row['kind'];tag=row['tag']
 if kind=='lower_closed':
  i=int(tag);fn='geometry_ops.lower_closed';args=dict(target=['empty',i//2],idx=i,orig=[],R=[],par={},psi=[])
 elif kind=='planar_inverse':fn='geometry_ops.planar_inverse';args=dict(rel=[],normals=[],par={})
 elif kind=='proxy_from_points':fn='legacy_terms.distance_components_from_points';args=dict(design={},world=[],hip=[])
 elif kind=='analytic_state':fn='geometry_ops.analytic_state';args=dict(v={},R=[],orig=[],par={})
 elif kind=='n16_inverse':fn='legacy_terms.inverse';args=dict(g=dict(side=tag),q=[],load=None)
 elif kind=='n16_proxy':fn='legacy_terms.geometry';args=dict(g=dict(side=tag),f={},k={},peer={},n=1025)
 elif kind=='assemble':fn='proof.assemble';args=dict(z={},raw={})
 elif kind=='bound':fn='proof.bound';args=dict(z={},raw={},report={})
 else:raise PermissionError(kind)
 return digest((fn,kind,tag,args))
class Kernel:
 def __init__(self,j,identity,abort,guard,rootquota):
  self.j=j;self.ident=identity;self.abort=abort;self.guard=guard
  self.p=plan();self.stack=[];self.nodes={};self.used=Counter();self.limits=Counter(x['kind'] for x in self.p)
  self.pos=0;self.pending=None;self.closing=None;self.dead=False;self.rootquota=rootquota
  self.stage='UNUSED';self.faults=[];self.raw={};self.owner=threading.get_ident()
 def check(self):
  demand(threading.get_ident()==self.owner and not self.dead and not self.j.bad,'stopped/foreign')
  demand(clock()<self.j.deadline-self.guard,'deadline')
 def fail(self,why):
  if self.dead:return
  self.dead=True;self.stage='SEALED_FAILED'
  self.faults.append(('protocol',repr(why)))
  try:self.abort('protocol')
  except BaseException as ex:self.faults.append(('cleanup',repr(ex)))
  # Never infer a negative from stale memory. Disk chain is authoritative.
  try:self.j.emit('HALT',faults=list(self.faults),last_verified=self.j.head,
                  unconfirmed='UNKNOWN',all_remaining='FROZEN')
  except BaseException as ex:self.faults.append(('log',repr(ex)))
 def commit(self,n,event,**kw):
  demand(not (set(n['bind']) & set(kw)) and 'event' not in n['bind'] and 'event' not in kw,'reserved journal fields')
  n['intent']=event
  self.j.emit(event,**n['bind'],**kw)
  n['state']=event;n.pop('intent')
  self.check()
 def top(self):return self.stack[-1] if self.stack else -1
 def binding(self,i,h):
  demand(type(i)==int and 0<=i<len(self.p) and type(h)==str and len(h)==64 and bytes.fromhex(h).hex()==h,'index/hash')
  item=self.p[i]
  demand(self.ident['mode']=='EMPTY' and h==fixture_input(item),'not public test data')
  pa=item['parent_index']
  return dict(item,**self.ident,op_id=self.ident['slot']+'.'+str(i),
   parent=self.nodes[pa]['bind']['op_id'] if pa>=0 else self.ident['slot'],input_sha=h)
 def sequence(self,i):
  demand(i==self.pos and self.closing is None,'cursor/ack')
  p=self.p[i];pa=p['parent_index']
  demand(self.top()==pa,'wrong parent')
  if pa>=0:
   ancestor=self.nodes[pa]
   demand(ancestor['state']=='ENTERED' and ancestor['bind']['tag']==p['tag']
     and ancestor['bind']['kind']==p['parent_type'],'ancestor')
  for k in range(i):
   demand(self.nodes[k]['state']==('ENTERED' if k in self.stack else 'DELIVERED'),'sibling order')
  demand(len(self.raw)==max(0,i-28),'raw order')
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
    self.commit(n,'RESERVED',before=before,after=before-1,ticket_hash=sha(token.encode()))
    return token
   n=self.nodes[i];demand(type(ticket)==str and n['ticket']==ticket and enc(n['bind'])==enc(b),'stale or changed')
   if op in ('start','entered'):
    demand(self.pending==i,'not sole pending')
    self.sequence(i);self.check()
    if op=='start':
     demand(n['state']=='RESERVED','replay')
     self.commit(n,'START_DECIDED')
     return ticket
    demand(n['state']=='START_DECIDED','no start')
    self.commit(n,'ENTERED');self.stack.append(i);self.pos+=1;self.pending=None
    return True
   demand(self.top()==i and self.pending is None,'wrong stack')
   if op=='return':
    demand(n['state']=='ENTERED' and self.closing is None,'return order')
    demand(all(k in self.nodes and self.nodes[k]['state']=='DELIVERED' for k,p in enumerate(self.p) if p['parent_index']==i),'missing child')
    self.closing=i
    payload=enc(data);o=sha(payload)
    demand(payload==enc(freeze(dict(empty=True,kind=b['kind'],tag=b['tag']))),'empty return')
    store(self.j.dir/('return_%02d.json'%i),payload)
    n['out']=o;self.commit(n,'RETURNED_DURABLE',output_sha=o)
    return o
   demand(self.closing==i,'not closing')
   if op=='ack':
    demand(n['state']=='RETURNED_DURABLE' and data==n['out'],'ack digest')
    self.commit(n,'ACKNOWLEDGED',output_sha=data)
    self.commit(n,'SEALED',output_sha=data)
    return 'sealed'
   demand(op=='received' and n['state']=='SEALED','missing seal receipt')
   self.commit(n,'DELIVERED',output_sha=n['out'])
   n['ticket']=None;self.stack.pop();self.closing=None;self.check()
   return True
  except BaseException as ex:
   self.fail(ex);raise
 def begin(self):
  self.check();demand(self.stage=='UNUSED' and self.rootquota==1,'root quota')
  self.rootquota=0;self.stage='RESERVED'
  self.j.emit('root_reserved',before=1,after=0);self.check()
  self.j.emit('root_started');self.check();self.stage='STARTED'
 def save(self,name,data):
  self.check()
  r=len(self.raw)
  demand(self.stage=='STARTED' and r<4 and name==('original','derivatives','bounds','verdict')[r],'name/order')
  demand(not self.stack and self.pending is None and self.closing is None and self.pos==min(31,29+r),'raw phase')
  demand(all(self.nodes[i]['state']=='DELIVERED' for i in range(self.pos)),'open return')
  if r==0:
   hashes=[]
   for i in range(29):
    h=sha((self.j.dir/('return_%02d.json'%i)).read_bytes())
    demand(h==self.nodes[i]['out'],'raw digest');hashes.append(h)
   expected=capsule(self.ident['key'],hashes)
  elif r<3:expected=dict(result=self.nodes[28+r]['out'],original=self.raw['original'],adjudicated=False)
  else:expected=dict(empty_only=True,bounds=self.raw['bounds'],adjudicated=True)
  b=enc(data);demand(b==enc(expected),'raw content')
  store(self.j.dir/('raw_'+name+'.json'),b)
  self.j.emit('raw_durable',name=name,output_sha=sha(b));self.raw[name]=sha(b);self.check()
  return sha(b)
 def complete(self):
  self.check()
  demand(self.pos==len(self.nodes)==31 and self.used==self.limits and not self.stack and self.pending is None and self.closing is None,'incomplete')
  demand(len(self.raw)==4 and all(n['state']=='DELIVERED' for n in self.nodes.values()),'raw or open')
  self.stage='CALLS_SEALED';self.j.emit(self.stage,used=dict(self.used))
