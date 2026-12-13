"""G2 main candidate. Budget covers interval boxes, no nonlinear solver."""
import sys,time,os,hashlib,json,math,traceback
from pathlib import Path
t0=time.perf_counter_ns()
here=Path(__file__).resolve().parent
root=here.parent
a=root/'F0F1_resume04/run';b=root/'F0F1_resume05/run'
sys.path[:0]=[str(here),str(b.parent/'lib'),str(Path(sys.executable).parent/'Lib/site-packages')]
def j(path):return json.loads(path.read_bytes())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest().upper()
def enc(x):return json.dumps(x,ensure_ascii=True,separators=(',',':'),allow_nan=False).encode()
def put(name,o):
 f=run/name
 with f.open('xb') as w:
  w.write(enc(o));w.flush();os.fsync(w.fileno())
 assert j(f)==o
 return sha(f)
assert __debug__ and sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode
assert sha(here/'lock.json')==sys.argv[1]
cfg=j(here/'lock.json');scope=j(here/'scope.json')
run=here/'result';run.mkdir()
hist=run/'events.jsonl';head='0'*64;seq=0
def log(event,**fields):
 global seq,head
 seq+=1
 record=enc(dict(seq=seq,prev=head,ns=time.perf_counter_ns(),event=event,**fields))+b'\n'
 with hist.open('ab') as h:
  h.write(record);h.flush();os.fsync(h.fileno())
 head=hashlib.sha256(record).hexdigest()
def check():
 for rel,h in {**cfg['files'],**scope['inputs']}.items():assert sha(root/rel)==h,rel
def window(pair):
 l,h=pair
 if max(abs(l),abs(h))<=49:return 'in'
 if l>49 or h< -49:return 'out'
 return 'unknown'
leaves=[];holes=[];attempts=0;prev=None;joins=0
def test(lo,hi,parent,depth):
 global attempts,prev,joins
 if attempts>=scope['max_trials'] or time.perf_counter_ns()>=t0+1190*10**9:raise TimeoutError()
 attempts+=1
 k=int((lo+hi)*4+.5);W,T,B=inputs[k];call=attempts
 log('box',number=call,parent=parent,depth=depth,lo=lo,hi=hi,k=k)
 ops=[]
 try:
  Ds=[];As=[];anchors=[]
  for i in range(2):
   ops.append('core'+str(i))
   d=core.prove(z,W,T,B,i,k,lo,hi)
   Ds.append(d)
   if 'G1' in d['cert']:anchors.append(d['cert']['G1'])
   for s in (lo,hi):
    if s*8==int(s*8) and s*8!=k:
     ops.append('anchor'+str(i))
     anchors.append(core.anchor(z,d,inputs[int(s*8)][2],i,s))
   ops.append('drive'+str(i));As.append(drive.prove(z,W,T,B,i,k,lo,hi,d))
  ops.append('material');materials=ground.prove(z,Ds,lo,hi)
  ops.append('proxy');space=proxy.prove(z,W,T,B,k,lo,hi,Ds,As)
  legs=sum([a['cert']['leg_deg'] for a in As],[])
  states=list(map(window,legs))
  if 'unknown' in states and depth<4:raise ValueError('49 refine')
  links=[]
  if prev and prev[0]['hi']==lo:
   for side in range(2):
    ops.append('join'+str(side));joins+=1
    links.append(core.join(z,prev[side],Ds[side],side,lo))
 except ValueError as exc:
  log('split' if depth<scope['depth'] else 'unresolved',number=call,ops=ops,reason=str(exc))
  if depth==scope['depth']:
   holes.append([lo,hi,str(exc)]);prev=None
   return
  mid=(lo+hi)/2
  test(lo,mid,parent,depth+1)
  test(mid,hi,parent,depth+1)
  return
 leaf=dict(number=call,parent=parent,lo=lo,hi=hi,k=k,depth=depth,anchors=anchors,links=links,
  legs=legs,window49=states,kinematics=[d['cert'] for d in Ds],drive=[a['cert'] for a in As],materials=materials,proxy=space)
 name='leaf_%05d.json'%call
 h=put(name,leaf)
 log('leaf',number=call,name=name,sha=h,ops=ops)
 leaves.append([lo,hi,name,h]);prev=Ds
try:
 log('start',clock=t0,lock=sys.argv[1])
 check()
 import core,drive,proxy,ground,numpy,flint
 assert flint.ctx.prec==192 and flint.__version__=='0.9.0'
 z=j(a/'G0/context.json')
 assert sha(a/'G0/context.json').lower()==j(a/'G0_release.json')['context']
 inputs=[]
 for k in range(9):
  f='K%02d'%k
  d=(b if k else a)/f
  inputs.append((j(d/'original.json'),j(d/'derivatives.json'),j(b/f/'bounds.json')))
 log('sources',rest=ground.references(z),precision=flint.ctx.prec,numpy=numpy.__version__,flint=flint.__version__)
 for parent in range(8):
  test(parent/8,(parent+1)/8,parent,0)
  log('parent',parent=parent,boxes=attempts,leaves=len(leaves),holes=len(holes))
  print('parent',parent,attempts,len(leaves),len(holes),flush=True)
 check()
 ok=bool(leaves) and not holes and leaves[0][0]==0 and leaves[-1][1]==1 and all(x[1]==y[0] for x,y in zip(leaves,leaves[1:]))
 h=put('cover.json',dict(boxes=attempts,joins_attempted=joins,leaves=leaves,holes=holes,covered=ok))
 assert time.perf_counter_ns()-t0<scope['max_main_program_seconds']*10**9
 log('sealed',sha=h,covered=ok,boxes=attempts,elapsed_ns=time.perf_counter_ns()-t0)
 print('covered',ok,'boxes',attempts,'leaves',len(leaves),'head',head)
except BaseException:
 log('failed',trace=traceback.format_exc(),boxes=attempts)
 raise
