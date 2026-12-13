"""S1: on the G2 interval cover, evaluate one analytic load witness per exact root."""
from pathlib import Path
import sys,json,math,hashlib,time,os,traceback
start=time.perf_counter_ns()
home=Path(__file__).resolve().parent
root=home.parent
sys.path[:0]=[str(home),str(root/'F0F1_resume05/lib')]
assert sys.flags.isolated and sys.dont_write_bytecode and __debug__
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest().upper()
def read(p):return json.loads(p.read_bytes())
def enc(v):return json.dumps(v,ensure_ascii=False,allow_nan=False,separators=(',',':')).encode()
pin=home/'scope.json'
assert sha(pin)==sys.argv[1]
spec=read(pin)
def check():
 assert sha(pin)==sys.argv[1]
 for n,h in spec['files'].items():assert sha(root/n)==h,n
check()
out=home/'result'
out.mkdir()
head='0'*64
def log(evt,**kw):
 global head
 b=enc(dict(prev=head,elapsed_ns=time.perf_counter_ns()-start,event=evt,**kw))+b'\n'
 with (out/'events.jsonl').open('ab') as f:f.write(b);f.flush();os.fsync(f.fileno())
 head=hashlib.sha256(b).hexdigest()
def put(n,v):
 b=enc(v)
 with (out/n).open('xb') as f:f.write(b);f.flush();os.fsync(f.fileno())
 assert read(out/n)==v
 return sha(out/n)
log('start',pin=sys.argv[1])
try:
 import numpy as np,flint
 from flint import arb as A,ctx
 ctx.prec=192
 import mass,torque,contact,rod
 from mass import balls,cross
 from contact import low,high,pair
 z=mass.context
 assert all(spec['files'][k]==v for k,v in mass.INPUTS.items())
 assert all(spec['files'][(contact.BASE/n).relative_to(root).as_posix()]==h.upper() for n,h in contact.SOURCES.items())
 log('version',flint=flint.__version__,numpy=np.__version__,python=sys.version,precision=ctx.prec)
 source=root/'F0F1_G2_01/result'
 cv=read(source/'cover.json')
 assert cv['covered'] and not cv['holes'] and len(cv['leaves'])==17
 records=[]
 end=0
 t=A('.000001');guard=A('.00001')
 for no,(a,b,n,h) in enumerate(cv['leaves']):
  assert end==a<b and sha(source/n)==h
  row=read(source/n)
  assert row['lo']==a and row['hi']==b
  log('box',number=no,g2=n,s=[a,b])
  sides=[mass.side(row,i) for i in [0,1]]
  first=mass.total(*sides)
  witness=contact.prove(first)
  assert A(witness['capacity_t']).overlaps(t)
  legs=[]
  for i,data in enumerate(sides):
   q=torque.evaluate(row,i,data)
   # Relative to exact hinge E on the same root. World torques about the hip
   # would require different moment origins. Right foot has zero ground wrench.
   F=balls([0,0,1])*A('147.15')*(1-i)
   M=cross(first/15-q['E'],F)
   g=q['gravity']
   leg=-(g[:4]+q['dec']@(q['velocity'].T@F+q['omega'].T@M))
   R=data['R']
   p=data['u'][5]
   # -R ey and -Rx(r) ex = -ex for left. Roll axis through E+Rx(r) h.
   roll_pivot=R@mass.rot(-p,1)[:,2]*A('.014')
   qa=np.array([-R[:,1]@M,-(1-2*i)*(M-cross(roll_pivot,F))[0]],object)
   ankle=-(g[4:]+q['ankle']@qa)
   alt,loads=rod.prove(i,data,F,M)
   assert all(x.overlaps(y) for x,y in zip(ankle,alt,strict=True))
   tau=[*leg,*ankle]
   cap=[A('11.16')]*4+[A(10)]*2
   margin=[c-abs(x)-guard for x,c in zip(tau,cap)]
   work=[m-t*c for m,c in zip(margin,cap)]
   assert all(m>0 for m in work) and all(abs(x)+guard<A(10)*(1-t) for x in alt)
   legs.append(dict(tau_Nm=list(map(pair,tau)),margin_Nm=list(map(low,margin)),work_Nm=list(map(low,work)),
       gravity_external_Nm=list(map(pair,g)),M_E_Nm=list(map(pair,M)),rod_effort_Nm=list(map(pair,alt)),
       rod_load_N=list(map(pair,loads)),hinge_m=list(map(pair,q['E'])),side_first_kgm=list(map(pair,data['first']))))
  record=dict(g2=n,s=[a,b],first_kgm=list(map(pair,first)),contact=witness,legs=legs)
  dest=f's_{no:02}.json'
  records.append([a,b,dest,put(dest,record)])
  log('accept',record=records[-1])
  end=b
 assert end==1
 check()
 digest=put('cover.json',dict(records=records,scope=sys.argv[1],guard_Nm='0.00001',t='0.000001'))
 log('sealed',cover=digest)
 print(digest,head)
except BaseException:
 log('failure',detail=traceback.format_exc())
 raise
