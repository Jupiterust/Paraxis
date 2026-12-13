"""A1 independent interval replay. No imports from G1/G2 research modules."""
from pathlib import Path
import sys,json,time,math,hashlib,collections
start=time.perf_counter_ns()
base=Path(__file__).resolve().parent
root=base.parent
lib=root/'F0F1_resume05/lib'
sys.path.insert(0,str(lib))
from flint import arb as F,ctx
ctx.prec=224
def read(p):return json.loads(p.read_bytes())
def digest(b):return hashlib.sha256(b).hexdigest()
def check(x,msg):
 if not x:raise AssertionError(msg)
def hi(x):return math.nextafter(float(F(x).upper()),math.inf)
def low(x):return -hi(-x)
def span(a,b):return F(a).union(F(b))
def dot(a,b):return sum(x*y for x,y in zip(a,b,strict=True))
def plus(a,b):return [x+y for x,y in zip(a,b,strict=True)]
def minus(a,b):return [x-y for x,y in zip(a,b,strict=True)]
def mul(a,s):return [x*s for x in a]
def mat(m,v):return [dot(row,v) for row in m]
def product(a,b):return [[dot(row,col) for col in zip(*b)] for row in a]
def cross(a,b):return [a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3)]
def eye(n):return [[F(int(i==j)) for j in range(n)] for i in range(n)]
class Dual:
 def __init__(self,x,d=None):
  self.x=F(x);self.d=d if d is not None else [F(0)]*7
 def __add__(self,y):
  if isinstance(y,Dual):return Dual(self.x+y.x,plus(self.d,y.d))
  return Dual(self.x+y,self.d)
 __radd__=__add__
 def __neg__(self):return Dual(-self.x,mul(self.d,-1))
 def __sub__(self,y):return self+(-y)
 def __rsub__(self,y):return (-self)+y
 def __mul__(self,y):
  if isinstance(y,Dual):return Dual(self.x*y.x,plus(mul(self.d,y.x),mul(y.d,self.x)))
  return Dual(self.x*y,mul(self.d,y))
 __rmul__=__mul__
 def sin(self):return Dual(self.x.sin(),mul(self.d,self.x.cos()))
 def cos(self):return Dual(self.x.cos(),mul(self.d,-self.x.sin()))
def normalized(a):
 t=dot([q.x for q in a],[q.x for q in a]).sqrt()
 check(t>0,'normalization')
 v=[q.x/t for q in a]
 dt=mat(list(zip(*(q.d for q in a))),v)
 return [Dual(x,[(d-x*e)/t for d,e in zip(q.d,dt)]) for x,q in zip(v,a)]
def rotate_xyz(v,x,y,z):
 a,b,c=v
 b,c=b*x.cos()-c*x.sin(),b*x.sin()+c*x.cos()
 a,c=a*y.cos()+c*y.sin(),c*y.cos()-a*y.sin()
 return [a*z.cos()-b*z.sin(),a*z.sin()+b*z.cos(),c]
def H(side,u,s):
 g=z['des'];oc,od,ce,pd=map(F,g['lengths']);eta=F(g['row'][4])
 bx,by,x,y,yaw,bz=map(F,z['body'])
 def body(v):return rotate_xyz(v,x,-y,yaw)
 o=plus([bx,by,bz],body([F(0),F(2*side-1)/8,F(0)]))
 a,b,c,d,r,p,t=[Dual(q,dd) for q,dd in zip(list(u)+[s],eye(7))]
 def ray(phi,theta):return body([theta.sin()*phi.sin(),theta.cos(),-theta.sin()*phi.cos()])
 v,w=ray(a,b),ray(c,d)
 C=mul(v,oc);D=mul(w,od)
 E=minus([t*(F(16*side)/1000),Dual(F(2*side-1)/8)+r.sin()*F('.014'),
          Dual(F(50+5*side)/1000)-t*(F(5*side)/1000)+(1-r.cos())*F('.014')],o)
 n=normalized(cross(v,w));dist=dot(n,E)
 L=minus(E,C);link=minus(plus(C,mul(L,eta)),D)
 ex=normalized(minus(L,mul(n,dist)));ey=mul(n,-1);ez=cross(ex,ey)
 rest=[[F(v,2e-12) for v in row] for row in z['rest'][side]]
 # Rotate each Q REST^T column by Rx(-r), then Ry(-p).
 cols=[]
 for row in rest:
  g0,g1,g2=mat(list(zip(ex,ey,ez)),row)
  h1=g1*r.cos()+g2*r.sin();h2=g2*r.cos()-g1*r.sin()
  cols.append([g0*p.cos()-h2*p.sin(),h1,g0*p.sin()+h2*p.cos()])
 check(sum(cols[j][j].x for j in range(3))>0,'trace')
 eq=[(dot(L,L)-ce*ce)*(1/(ce*ce)),(dot(link,link)-pd*pd)*(1/(ce*ce)),dist*(1/ce)]
 eq += [(cols[i-2][i-1]-cols[i-1][i-2])*F('.5') for i in range(3)]
 return [q.x for q in eq],[q.d for q in eq]
def contraction(Y,J):
 M=[minus(x,y) for x,y in zip(eye(6),product(Y,[q[:6] for q in J]))]
 return M,max(sum(abs(x).upper() for x in q).upper() for q in M)
def verify(row,i):
 a=row['lo'];b=row['hi'];k=row['k'];S=span(a,b);mid=(F(a)+F(b))/2
 cert=row['kinematics'][i]
 rec=raw[k]['legs'][i]
 check(cert['anchor_u']==rec['u'] and cert['anchor_du']==rec['du'] and rec['Y']==cert['preconditioner'],'predictor')
 u=list(map(F,rec['u']));du=list(map(F,rec['du']))
 Y=[list(map(F,q)) for q in rec['Y']]
 def pred(t):return plus(u,mul(du,t-F(k)/8))
 rad=F(1)/2**22+i*((F(b)-a)**2/16+(mid-F(k)/8)**2/256)
 delta=F(0,hi(rad))
 tube=[q+delta for q in pred(S)]
 _,J=H(i,tube,S)
 M,n=contraction(Y,J)
 check(n<1,'noncontraction')
 Fmid,_=H(i,pred(mid),mid)
 _,Jline=H(i,pred(S),S)
 drift=mat(Jline,du+[F(1)])
 K=minus(mat(M,[delta]*6),plus(mat(Y,Fmid),mul(mat(Y,drift),S-mid)))
 slack=rad-max(abs(q).upper() for q in K)
 check(slack>0,('inclusion',a,i,slack))
 # Original solution is enclosed by intersection of the two sound return sets.
 for q,h in zip(K,cert['delta_K']):check(q.overlaps(span(*h)),'disjoint corrections')
 for q in cert['delta_K']:check(max(map(abs,q))<cert['rad'][0],'serialized containment')
 for h,v in zip(cert['K'],cert['X']):check(v[0]<h[0]<=h[1]<v[1],'tube')
 for j in row['links']+row['anchors']:
  if j['side']!=i:continue
  s=F(j['s'])
  merged=[span(*v) for v in j['merged']]
  _,Ju=H(i,merged,s)
  check(contraction(Y,Ju)[1]<1 and j['inj']<1,'common-root injectivity')
 return dict(norm=hi(n),slack=low(slack))
z=read(root/'F0F1_resume04/run/G0/context.json')
r=base/'result'
raw=[read(root/('F0F1_resume05/run/K%02d'%k if k else 'F0F1_resume04/run/K00')/'derivatives.json') for k in range(9)]
scope=read(base/'scope.json');lock=read(base/'lock.json')
for name,h in {**scope['inputs'],**lock['files']}.items():check(digest((root/name).read_bytes()).upper()==h,'input '+name)
head='0'*64;ev=[]
for n,b in enumerate((r/'events.jsonl').read_bytes().splitlines(keepends=True),1):
 m=json.loads(b);check(m['prev']==head and m['seq']==n,'chain');head=digest(b);ev.append(m)
check(head=='b8750d5247883db6c1ca737eda29e3f2776b9980b041e9810f8ffca9ca5b7ed1','head')
cv=read(r/'cover.json')
check(ev[-1]['sha']==digest((r/'cover.json').read_bytes()).upper() and not cv['holes'],'ledger')
xs=[];seen=set();prev=0;replay=[];nom=[]
for a,b,f,h in cv['leaves']:
 t=read(r/f);check(h==digest((r/f).read_bytes()).upper() and a==t['lo']==prev and b==t['hi'] and a<b and int(8*a)==t['parent'] and b<=(t['parent']+1)/8,'cover')
 check(len(t['links'])==2*int(a>0),'link count')
 for l in t['links']:
  check(l['s']==a and l['side'] in (0,1),'joint')
 for p in t['anchors']:seen.add((p['s'],p['side']))
 for side in (0,1):
  val=verify(t,side);replay.append(val)
  d=t['drive'][side];g=t['materials']['sides'][side]
  check(d['A_smin']>1e-11 and d['passive_sine'][0]>.012,'transmission')
  check(all(x['B'][0]>1e-11 and x['disc'][0]>0 and x['rod_error_m']<1e-6 and x['turn']==0 and x['other_turn']==0 for x in d['cranks']),'cranks')
  check(all(x['smin']>.001 and 80<=x['theta_deg'][0]<=x['theta_deg'][1]<=100 for x in d['sphere']),'sphere')
  check(len(g['edges'])==12 and g['lowest_m']==min(y['z_m'][0] for y in g['edges'])>5e-5,'wheel')
  check(t['proxy']['LR'[side]]['axis_separation_mm']>0,'axis')
  check(t['materials']['plate_bottom_mm']==[[0,0],[5*(1-b),5*(1-a)]],'sole')
  for j,deg in enumerate(d['leg_deg']):
   check(max(map(abs,deg))<51,'margin')
   check(t['legs'][4*side+j]==deg,'leg order')
   check(t['window49'][4*side+j]==('in' if max(map(abs,deg))<=49 else 'out' if deg[0]>49 or deg[1]<-49 else 'unknown'),'comparison')
 prev=b;xs.append(t)
check(prev==1 and seen=={(k/8,i) for k in range(9) for i in range(2)},'anchors')
print(json.dumps(dict(sha=head,joined=len(xs)-1,anchors=len(seen),calls=len(replay),max_norm=max(x['norm'] for x in replay),min_slack=min(x['slack'] for x in replay),elapsed=(time.perf_counter_ns()-start)/1e9)))
