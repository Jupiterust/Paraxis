"""Read-only A1 replay of S. Alternative world-space moment balance and angular rates."""
from pathlib import Path
import hashlib,csv,math,json,sys,time
t0=time.perf_counter_ns()
base=Path(__file__).resolve().parent
root=base.parent
base=root/"F0F1_S_01"
sys.path.insert(0,str(root/'F0F1_resume05/lib'))
import numpy as np
from flint import arb as B, ctx
ctx.prec=224
assert __debug__
def read(p):return json.loads(p.read_bytes())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest().upper()
def hi(x):return math.nextafter(float(x.upper()),math.inf)
def lo(x):return -hi(-x)
def pair(x):return [lo(x),hi(x)]
def span(q):return B(q[0]).union(B(q[1]))
def v(*a):return np.array(a,object)
def ball(z,eps=0):return v(*(B(x,eps) for x in z))
def cross(x,y):return v(*(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3)))
def norm(x):return (x@x).sqrt()
def compatible(x,box):assert len(x)==len(box) and all(a.overlaps(span(b)) for a,b in zip(x,box))
def rot(q,axis):
 c,s=q.cos(),q.sin()
 a,b=(axis+1)%3,(axis+2)%3
 m=np.array([X,Y,Z],object)
 m[a,a]=m[b,b]=c;m[a,b]=-s;m[b,a]=s
 return m
X,Y,Z=[ball(a) for a in np.eye(3)]
pin='72A3925A5A115296DC09E3A5BF13C88EC8BB65EEC33D33A5ABF5989ADA768742'
assert sha(base/'scope.json')==pin
files=read(base/'scope.json')['files']
for p,h in files.items():assert sha(root/p)==h
def source(tail):
 p,=[root/q for q in files if q.endswith('/'+tail)]
 return p
R=base/'result';G=root/'F0F1_G2_01/result'
assert sha(G/'cover.json')=='3BD055657C0A61E2E7AD92F9DE706F3621ED68BEFBCA46C7FDF489EFBA1B09A1'
headers=read(G/'cover.json')['leaves']; rec=read(R/'cover.json')['records']
assert len(headers)==len(rec)==17 and read(R/'cover.json')['scope']==pin
chain='0'*64
events=[]
for ln in (R/'events.jsonl').read_bytes().splitlines(True):
 e=json.loads(ln);assert e['prev']==chain
 chain=hashlib.sha256(ln).hexdigest();events.append(e)
assert chain=='27e59c77d36f5bc7a20dbd44a5b09eccc127560569ff65f0453ee9f8b1782874'
assert [q['event'] for q in events]==['start','version']+['box','accept']*17+['sealed']
assert events[-1]['cover']==sha(R/'cover.json') and events[0]['pin']==pin
assert rec==[q['record'] for q in events if q['event']=='accept']
z=read(source('context.json'));d=z['des']
oc,od,ce,dp=map(B,d['lengths']);eta=B(d['row'][4]);cp=ce*eta
bx,by,rx,ry,rz,bz=map(B,z['body'])
body=rot(rz,2)@rot(-ry,1)@rot(rx,0)
f1=read(source('F1同姿质量与支承接口原量.json'))
parts=f1['mass']['parts']
assert len(parts)==50 and abs(math.fsum(a['m'] for a in parts)-15)<1e-12
fixed=sum(B(a['m'],1e-13)*ball(a['r'],1e-12) for a in parts if a['side'] is None)
grav=B('9.81'); weight=grav*15
def side(row,side_id):
 s=span([row['lo'],row['hi']])
 i=side_id;sig=1-2*i
 g=z['seeds']['LR'[i]]
 k=row['kinematics'][i]
 u,w,h,j,r,p=map(span,k['K'])
 drive=row['drive'][i]
 hip=v(bx,by,bz)-sig*body[:,1]/8
 def ray(a,b):return body@v(a.sin()*b.sin(),b.cos(),-a.cos()*b.sin())
 U,V=ray(u,w),ray(h,j)
 C=hip+U*oc;D=hip+V*od
 plate=Z*B('.05')-Y*sig/8+i*(16*X+5*Z*(1-s)-16*X*(1-s))/1000
 turn=rot(r,0);T=turn@rot(p,1)
 pivot=plate+Z*B('.014')
 E=pivot-turn[:,2]*B('.014')
 e=(E-C)/ce
 n=cross(U,V);n=n/norm(n)
 P=C+(E-C)*eta
 W=C+(E-C)*B(d['wheel_ratio'])
 h1,h2=map(B,d['caster_offset'])
 Aux=C+e*h1+cross(n,e)*h2
 mm=[B('.52')*oc,B('.52')*od,B('.4')*ce,B('.48')*dp,B(1),B('.23')]
 rodcentres=[(hip+C)/2,(hip+D)/2,(C+E)/2,(D+P)/2,W,Aux]
 mrod=sum(m*x for m,x in zip(mm,rodcentres))
 # The five retained AA2 offsets are purely axial. The frozen plate has the cutout centroid shift.
 foot=[('.085',E+cross(n,e)*B('.008')),('.0225',E+cross(n,e)*B('.002')),
       ('.051',E+turn[:,2]*B('.005')),('.0275',E+turn[:,2]*B('.008')),
       ('.034',plate+Z*B('.007')),('.1736',plate-X*B(.022050691244239626,1e-14)-Z*B('.025')),
       ('.08',E+T@(ball(g['center'],3e-14)+ball(g['F'],3e-14))/2),
       ('.03',E+T@ball(g['F'],3e-14))]
 cranks=[]
 for jj in (0,1):
  theta=span(drive['cranks'][jj]['angle'])
  output=E+T@ball(g['o'][jj],3e-14)
  axle=T@ball(g['physical_outward'][jj])
  arm=T@rot(theta,1)@ball(g['e'][jj],3e-14)
  eye=plate+ball(g['sole_points'][jj],1e-15)
  pin=output+arm
  line=eye-pin
  cranks.append((axle,arm,eye,line/norm(line)))
  foot.extend([('.21',output-axle*B('.008')),('.02',output+arm/2),('.04',(pin+eye)/2)])
 mf=sum(B(m)*x for m,x in foot)
 assert abs(sum(B(m) for m,x in foot)-B('1.0436'))<B('1e-14')
 def efforts(F,M):
  # Virtual rates by differentiating three scalar constraints on omega
  # directly in physical motor coordinates. No passive-angle Jacobian.

  b=P-D
  a1=cross(n,U);a2=cross(n,V);a3=cross(P-C,b)
  den=a1@cross(a2,a3)
  assert abs(den)>B('1e-6')
  tor=[]
  for group,(ph,th,length) in enumerate([(u,w,oc),(h,j,od)]):
   ga,gb=map(span,drive['sphere'][group]['gains'])
   for rate in (0,1):
    dt=B(2*rate-1)/(gb-ga);df=1-rate-ga*dt
    rate3=body@v(ph.cos()*th.sin()*df+ph.sin()*th.cos()*dt,-th.sin()*dt,ph.sin()*th.sin()*df-ph.cos()*th.cos()*dt)
    dc=rate3*oc*(1-group);dd=rate3*od*group
    omega=(cross(a2,a3)*(-n@dc/oc)+cross(a3,a1)*(-n@dd/od)+cross(a1,a2)*(b@(dd-dc)))/den
    def vel(pt):return dc+cross(omega,pt-C)
    rates=[dc/2,dd/2,(dc+vel(E))/2,(dd+vel(P))/2,vel(W),vel(Aux)]
    torque=grav*(sum(m*x[2] for m,x in zip(mm,rates))+B('1.0436')*dc[2]+cross(omega,mf-C*B('1.0436'))[2])-(dc@F+omega@(M-cross(C,F)))
    tor.append(torque)
  # Take moments in world about the physical pitch and roll hinges.
  eq=[]
  for ix,(axis,origin) in enumerate([(-turn[:,1],E),(-sig*X,pivot)]):
   def moment(pt,force):return axis@cross(pt-origin,force)
   known=axis@(M-cross(origin,F))
   for m,pt in foot[2+ix*2:6]:known-=moment(pt,grav*B(m)*Z)
   for _,_,eye,_ in cranks:known-=moment(eye,grav*B('.02')*Z)
   eq.append([moment(eye,line) for _,_,eye,line in cranks]+[-known])
  (a,b0,y),(c,d0,z0)=eq
  det=a*d0-b0*c
  assert abs(det)>B('1e-7')
  load=[(y*d0-b0*z0)/det,(a*z0-y*c)/det]
  for lam,(axis,arm,eye,line) in zip(load,cranks):
   tor.append(axis@cross(arm,lam*line+Z*grav*B('.03')))
  return tor,load
 return mrod+mf,efforts
here=Path(__file__).resolve().parent
manifest=read(here/'forces_sources.json')
for p,meta in manifest['inputs'].items():assert sha(root/p)==meta['sha256'].upper()
def totals(k,side,f,err):
 total=ball([0]*6);rad=ball([0]*6)
 for j in range(720):
  ix,iy=divmod(j,20)
  y=(-36 if iy==6 else 36) if ix<4 and iy in [6,13] else 10*iy-95
  pt=ball([ix*10-295+32*side,y-250+500*side,10*side*int(k=='F0')])/2000
  r=720*side+j
  force=ball(f[r]);er=ball(err[r])
  total+=np.concatenate([force,cross(pt,force)])
  dp=abs(pt)
  rad+=np.concatenate([er,v(*(dp[h-2]*er[h-1]+dp[h-1]*er[h-2] for h in range(3)))])
 return total,rad
result={}
for k,item in manifest['keys'].items():
 ep=read(here/'endpoint_data'/('F0.json' if k=='F0' else 'F1.json'))
 if k=='F0':
  forces=np.asarray(read(root/item['vector'])['contact']['grid'])
  err=np.zeros_like(forces);t=B('.000001')
 else:
  with np.load(root/item['closed'],allow_pickle=False) as zf:
   f0=zf[k[-1]];e0=zf['e'+k[-1]]
   forces=f0[:-1].reshape(1440,3);err=e0[:-1].reshape(1440,3);t=B(float(f0[-1]),float(e0[-1]))
 parts2=[side(ep,i) for i in (0,1)]
 first=fixed+parts2[0][0]+parts2[1][0]
 compatible(first,ep['first_kgm'])
 net=np.concatenate([-weight*Z,cross(first,-grav*Z)])
 error=ball([0]*6)
 summaries=[]
 for i,(_,mapping) in enumerate(parts2):
  center,bands=totals(k,i,forces,err)
  net+=center;error+=bands
  tor,load=mapping(center[:3],center[3:])
  # Evaluate 6x6 affine columns by differences on the same interval model.
  zero=ball([0]*6);offset,_=mapping(zero[:3],zero[3:])
  mat=[]
  for x in np.eye(6):
   q=ball(x)
   tr,_=mapping(q[:3],q[3:])
   mat.append(v(*(a-b for a,b in zip(tr,offset))))
  matrix=np.array(mat,object).T
  # Bound per-component sensitivity of each motor to every contact force.
  band=ball([0]*6)
  for j in np.flatnonzero(err[i*720:(i+1)*720].sum(axis=1)):
   ix,iy=divmod(int(j),20)
   y=(-36 if iy==6 else 36) if ix<4 and iy in (6,13) else 10*iy-95
   pt=ball([ix*10-295+32*i,y-250+500*i,0])/2000
   for axis,r in zip((X,Y,Z),err[i*720+j]):
    if r:band+=abs(matrix@np.concatenate([axis,cross(pt,axis)]))*B(float(r))
  effort=[abs(q)+r for q,r in zip(tor,band)]
  excess=[q-c*(1-t) for q,c in zip(effort,[B('11.16')]*4+[B(10)]*2)]
  summaries.append(dict(tau=list(map(pair,tor)),band=list(map(hi,band)),load=list(map(pair,load)),work_upper=list(map(hi,excess)),lm2_nom=pair(abs(tor[1])-B('11.16')*(1-t))))
 guards=error+ball([1e-11]*3+[2e-9]*3)
 protected=list(map(hi,abs(net)+guards))
 assert max(protected[:3])<1e-5 and max(protected[3:])<1e-6
 result[k]=dict(legs=summaries,net=list(map(pair,net)),protected=protected,mass=list(map(pair,first)))
print(json.dumps(dict(results=result,elapsed_s=(time.perf_counter_ns()-t0)/1e9)))
