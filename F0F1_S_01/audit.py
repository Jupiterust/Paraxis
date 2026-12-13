"""Read-only A1 replay of S. Alternative world-space moment balance and angular rates."""
from pathlib import Path
import hashlib,csv,math,json,sys,time
t0=time.perf_counter_ns()
base=Path(__file__).resolve().parent
root=base.parent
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
 def efforts(cg):
  # Virtual rates by differentiating three scalar constraints on omega
  # directly in physical motor coordinates. No passive-angle Jacobian.
  F=weight*(1-i)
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
    torque=grav*(sum(m*x[2] for m,x in zip(mm,rates))+B('1.0436')*dc[2]+cross(omega,mf-C*B('1.0436'))[2])-F*vel(cg)[2]
    tor.append(torque)
  # Take moments in world about the physical pitch and roll hinges.
  eq=[]
  for ix,(axis,origin) in enumerate([(-turn[:,1],E),(-sig*X,pivot)]):
   def moment(pt,force):return axis@cross(pt-origin,force)
   known=moment(cg,F*Z)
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
# Recover the two Z working domains without executing their original code.
diag={}
for backend in 'CD':
 m=np.load(source(backend+'_同姿冻结力学矩阵.npz'),allow_pickle=False)
 l=np.load(source(backend+'-Z_LP矩阵与格序.npz'),allow_pickle=False)
 assert np.all(m['caps']==[11.16]*8+[10]*4)
 assert l['lower'][-1]==2e-7 and l['upper'][-1]==1
 for j in range(24):
  a,b=l['ub_rows'][11528+j:11530+j]
  col=l['ub_columns'][a:b];val=l['ub_values'][a:b]
  vec=np.zeros(4321);vec[col]=val
  sign=1 if j<12 else -1
  assert np.max(abs(vec[:-1]-sign*m['motor_map'][j%12]))<1e-13
  assert vec[-1]==m['caps'][j%12] and abs(l['u'][11528+j]-(vec[-1]-sign*m['gravity'][j%12]))<1e-13
 changed=read(R/rec[0][2])['legs'][0]['gravity_external_Nm']
 diag[backend]=[pair(span(b)-B(float(m['gravity'][j]))) for j,b in zip([0,1,2,3,8,9],changed)]
 for x in (m,l):x.close()
result=[];prev=0
for (a,b,f,h),(s,t,n,dh) in zip(headers,rec,strict=True):
 assert a==s==prev and b==t and t>s and sha(G/f)==h and sha(R/n)==dh
 prev=t
 row=read(G/f);q=read(R/n)
 assert q['s']==[s,t] and q['g2']==f
 L,Rt=side(row,0),side(row,1)
 first=fixed+L[0]+Rt[0]
 compatible(first,q['first_kgm'])
 cg=first/15
 proof=q['contact']
 assert proof['capacity_t']=='0.000001' and proof['normal_total_N']=='147.15'
 # Independent patch summation, exact design grid. A 1e-7 N allowance
 # exceeds all centroid-rounding effects enclosed by contact.py.
 u=(cg[0]+B('.12'))/B('.015');w=(cg[1]+B('.125'))/B('.035')
 cells={};wts=[];mr=[B(0),B(0),B(0)]
 for pp in proof['patches']:
  x0,x1=pp['ix'];y0,y1=pp['iy']
  i,j=pp['sign'];force=weight*(1+i*u+j*w)/144
  assert i in (-1,1) and j in (-1,1) and force.overlaps(span(pp['each_N']))
  assert force>B('1e-7') and force<B('1.9999599')
  assert [x0,x1,y0,y1]==[3+3*i,8+3*i,7+7*j,12+7*j]
  for x in range(x0,x1+1):
   for y in range(y0,y1+1):
    assert (x,y) not in cells and (x>=4 or y<6 or y>13)
    cells[x,y]=force
    for idx,val in enumerate([1,B(10*x-295)/2000,B(10*y-345)/2000]):mr[idx]+=force*val
 assert len(cells)==144 and mr[0].overlaps(weight) and all(mr[j+1].overlaps(first[j]*grav) for j in (0,1))
 assert all(x>B('2.01e-8') for x in (cg[0]+B('.145'),B('.025')-cg[0],cg[1]+B('.170'),-cg[1]-B('.080')))
 margins=[];axial=[];efforts=[]
 for (mass,mapping),got in zip([L,Rt],q['legs'],strict=True):
  tau,load=mapping(cg)
  compatible(mass,got['side_first_kgm']);compatible(tau,got['tau_Nm'])
  compatible(load,got['rod_load_N']);compatible(tau[4:],got['rod_effort_Nm'])
  for j,y in enumerate(tau):
   cap=B('11.16') if j<4 else B(10)
   guard=cap*B('.999999')-B('1e-5')
   margin=lo(guard-abs(y))
   assert margin>0 and got['work_Nm'][j]>0
   assert got['work_Nm'][j]<=lo(guard-abs(span(got['tau_Nm'][j])))+1e-6
   margins.append(margin);efforts.append(pair(y))
  axial.extend(map(pair,load))
 result.append(dict(s=[s,t],margin=margins,tau=efforts,rod=axial,pressure_kPa=max(hi(q*40) for q in cells.values())))
assert prev==1
print(json.dumps(dict(chain=chain,records=result,gravity_delta_Nm=diag,minimum=min(min(q['margin']) for q in result),
  pressure_upper=max(q['pressure_kPa'] for q in result),rod_max=max(max(x[1] for x in q['rod']) for q in result),elapsed=(time.perf_counter_ns()-t0)/1e9),allow_nan=False))
