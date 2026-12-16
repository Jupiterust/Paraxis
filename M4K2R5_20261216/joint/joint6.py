from pathlib import Path
from math import pi
from itertools import product
import numpy as np,json,csv,hashlib
dst=Path(__file__).resolve().parent
root=Path('E:/Paraxis')
src={}
def read(p,s):
 d=p.read_bytes()
 assert s==hashlib.sha256(d).hexdigest().upper()
 src[p.relative_to(root).as_posix()]=s
 return d.decode('utf-8-sig')
def freeze(p,s):
 p=root/p
 idx={k:h for h,k in (w.split('  ',1)for w in read(p/'SHA256.txt',s).splitlines())}
 return lambda k: read(p/k,idx[k])
def save(k,a):
 with (dst/k).open('w',encoding='utf-8-sig',newline='') as h:
  w=csv.DictWriter(h,list(a[0]));w.writeheader();w.writerows(a)
def parse(t):return list(csv.DictReader(t.splitlines()))
def length(x):return np.linalg.norm(x,axis=-1)
def rotate(x):return np.stack([x[...,1],-x[...,0]],axis=-1)
k5=freeze('M4K2R4_20261216','C2A70D675AFD107D588B6E9332319A6EB6AAE946BD093671DAE645608246FE5A')
k3=freeze('M4K2R2_20261216','462FECF3C9D0B4F98A5C475832B397124829A577816B4D5A3B09BA97153D2AFC')
rows=parse(k3('flange.csv'));old=parse(k5('loads5.csv'));oldU=parse(k5('K05T.csv'))
for file in ['depth5.py','keysU.py','audit5.py','cyl.csv','REPORT.md']:k5(file)
(dst/'evidence.json').write_text(json.dumps(src,indent=1))
n=len(rows);assert n==1408==len(old) and len(oldU)==6*n
group=np.array([r['group']for r in old]);tags=['foot','Q1','450','challenge']
for j,(r,b)in enumerate(zip(rows,old)):
 assert all(r[q]==b[q]for q in ('i','j','m','share'))
 assert all(r[q]==oldU[6*j][q]for q in ('i','j','k','share'))
F=np.array([[float(r['F'+c]) for c in 'xyz']for r in rows])
M=np.array([[1000*float(r['M'+c])for c in 'xyz']for r in rows])-np.cross([0,1,0],F)
N=abs(F[:,1]);H=F[:,::2];V=length(H);B=M[:,::2];T=M[:,1]
ang=np.arange(6)*pi/3;pos=16*np.stack([np.cos(ang),np.sin(ang)],axis=1)
A0=pi*(22**2-10.3**2-6*2.15**2)
I0=pi*(22**4-10.3**4-6*2.15**4-6*2*16**2*2.15**2)/4
R=17.4;I=I0-1.5*(4.96*4.46)*(R**2+(4.96**2+4.46**2)/12)
A=A0-3*(4.96*4.46-(4-pi)*.4**2)
def loss(A,I):
 c=16*22*A/I
 # exact maximization over preload scatter vertices and free azimuth
 sig=np.array(list(product([-1,1],repeat=6)))
 x=max((sig.sum(1)+length(sig@pos)*22*A/I)/6)
 assert abs(x-max(2*c,1+3**.5*c,2+c,3)/3)<1e-10
 return x
def hold(A,I,mu,b=B,t=T,v=V):
 return (N+22*A*length(b)/I+(v+11*A*abs(t)/I)/mu)/6
def bolt(b):
 z=F[:,1,None]/6-(b@rotate(pos).T)/(3*16**2)
 assert np.max(length(-z@rotate(pos)-b))<1e-8
 return np.max(abs(z),axis=1)
assert np.max(abs(hold(A0,I0,.18)-[float(v['stick'])for v in old]))<1e-6
assert np.max(abs(hold(A,I,.18)-[float(v['stick'])for v in oldU[::6]]))<1e-6
assert np.max(abs(bolt(B)-[float(v['ext'])for v in oldU[::6]]))<1e-6
print('old match',A0,I0,A,I,loss(A0,I0),loss(A,I))
p=[]
for name,Ai,Ii in [('flat',A0,I0),('U',A,I)]:
 L=loss(Ai,Ii)
 for tag in tags:
  ix=group==tag
  for mu,eta,scatter in product([.12,.18,.25],[.75,.85,.95],[.05,.10]):
   req=hold(Ai,Ii,mu);sep=hold(Ai,Ii,1,t=0*T,v=0*V)
   ext=max(bolt(B)[ix]);d=eta*(1-scatter*L);init=max(req[ix])/d
   force=init*(1+scatter)+ext
   p.append(dict(face=name,group=tag,mu=mu,eta=eta,scatter=scatter,remain=max(req[ix]),init=init,seal_init=max(sep[ix])/d,ext=ext,peak=force,thread2p3=force/(.5*pi*3.5*2.3),thread2p8=force/(.5*pi*3.5*2.8),root=force/(pi*3.1**2/4),head=force/(pi*(7.5**2-4.3**2)/4),loss1700=1700-max(req[ix])/(1-scatter*L),hold1700=max(req[ix])/(1700*(1-scatter*L)),fail1700=sum(req[ix]>1700*d)))
save('preload.csv',p)
for q in p:
 if q['mu']==.18 and q['eta']==.85 and q['scatter']==.05 and q['group']in ['foot','challenge']:print(q)
# completely slipped. 2 strips per key on 3 tangents, symmetric gap with signed pitch error.
phi=np.deg2rad([90,210,330])
rad=np.stack([np.cos(phi),np.sin(phi)],axis=1);U=rotate(rad)
r=np.tile([R-.9,R+.9],3)
P=np.column_stack([np.repeat(U,2,axis=0),r/R])
D=np.column_stack([H,T/R])
errors=np.array(list(product([-1,1],repeat=3))) # all eight corners
def solve(K,C,g,er):
 # generalized displacement = [dx,dz,R theta]. f denotes force transmitted
 if C<0: # ideal fixed center
  P0=P[:,2:];D0=D[:,2:];G=np.zeros((1,1));states=[s for s in product([-1,0,1],repeat=6) if min(s)*max(s)>=0]
 else:
  P0=P;D0=D;G=np.diag([C,C,0.]);states=product([-1,0,1],repeat=6)
 Hs=np.zeros((len(er),n,3));Fs=np.zeros((len(er),n,6))
 ok=np.zeros((len(er),n),bool)
 for st in states:
  sign=np.asarray(st);active=sign!=0
  if not any(active):continue
  # positive rotation engages outer edge first when centered
  if C<0 and any(abs(sign[i])>abs(sign[i+1])for i in (0,2,4)):continue
  G1=G+K/2*P0[active].T@P0[active]
  if np.linalg.matrix_rank(G1)<len(G1):continue
  L=np.linalg.inv(G1);disp=D0@L
  pitch=(er[:,active]+sign[active]*g)@P0[active]@L*(K/2)
  net=P0.T
  u=(disp@net)[None,:,:]+(pitch@net-er)[:,None,:]
  correct=np.all(np.where(active,sign*u>=g-1e-10,abs(u)<=g+1e-10),axis=2)
  a,b=np.where(correct&~ok)
  if not len(a):continue
  Hs[a,b,-len(G1):]=disp[b]+pitch[a]
  Fs[a,b]=(u[a,b]-sign*g)*active*(K/2)
  ok[a,b]=True
  if ok.all():break
 if not ok.all():raise ValueError((K,C,g,np.sum(~ok)))
 res=D[None,:,:]-Fs@P
 if C>=0:res-=Hs@G
 assert np.max(abs(res[...,2:]))<1e-6
 if C>=0:assert np.max(abs(res))<1e-6
 return Hs,Fs
def evalcase(K,C,g,err):
 er=np.repeat(errors*err,2,axis=1);hs,fs=solve(K,C,g,er)
 dx=hs[:,:,:2];ang=hs[:,:,2]/R
 ff=fs.reshape(len(er),n,3,2);f=ff.sum(-1)
 locator=H[None,:,:]-f@U
 # key resultant height 1.2mm above seating face, remaining locator assumed at face.
 b=B[None,:,:]-1.2*rotate(f@U)
 normal=(N[None,:]+22*A*length(b)/I)/6
 db=dx[:,:,None,:]+ang[:,:,None,None]*rotate(pos)[None,None,:,:]
 clearance=.15-.05-np.max(length(db),axis=-1)
 land=.18-.05-np.max(abs(dx@rad.T),axis=-1)-2.2*abs(ang)
 peak=abs(f).max(2)
 tilt=abs(fs).max(2)/(1.8*2.4)
 ext=np.max(abs(F[None,:,1,None]/6-b@rotate(pos).T/(3*16**2)),axis=2)
 delta=[0,.001,.002]
 edge={}
 for inc in delta:
  a=K/(3.6*2.4)*(abs(ang)+inc)
  edge['edge'+str(int(inc*1000))]=np.where(peak>=.5*a*3.6**2*2.4,peak/(3.6*2.4)+a*1.8,np.sqrt(2*a*peak/2.4))
 # shift of torque line and center force residual explicitly checked; retain single witnesses
 assert np.max(abs((fs@P)[:,:,2]*R-T))<1e-6
 if C==20000 and K==80000 and g==.03:
  full=[]
  for tag in tags:
   sub=np.where(group==tag)[0]
   for mode,data in [('pressure',tilt),('locator',length(locator)),('bolt',-clearance),('motion',abs(ang))]:
    a,b=np.unravel_index(data[:,sub].argmax(),data[:,sub].shape);b=sub[b]
    full.append(dict(group=tag,control=mode,idx=b,i=rows[b]['i'],m=rows[b]['m'],share=rows[b]['share'],pitch_corner=a,dx=dx[a,b,0],dz=dx[a,b,1],theta_rad=ang[a,b],Fx=H[b,0],Fz=H[b,1],My=T[b],Qx=locator[a,b,0],Qz=locator[a,b,1],**{f'f{j+1}':v for j,v in enumerate(fs[a,b])}))
  save('witness.csv',full)
 return dict(peak=peak,strip=tilt,**edge,root=peak*1.2*6/(3.6*4.4**2),locator=length(locator),theta=abs(np.rad2deg(ang)),shift=length(dx),bolt_used=.10-clearance,radial_used=.13-land,seal=normal,ext=ext)
res=[];details=[]
for K,C,g,err in product([20000,80000,200000],[0,20000,100000,-1],[.03,.015],[.005]):
 q=evalcase(K,C,g,err)
 for tag in tags:
  ix=group==tag
  z=dict(K=K,C=C,g=g,err=err,group=tag)
  for key,out in q.items():
   idx=np.unravel_index(out[:,ix].argmax(),out[:,ix].shape)
   a,b=idx[0],np.where(ix)[0][idx[1]]
   z[key]=out[a,b]
   details.append(dict(K=K,C=C,g=g,err=err,group=tag,metric=key,pitch_corner=a,idx=b,**{key2:val[a,b]for key2,val in q.items()}))
  z['shank_margin']=.10-z['bolt_used'];z['slot_margin']=.13-z['radial_used']
  res.append(z)
  if tag in ['foot','challenge'] and K==80000:print('keys',*(round(float(x),4) if k!='group'else x for k,x in z.items()),flush=True)
save('keys.csv',res);save('cases.csv',details)

a=parse((dst/'keys.csv').read_text(encoding='utf-8-sig'))
b=parse((dst/'cases.csv').read_text(encoding='utf-8-sig'))
assert len(a)==96 and len(b)==96*len(q)
for kk in ['20000','80000','200000']:
 t=[x for x in a if x['K']==kk]
 u=[x for x in b if x['K']==kk]
 assert len(t)==32 and len(u)==len(t)*len(q)
 for j,w in enumerate(t):
  entries=u[j*len(q):(j+1)*len(q)]
  assert all(all(v[k]==w[k]for k in ['group','g','err','C','K']) and v[v['metric']]==w[v['metric']] for v in entries)
 print('reread K',kk,len(t),len(u),'pass')

