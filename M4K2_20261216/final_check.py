from axes import *
from math import hypot,sqrt,pi,tan
from itertools import product
w=readcsv('final.csv');f=json.loads(Path('final.json').read_text());loads=readcsv(K/'shaft/affine.csv')
assert len(w)==176 and len(f)==352
z=readcsv('web/forces.csv')
audit=[];arms=[];hub=[];profiles=json.loads(Path('final_profile.json').read_text())
for i,r in enumerate(w):
 y=lambda k:float(r[k])
 assert int(y('index'))==i//2
 t=scenes[r['case'] if i>=96 else 'II_L_080'];side=r['side']
 for s0,j in enumerate('CD'):
  v=f[2*i+s0];a=loads[2*(i//2)+s0];assert a['arm']==j==v['j']
  A,V,N0,h,M,H=map(float,[a[k] for k in ('axial','tangent','N0','N_z','M_O_j','L')])
  N=N0+h*y('Pn');F=np.r_[-A,-V,N];G=np.r_[0,-M,-H*V]
  assert abs(y(j+'_Bb')+H*N-M)<1e-6 and abs(y(j+'n')-N)<1e-6
  p=np.array(v['s']);R=np.column_stack([np.zeros(len(p)),v['R']])
  moment=np.cross(np.outer(p,[1,0,0]),R)
  eF=np.linalg.norm((R.sum(0)-F)[1:]);eM=np.linalg.norm(G-moment.sum(0))
  assert max(eF,eM)<1e-6
  near=np.array([(H-108)*(-V),M-108*N])/28 if j=='C' else np.zeros(2)
  far=F[1:]-near
  if j=='C':
   for k in (20000,100000):
    angle=(.04+np.linalg.norm(near-far)/k)/28
    hub.append(dict(i=i,k=k,band=max(np.linalg.norm(near),np.linalg.norm(far)),hole=.09-11*angle,shoulder=.04-11*angle,head=.01-np.linalg.norm(F[1:])/(2*k)-2.5*angle))
  for n in [2,3]:
   U=basis(t,side,j)[:3,:3].T@place(t,j,n,side)[:3,:3]
   key=name(j,n)[2:]
   take=p>81 if n==2 else p<81
   centre=89 if n==2 else 73
   force=R[take].sum(0);tot=moment[take].sum(0);mid=tot-np.cross([centre,0,0],force)
   assert abs(np.linalg.norm(mid)/1000-y(j+str(n)+'M'))<1e-7
   axis=np.r_[np.cos(np.radians(60 if j=='C' else 65)),np.sin(np.radians(60 if j=='C' else 65)),0]
   arch=abs(axis@U.T@tot)
   assert arch<.0003
   R0=U.copy();R0[:,0]=[1.,0.,0.]
   R0[:,1]=unit(np.r_[0.,U[1:,1]]);R0[:,2]=np.cross(R0[:,0],R0[:,1])
   residual=abs(axis@R0.T@tot)
   assert residual<1e-6,(i,j,n,residual)
   audit.append(dict(i=i,key=key,N=eF,Nmm=eM,free_Nmm=residual,arch=arch))
   for fraction in [0,1]:
    L=(force+np.r_[-A*fraction,0.,0.])@U;B=tot@U
    X,Y,Z=L
    for d,x,th,wi in profiles[key][1:-1]:
     if d>72:continue
     mx,my,mz=B-np.cross([x,d,0],L)
     sig=abs(Y)/(th*wi)+6*abs(mx)/th/wi**2+6*abs(mz)/wi/th**2
     h1,b1=sorted((th,wi))
     # torsion by the smaller polar section of an inscribed circular bar as a comparison
     shear=abs(my)*16/(pi*h1**3)
     arms.append(dict(i=i,key=key,fraction=fraction,d=d,sig=sig,torsion=my/1e3,circle_shear=shear,screen=hypot(sig,sqrt(3)*shear)))
   up=99.107 if j=='C' else 87.6;length=4.974 if j=='C' else 5.8
   for frac in [0.,1.]:
    L=U.T@(force+np.r_[-A*frac,0.,0.]);B=U.T@tot-np.cross(up*axis,L)
    # projection pressure necessary bound for single bore if it alone transfers all transverse couple
    audit[-1]['up_'+str(int(frac))]=np.linalg.norm(B)/1000
    audit[-1]['need_'+str(int(frac))]=4*np.linalg.norm(B)/(5.1*length**2)
save('final_balance.csv',audit);save('final_stress.csv',arms);save('final_seat.csv',hub)
print('residual',*[max(r[k] for r in audit) for k in ('N','Nmm','free_Nmm')])
for key in profiles:
 for foot in [True,False]:
  sub=[r for r in arms if r['key']==key and (r['i']<96)==foot]
  print(key,foot,[(k,max((round(abs(r[k]),2),r['d'],r['i']) for r in sub)) for k in ['sig','screen']],*[round(max(r[k] for r in audit if r['key']==key and (r['i']<96)==foot),2) for k in ['up_0','up_1','need_1']])
print('seat',max(q['band'] for q in hub),*[min(q[k] for q in hub) for k in ['hole','shoulder','head']])
