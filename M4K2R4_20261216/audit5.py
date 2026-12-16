from datum import *
from math import pi
ls=readcsv(P/'final.csv');ey=np.array([0,1.,0]);rows=[]
A=pi*(22**2-10.3**2-6*2.15**2)
I=pi/4*(22**4-10.3**4-6*2.15**4)-3*pi*16**2*2.15**2
c=16*22*A/I
loss=max(2*c,1+3**.5*c,2+c,3)/3
def skew(v):return np.cross(v,np.eye(3)).T
systems=[]
for name,y,r,n,ph in [('shell',32.1,53,6,0),('plate',40.1,53,6,0),('frame',42.6,42,6,0),('front',4.5,32,9,10)]:
 x=np.deg2rad(np.arange(n)*360/n+ph)
 H=np.vstack([np.tile(np.eye(3),n),np.hstack([skew(q) for q in r*np.stack([np.cos(x),0*x,np.sin(x)],1)])])
 systems.append((name,y,np.linalg.pinv(H)))
b=readcsv('bearing/loads.csv');p=readcsv('plate/loads.csv')
for idx,(h,j,k,f,F,M) in enumerate(loads()):
 m=mnum(j,k);s=ls[h]['side'];t=scenes[ls[h]['case'] if h>=96 else 'II_L_080']
 U=ms(t,s,m,phase[m])[:3,:3].T@ms(t,s,m,phase[m],spin=True)[:3,:3]
 M1=M-np.cross(ey,F);V=np.linalg.norm(F[::2]);N=abs(F[1]);T=abs(M[1]);B=np.linalg.norm(M1[::2])
 res=np.linalg.solve([[1,1],[4,22]],np.stack([F[::2],np.cross(ey,M1)[::2]]))
 assert all(int(b[idx][z])==v for z,v in [('m',m),('i',h),('share',f)])
 assert np.max(abs(res-np.array([float(b[idx][q])for q in ['R1x','R1z','R2x','R2z']]).reshape(2,2)))<1e-7
 r=dict(i=h,j=j,m=m,share=f,group=flag(h),frontR=np.linalg.norm(res[0]),rearR=np.linalg.norm(res[1]),newB=B/1000,absT=T/1000)
 seal=(N+B*A*22/I)/6;hold=seal+(V+T*A*11/I)/(.18*6)
 r.update(seal=seal,stick=hold,init85=hold/(.85*(1-.05*loss)),loss1600=hold-1600*.75*(1-.05*loss),loss2000=hold-2000*.85*(1-.05*loss))
 for z,(q,y,L) in enumerate(systems):
  a=(L@np.r_[U@F,U@(M1+np.cross((y+.5)*ey,F))]).reshape(-1,3)
  for key,w in [('Y',max(abs(a[:,1]))),('V',max(np.linalg.norm(a[:,::2],axis=1)))]:
   r[q+key]=w
   if z<3:assert abs(w-float(p[idx*3+z][key]))<1e-7
 for tol in [.002,.005]:
  D=T/18.25;peak=min(D,(D+4*80000*tol)/3)
  r['key'+str(int(1000*tol))]=peak
 rows.append(r)
save5('loads5.csv',rows)
print('area,I,loss',A,I,loss)
for cat in ['foot','Q1','450','challenge']:
 sub=[r for r in rows if r['group']==cat];print(cat,len(sub),{q:round(float(max(v[q] for v in sub)),3)for q in list(sub[0])[5:]},[sum(int(x[v]>0)for x in sub) for v in ('loss1600','loss2000')])
 q=next(y for y in readcsv('torque/centered.csv') if y['K']=='80000' and y['tol']=='0.005' and y['group']==cat)
 assert abs(float(q['peak'])-max(x['key5']for x in sub))<1e-6
for src1 in [k4/'K04_parts.csv',d5/'K05_parts.csv']:
 rr=readcsv(src1);print(src1,sum(float(q['grams']) for q in rr),{c:sum(float(q['grams'])for q in rr if q['key'][0]==c)for c in 'BMRS'})
assert all(float(x['volume'])<1e-6 for x in readcsv('pairs.csv'))
assert min(float(x['d'])for x in readcsv('K05_fit.csv'))>0
for tag in ['C','D']:
 for file in [k4/'actual.csv',d5/'actual.csv']:
  r=readcsv(file)
  print(tag,file.name,[round(max(float(x['sig'])for x in r if x['group']=='challenge' and x['j']==tag and abs(float(x['r'])-a)<.001),2)for a in (19.9,20.19,20.5,21.4)])
print('delta',max(abs(float(x['delta']))for x in readcsv('K05_compare.csv')))

