from core6 import *
from math import pi
from itertools import product
def groupA(n,r,phi):
 a=np.radians(phi+np.arange(n)*360/n);X=r*np.stack([np.cos(a),np.zeros(n),np.sin(a)],1)
 G=np.vstack([np.tile(np.eye(3),n),np.hstack([np.cross(v,np.eye(3)).T for v in X])])
 return G,np.linalg.pinv(G)
models={'front':groupA(9,32,10),'shell':groupA(6,53,0),'direct':groupA(6,50,30)}
def query(tag,F,M):
 G,L=models[tag];z=np.r_[F,M];Q=L@z;assert np.linalg.norm(G@Q-z)<1e-6
 Y=abs(Q[1::3]);V=np.hypot(Q[0::3],Q[2::3])
 return max(Y),max(V),max(Y+V/.18)
s=readcsv(P/'final.csv');paths=readcsv('path/load6.csv');loads5=readcsv(old/'loads5.csv');pre=readcsv('joint/preload.csv')
o=[];x=[0,1,0];A=math.pi*(22**2-10.3**2-6*2.15**2)-3*(4.96*4.46-(4-math.pi)*.4**2)
I=math.pi/4*(22**4-10.3**4-6*2.15**4)-3*math.pi*16**2*2.15**2-1.5*(4.96*4.46)*(17.4**2+(4.96**2+4.46**2)/12)
C=16*22*A/I;loss=max(2*C,1+3**.5*C,2+C,3)/3
for idx,(h,j,l,f,F0,M0)in enumerate(loads()):
 m=mnum(j,l);side=s[h]['side'];t=scenes['II_L_080' if h<96 else s[h]['case']]
 U=ms(t,side,m,phase[m])[:3,:3].T@ms(t,side,m,phase[m],spin=True)[:3,:3]
 F=U@F0;M=U@M0
 V=F.copy();V[1]=0;R1=(21*V-np.cross(x,M))/18;R2=V-R1
 r=loads5[idx];cat=flag(h);assert (int(r['m']),int(r['i']),int(r['share']))==(m,h,f)
 assert np.linalg.norm(np.cross(x,-3*R1-21*R2)-M+[0,M[1],0])<1e-7
 assert max(abs(np.linalg.norm(u)-float(r[n]))for u,n in [(R1,'frontR'),(R2,'rearR')])<1e-6
 B=np.linalg.norm((M-np.cross(x,F))[::2]);T=abs(M[1]);P0=(abs(F[1])+22*A*B/I+(np.linalg.norm(V)+11*A*T/I)/.18)/6/.85/(1-.05*loss)
 a=dict(i=h,m=m,f=f,group=cat,pre=P0,Fy=F[1],R=np.linalg.norm(R1))
 for i,(key,depth) in enumerate([('front',4.5),('shell',32.1),('direct',40.1)]):
  out=query(key,F,M+(depth-.5)*np.cross(x,F))
  p=paths[3*idx+i];assert (int(p['i']),int(p['m']),int(p['share']),p['p'])==(h,m,f,key)
  assert max(abs(u-float(p[n]))for u,n in zip(out,('N','S','P18')))<1e-6
  for n,u in zip(('N','S','P18'),out):a[key+n]=u
 for q in (0,1.9/2.8):
  Q=q*R1;G=F-Q;H=M+4*np.cross(x,F)-np.cross([0,1.9,0],Q)
  z=query('front',G,H)
  assert np.linalg.norm(H+1.9*np.cross(x,Q)-4*np.cross(x,G+Q)-M)<1e-7
  if q:
   a.update(fullN=z[0],fullS=z[1],fullP=z[2],lateral=np.linalg.norm(G[::2]))
  else:assert abs(z[2]-a['frontP18'])<1e-6
 o.append(a)
save6('interfaces.csv',o)
for cat in ['foot','Q1','450','challenge']:
 sub=[r for r in o if r['group']==cat]
 p=next(z for z in pre if z['group']==cat and z['face']=='U' and float(z['mu'])==.18 and float(z['eta'])==.85 and float(z['scatter'])==.05)
 assert abs(float(p['init'])-max(q['pre'] for q in sub))<1e-6
 print(cat,{k:round(float(max(z[k]for z in sub)),3) for k in list(o[0])[4:]},'control',max(sub,key=lambda x:x['fullP'])['i'])
# independent replay of unilateral contact and angular equilibrium
v=[]
for p in readcsv('seat/partial.csv'):
 k,rho,delta,d,ang,h,R=[float(p[q])*factor for q,factor in zip(['k','rho','delta_um','delta_center_um','tilt_mrad','dx','R'],[1,1,.001,.001,.001,1,1])]
 y=np.arange(round(5.6/h))*h-2.8+h*.5
 p1=np.maximum(d+ang*y-(y>-1)*delta,0)*k*np.where(y>-1,rho,1)
 assert max(abs(p1.sum()*55*h-R),abs(p1@y*55*h),abs(max(p1[y>-1])-float(p['PB_MPa'])),abs(max(p1[y<-1])-float(p['PA_MPa'])))<1e-6
# replay sampled key wrench and contact law
for y in readcsv('joint/witness.csv'):
 d=np.array([float(y['dx']),float(y['dz'])]);ang=float(y['theta_rad']);err=np.array(list(product([-.005,.005],repeat=3))[int(y['pitch_corner'])])
 z=np.array([0.,0.]);t=0
 for j,v in enumerate(np.radians([90,210,330])):
  a=np.array([np.sin(v),-np.cos(v)])
  for l,r in enumerate((16.5,18.3)):
   u=d@a+r*ang-err[j];f=40000*math.copysign(max(0,abs(u)-.03),u)
   assert abs(f-float(y['f'+str(2*j+l+1)]))<1e-6
   z+=f*a;t+=r*f
 assert np.linalg.norm(z+20000*d-[float(y['Fx']),float(y['Fz'])])<1e-6 and abs(t-float(y['My']))<1e-6
print('load, seat, preload, witnesses pass')

