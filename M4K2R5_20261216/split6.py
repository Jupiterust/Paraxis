from core6 import *
# parallel bands; B load acts 1.9 mm in front of the PCD64 face.
from math import sin,cos,radians
X=np.array([[32*cos(radians(t)),0.,32*sin(radians(t))]for t in range(10,360,40)])
s=readcsv(P/'final.csv');a=readcsv('interfaces.csv')
res=[];e=np.array([0,1,0])
for idx,(h,j,l,f,F0,M0) in enumerate(loads()):
 m=mnum(j,l);side=s[h]['side'];t=scenes['II_L_080' if h<96 else s[h]['case']]
 U=ms(t,side,m,phase[m])[:3,:3].T@ms(t,side,m,phase[m],spin=True)[:3,:3]
 F=U@F0;M=U@M0
 V=F.copy();V[1]=0;R1=(21*V-np.cross(e,M))/18
 R=np.linalg.norm(R1)
 for gap in [0,2,5,10,40]:
  q=3.8/5.6*max(0,R-99*gap)
  Q=q*R1/R if R else R1
  G=F-Q;H=M+4*np.cross(e,F)-1.9*np.cross(e,Q)
  b=G/9+np.cross([0,H[1],0],X)/(9*32**2)
  b[:,1]+=2*(H[2]*X[:,0]-H[0]*X[:,2])/(9*32**2)
  assert np.linalg.norm(b.sum(0)+Q-F)<1e-6 and np.linalg.norm(np.cross(X,b).sum(0)+1.9*np.cross(e,Q)-4*np.cross(e,F)-M)<1e-6
  v=max(abs(b[:,1])+np.linalg.norm(b[:,::2],axis=1)/.18)
  if gap in (0,40):assert abs(v-float(a[idx]['fullP' if not gap else 'frontP18']))<1e-6
  res.append(dict(i=h,m=m,share=f,group=flag(h),gap_um=gap,R=R,RB=q,shoulder_Nmm=1.9*R-2.8*q,P18=v))
save6('split.csv',res)
for cat in ['foot','Q1','450','challenge']:
 for t in [0,2,5,10,40]:
  z=[p for p in res if p['group']==cat and p['gap_um']==t]
  v=max(z,key=lambda q:q['P18'])
  print(cat,t,round(v['P18'],3),v['i'],v['m'],v['share'],round(v['RB'],3))
