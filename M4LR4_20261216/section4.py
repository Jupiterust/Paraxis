from solver import *
from solve4 import stepbeam,depth
z=np.load('Rsol.npz');D=z['D'];X=z['nodes'];f=z['ear'];T=f[:,:,:,:,2,:];ff=f[:,:,:,:,:2,:]
print('pin pair T',abs(T.sum(3)).max())
for x,r in [(61,3),(62.5,2.2)]:
 a=abs(ff.sum(axis=2)[:,:,:,0])/(12*r)+abs((66.5-x)*ff[:,:,0,:,1]+(77.5-x)*ff[:,:,1,:,1])/(24*r)+abs((66.5-x)*T[:,:,0]+(77.5-x)*T[:,:,1])/(2*r*r)
 print('neck',x,a.max(),np.unravel_index(a.argmax(),a.shape))
rows=[];ns=(len(X)-8)//2
for i,ang in enumerate([110,170]):
 a=math.radians(ang);V=np.array([[0,1,0],[-math.sin(a),0,math.cos(a)],[math.cos(a),0,math.sin(a)]])
 stations=[X[8+j,1] for j in range(ns) if np.min(abs(X[:8,1]-X[8+j,1]))<1.01 and abs(X[8+j,1])>1]
 assert len(stations)==8
 for j in range(ns-1):
  k=8+i*ns+j
  y,Y=X[k:k+2,1];mid=(y+Y)/2
  thick=min(abs(mid-s)for s in stations)<=8 or abs(abs(mid)-88)<=6
  R=stepbeam(Y-y,a,depth(mid))[0]@D[6*k:6*k+12]
  for side,p in enumerate([y,Y]):
   N,U,W=V@R[side*6:side*6+3];M,Mt,Mn=V@R[side*6+3:side*6+6]
   hole=min(abs(p-s)for s in stations)<.01
   # section axes y,t,n. remove four wall rectangles n +/-5.5
   d=22;w=26-2*depth(p);h=1.5-depth(p)
   Ah=4*6.02*h if hole else 0
   A=d*w-20.4*23-Ah
   It=(w*d**3-23*20.4**3)/12-Ah*(5.5**2+6.02**2/12)
   In=(d*w**3-20.4*23**3)/12-Ah*((w/2-h/2)**2+h**2/12)
   stress=abs(N)/A+abs(Mt)*11/It+abs(Mn)*w/2/In
   rows.append(dict(deg=ang,y=p,section='net' if hole else 'land' if thick else ('ramp' if 0<depth(p)<.7 else 'lean'),area=A,It=It,In=In,normal=stress.max(),ctrl=stress.argmax(),torsion=np.max(abs(M))))
wr('section',rows)
for kind in ['net','land','lean','ramp']:
 print(max((q for q in rows if q['section']==kind),key=lambda x:x['normal']))

