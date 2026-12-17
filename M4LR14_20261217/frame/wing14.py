from source14 import *
"""Single-wing rigid patch. Compression-only normal foundation and rotational springs."""
import numpy as np, csv
from itertools import product
def write(name,rows):
 with open(name+".csv","w",newline="") as f:
  w=csv.DictWriter(f,rows[0].keys());w.writeheader();w.writerows(rows)
T=float(next(r for r in csv.DictReader(open(base/"frame/wing.csv")) if r["tag"]=="RN")["T"])
def solve(style,band,move,k,K,q,n,detail=False,a=.62,b=.6,depth=.040,dx=.0525):
 w,ri,ro,off=1.9375,2.380,2.680,.0525
 d=w+dx
 tip=np.sqrt(2.245**2-d**2)
 top=tip if style=='R13' else a-move
 if band=="center": b=1.2;top=.6
 if band=="rear": top=b-a-move
 if band=="window":
  # Equal available support and shoulder windows, including relief
  top=tip; b=top+1.1
 h=b/n; y=top-b+h*(np.arange(n)+.5)
 # local pressure slopes expressed relative to x=2.25 mm
 lo1=np.sqrt(w*w-np.minimum(y+move,0)**2)+dx-2.25
 hi1=np.sqrt(2.245**2-y*y)-2.25
 lo2=np.sqrt(ri**2-y*y)+off-2.25
 hi2=np.sqrt(ro**2-y*y)+off-2.25
 assert min(hi1-lo1)>0 and min(lo2-hi1)>0 and max(hi2+2.25-dx)<3.15 and max(y)+move<3.45
 relief=depth*(np.abs(y+move)>a) if style=="R14" and band=="window" else np.zeros(n)
 def moments(a,b):
  l=(b-a)*h;x=(a+b)/2
  L=l.sum(); X=l@x; Y=l@y
  XY=(l*x)@y
  return np.array([[L,X,Y],[X,l@(x*x+(b-a)**2/12),XY],[Y,XY,l@(y*y)]])
 def evalface(lo,hi,z,ax,ay,cut):
  intercept=z+ay*y-cut
  u,v=lo,hi
  if ax>0:u=np.clip(-intercept/ax,lo,hi)
  elif ax<0:v=np.clip(-intercept/ax,lo,hi)
  else:v=np.where(intercept>0,hi,lo)
  J=k*moments(u,v)
  F=J@[z,ax,ay]
  if cut is not None:
   m=k*(v-u)*h*cut; F-=np.array([m.sum(),m@((v+u)/2),m@y])
  peak=k*np.maximum(0,intercept+ax*(v if ax>0 else u))
  return J,F,peak,u,v
 M1=moments(lo1,hi1); M2=moments(lo2,hi2)
 state=np.array([T/k/M1[0,0]-q*.001*y.mean(),T/k/M2[0,0],0.,0.])
 # positive angles increase back pressure and decrease shoulder pressure
 D1=np.array([[1.,0,0,0],[0,0,-1,0],[0,0,0,-1]])
 D2=np.array([[0.,1,0,0],[0,0,1,0],[0,0,0,1]])
 J0=np.diag([0.,0.,K,K])
 for it in range(40):
  A=evalface(lo1,hi1,state[0],-state[2],q*.001-state[3],relief)
  B=evalface(lo2,hi2,*state[1:],0.0)
  err=J0@state+D1.T@A[1]+D2.T@B[1]-np.array([T,T,0,0])
  if max(abs(err))<1e-9: break
  state-=np.linalg.solve(J0+D1.T@A[0]@D1+D2.T@B[0]@D2,err)
 assert max(abs(err))<1e-9
 row=dict(style=style,band=band,withdrawal=move,k=k,K=K,q_mrad=q,n=n,T=T,zA=state[0],zB=state[1],ax=state[2],ay=state[3],iter=it,maxResidual=max(abs(err)),Kax=K*state[2],Kay=K*state[3])
 row.update(a=a,b=b,depth=depth,dx=dx,ymin=top-b,ymax=top,reliefPeak=max(A[2][relief>0],default=0.))
 # max approach anywhere on outward half of the shoulder (radius bound).
 row['approachBound']=state[0]+max(2.25*state[2],-.005*state[2])+2.255*abs(.001*q-state[3])
 row["nominalP"]=T/M1[0,0]
 samples=[]
 for name,patch,M,lo,hi in [('A',A,M1,lo1,hi1),('B',B,M2,lo2,hi2)]:
  J,F,peak,u,v=patch
  keys='area active frac peak force cx cy'.split()
  row.update({name+'_'+key:val for key,val in zip(keys,[M[0,0],J[0,0]/k,J[0,0]/k/M[0,0],max(peak),F[0],2.25+F[1]/F[0],F[2]/F[0]])})
  if detail:
   for i in range(n):
    samples.append(dict(style=style,band=band,face=name,relief=relief[i] if name=="A" else 0,y=y[i],dy=h,xmin=lo[i]+2.25,xmax=hi[i]+2.25,u=u[i]+2.25,v=v[i]+2.25,pmax=peak[i]))
 return row,samples
def run():
 rows=[];mesh=[];samples=[];trials=[]
 old=list(csv.DictReader(open(base/'frame/balance.csv')))
 for (style,band),move,k,K,q in product([('R13','end'),('R14','end'),('R14','rear'),('R13','window'),('R14','window')],[0,.43],[5e4,2e5,5e5],[2e3,1e4,1e5],[-5.,0.,5.]):
  detail=move==0 and k==2e5 and K==1e4 and q==5.
  args=(style,band,move,k,K,q)
  a,s=solve(*args,2048,detail);samples.extend(s);rows.append(a)
  b,_=solve(*args,512)
  mesh.append(dict(case=len(rows),**{m:abs(a[m]-b[m]) for m in ['A_peak','B_peak','A_frac','B_frac','Kax','Kay']}))
  if detail:print(style,band,*[a[j] for j in ['A_peak','B_peak','A_area','nominalP','approachBound','reliefPeak']])
  if style=='R13' and band=='end':
   ref=next(r for r in old if r['style']=='R13' and r['band']=='end' and [float(r[j]) for j in ['withdrawal','k','K','q_mrad']]==[move,k,K,q])
   for j in ['A_peak','B_peak','A_force','B_force','Kax','Kay']: assert abs(a[j]-float(ref[j]))<1e-7
 write("balance",rows);write("mesh",mesh);write("sample",samples)
 print("max",max(a['maxResidual']for a in rows),{m:max(q[m]for q in mesh)for m in mesh[0]})
 for hw,move,q,b in product([.40,.50,.61,.62,.63,.70,.85],[0,.43],[-5.,-2.,0.,2.,5.,10.],[.3,.6]):
  for style in ['R13','R14']:
   r,_=solve(style,'end',move,2e5,1e4,q,2048,a=hw,b=b)
   trials.append(r)
 write('trials',trials)
if __name__=="__main__":run()
