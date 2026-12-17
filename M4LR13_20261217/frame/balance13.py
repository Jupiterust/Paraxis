"""Single-wing rigid patch. Compression-only normal foundation and rotational springs."""
import numpy as np, csv
from itertools import product
def write(name,rows):
 with open(name+".csv","w",newline="") as f:
  w=csv.DictWriter(f,rows[0].keys());w.writeheader();w.writerows(rows)
T=float(next(r for r in csv.DictReader(open("wing.csv")) if r["tag"]=="RN")["T"])
def solve(style,band,move,k,K,q,n,detail=False):
 w,ri,ro,off={"R11":(1.9375,2.375,2.575,.0475),"R12":(1.9325,2.375,2.675,.0475),"R13":(1.9375,2.380,2.680,.0525)}[style]
 dx=w-1.885; d=w+dx
 b,top=(1.2,.6) if band=="center" else (.6,np.sqrt(2.245**2-d**2))
 h=b/n; y=top-b+h*(np.arange(n)+.5)
 # local pressure slopes expressed relative to x=2.25 mm
 lo1=np.sqrt(w*w-np.minimum(y+move,0)**2)+dx-2.25
 hi1=np.sqrt(2.245**2-y*y)-2.25
 lo2=np.sqrt(ri**2-y*y)+off-2.25
 hi2=np.sqrt(ro**2-y*y)+off-2.25
 assert min(hi1-lo1)>0 and min(lo2-hi1)>0 and max(hi2+2.25-dx)<3.15 and max(y)+move<3.45
 def moments(a,b):
  l=(b-a)*h;x=(a+b)/2
  L=l.sum(); X=l@x; Y=l@y
  XY=(l*x)@y
  return np.array([[L,X,Y],[X,l@(x*x+(b-a)**2/12),XY],[Y,XY,l@(y*y)]])
 def evalface(lo,hi,z,ax,ay):
  intercept=z+ay*y
  u,v=lo,hi
  if ax>0:u=np.clip(-intercept/ax,lo,hi)
  elif ax<0:v=np.clip(-intercept/ax,lo,hi)
  else:v=np.where(intercept>0,hi,lo)
  J=k*moments(u,v)
  F=J@[z,ax,ay]
  peak=k*np.maximum(0,intercept+ax*(v if ax>0 else u))
  return J,F,peak,u,v
 M1=moments(lo1,hi1); M2=moments(lo2,hi2)
 state=np.array([T/k/M1[0,0]-q*.001*y.mean(),T/k/M2[0,0],0.,0.])
 # positive angles increase back pressure and decrease shoulder pressure
 D1=np.array([[1.,0,0,0],[0,0,-1,0],[0,0,0,-1]])
 D2=np.array([[0.,1,0,0],[0,0,1,0],[0,0,0,1]])
 J0=np.diag([0.,0.,K,K])
 for it in range(40):
  A=evalface(lo1,hi1,state[0],-state[2],q*.001-state[3])
  B=evalface(lo2,hi2,*state[1:])
  err=J0@state+D1.T@A[1]+D2.T@B[1]-np.array([T,T,0,0])
  if max(abs(err))<1e-9: break
  state-=np.linalg.solve(J0+D1.T@A[0]@D1+D2.T@B[0]@D2,err)
 assert max(abs(err))<1e-9
 row=dict(style=style,band=band,withdrawal=move,k=k,K=K,q_mrad=q,n=n,T=T,zA=state[0],zB=state[1],ax=state[2],ay=state[3],iter=it,maxResidual=max(abs(err)),Kax=K*state[2],Kay=K*state[3])
 samples=[]
 for name,patch,M,lo,hi in [('A',A,M1,lo1,hi1),('B',B,M2,lo2,hi2)]:
  J,F,peak,u,v=patch
  keys='area active frac peak force cx cy'.split()
  row.update({name+'_'+key:val for key,val in zip(keys,[M[0,0],J[0,0]/k,J[0,0]/k/M[0,0],max(peak),F[0],2.25+F[1]/F[0],F[2]/F[0]])})
  if detail:
   for i in range(n):
    samples.append(dict(band=band,face=name,y=y[i],dy=h,xmin=lo[i]+2.25,xmax=hi[i]+2.25,u=u[i]+2.25,v=v[i]+2.25,pmax=peak[i]))
 return row,samples
rows=[];mesh=[];samples=[]
for args in product(['R11','R12','R13'],['center','end'],[0,.43],[5e4,2e5,5e5],[2e3,1e4,1e5],[-5.,0.,5.]):
 detail=args[0]=='R13' and args[2:]==(0,2e5,1e4,5.)
 a,s=solve(*args,2048,detail);samples.extend(s);rows.append(a)
 b,_=solve(*args,512)
 mesh.append(dict(case=len(rows),**{m:abs(a[m]-b[m]) for m in ['A_peak','B_peak','A_frac','B_frac','Kax','Kay']}))
 if detail or (args[2:]==(0,2e5,1e4,0.) and args[0]=='R13'):print(a)
write("balance",rows);write("mesh",mesh);write("sample",samples)
print("max",max(a['maxResidual']for a in rows),{m:max(q[m]for q in mesh)for m in mesh[0]})

