from path6 import *
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCP.gp import gp_Pln
a=get('P6F.step')[0]
def plane(y):
 return BRepBuilderAPI_MakeFace(gp_Pln(g.gp_Pnt(0,y,0),g.gp_Dir(0,1,0)),-90,90,-90,90).Face()
def prop(q):
 z=g.GProp_GProps();g.BRepGProp.SurfaceProperties_s(q,z,1e-9);return z
section=share(plane(-12),a)
seats=list(g.walk(section,g.TopAbs_FACE))
print('count',len(seats),flush=True)
params=[]
for s in seats:
 q=prop(s);x,y,z=q.CentreOfMass().Coord();I=q.MatrixOfInertia()
 H=np.array([[I.Value(3,3),-I.Value(1,3)],[-I.Value(1,3),I.Value(1,1)]])
 b=g.box(s);ext=np.array([max(b[3]-x,x-b[0]),max(b[5]-z,z-b[2])])
 j=round(math.atan2(z,x)*3/pi)%6
 params.append((j,x,z,q.Mass(),np.linalg.inv(H),ext,np.linalg.eigvalsh(H)[0]))
params.sort(key=lambda v:v[0]);print(*[(z[0],z[1],z[2],z[3],z[-1])for z in params])
assert len(params)==6
L=23.6
U=readcsv(d5/'loads5.csv');V=readcsv(d5/'directload.csv');labels=readcsv(P/'final.csv')
res=[];subset=[]
for idx,(h,j,l,k,F,M) in enumerate(loads()):
 m=mnum(j,l);s=labels[h]['side'];t=scenes[labels[h]['case'] if h>=96 else 'II_L_080']
 T=ms(t,s,m,phase[m])[:3,:3].T@ms(t,s,m,phase[m],spin=True)[:3,:3]
 F=T@F;M=T@M
 for tag,n,r,ph,depth in [('front',9,32,10,4.5),('shell',6,53,0,32.1),('direct',6,50,30,40.1)]:
  P0=M+np.cross([0,depth-.5,0],F)
  az=np.radians(np.arange(n)*360/n+ph)
  X=r*np.stack([np.cos(az),0*az,np.sin(az)],axis=1)
  Q=F/n+np.cross([0,P0[1],0],X)/(n*r*r)
  Q[:,1]+=2*(P0[2]*X[:,0]-P0[0]*X[:,2])/(n*r*r)
  assert np.linalg.norm(Q.sum(0)-F)<1e-7 and np.linalg.norm(np.cross(X,Q).sum(0)-P0)<1e-7
  Y=abs(Q[:,1]);S=np.linalg.norm(Q[:,::2],axis=1)
  for nm,peak in [('Y',max(Y)),('V',max(S))]:
   check0=float(V[2*idx][nm]if tag=='direct'else U[idx][tag+nm]);assert abs(check0-peak)<1e-6
  res.append(dict(i=h,m=m,share=k,case=flag(h),p=tag,N=max(Y),S=max(S),P12=max(Y+S/.12),P18=max(Y+S/.18),P25=max(Y+S/.25)))
  if tag=='shell':
   for id,x,z,A,inv,ext,Imin in params:
    Fx,Fy,Fz=Q[id];b=np.cross(X[id]-[x,L,z],Q[id])
    c=inv@[b[2],-b[0]];U0=abs(Fy)/A+abs(c)@ext
    delta=S[id]*L**3/(3*69000*Imin)
    subset.append(dict(i=h,m=m,share=k,case=flag(h),ear=id,N=abs(Fy),S=S[id],stress=U0,disp=delta,p0=Y[id]+S[id]/.18))
tab('load6.csv',res);tab('ear6.csv',subset)
for t0 in ['foot','Q1','450','challenge']:
 for t1 in ('front','shell','direct','ear'):
  r=[q for q in (subset if t1=='ear' else res) if q['case']==t0 and (t1=='ear'or q['p']==t1)]
  print(t0,t1,*[(k,round(max(float(q[k]) for q in r),4))for k in list(r[0])[5:]])

