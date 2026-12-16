from core9 import *
def parts8():return get("shop/P9E.step")
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCP.gp import gp_Pln
from collections import defaultdict
o,R,_=frame(ref,'L')
def localstep():
 b=list(g.walk(g.read(old/'K05.step'),g.TopAbs_SOLID));p=readcsv(old/'K05_parts.csv');assert len(b)==len(p)==88
 return {w['key']:g.tx(v,xf(R,o)) for w,v in zip(p,b)}
arm=Path('K09_arms.step') if Path('K09_arms.step').exists() and '--base' not in __import__('sys').argv else k8/'K08_arms.step'
prefix='before' if arm.is_absolute() else 'after'
a=localstep()
for key,sh in zip(['BC2','BC3','BD2','BD3'],get(arm)):a[key]=g.tx(sh,xf(R,o))
raw=json.loads((P/'final.json').read_bytes());aff=readcsv(K/'shaft/affine.csv');labels=readcsv(P/'final.csv')
out=[];test=[];dies=[];rmax=[]
for j in 'CD':
 for i in (2,3):
  Q=frameM(ref,'L',j,i)@flat(j)
  st=g.tx(a['B'+j+str(i)],np.linalg.inv(Q))
  tang=[]
  for h,l,k,f,F,M in loads():
   if l!=j or i!=k:continue
   q=labels[h];t=scenes['II_L_080' if h<96 else q['case']];side=q['side'];index=int(j=='D')
   U=basis(t,side,j)[:3,:3]
   v=raw[2*h+index];X=np.array(v['s']);B=np.column_stack((np.zeros(len(X)),v['R']));take=X>81 if i==2 else X<81
   force=U@(B[take].sum(0)-[f*float(aff[2*(h//2)+index]['axial']),0.,0.])
   moment=U@np.cross([1,0,0],(X[take]@B[take]))
   pose=frameM(t,side,j,i)@flat(j);D=pose[:3,:3].T
   m=ms(t,side,mnum(j,i),phase[mnum(j,i)],spin=True)
   assert np.linalg.norm(m[:3,:3]@F-force)<1e-6
   assert np.linalg.norm(m[:3,:3]@M+np.cross(m[:3,3]-pose[:3,3]-.5*m[:3,1],force)-moment)<1e-6
   tang.append((h,f,D@force,D@moment))
  # actual STEP section properties. Scan contiguous root and lowest-y D flank separately
  F=np.array([r[2] for r in tang]);M=np.array([r[3] for r in tang])
  for x in [6.3,7,7.9,8.4,8.5,8.6,8.9,9,9.2,9.4,9.6,9.8,10,10.2,10.26,10.29,10.31,10.34,10.4,10.5,10.56,10.65,10.8,11,11.1,11.5,11.9,12.2,12.5,12.6,12.7,12.8,12.9,13.,13.1,13.2,13.3,13.4,13.5,13.6,14.1,14.6,14.9,15.25,15.75,16.25,16.55,16.85,17.1,17.3,17.8,18.1,18.4,18.65,18.9,19.05,19.24,19.26,19.6,19.9,20.19,20.5,21.4,22.01,22.99,23.1,26,30,35,40,45,48.9,49.1,50.9]+([] if j=='C' else list(np.arange(54.5,60.51,.25))):
   p=BRepBuilderAPI_MakeFace(gp_Pln(g.gp_Pnt(x,0,0),g.gp_Dir(1,0,0)),-160.,160.,-160.,160.).Face()
   v=g.BRepAlgoAPI_Common(st,p);assert v.IsDone()
   faces=list(g.walk(v.Shape(),g.TopAbs_FACE));face=min(faces,key=lambda fac:g.box(fac)[1]) if x>=54 else v.Shape()
   b=g.GProp_GProps();g.BRepGProp.SurfaceProperties_s(face,b,1e-9)
   Y,Z=b.CentreOfMass().Coord()[1:];A=b.Mass();box=g.box(face)
   I=b.MatrixOfInertia();mat=np.array([[I.Value(3,3),-I.Value(2,3)],[-I.Value(2,3),I.Value(2,2)]])
   mm=M-np.cross([x,Y,Z],F);c=np.stack([-mm[:,2],mm[:,1]],axis=1)@np.linalg.inv(mat)
   sig=abs(F[:,0])/A+abs(c)@np.array([max(box[4]-Y,Y-box[1]),max(box[5]-Z,Z-box[2])])
   for case in ['foot','challenge','normal']:
    sel=[m for m,(h,*_) in enumerate(tang) if (flag(h) if flag(h) in ('foot','challenge') else 'normal')==case]
    u=max(sel,key=lambda m:sig[m])
    out.append(dict(j=j,i=i,r=x,n=len(faces),area=A,group=case,h=tang[u][0],share=tang[u][1],sig=sig[u]))
  x=min(pair(j))
  for k,T in [('A',frameS(ref,'L',j,i)),('B',frameM(ref,'L',j,i))]:
   shape=g.tx(a[k+j+str(i)],np.linalg.inv(T))
   for n,b in [('insert',ax(x-45,x-3.35,6.8)),('tail',ax(x+31.4,x+47,7.2)),('blank',ax(x+29.75,x+33.6,5)),('support',ax(x-15,x-5,6.7))]:
    dies.append(dict(j=j,i=i,k=k,n=n,gap=g.dist(shape,b)))
out9(prefix+'.csv',out);out9(prefix+'_die.csv',dies)
for j in 'CD':
 for lo,hi in [(6,10.29),(10.31,17.1),(17.1,23),(19,23),(23,51),(54,61)]:
  if lo>51 and j=='C':continue
  print(j,lo,[(case,round(max((r['sig'],float(r['r']))for r in out if r['group']==case and r['j']==j and lo<=r['r']<=hi)[0],2),max((r['sig'],float(r['r']))for r in out if r['group']==case and r['j']==j and lo<=r['r']<=hi)[1])for case in ('foot','normal','challenge')])
print('tool',min(dies,key=lambda r:r['gap']))



