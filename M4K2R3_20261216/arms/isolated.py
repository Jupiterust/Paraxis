from arm4 import *
from alt4 import mk4 as alt
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace as Face
from OCP.gp import gp_Pln
from reinforce import rib
def write(f,a):
 with open(f,'w',encoding='utf-8-sig',newline='')as stream:
  w=csv.DictWriter(stream,fieldnames=list(a[0]));w.writeheader();w.writerows(a)
fl=readcsv(K3/'flange.csv')
secs=[];rows=[];wei=[]
def stress(tag,j,fn):
 v=fn(j,2);s=g.tx(v,np.linalg.inv(flat(j)));mask='C'==j
 wei.append(dict(tag=tag,j=j,grams=g.mass(v)*.0027))
 forces=[];mom=[]
 use=[r for r in fl if r['j']==j]
 for i in (2,3):
  U=np.linalg.inv(frameM(ref,'L',j,i)@flat(j))@ms(ref,'L',mnum(j,i),phase[mnum(j,i)])
  q=U[:3,:3];center=U[:3,3]-.5*q[:,1]
  for r in use:
   if int(r['k'])!=i:continue
   F=q@np.array([float(r['F'+z]) for z in 'xyz'])
   M=q@np.array([float(r['M'+z]) for z in 'xyz'])*1000+np.cross(center,F)
   forces.append(F);mom.append(M)
 use=sorted(use,key=lambda r:r['k']);F=np.array(forces);M=np.array(mom)
 for x in np.arange(54.5,60.51,.25):
  p=Face(gp_Pln(gp_Pnt(x,0,0),g.gp_Dir(1.,0.,0.)),-170.,170.,-170.,170.).Face()
  r=g.BRepAlgoAPI_Common(p,s);b=g.GProp_GProps()
  assert r.IsDone()
  sl=min(g.walk(r.Shape(),g.TopAbs_FACE),key=lambda f:g.box(f)[1]);g.BRepGProp.SurfaceProperties_s(sl,b,1e-8)
  lo,hi=g.box(sl)[1:3],g.box(sl)[4:6]
  count=len(list(g.walk(r.Shape(),g.TopAbs_FACE)))
  y,z=b.CentreOfMass().Coord()[1:];I=b.MatrixOfInertia()
  assert abs(I.Value(2,3))<.01
  S=b.Mass();Zy=I.Value(2,2)/max(hi[1]-z,z-lo[1]);Zz=I.Value(3,3)/max(hi[0]-y,y-lo[0])
  m=M-np.cross([x,y,z],F)
  sig=abs(F[:,0])/S+abs(m[:,1])/Zy+abs(m[:,2])/Zz
  secs.append(dict(tag=tag,j=j,x=x,n=count,area=S,y=y,Zy=Zy,Zz=Zz,max_sig=max(sig)))
  for k,val in enumerate(sig):rows.append(dict(tag=tag,j=j,x=x,n=count,i=use[k]['i'],k=use[k]['k'],f=use[k]['share'],sigma=val))
 print(tag,j,wei[-1],[(v['x'],v['n'],round(v['max_sig'],1)) for v in secs if v['j']==j and v['tag']==tag],flush=True)
if __name__=='__main__':
 for tag,fn in [('K04',mk4),('alt4',alt)]:
  for j in 'D':stress(tag,j,fn)
 write('isolatedsect.csv',secs);write('isolatedstress.csv',rows);write('isolatedweight.csv',wei)
