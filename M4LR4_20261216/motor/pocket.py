from makeL import *
import hashlib
K=Path('E:/Paraxis/M4K2R11_20261216')
L=Path('E:/Paraxis/M4L_20261216')
def pocket(a,depth,w):
 t=math.radians(a)
 x=53-depth
 q=g.block(x,-36.1-w,-4,61-x,w*2,8)
 for z in [-4,4]:q=g.union(q,g.cyl(w,z,61-x,x,-36.1,(1,0,0)))
 return g.tx(q,xf(np.array([[cos(t),0,-sin(t)],[0,1,0],[sin(t),0,cos(t)]])))
def props(q):
 p=g.GProp_GProps();g.BRepGProp.VolumeProperties_s(q,p,1e-9);return np.array([p.Mass()*.0027,*p.CentreOfMass().Coord()])
def run():
 import OCP.ShapeUpgrade as u
 p=local[14]
 rows=[]
 save('stock',[p])
 for name,depth,w in [('P3',3,2),('P4',4,2.25)]:
  q=p
  for a in range(15,345,30):
   cut=pocket(a,depth,w)
   v=props(g.BRepAlgoAPI_Common(q,cut).Shape())[0]/.0027
   q=g.cut(q,cut)
   rows.append(dict(version=name,deg=a,removed_mm3=v,g=v*.0027))
  s=u.ShapeUpgrade_UnifySameDomain(q,True,True,False);s.Build();q=s.Shape()
  assert valid(q)[:2]==(1,True)
  save(name,[q])
  q=get(name+'.step')[0];assert valid(q)[:2]==(1,True)
  dm=props(p)[0]-props(q)[0]
  print(name,props(q),dm,8*dm,flush=True)
  print('err',dm-sum(v['g']for v in rows if v['version']==name),flush=True)
  assert abs(dm-sum(v['g']for v in rows if v['version']==name))<1e-5
  out10('map'+name+'.csv',[dict(key=s+'M'+j+'_1',T=(s+j),grams_saved=dm,**dict(zip('xyz',((A[s+j]@np.r_[props(p)[1:],1])[:3]*props(p)[0]-(A[s+j]@np.r_[props(q)[1:],1])[:3]*props(q)[0])/dm))) for s in 'LR'for j in '1234'])
 out10('pockets.csv',rows)
 out10('source.csv',[dict(source=str(k),SHA=hashlib.sha256(k.read_bytes()).hexdigest()) for k in [K/'K12S_local.step',L/'motors.json',L/'load/cases.csv',L/'mass/budget.csv']])
if __name__=='__main__':run()

