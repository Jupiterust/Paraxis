from base7 import *
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCP.gp import gp_Pln
def area(a):
 g1=g.GProp_GProps();g.BRepGProp.SurfaceProperties_s(a,g1,1e-8);return g1.Mass()
def plane(v,s,y):
 pl=BRepBuilderAPI_MakeFace(gp_Pln(g.gp_Pnt(0,y,0),g.gp_Dir(0,1,0)),-90,90,-90,90).Face()
 return area(share(share(s,pl),share(v,pl)))
full=assembly();u=readmotor()
for fn in ('P7W','P7'):
 arr=get(fn+'.step')
 xx={str(n):w for n,w in enumerate(arr)}
 xx.update(plate=u[1],K05D=g.read(d5/'direct.step'),output=full[52],front=full[41],needle=full[42],rotor1=full[59],rotor2=full[60],mag=full[40],nine=g.compound([full[k] for k in [3,*range(114,122)]]))
 o=[]
 for l,t in combinations(xx,2):
  if not l.isnumeric():continue
  x=xx[l];y=xx[t]
  a,b=g.box(x),g.box(y)
  r=max(max(a[j]-b[j+3],b[j]-a[j+3]) for j in range(3))
  if r>.21:continue
  h=V(share(x,y));o.append(dict(A=l,B=t,V=h))
  if h>1e-6:print(l,t,h,flush=True)
 print(fn,'pairs',len(o),max(r['V'] for r in o),flush=True)
 tab(fn+'audit.csv',o)
 for i,q in enumerate(arr[14:]):
  print(i,vol(q)-V(share(q,u[2])),plane(arr[0],q,-4.5),plane(u[1],q,-32.1),flush=True)
 for dy in (0,.12,.25,.5,1,2,4,6,10,16,24,30):
  h=V(share(arr[1],g.tx(arr[0],xf(np.eye(3),[0,dy,0]))));print('travel',dy,h,flush=True)
 for v,dy,y in [(arr[0],.12,-4.5),(u[1],-.12,-32.1)]:
  b=g.tx(arr[1],xf(np.eye(3),[0,dy,0]))
  print('stop',dy,plane(v,b,y),V(share(b,v)),flush=True)

