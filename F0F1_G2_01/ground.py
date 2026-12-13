"""Support functions of the frozen W0 bands, hub and pin. SI."""
from flint import arb as A
import math,hashlib
import numpy as np
def require(q,msg):
 if not q: raise ValueError(msg)
def low(x):return math.nextafter(float(x.lower()),-math.inf)
def high(x):return math.nextafter(float(x.upper()),math.inf)
def pair(x):
 require(x.is_finite(),'ground nonfinite')
 return [low(x),high(x)]
def references(z):
 ref=np.asarray(z['rest'],dtype='<f8')
 assert hashlib.sha256(ref.tobytes()).hexdigest()=='2dc8ee86e2e501429e3f28f2b209756819853491f31c7ac69c6316e6b0043e5e'
 src=z['rest_source'];records=[]
 def unit(v):return v/(v@v).sqrt()
 def vec(v):return np.array([A(float(a)) for a in v],object)
 for i,side in enumerate('LR'):
  C,D,P,E,W,U=map(vec,src['points_mm'][i]);x=unit(E-C);n=-vec(src['normal'][i])
  y=unit(n-x*(x@n));Z=np.array([x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0]],object)
  axes=np.stack([x,y,Z],1)
  gap=high(max(abs(v).upper() for v in (axes-ref[i]).flat))
  assert gap<2e-12 and y[1]>0
  g=z['seeds'][side];stock=g['stock']
  assert stock['sole_frozen'][0][-3:]==[180,100,8] and stock['sole_frozen'][0][4]==-50
  assert len(g['board_poly_m'])==8 and g['sole_points']==[[0.,(1-2*i)*.03,-.03],[0.,-(1-2*i)*.03,-.03]]
  for eye in g['e']:
   v=vec(eye);a=unit(v)*A('.024')
   assert all(abs(t)<A('2e-14') for t in a-v)
  records.append(dict(side=side,ideal_axis_max_error=gap,normal_dot_x=pair(n@x),board_xy_m=g['board_poly_m']))
 return records
def prove(z,Ds,lo,hi):
 cert=[]
 for i,D in enumerate(Ds):
  X=D['xyz'];nz=D['n'][2];st=z['seeds']['LR'[i]]['stock']
  require(abs(nz)<1,'wheel axis')
  radial=(1-nz*nz).sqrt()
  bars=[]
  for label,j in [('main_tire',4),('hub',4),('aux_rotor',5),('aux_pin',5)]:
   for item in st[label]:
    if item[0]=='-':continue
    assert item[1:4]==['cyl',0,0] and item[5:8]==[0.,0.,1.]
    radius=A(float(item[-2]),1e-10)/1000
    if radius>A('.05'):
     assert abs(radius-A(z['des']['radius' if j==4 else 'aux_radius']))<A('1e-12')
    for t in (item[4],item[4]+item[-1]):
     h=X[j,2]+A(t)*nz/1000-radius*radial
     require(h>A('.00005'),'wheel ground')
     bars.append(dict(material=label,t_mm=t,z_m=pair(h)))
  cdp=[pair(q[2]) for q in X[:3]]
  require(min(u[0] for u in cdp)>.00695,'CDP')
  cert.append(dict(edges=bars,CDP_m=cdp,nz=pair(nz),centers_m=[pair(x[2]) for x in X[4:]],lowest_m=min(u['z_m'][0] for u in bars)))
 return dict(sides=cert,plate_bottom_mm=[[0,0],[5*(1-hi),5*(1-lo)]],plate_thickness_mm=8)
