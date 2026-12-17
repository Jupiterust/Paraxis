"""Rigid sweep after losing one band, with trial elastic radial expansion. Local mm."""
import sys
sys.path.insert(0,'hub')
from hub10 import *
from scipy.spatial.transform import Rotation
h=80.58
parts=loadpair('hub/J10')
o,a,mat=frame('L','C')
halves=[g.tx(parts['LC_half'+str(i)],np.linalg.inv(mat))for i in [1,2]]
rows=[];bounds=[]
for dr in (0.,.005,.010,.015,.020,.05):
 for deg in (1.,1.1,1.2,1.25,1.30,1.35,1.4,1.45,1.5):
  cs=np.cos(np.deg2rad(deg));sn=np.sin(np.deg2rad(deg))
  # min global radius of the tilted tube, max axial excursion, min rise above a tab
  bounds.append(dict(dr=dr,deg=deg,bottom=(9.30+dr)*cs-.175*sn-9.30,
       lip=.44-(9.90+dr)*sn-.175*cs,
       tab=.005+9.30*sn/cs-.175/cs))
out10('escapeBound.csv',bounds)
def sample(q,n,stage,angle,T):
 for i,half in enumerate(halves):
  s=g.tx(q,T)
  dist=g.dist(s,half)
  v=common6(s,half) if dist<1e-6 else 0.
  rows.append(dict(band=n,stage=stage,angle=angle,half=i+1,gap=dist,V=v))
for j in [0,1]:
 mid=h+.46+.45*j;sign=1-2*j
 for r in [9.60,9.605,9.61,9.615]:
  sample(band(h,j,r),j,'open',r,np.eye(4))
 q=band(h,j,9.615)
 def pose(t,deg):
  B=Rotation.from_euler('y',-t*1.30,degrees=True).as_matrix()@Rotation.from_euler('z',deg,degrees=True).as_matrix()
  return xf(B,[0,0,mid+t*sign*.225]-B@np.array([0.,0.,mid]))
 for t in np.linspace(0.,1.,17):sample(q,j,'tilt',t*1.30,pose(t,0))
 for deg in [0,1,2,3,5,10,15,30,45,60,75,90,105,120,135,150,165,180]:
  sample(q,j,'spin',deg,pose(1,deg))
 for t in [1,.75,.5,.25,0.]:sample(q,j,'swap',t,pose(t,180)@xf(np.eye(3),[0,0,sign*.45*(1-t)]))
 sample(q,j,'no_tilt',3.,pose(0,3))
out10('escape.csv',rows)
for s in ['open','tilt','spin','swap','no_tilt']:
 a=[x for x in rows if x['stage']==s];print(len(a),min(a,key=lambda x:x['gap']),max(a,key=lambda x:x['V']),flush=True)

