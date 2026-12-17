import sys
sys.path.insert(0,'..')
from hub10 import *
from scipy.spatial.transform import Rotation
h=80.58
def at(a):
 return xf(Rotation.from_euler('z',a,degrees=True).as_matrix())
def keypair():
 q=halfs(h)
 for j in [0,1]:
  for a in [-120,120]:
   k=g.block(9.15,-.60,h+.215+.505*j,.29,1.20,.435)
   q[1-j]=simple(g.union(q[1-j],g.tx(k,at(a+180*j))))
 return q
def keyed(j,r=9.6,d=0.):
 q=band(h,j,r,0.)
 for a in [-1,1]:
  # the centre is 1/6 of the neutral circumference from midback
  deg=180+180*j+a*60*9.6/r
  cutter=g.BRepAlgoAPI_Common(g.ring(r-.09,r-.6,h,1.37),g.block(8,-.85,h,4,1.70,1.37)).Shape()
  q=g.cut(q,g.tx(cutter,at(deg)))
 return simple(g.tx(q,xf(np.eye(3),[(2*j-1)*d,0.,0.])))
if __name__=='__main__':
 nominal=keypair()+[keyed(j) for j in [0,1]]
 save('J10K',nominal)
 got=get('J10K.step')
 rows=[]
 for i,s in enumerate(got):
  assert valid(s)[:2]==(1,True)and abs(precision(s)[0]-precision(nominal[i])[0])<1e-5
  for t in got[:i]:assert common6(s,t)<1e-6
  rows.append(dict(id=['half1','half2','thrust','thrust2'][i],V=precision(s)[0],g=precision(s)[0]*.00785))
 out10('J10K.csv',rows)
 print(sum(t['g']for t in rows),flush=True)

