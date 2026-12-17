"""J9H local trial. Axis z; z=0 is low face. Not part of J9."""
from hub9 import *
from math import asin,pi,sin,sqrt
from scipy.spatial.transform import Rotation
def turn(j):return xf(np.diag([(-1)**j,(-1)**j,1.]))
def hooked():
 q=g.ring(10.,6.53,0,1.37)
 for j in range(2):
  z=.18+j*.59
  cutter=g.cut(g.ring(10.5,9.7,z,.42),g.block(-11 if j else 8.3,-.45,0,2.7,.90,2))
  q=g.cut(q,cutter)
 q=g.cut(g.cut(q,cone(6.74,6.52,-.02,.22)),cone(6.52,6.74,1.17,.22))
 for j in range(2):
  z=.18+j*.59
  stem=g.block(9.85,-.44,z+.008,.33,.88,.404)
  cap=simple(g.BRepAlgoAPI_Common(g.ring(10.30,10.10,z+.01,.40),g.block(9.,-1.20,0,2.,2.40,2.)).Shape())
  q=g.union(q,g.tx(g.union(stem,cap),turn(j)));print(j,valid(q),flush=True)
 return [simple(g.BRepAlgoAPI_Common(q,g.block(y,-11,-1,11,22,3)).Shape())for y in [.05,-11.05]]
A=pi-asin(.65/10);B=pi-asin(1.65/10)
def bandH(j,r=10,d=0):
 z=.215+j*.59
 y=r*sin(pi-10*A/r)
 Y=r*sin(pi-10*B/r)
 q=g.cut(g.ring(r+.30,r-.30,z,.35),g.block(0,-y,0,15,2*y,2))
 cut=g.BRepAlgoAPI_Common(g.ring(r+.5,r+.02,z-.01,.37),g.block(0,-Y,0,15,2*Y,2)).Shape()
 return simple(g.tx(g.tx(g.cut(q,cut),xf(np.eye(3),[-d,0.,0.])),turn(j)))
if __name__=='__main__':
 news=hooked()+[bandH(j) for j in [0,1]]
 save('J9H',news)
 names=['half1','half2','thrust','thrust2']
 got=get('J9H.step');rows=[]
 for i,q in enumerate(got):
  m=precision(q)[0]
  assert valid(q)[:2]==(1,True)and abs(m-precision(news[i])[0])<.001
  rows.append(dict(id=names[i],V=m,g=m*.00785,deltaV=m-precision(news[i])[0]))
  for t in got[:i]:assert common6(q,t)<1e-6
 print('g per group',sum(t['g']for t in rows),flush=True)
 out10('J9H.csv',rows)
 # release through guide: axial expansion at R10.70, polar clearance, guided shift then closure
 rows=[]
 for j in [1,0]:
  for case,points in [('axial',[(10.70,0.,u) for u in np.linspace(-1.5,0,16)]),('center',[(r,0.,0.)for r in np.linspace(10.70,10.25,16)]),('shift',[(10.25,x,0.)for x in np.linspace(0,.24,13)]),('close',[(10+x,.96*x,0.)for x in np.linspace(.25,0,26)]),('bad_center',[(10+x,0.,0.)for x in [.20,.15,.10,.05]])]:
   for r,d,u in points:
    part=g.tx(bandH(j,r,d),xf(np.eye(3),[0.,0.,u]))
    for n in ([0,1]if j else [0,1,3]):
     dist=g.dist(part,got[n]);V=common6(part,got[n])if dist<1e-6 else 0
     rows.append(dict(band=j,mode=case,r=r,d=d,u=u,against=names[n],gap=dist,V=V))
   print(j,case,max(x['V']for x in rows if x['mode']==case and x['band']==j),flush=True)
   out10('pathH.csv',rows)
 assert max(x['V']for x in rows if x['mode']!='bad_center')<1e-6
 assert max(x['V']for x in rows if x['mode']=='bad_center')>1e-4


