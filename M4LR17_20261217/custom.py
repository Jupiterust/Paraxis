from build17 import *
from math import radians,cos,sin
def rotate(u,deg):
 a=radians(deg)
 return g.tx(u,np.array([[cos(a),-sin(a),0,0],[sin(a),cos(a),0,0],[0,0,1,0],[0,0,0,1.]]))
def keyed(a,deg):
 w=g.ring(6.4,5.18,a-3.95,.50)
 for x in [4.8,-5.4]:w=g.union(w,g.block(x,-.75,a-3.95,.60,1.50,.50))
 for y in [5.55,-6.20]:
  w=g.union(w,rotate(g.block(-.75,y,a-3.50,1.5,.65,.60),deg))
 return simple(w)
if __name__=='__main__':
 f=loadset('J17W_fitted')
 rows=[];witness={}
 for k in keys:
  T=axis(*k);a,b=dims(k)
  def local(h):return g.tx(f[k+'_'+h][0],np.linalg.inv(T))
  for angle in ([0,15,30,45,60,75,90,135,179]if k=='LC'else [37.5]):
   w=keyed(a,angle)
   for h in ['cap','monobloc','clip']:
    q=local(h)
    if h=='cap':q=rotate(q,angle)
    rows.append(dict(k=k,clock=angle,name=h,vol=precision(w)[0],V=common6(w,q)))
  for name in ['monobloc','cap','washer','clip','sleeve']:
   x=local(name)
   if name=='cap':x=rotate(x,37.50)
   if name=='washer':x=keyed(a,37.50)
   witness[k+'_'+name]=g.tx(x,T)
 out10('clock.csv',rows)
 trial=export('W37',witness)
 pairs('clockPairs',trial,trial)
 print('high',max(t['V']for t in rows),flush=True)

