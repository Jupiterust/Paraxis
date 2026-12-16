from common7 import *
from keysU import roundpad
b=g.tx(readmotor()[0],xf(np.eye(3),[0,1,0]))
test=[]
for ang in np.deg2rad([90,210,330]):
 c,s=np.cos(ang),np.sin(ang);T=xf(np.array([[c,0,-s],[0,1,0],[s,0,c]]))
 b=g.union(b,g.tx(roundpad(4.6,4.42,.5,.5,2.9),T))
 test.append(g.tx(roundpad(4.6,4.42,.5,.6,2.9),T))
ring=g.cut(bolt(10.28,[0,0,0],.5,2),bolt(6.55,[0,0,0],.4,2.1))
a=get('K07_arms.step');out=[]
for name,f in [('key',b),('combo',g.union(b,ring))]:
 v=savepart(f,'K07_'+name+'.step')[0]
 for j,x in enumerate(a):
  y=g.tx(x,np.linalg.inv(I6@at6(ref,'L','M'+str(j+1)+'_0')))
  body=common6(y,v);gap=min(g.dist(y,t) for t in test)
  assert body<1e-6 and abs(gap-.02)<1e-5
  out.append(dict(name=name,m=j+1,delta_g=.0027*(vol(v)-vol(get(old/'K05U_flange.step')[0])),overlap=body,gap=gap,guide=g.dist(y,ring)if name=='combo' else ''))
save7('adapter.csv',out)
