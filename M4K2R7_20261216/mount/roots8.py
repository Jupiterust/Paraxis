from p8 import *
b=readmotor()[1];s=readmotor()[2];a=get('P8B.step')[0];u=get('plate8B.step')[0]
res=[]
for j in range(6):
 for name,r,i,low,hi,source in [('plate',4.5,1.7,-37.1,-32.1,b),('new',4.5,3.44,-37.1,-32.1,u),('rearhead',3.,0,-40.1,-37.1,b),('root',4,2.9,-32.1,-4.5,s),('margin',4.4,2.9,-10.5,-4.5,s),('actual',4,2.9,-32.1,-4.5,a),('neck',3.4,2.9,-33.9,-30,a),('boss',4,2.9,-4.5,-2.1,a)]:
  t=bolt(r,P,low,hi)
  if i:t=cut(t,bolt(i,P,low-1,hi+1))
  t=g.tx(t,turn(j))
  res.append(dict(j=j,tag=name,r=r,i=i,y0=low,y1=hi,vol=vol(t),common=V(share(source,t))))
  print(j,name,vol(t),res[-1]['common'],flush=True)
tab('roots.csv',res)

