from shop10 import *
a=get('P10A.step');m=get(k8/'plate8.step')[0]
xx={str(i):v for i,v in enumerate(a)}
xx.update(plate=m)
o=[]
for i,j in combinations(xx,2):
 x,y=xx[i],xx[j]
 b,c=g.box(x),g.box(y)
 if max(max(b[k]-c[k+3],c[k]-b[k+3])for k in range(3))>.21:continue
 v=V(share(x,y));o.append(dict(i=i,j=j,vol=v))
 if v>1e-6:print('hit',i,j,v,flush=True)
print('pairs',len(o),max(x['vol']for x in o),flush=True)
tab('pairs10.csv',o)
for t in [0,.02,.1,.2,.5,1,2,3,4,6,9,12,16,20,24,27,28,29,30,32,35]:
 u=g.tx(a[0],xf(np.eye(3),[0,t,0]))
 print(t,V(share(u,a[1])),V(share(u,m)),flush=True)
for j in range(6):
 q=share(a[0],g.tx(bolt(4.25,P,-35,-30),turn(j)))
 print('seat',j,plane(q,m,-32.1),flush=True)





