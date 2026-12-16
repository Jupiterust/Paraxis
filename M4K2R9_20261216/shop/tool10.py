from shop10 import *
a=get('P10A.step');base=get(k9/'shop/P9E.step')[0]
b=change(base,8.5)
export('head10B.step',[b])
out=[];margin=[]
for s,name,d in [(a[0],'A',3),(b,'B',4)]:
 print(name,'loss',vol(base)-vol(s))
 for j in range(6):
  c=4.4+d/2
  for k,r,y0,y1 in [('blade',d/2,-7.7,-4.5),('neck',d/2-.1,-10.7,-7.7),('shank',d/2+.30,-34.5,-10.7),('holder',7,-48,-34.5),('wide',d/2+.1,-7.7,-4.5)]:
   sh=bolt(c+r,P,y0,y1)
   if k!='holder':sh=cut(sh,bolt(c-r if k!='wide' else 4.4,P,y0-.1,y1+.1))
   v=V(share(g.tx(sh,turn(j)),s))
   print(name,j,k,v,flush=True)
   out.append(dict(name=name,j=j,k=k,d=d,orbit=c,r=r,y0=y0,y1=y1,hit=v))
  for R in [4.50]:
   t=g.tx(ann(3.75,R,-4.5,0),turn(j))
   margin.append(dict(name=name,j=j,R=R,miss=vol(t)-V(share(t,s))))
tab('tool10.csv',out);tab('margin10.csv',margin)
for v,dy,y in [(a[0],.12,-7.5),(a[0],.12,-4.5),(get(k8/'plate8.step')[0],-.12,-32.1)]:
 f=g.tx(a[1],xf(np.eye(3),[0,dy,0]))
 print('stop',dy,y,plane(v,f,y),V(share(f,v)),flush=True)

