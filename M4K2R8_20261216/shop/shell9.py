from shop9 import *
a=get('P9E.step');m=get(k8/'plate8.step')[0]
r=a[1]
for j in range(6):
 r=cut(r,g.tx(bolt(5.5,P,-32.3,-31.35),turn(j)))
 print('valid',j,valid(r),flush=True)
f=export('shell9F.step',[r])[0]
print('delta grams',.0014*(vol(f)-vol(a[1])))
for tag,q in [('R',a[1]),('F',f)]:
 for v,dy,y in [(a[0],.12,-7.5),(a[0],.12,-4.5),(m,-.12,-32.1)]:
  b=g.tx(q,xf(np.eye(3),[0,dy,0]))
  print(tag,'stop',dy,y,plane(v,b,y),V(share(b,v)),flush=True)
for j in range(6):
 for r0,r1,y0,y1 in [(4.2,4.21,-31.98,-31.5),(4.2,4.5,-31.35,-10.5),(4.6,5.,-9,-4.62)]:
  q=a[1] if y0<-31.5 else f
  ring=g.tx(cut(bolt(r1,P,y0,y1),bolt(r0,P,y0-.1,y1+.1)),turn(j))
  print('missing',j,y0,vol(ring)-V(share(ring,q)),flush=True)

