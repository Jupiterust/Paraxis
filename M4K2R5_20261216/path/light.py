from metal import *
from itertools import combinations
parts=list(local(5.0))
p=[53,0,0]
body=g.union(bolt(3.3,p,-2.1,-.1),bolt(2.24,p,-9.1,-2.1))
nut=cut(body,bolt(1.5,p,-9.2,-1.6))
screw=g.union(bolt(2.8,p,-39.35,-37.1),bolt(1.5,p,-37.1,-3.1))
for n in range(6):
 for v in (nut,screw):parts.append(g.tx(v,turn(n)))
arr=export('P6G.step',parts)
print('mass',vol(arr[0])*.0027,vol(arr[1]),sum(vol(w) for w in arr[2:])*.00785,flush=True)
full=assembly()
u=readmotor()
xx={str(n):w for n,w in enumerate(arr)}
xx.update(plate=u[1],K05D=g.read(d5/'direct.step'),output=full[52],front=full[41],needle=full[42],rotor1=full[59],rotor2=full[60],mag=full[40],nine=g.compound([full[k] for k in [3,*range(114,122)]]))
o=[]
for l,t in combinations(xx,2):
 if not l.isnumeric():continue
 x=xx[l];y=xx[t]
 a,b=g.box(x),g.box(y)
 r=max(max(a[j]-b[j+3],b[j]-a[j+3]) for j in range(3))
 if r>.21:continue
 h=V(share(x,y));o.append(dict(A=l,B=t,V=h))
 if h>1e-6:print(l,t,h,flush=True)
print('pairs',len(o),max(r['V'] for r in o))
tab('auditG.csv',o)
for dy in (0,.25,.5,1,2,4,6,10,16,24,30):
 h=V(share(arr[0],g.tx(arr[1],xf(np.eye(3),[0,-dy,0]))));print('travel',dy,h,flush=True)







