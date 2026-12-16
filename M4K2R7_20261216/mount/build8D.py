from p8 import *
a=get('P8C.step')
b=g.union(bolt(3.8,P,-2.1,-.1),bolt(2.84,P,-9.1,-2.1))
nut=cut(b,bolt(1.5,P,-9.2,-1.6))
s=a[0]
for j in range(6):
 s=cut(s,g.tx(bolt(2.9,P,-6,.1),turn(j)))
 s=cut(s,g.tx(bolt(3.9,P,-2.1,1),turn(j)))
 a[2+2*j]=g.tx(nut,turn(j))
 print('done',j,valid(s),flush=True)
a[0]=s
q=export('P8D.step',a)
tab('P8D.csv',[dict(i=i,name=('root' if i==0 else 'PA' if i==1 else 'nut' if i%2==0 else 'screw'),volume=vol(r),rho_trial=(d:=1.4 if i==1 else 7.85 if 2<=i<14 else 2.7),grams=vol(r)*d/1000)for i,r in enumerate(q)])
print('mass',sum(float(t['grams']) for t in readcsv('P8D.csv')))
for j in range(6):
 t=g.tx(bolt(2.9,P,-32.1,.5),turn(j))
 print('nut',j,plane(q[0],q[2+j*2],-2.1),V(share(q[0],t)),flush=True)

