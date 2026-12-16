from p8 import *
k8=k7.parent/'M4K2R7_20261216'
check(k8/'SHA256.txt','844B712CA0AA3823380707EB5B7474ABF4C9A788B39DCFB6314398D36BDE0AEC')
def design():
 a=get(k8/'mount/P8C.step')
 b=g.union(bolt(3.68,P,-2.1,-.1),bolt(2.84,P,-4.5,-2.1))
 b=g.union(b,bolt(2.3,P,-9.1,-4.5))
 nut=cut(b,bolt(1.5,P,-9.2,-1.6))
 for t in [-1,1]:nut=cut(nut,bolt(.55,[53,0,t*2.3],-1.5,.1))
 s=a[0]
 for j in range(6):
  s=cut(s,g.tx(bolt(2.9,P,-6,.1),turn(j)))
  s=cut(s,g.tx(bolt(3.75,P,-2.1,1),turn(j)))
  a[2+2*j]=g.tx(nut,turn(j))
  print('done',j,valid(s),flush=True)
 a[0]=s;a[1]=get(k8/'shell8R.step')[0]
 q=export('P9E.step',a)
 tab('P9E.csv',[dict(i=i,name=('root' if i==0 else 'PA' if i==1 else 'nut' if i%2==0 else 'screw'),volume=vol(r),rho_trial=(d:=1.4 if i==1 else 7.85 if 2<=i<14 else 2.7),grams=vol(r)*d/1000)for i,r in enumerate(q)])
 print('mass',sum(float(t['grams']) for t in readcsv('P9E.csv')))
 for j in range(6):
  t=g.tx(bolt(2.9,P,-32.1,.5),turn(j))
  print('nut',j,plane(q[0],q[2+j*2],-2.1),V(share(q[0],t)),flush=True)
if __name__=='__main__':design()


