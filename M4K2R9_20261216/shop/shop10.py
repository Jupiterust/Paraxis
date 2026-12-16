from p8 import *
k8=k7.parent/'M4K2R7_20261216'
k9=k7.parent/'M4K2R8_20261216'
check(k9/'SHA256.txt','A4F462E9C69D17393D5CB780D956AAC2484B726EB7F479E7B758A0683CDDA58B')
def ann(r,R,y,z):
 return cut(bolt(R,P,y,z),bolt(r,P,y-.2,z+.2))
def change(s,rad):
 tool=ann(4.41,rad,-7.8,-4.5)
 for j in range(6):
  v=vol(s)
  s=cut(s,g.tx(tool,turn(j)));assert valid(s)[:2]==(1,True)
  print('cut',j,rad,v-vol(s),flush=True)
 return s
if __name__=='__main__':
 a=get(k9/'shop/P9E.step')
 f=get(k9/'shop/shell9F.step')[0]
 s=change(a[0],7.5)
 q=export('P10A.step',[s,f,*a[2:]])
 tab('P10A.csv',[dict(i=i,name=('root' if i==0 else 'PA' if i==1 else 'nut' if i%2==0 else 'screw'),volume=vol(r),rho_trial=(d:=1.4 if i==1 else 7.85 if 2<=i<14 else 2.7),grams=vol(r)*d/1000)for i,r in enumerate(q)])
 print('mass',sum(float(t['grams'])for t in readcsv('P10A.csv')))

