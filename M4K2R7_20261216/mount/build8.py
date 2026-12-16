from p8 import *
def make():
 b=readmotor()[1];a=get(k7/'light/P7A.step')
 s=a[0];u=b
 diag=[]
 for j in range(6):
  z=g.tx(cut(bolt(3.2,P,-33.9,-32.1),bolt(1.8,P,-34,-32)),turn(j))
  s=g.union(s,a[14+j]);s=g.union(s,z)
  u=cut(u,g.tx(bolt(3.24,P,-34.1,-31),turn(j)))
  print('built',j,valid(s),valid(u),flush=True)
 assert abs(vol(s)-vol(a[0])-6*vol(a[14])-6*pi*(3.2**2-1.8**2)*1.8)<.01
 assert abs(vol(u)-vol(b)+6*pi*(3.24**2-1.7**2)*2)<.01
 plate=export('plate8.step',[u])[0]
 arr=export('P8.step',[s,*a[1:14]])
 print('mass delta',vol(arr[0])*.0027,vol(plate)*.0027,(vol(s)-vol(a[0])-6*vol(a[14])+vol(plate)-vol(b))*.0027)
 tab('P8.csv',[dict(i=i,name=('root' if i==0 else 'PA' if i==1 else 'nut' if i%2==0 else 'screw'),volume=vol(q),rho_trial=(d:=1.4 if i==1 else 7.85 if 2<=i<14 else 2.7),grams=vol(q)*d/1000)for i,q in enumerate(arr)])
if __name__=='__main__':make()

