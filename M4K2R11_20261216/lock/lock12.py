from verify11 import *
k11=k10.parent/'M4K2R10_20261216'
def pin(q=0,formed=False):
 v=g.union(hx(2.48,-40,-38.55,q),bolt(2.4,P,-40.55,-40))
 v=g.union(v,bolt(1.7,P,-42,-40.55))
 v=g.cut(v,bolt(1.3,P,-42.1,-40.85))
 if formed:
  for sign in [-1,1]:
   a=[53,0,.8*sign]
   # shell alterations outside r=1.3
   u=g.cut(bolt(1.30,a,-42,-41.2),bolt(1.50,P,-42.1,-41.1))
   v=g.union(v,u)
   v=g.cut(v,bolt(.9822,a,-42.1,-41.2))
 return v
def plate():
 o=next(i for i,k in enumerate(readcsv(k10/'K09_parts.csv'))if k['key']=='F1_0')
 v=g.tx(get(k10/'K09.step')[o],np.linalg.inv(I6@at6(ref,'L','F1_0')))
 for j in range(6):
  v=g.cut(v,move(bolt(1.75,P,-42.2,-40),j))
  v=g.cut(v,move(bolt(2.45,P,-40.65,-40),j))
  for sign in [-1,1]:
   v=g.cut(v,move(bolt(1.32,[53,0,.8*sign],-42.2,-41.1),j))
 return v
if __name__=='__main__':
 check(k11/'SHA256.txt','0845992C838ABE9560D2FFC8427A37A7D119ABD64A7182DF84673DF45D391FD9')
 a=get(k11/'head/Lock11.step')
 print('before',mass(a),flush=True)
 a[15]=plate()
 print('plate',valid(a[15]),g.box(a[15]),flush=True)
 for flag,name in [(False,'Loose12'),(True,'Lock12')]:
  for j in range(6):a[22+j]=move(pin(phase[j],flag),j)
  print(name,mass(a),vol(a[22]),valid(a[22]),flush=True)
  q=savepart(g.compound(a),name+'.step')
  assert len(q)==28 and max(abs(vol(t)-vol(v))for t,v in zip(q,a))<1e-5
  print('ok',name,flush=True)

