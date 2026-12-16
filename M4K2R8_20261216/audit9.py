from core9 import *
data=readcsv('chain.csv');forces=json.loads(Path('forces.json').read_text())
assert len(data)==len(forces)==960
err=[]
def test(x):err.append(np.max(np.abs(x)))
def balance(v,i,sign):
 f=np.zeros(3);m=f.copy()
 for j,(q,n,h) in enumerate(v):
  a=j*np.pi/3
  V=np.r_[q[0],n,q[1]]
  f+=V;m+=np.cross([53*np.cos(a),-32.5,53*np.sin(a)],V)+[-h[1],0,h[0]]
 test(f-sign*F[i]);test(m-sign*M[i])
for r,w in zip(data,forces):
 i=int(r['idx']);sign=int(r['sign'])
 balance(zip(w['Q'],w['N'],w['m']),i,sign)
 q=np.array(w['q9']);a=np.radians(10+np.arange(9)*40)
 loc=np.c_[32*np.cos(a),-4*np.ones(9),32*np.sin(a)]
 u=np.array(w['u'])
 test(q.sum(0)+float(r['RB'])*u-sign*F[i])
 test(np.cross(loc,q).sum(0)+(float(r['Barm'])-4*float(r['RB']))*np.cross(e,u)-sign*M[i])
 test(float(r['nine'])-max(abs(q[:,1])+np.hypot(q[:,0],q[:,2])/.18))
 test(float(r['P'])-max(np.linalg.norm(w['m'],axis=1)/1.7396-33672.2281145988/63672.2281145988*np.array(w['N'])))
print('960 chain',max(err));assert max(err)<1e-6;err=[]
part=readcsv('shoulder/partial.csv');assert len(part)==1200
for k in range(0,len(part),6):
 s=part[k:k+6];v=lambda q,x:float(q[x])
 balance([([v(r,'Fx'),v(r,'Fz')],v(r,'normal')-v(r,'bolt'),[v(r,'m1'),v(r,'m2')])for r in s],int(s[0]['idx']),int(s[0]['sign']))
print('200 partial',max(err));assert max(err)<1e-6;err=[]
for r in readcsv('interfaces/keyWitness9.csv'):
 row=lambda k:float(r[k])
 t=np.radians([90,210,330])
 test(np.array([row('F'+j)for j in '123'])@np.c_[np.sin(t),-np.cos(t)]+[row('Qx')-row('Fx'),row('Qz')-row('Fz')])
 test(sum(row('M'+j)for j in '123')-row('T'))
print('keys',max(err));assert max(err)<1e-6;err=[]
for r in readcsv('interfaces/pinWitness9.csv'):
 test((row('Y2')-row('Y1'))*row('r')+(row('dog')-row('dog2'))*row('side')*(65**.5+14.25**.5)/2-row('T'))
 test(row('sh1')+row('sh2')+row('X1')+row('X2')-row('sign')*abs(row('N')))
print('pins',max(err));assert max(err)<1e-6
V={r['k']:float(r['V'])for r in readcsv('Avolume.csv')};v={r['k']:float(r['V'])for r in readcsv(k8/'Avolume.csv')}
assert set(v)==set(V)
def rho(k):return 2.70 if k[0]!='X' or k[3:]=='0' else 1.4 if k[3:]=='1' else 7.85
print('mass changes g',sum((V[k]-v[k])*rho(k)*.001 for k in V),sum(V[k]*rho(k)*.001 for k in V if k.startswith('X1_') or k=='M1_1'))
for name in ['before','after']:
 for lo,hi in [(6.3,10.29),(10.31,22.99)]:
  for group_name in ['foot','challenge']:
   a=[r for r in readcsv(name+'.csv') if r['j']=='C' and lo<=float(r['r'])<=hi and r['group']==group_name]
   print(name,lo,group_name,max((float(r['sig']),r['r'],r['n'])for r in a))
for E in [200000,550000]:
 c=sum((x2**3-x1**3)*64/(3*math.pi*E*d**4) for x1,x2,d in [(0,3.2,2.5),(3.2,6.2,2.4),(6.2,30,3.1)])
 print('ideal tool E/compliance/force @ 0.05mm',E,c,.05/c)
print('seat at 1200 residual, 85% / 5%, target, initial high, head, tail, edge trial',1200/.8075,1260/.8075,1260/.8075/(math.pi*(3.68**2-2.9**2)),1260/.8075/(math.pi*(2.3**2-1.5**2)),(1260/.8075+1112.20)/(math.pi*(16-3.44**2)))

