from envelope import *
sys.path.insert(1,str(p.parent))
from real import ms,readmotor
def calc():
 pieces=readmotor()
 mm=[fmodel(g.mesh(t)) for t in pieces]
 rows=[]
 for n,t in scenes.items():
  for side in 'LR':
   for h,phase in enumerate((255,285,335,205),1):
    for j in 'CD':
     for i in (2,3):
      v,o=axis1(j,t,i,side)
      b=unit(np.cross(v,[0,0,1]))
      q=(84 if j=='C' else 88)-5
      T=xf(np.array([b,np.cross(v,b),v]).T,o+q*v)
      for k,m in enumerate(mm):
       U=np.linalg.inv(ms(t,side,h,phase=phase,spin=(k==0)))@T
       x=U[:3,3];z=U[:3,2]
       if min(abs(x[1]+22),abs(x[1]+40.4*z[1]+22))>43 and (x[1]+22)*(x[1]+40.4*z[1]+22)>0:continue
       d,_=gap(obj(geo(40.4,9),U),obj(m,np.eye(4)))
       rows.append(dict(n=n,side=side,arm=j,k=i,motor=h,part=k,phase=phase,mm=d))
 put('motors.csv',rows)
 for j in 'CD':
  q=[r for r in rows if r['arm']==j]
  print(min(q,key=lambda r:r['mm']),sum(r['mm']<=0 for r in q),len(q))
calc()
