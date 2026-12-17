from kit import *
d=Path('E:/Paraxis/M4LR7_20261217')
v=dict(zip([t['id']for t in readcsv(d/'L07A_E0.csv')],get(d/'L07A_E0.step')))
for k in ['LC','LD','RC','RD']:
 side=k[0];group=k[1]
 o=np.r_[0,-125 if side=='L' else 125,0]
 a=ref[side+'.'+('C'if group=='C'else'DP')][9:12]-ref[side+'.OD'][9:12];a/=np.linalg.norm(a)
 for suffix in ['_monobloc','_washer']:
  q=v[k+suffix]
  m=np.array(g.mesh(q)).reshape(-1,3)-o;s=m@a;r=np.linalg.norm(m-np.outer(s,a),axis=1)
  print(k,suffix,np.unique(np.stack((s,r),axis=1)[(s<100)&(r<13)&((s<78)|(s>84))].round(2),axis=0)[:30])
