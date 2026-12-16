from datum import *
s=readcsv(P/'final.csv');o=[]
for h,j,k,f,F,M in loads():
 m=mnum(j,k);side=s[h]['side'];t=scenes[s[h]['case'] if h>=96 else 'II_L_080']
 U=ms(t,side,m,phase[m])[:3,:3].T@ms(t,side,m,phase[m],spin=True)[:3,:3]
 L=U@F;N=U@M+np.cross([0,39.6,0],L)
 for drop in [0,1]:
  X=boltgroup()*50/16
  X=X@np.array([[3**.5/2,0,.5],[0,1,0],[-.5,0,3**.5/2]])
  a=[]
  for q in range(6 if drop else 1):
   Y=np.delete(X,q,0) if drop else X
   G=np.vstack([np.tile(np.eye(3),len(Y)),np.hstack([np.cross(v,np.eye(3)).T for v in Y])])
   Z=np.linalg.pinv(G)@np.r_[L,N];assert np.linalg.norm(G@Z-np.r_[L,N])<1e-6
   a.append([max(abs(Z[1::3])),max(np.linalg.norm(Z.reshape(-1,3)[:,::2],axis=1))])
  o.append(dict(i=h,m=m,f=f,group=flag(h),drop=drop,Y=max(v[0]for v in a),V=max(v[1]for v in a)))
save5('directload.csv',o)
for group in ['foot','Q1','450','challenge']:
 for d in (0,1):
  print(group,d,[max(float(r[u]) for r in o if r['group']==group and r['drop']==d)for u in ['Y','V']])

