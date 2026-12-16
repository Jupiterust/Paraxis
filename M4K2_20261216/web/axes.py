from profiles import *
def basis(p,t):
 o,r,th=frame(t,p['side']);return r@rx(th if p['arm']=='D' else 0)
def aux(p):
 return p['k'][:-1]+('1' if p['k'][-1]=='2' else '4')
def mapR(k,t):return t[k][:9].reshape(3,3).T
def hinge(p):
 t0=scenes['E0'];k=p['k'];op=aux(p)
 def motion(x,t):return mapR(x,t)@mapR(x,t0).T
 S=np.vstack([motion(k,t)-motion(op,t) for t in scenes.values()])
 _,sv,q=np.linalg.svd(S,full_matrices=False);a=q[-1]
 v=basis(p,t0).T@a
 if v[0]<0:v=-v;a=-a
 return a,v,sv
if __name__=='__main__':
 for p in profiles:
  a,v,s=hinge(p);o,r,th=frame(scenes['E0'],'L');P0=world(scenes['E0'],p['k'])-o
  b=P0@a;h=np.linalg.norm(P0-np.outer(b,a),axis=1)
  print(p['k'],v,s,np.rad2deg(np.arccos(v[0])),np.unique(np.round(h,3))[:10],np.count_nonzero(h<3.1))
  print(np.unique(np.round(b[h<3.1],4))[:10])
