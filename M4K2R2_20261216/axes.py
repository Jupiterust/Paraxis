from src import *
K=e/'M4K_20261216'
check(K/'SHA256.txt','D675092981E91390E5D8D3D905574D6F28931099C83A2BC9A8A564D1F64BEB28')
def rx(a):
 c,s=np.cos(a),np.sin(a);return np.array([[c,-s,0],[s,c,0],[0,0,1]])
def xf(R,o=np.zeros(3)):
 T=np.eye(4);T[:3,:3]=R;T[:3,3]=o;return T
def basis(t,side,j):
 o,r,th=frame(t,side);return xf(r@rx(0 if j=='C' else th),o)
def readcsv(f):return list(csv.DictReader(Path(f).open(encoding='utf-8-sig')))
def rot(t,k):return t[k][:9].reshape(3,3).T
def name(j,i,side='L'):return side+'.'+('G2_' if j=='D' else '')+'L'+str(i)
ref=scenes['E0']
def axis(j,i):
 k,h=name(j,i),name(j,5-i if False else (1 if i==2 else 4))
 A=np.vstack([rot(v,k)@rot(ref,k).T-rot(v,h)@rot(ref,h).T for v in scenes.values()])
 _,S,V=np.linalg.svd(A,full_matrices=False);v=basis(ref,'L',j)[:3,:3].T@V[-1]
 if v[0]<0:v=-v
 return v,S
def unit(v):return v/np.linalg.norm(v)
def branch(v):
 y=unit(np.r_[0.,v[1:]]);return np.array([[1.,0,0],y,np.cross([1.,0,0],y)]).T
def place(t,j,i,side):
 k=name(j,i,side);v,_=axis(j,i)
 R=rot(t,k)@rot(ref,k).T@basis(ref,'L',j)[:3,:3]@branch(v)
 o=basis(t,side,j)[:3,3]
 assert np.linalg.norm(R[:,0]-basis(t,side,j)[:3,0])<1e-6
 return xf(R,o)
if __name__=='__main__':
 out=[]
 for j in 'CD':
  for i in (2,3):
   v,S=axis(j,i);Q=branch(v);a=Q.T@v
   print(j,i,v,S,a)
   for k in (i,1 if i==2 else 4):
    z=name(j,k);U=place(ref,j,i,'L')
    pts=(world(ref,z)-U[:3,3])@U[:3,:3]
    u=pts@a;r=np.linalg.norm(pts-np.outer(u,a),axis=1)
    print(z,'min',min(r),[(float(x),int(n),round(float(min(u[abs(r-x)<.005])),3),round(float(max(u[abs(r-x)<.005])),3)) for x,n in zip(*np.unique(np.round(r,2),return_counts=True)) if n>8 and x<11][:10])
    if k==i:
     for scene,t in scenes.items():
      for side in 'LR':
       R=place(t,j,i,side);b=(world(t,name(j,i,side))-R[:3,3])@R[:3,:3]
       out.append(dict(scene=scene,side=side,arm=j,i=i,resid=np.max(abs(pts-b)),x=a[0],y=a[1],z=a[2]))
 save('axes.csv',out);print('residual',max(r['resid'] for r in out))
