"""Screen independent post-conditioning output screw force intervals, not tie settings."""
from limits12 import read,Path,np,itertools
from sys import argv
def screen(i,f,u):
 P=Path(__file__).resolve().parent
 def table(k):return [r for r in read(P/(k+'.csv')) if int(r['arm'])==i]
 def mat(t):return np.array([[float(r[k])for k in 'abc']for r in t])
 v=table('remote');m=mat(table('heads'));r=mat(v)
 assert r.shape==(704,3) and m.shape==(6,3)
 assert min(u)>=0 and min(np.array(f)-u)>0 and len(u)==len(f)==6
 s=np.array(list(itertools.product([-1.,1.],repeat=6)))
 a=r[:,None,:]+((f+u*s)@m)[None,:,:]
 p=a[:,:,0]-22*np.linalg.norm(a[:,:,1:],axis=2)
 x,j=np.unravel_index(p.argmin(),p.shape)
 return p[x,j],v[x],j
if __name__=='__main__':
 if len(argv)==1:
  for i in [2,3]:
   for u in (62.5,113.86,125):
    print(i,u,screen(i,[1250]*6,[u]*6))
 else:
  assert len(argv)==14
  print(screen(int(argv[1]),list(map(float,argv[2:8])),list(map(float,argv[8:]))))
