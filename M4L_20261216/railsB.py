import numpy as np,json,csv,math
from pathlib import Path
def rd(f):
 with open(f+'.csv',encoding='utf-8-sig')as h:return list(csv.DictReader(h))
def wr(f,rows):
 with open(f+'.csv','w',encoding='utf-8-sig',newline='')as h:w=csv.DictWriter(h,list(rows[0]));w.writeheader();w.writerows(rows)
def shift(p):
 x,y,z=p;M=np.eye(6);M[:3,3:]=[[0,z,-y],[-z,0,x],[y,-x,0]];return M
def mech(l,b,t,w,d):
 # beam coordinates y-world, transverse tangent, radial
 E=69000.;G=E/2.66
 A=d*w-(d-2*t)*(w-2*t)
 J=2*t*(d-t)**2*(w-t)**2/(d+w-2*t)
 K=np.zeros((12,12))
 for j,a in [(0,E*A),(3,G*J)]:
  v=np.zeros(12);v[j]=1;v[j+6]=-1;K+=np.outer(v,v)*a/l
 for j,m,s,breadth,depth in [(1,5,1,d,w),(2,4,-1,w,d)]:
  I=(breadth*depth**3-(breadth-2*t)*(depth-2*t)**3)/12
  v=np.zeros(12);v[[j,m,j+6,m+6]]=[1,s*l/2,-1,s*l/2]
  u=np.zeros(12);u[m]=1;u[m+6]=-1
  K+=12*E*I/(l**3*(1+12*E*I/(G*2*t*(depth-t)*l*l)))*np.outer(v,v)+E*I/l*np.outer(u,u)
 T=np.kron(np.eye(4),[[0,1,0],[-np.sin(b),0,np.cos(b)],[np.cos(b),0,np.sin(b)]])
 return T.T@K@T,A
mot=list(json.load(open('motors.json')))
v=rd('load/cases')
assert all(r['motor']==mot[j%8] and int(r['case_id'])==j//8 for j,r in enumerate(v))
P=np.array([[float(r[k])for k in 'xyz']for r in v[:8]])
loads=np.array([[float(r[k])for k in ('Fx','Fy','Fz','Mx','My','Mz')]for r in v]).reshape(-1,48).T
args=np.deg2rad([110,170])
directions=np.array([np.cos(args),[0,0],np.sin(args)]).T
def calc(t,w,d,h,variant,fixture='center',join=None):
 seats=[np.load('Bseat'+k[1]+'_%g_'%h+variant+'.npz')for k in mot]
 Y=[p['C'][1,1]+(250 if k[0]=='R' else 0)for k,p in zip(mot,seats)]
 y=np.sort([0]+Y)
 nodes=np.vstack([P]+[np.array([[0,s,0]for s in y])+a*(61+d/2)for a in directions])
 N=len(nodes)*6
 K=np.zeros((N,N));F=np.zeros((N,832));F[:48]=loads
 def ix(j):return slice(j*6,j*6+6)
 def idx(b,s):return 8+9*b+int(np.where(y==s)[0][0])
 U=np.vstack([shift(x)for x in nodes])
 V=[];blocks=[]
 for j,p in enumerate(seats):
  c=p['C'].copy()
  if j>=4:c[:,1]+=250
  assert np.max(abs(P[j]-c[0]))<1e-6
  B=np.zeros((18,N))
  for u,q in enumerate([j,idx(0,Y[j]),idx(1,Y[j])]):B[ix(u),ix(q)]=shift(c[u]-nodes[q])
  H=p['H']
  if join is not None:
   C=np.diag([0]*6+list(join)*2)
   H=H-H@np.linalg.solve(np.eye(18)+C@H,C@H)
  K+=B.T@H@B;V.append((B,H))
 for i,b in enumerate(args):
  for a,e in zip(y,y[1:]):
   j=idx(i,a);k=idx(i,e);sl=slice(6*j,6*k+6)
   M,A=mech(e-a,b,t,w,d);K[sl,sl]+=M;blocks.append((M,sl))
 assert np.max(abs(K@U))<.001
 pins=[idx(i,0)for i in range(2)]if fixture=='center' else [idx(i,s)for i in range(2)for s in [y[2],y[-3]]]
 free=np.setdiff1d(np.arange(N),[6*p+q for p in pins for q in range(6)])
 D=np.zeros_like(F)
 D[free]=np.linalg.solve(K[np.ix_(free,free)],F[free])
 R=K@D-F
 err=np.max(abs(R[free]));bal=np.max(abs(U.T@(R+F)))
 assert err<1e-4 and bal<.001
 def mag(x):return np.linalg.norm(x,axis=0)
 dis=np.array([mag(D[ix(i)][:3])for i in range(8)])
 rot=np.array([mag(D[ix(i)][3:])*180/np.pi for i in range(8)])
 pair=[]
 for j in (0,2,4,6):
  b=D[ix(j+1)]-shift(P[j+1]-P[j])@D[ix(j)]
  pair.append(mag(b[:3]))
 total=(D*F).sum(0);E=sum(((M@D[sl])*D[sl]).sum(0)for M,sl in blocks)
 comp=[H@B@D for B,H in V]
 assert max(np.max(abs(z[:6]-loads[ix(j)]))for j,z in enumerate(comp))<1e-4
 react=np.array([z[6:]for z in comp]).reshape(16,6,-1)
 key=dict(h=h,variant=variant,t=t,w=w,d=d,fixture=fixture,flex=int(join!=None))
 rows=[]
 for l,r in [(0,768),(768,800),(800,832)]:
  j,k=np.unravel_index(dis[:,l:r].argmax(),(8,r-l));k+=l
  rows.append(dict(**key,group=l,mass=2*A*508*.0027+sum(float(i['grams'])for i in rd('frameB')[:8])-109.87528411650112,id=k,motor=mot[j],disp=dis[j,k],angle=rot[:,l:r].max(),rel=max(x[l:r].max()for x in pair),beamUE=E[k]/total[k],jointN=mag(react.transpose(1,0,2)[:3])[:,l:r].max(),jointM=mag(react.transpose(1,0,2)[3:])[:,l:r].max(),err=err,bal=bal))
 if h==2.2 and variant=='pads'and (d,w,t)==(22,26,1)and fixture=='center'and join is None:
  np.savez('Bsol.npz',nodes=nodes,D=D,R=R,F=F,K=K,react=react,beam=E)
  wr('Bpeaks',[dict(id=k,scene=v[8*k]['scene'],motor=mot[dis[:,k].argmax()],peak=dis[:,k].max(),deg=rot[:,k].max(),rel=max(x[k]for x in pair),beamUE=E[k]/total[k])for k in range(832)])
 return rows
if __name__=='__main__':
 rows=[]
 for var in ('ring','pads'):
  for h in (3.2,2.2):
   for t,w,d in [(.8,22,18),(1,26,22),(1.5,26,22),(1.2,30,28)]:
    r=calc(t,w,d,h,var);rows+=r
    print(var,h,t,w,d,*(round(r[0][k],4)for k in ['mass','disp','angle','rel','beamUE','jointN','jointM']))
 for opt in [dict(fixture='offset'),dict(join=[1e-5]*3+[1e-6]*3)]:
  rows+=calc(1,26,22,2.2,'pads',**opt)
 wr('Bcompare',rows)
