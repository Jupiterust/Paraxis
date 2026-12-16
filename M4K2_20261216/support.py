from axes import *
from functools import lru_cache
def angle(t,side,j,i):
 return (basis(t,side,j)[:3,:3].T@place(t,j,i,side)[:3,:3])[1:,1]
@lru_cache(96)
def support(scene,side,j,step,width,kbed,armflex):
 t=scenes[scene];N=round(width/step);w=width/N
 x=np.hstack([l+w*(np.arange(N)+.5) for l in (66,96-width)])
 outer=x>81;u=outer.astype(float)
 rows=[*np.kron(np.stack([np.ones(len(x)),x/81]),np.eye(2))]
 W=np.diag(np.full(len(x),1/(w*kbed)))
 # shaft energy at x = 66 ... 98 using all reactions to left of a cut
 bounds=np.r_[66,x,98]
 mid=(bounds[:-1]+bounds[1:])*.5
 I=np.pi*(14**4-8**4)/64;A=np.pi*132/4
 for sign in (-1,1):
  cut=mid+sign*np.diff(bounds)/np.sqrt(12)
  shear=(cut[:,None]>x).astype(float)
  moment=(cut[:,None]-x)*shear
  W+=(moment.T*np.diff(bounds))@moment/(2*205000*I)+(shear.T*np.diff(bounds))@shear*2.66/(2*205000*A*.85)
 W=np.kron(W,np.eye(2))
 for i,select in [(2,u),(3,1-u)]:
  dy=angle(t,side,j,i);dz=np.array([-dy[1],dy[0]])
  rows.append(np.kron(select*x/81,dz))
  if armflex:
   # centerline integration along ruled sections. local yr is projected radial distance from J3, ex along OX.
   table=profiles[name(j,i)[2:]]
   for p,q in zip(table,table[1:]):
    length=math.hypot(q[0]-p[0],q[1]-p[1])
    for sign in (-1,1):
     y,s0,b,h=np.array(p)+(np.array(q)-p)*(.5+sign/np.sqrt(12))
     fy=np.kron(select,dy);fz=np.kron(select,dz)
     mx=-y*fz;my=-np.kron(select*(x-s0),dz);mz=np.kron(select*(x-s0),dy)
     lo,hi=sorted([b,h]);J=hi*lo**3*(1/3-.21*lo/hi*(1-lo**4/(12*hi**4)))
     for f,c in [(mx,12/b/h**3),(mz,12/h/b**3),(my,2.66/J),(fy,1/b/h),(fz,2.66/(.85*b*h))]:
      W+=np.outer(f,f)*(length*.5*c/69000)
 return x,np.full(len(x),w),outer,W,np.array(rows),np.full(len(x),.020)
def extra(row,mat,md,O,lc,ld,d,b,dt,tangent,r,strip,width,kbed,armflex):
 scene=row['case'] if row['case'] in scenes else 'II_L_080'
 lst=[]
 for j,X,H,V in [('C',mat,lc,tangent@[r['Ce'],r['Ct']]),('D',md,ld,dt@(d*r['Dax']-b*r['Ptrans']))]:
  rhs=np.array([-V*O,X[2],-H*V*O/81,(X[1]+H*X[2])/81,np.zeros(4),np.zeros(4)])
  lst.append((*support(scene,row['side'],j,strip,width,kbed,armflex),rhs))
 return lst
profiles=json.loads((base/'profiles.json').read_bytes())

