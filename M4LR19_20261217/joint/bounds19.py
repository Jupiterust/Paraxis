import csv
from pathlib import Path
import numpy as np
def run(dest='bounds'):
 v=list(csv.DictReader(open('cases.csv',encoding='utf-8-sig')))
 rows=[];dep=[]
 for t in v:
  with np.load(t['file'])as p:
   X=p['X'];U=p['U'];ele=p['ele'];r=np.linalg.norm(X[:,:2],axis=1);z=X[:,2]
   R=p['R'];F=p['F'];n=p['normal'];A=p['A'];Q=p['fc'];pair=p['pair'];kind=p['type']
   a=np.arctan2(X[:,1],X[:,0]);normal=X[:,:2]/r[:,None]
   index=np.zeros(len(X),int)
   for j in [1,2]:index[ele[p['part']==j]]=j
   def select(k,z0=None,r0=None):
    return np.flatnonzero((index==k)&(np.isclose(z,z0)if z0 else True)&(np.isclose(r,r0)if r0 else True))
   np.testing.assert_allclose(Q,p['kc']*A*np.maximum(0,((U[pair[:,0]]-U[pair[:,1]])*n).sum(1)),rtol=0,atol=1e-8)
   f=F+R
   for i,s in enumerate([-1,1]):np.add.at(f,pair[:,i],s*Q[:,None]*n)
   err=max(max(abs(f[index==i].sum(0)))for i in range(3))
   mom=max(max(abs(np.cross(X[index==i],f[index==i]).sum(0)))for i in range(3))
   assert max(err,mom)<1e-5
   for scale in [1,1332/703]:
    def overlap(i,j):
     a=select(1,5.64,i);b=select(2,5.64,i)[-len(a):]
     np.testing.assert_allclose(X[a],X[b],atol=1e-9)
     q=(U[a,2]-U[b,2])*scale
     return max(q)*1000, min(q)*1000
    inner=overlap(4.285,0)[0];outer=overlap(4.5,0)[0]
    v=select(1,5.64,4.285);u=select(2,5.64,4.50)[-len(v):]
    proj=(U[:,:2]*normal).sum(1)*scale;gap=4.5-4.285+proj[u]-proj[v]
    side=select(0,None,5.18);side=side[z[side]<=4.32+1e-6]
    sh=select(0,None,4.60)
    drift=max(abs(U[index==1,0]))*scale*1e3
    back=select(0,4.67,4.60)
    lift=select(0,3.52)
    ring=select(1,4.67,4.285)
    out=dict(file=t['file'],P=703*scale,eq=err*scale,moment=mom*scale,
       xAnchor=scale*abs(R[index==0,0].sum()),clipX=drift,ringRadialMin=1000*min(proj[v]),ringRadialMax=1000*max(proj[v]),lipOverlap=1000*min(gap),
       inner=inner,outer=outer,frontGap=1000*(.03+min(proj[side])),toeGap=1000*(.10+min(proj[sh])),
       frontMax=1000*max(U[lift,2])*scale,frontMin=1000*min(U[lift,2])*scale,
       nearShoulder=(4.67-4.54+min(U[ring,2])*scale)*1000,
       **{k:scale*float(t[k])for k in ['toePen','ringPen','lipPen','toePmax','ringPmax','lipPmax','toeRMS','clipRMS','lipRMS','toeMax','clipMax','lipMax','disp']})
    rows.append(out)
   # force integrated near open ends for +/-15 degrees on either side of slot
   j=kind==1;b=a[pair[j,0]]
   order=np.unique(np.round(b,8))
   dh=(max(b)-min(b))/(len(order)-1)
   q=np.clip((np.pi/12-(b-min(b)))/dh+.5,0,1)
   frac=(Q[j]@q)/Q[j].sum()
   K=703000/float(t['disp']);P0=69.473995444465;U0=22.267308299219483
   peak=P0+np.sqrt(P0**2+2*K*(P0*.113+.05*U0))
   dep.append(dict(K=K,peak=peak,file=t['file'],loadShare=frac,arcShare=np.pi/12/(np.pi-min(b)),amplify=frac/((np.pi/12)/(np.pi-min(b)))))
 for stem,a in [(dest,rows),(dest+'_arc',dep)]:
  with open(stem+'.csv','w',encoding='utf-8-sig',newline='')as h:
   w=csv.DictWriter(h,fieldnames=a[0]);w.writeheader();w.writerows(a)
 print('cases',len(rows)//2)
 for q in rows[::2]:
  print(q['file'],*[round(q[k],3)for k in ('inner','outer','clipX','frontGap','lipOverlap','toeRMS','clipRMS','lipRMS','ringPmax')])
if __name__=='__main__':run()

