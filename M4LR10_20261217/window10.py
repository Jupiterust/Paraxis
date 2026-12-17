from couple10 import *
from scipy.linalg import null_space
import couple10
rows=[]
for mesh in ('std','fine'):
 orig=matrix
 if mesh!='std':
  h=np.load('arm/'+mesh+'RC2_2.4.npz')['H']
  couple10.matrix=lambda q:h if q=='RC2' else orig(q)
 for tag in ('RN','RS'):
  ref=np.load(tag+'.npz')
  for pose,i,j in poses:
   for m in [0,1]:
    _,test,S=case(pose,m,**options[tag])
    ix,F,W,A,Z,T,L,r=model(pose,m)
    assert np.min(abs(W))>.15
    N=null_space(A)
    q=W*np.array([0,0,1,1])[:,None]
    u=N@np.linalg.solve(N.T@np.linalg.inv(S)@N,N.T@(F-Z.T@q))
    z=Z@u
    assert abs(z-test['z']).max()<1e-8
    for group,l,h0,g0 in [('loose',.02384,.07616,.53384),('sorted',.04,.06,.56),('fit',.045,.055,.575)]:
     for k,key in enumerate(stations):
      sign=-np.sign(W[k]);offset=z[k]*(1 if k>1 else -1)
      v0,v1=sign*l+offset,sign*h0+offset
      for n,val in enumerate(ix):
       need=max(abs(v0[n]),abs(v1[n]));margin=g0-need
       # trial clearance reduction at a stop at R=10, relative slope 40 microns across D14 length
       rows.append(dict(mesh=mesh,tag=tag,group=group,station=key,ix=val,mirror=m,pose=pose,W=W[k,n],z=z[k,n],loc=l if abs(v0[n])>=abs(v1[n])else h0,required=need,margin=margin,tilted=margin-10*.04/14,budget=margin-10*.04/14-.01))
couple10.matrix=orig
wr('window',rows)
for g in ['loose','sorted','fit']:
 for tag in ('RN','RS'):
  t=[r for r in rows if r['group']==g and r['tag']==tag]
  for me in ('std','fine'):
   s=min((r for r in t if r['mesh']==me),key=lambda r:r['margin'])
   print(g,tag,me,s['station'],s['ix'],*[round(s[k],6) for k in ['loc','required','margin','tilted','budget']])


