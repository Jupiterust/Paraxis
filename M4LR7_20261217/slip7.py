import joint7 as j
import numpy as np
src=j.line
rows=[]
def two(w,l=14):
 f=w[:,1:3];d=np.stack([w[:,5],-w[:,4]],axis=1)
 b=l/2-2/3;A=f/2+d/(2*b);B=f-A
 return np.maximum(j.norm(A),j.norm(B))/14,j.norm(A)+j.norm(B)
for rule in ['strip','two']:
 j.line=src if rule=='strip' else two
 for mu in [0,.001,.002,.005,.01,.015,.02,.05]:
  for pose,*_ in j.poses:
   for mirror in [0,1]:
    y,a,S=j.trial(pose,mirror,'C2C3',mu=mu)
    rows.append(dict(law=rule,mu=mu,pose=pose,mirror=mirror,**y,N=abs(a['w'][[1,3,4,6],0]).max()))
  r=rows[-6:]
  print(rule,mu,sum(x['hit']for x in r),*[round(max(x[k]for x in r),4) for k in ['N','E','groove','peak','iter']])
j.wr('slip',rows)
