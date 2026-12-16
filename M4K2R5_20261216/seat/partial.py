from seat import *
# Piecewise affine envelope with unknown d,t. Positive slope branch,
# enumerate active lengths in both bands and use linear equilibrium for each.
def enumerate_segments(step):
 u=np.arange(round(1.8/step));v=np.arange(round(3.8/step))
 A=-1-step*(u+.5);B=2.8-step*(v+.5)
 def part(s):
  return np.cumsum(s),np.cumsum(s*s),np.r_[s[1:],-100]
 a,aa,an=part(A);b,bb,bn=part(B)
 a=a[:,None];aa=aa[:,None];an=an[:,None];A=A[:,None]
 n=(u+1)[:,None];m=v+1
 def screen(R,k,rho,delta):
  H00=(n+rho*m);H01=a+rho*b;H11=aa+rho*bb
  s=R/(55*step*k)+rho*delta*m;t=rho*delta*b
  den=H00*H11-H01*H01
  d=(H11*s-H01*t)/den;theta=(H00*t-H01*s)/den
  ok=(theta>=-1e-12)&(d+theta*A>0)&(d+theta*B-delta>0)&((d+theta*an<=0)|(n==len(u)))&((d+theta*bn-delta<=0)|(m==len(v)))
  l,z=np.where(ok)
  assert len(l)==1,(step,R,k,rho,delta,l,z)
  i,j=l[0],z[0];d=d[i,j];theta=theta[i,j]
  a1=k*np.maximum(d+theta*A[:,0],0);b1=k*rho*np.maximum(d+theta*B-delta,0)
  RA=55*step*a1.sum();RB=55*step*b1.sum()
  assert abs(RA+RB-R)<1e-6 and abs(55*step*(np.dot(a1,A[:,0])+np.dot(b1,B)))<1e-6
  return dict(R=R,k=k,rho=rho,delta_um=delta*1000,A_mm=(i+1)*step,B_mm=(j+1)*step,PA_MPa=max(a1),PB_MPa=max(b1),RA=RA,RB=RB,tilt_mrad=theta*1000,delta_center_um=d*1000)
 return screen
q=readcsv('reaction.csv');r=[]
for dx in (.02,.01):
 screen=enumerate_segments(dx)
 for cat in ['foot','Q1','450','challenge']:
  R=max(float(x['front']) for x in q if x['group']==cat)
  for k in (500,1000,3000):
   for rho in (.1,1.):
    for step in (.0,.005,.04):
     v=screen(R,k,rho,step);r.append(dict(group=cat,dx=dx,**v))
     if dx==.01 and k==1000 and cat in ['foot','challenge']:print(cat,step,rho,*[round(v[u],3)for u in ['A_mm','B_mm','PA_MPa','PB_MPa','RA','RB','tilt_mrad']])
save('partial.csv',r)
a,b=np.array_split(np.array([[v[k]for k in ['A_mm','B_mm','PA_MPa','PB_MPa','RA','RB','tilt_mrad']]for v in r]),2)
print('max grid change',np.max(abs(a-b),axis=0))

