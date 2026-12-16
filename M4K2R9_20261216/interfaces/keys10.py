from src import *
import strip
a=rd('M4K2R2_20261216/flange.csv');b=rd('M4K2R4_20261216/loads5.csv')
assert len(a)==len(b)==1408 and all(all(x[k]==y[k] for k in ('i','j','share','m')) for x,y in zip(a,b))
R=17.62;w=3.48;depth=2.4;K=8e4*w/3.6
T=np.c_[np.sin(np.radians([90,210,330])),-np.cos(np.radians([90,210,330]))]
s=[];ctrl=[];signs=np.array(list(product([-1,1],repeat=3)))
D=np.array([[float(q['Fx']),float(q['Fz']),1000*float(q['My'])/R]for q in a])
def run(name,dev,ar,az,n=8,p=4,mixed=False):
 m=n*p;strip.m=m
 x=np.repeat(w*((np.arange(n)+.5)/n-.5),p)
 y=np.tile(depth*((np.arange(p)+.5)/p-.5),n)
 L=strip.L=np.c_[T.repeat(m,axis=0),np.tile(1+x/R,3)]
 gap=np.full(3*m,.017)
 rows={}
 # all sign corners; via D3 translation elimination only +++ +-- ++- --- need solves
 shifts=.001*dev*2/3*(signs@T)
 for j in range(8):
  radial=signs[j]*ar*.001;axial=np.array([1,-1,1])*az*.001
  if mixed:axial[j%3]=0;radial[(j+1)%3]=0
  i=np.tile(np.arange(len(a)),4)
  eps=np.repeat(np.array([-3,-1,1,3])*dev*.001/3,len(a))
  strip.errors=eps[:,None]+(radial[:,None]*x+axial[:,None]*y).reshape(1,-1)
  z,f,Q,it=strip.solve(K,0,gap,0,np.zeros(2),D[i])
  who=np.array([0,1,3,7])
  zz=z.copy();zz[:,:2]+=shifts[who.repeat(len(a))]
  # max shift among all translated corner solutions
  move=z[:,:2].reshape(4,-1,2)
  for h,k in enumerate([0,1,3,7]):
   options=np.where(signs.sum(1)==signs[k].sum())[0]
   V=move[h,:,None,:]+shifts[options]
   opt=np.argmax(np.linalg.norm(V,axis=-1),axis=1)
   zz[h*len(a):(h+1)*len(a),:2]=V[np.arange(len(a)),opt]
   if h==0:corners=options[opt]
   else:corners=np.r_[corners,options[opt]]
  V=f.reshape(-1,3,m).sum(2);Ma=f.reshape(-1,3,m)@(R+x)
  edge=(abs(z[:,:2]@T.T+z[:,2,None]-eps[:,None])+abs(z[:,2,None]/R-radial)*w/2+abs(axial)*depth/2-.017).clip(min=0)*K/(w*depth)
  tags=np.array([q['group']for q in b])[i]
  for group in ['foot','challenge','450','Q1']:
   mask=tags==group
   row=rows.setdefault(group,dict(name=name,group=group,dev=dev,ar=ar,az=az,n=n,p=p,solves=0))
   row['solves']+=sum(mask)
   for metric,value in dict(force=abs(V).max(1),corner=edge.max(1),strip=abs(f).max(1)*m/(w*depth),shift=np.linalg.norm(zz[:,:2],axis=1)).items():
    q=np.argmax(np.where(mask,value,-1))
    if value[q]<=row.get(metric,-1):continue
    row[metric]=value[q];k=i[q]
    row['W'+metric]=dict(name=name,group=group,metric=metric,value=value[q],idx=k,i=a[k]['i'],motor=a[k]['m'],share=a[k]['share'],corner=corners[q],r1=radial[0],r2=radial[1],r3=radial[2],a1=axial[0],a2=axial[1],a3=axial[2],Fx=D[k,0],Fz=D[k,1],T=D[k,2]*R,dx=zz[q,0],dz=zz[q,1],theta=zz[q,2]/R,F1=V[q,0],F2=V[q,1],F3=V[q,2],M1=Ma[q,0],M2=Ma[q,1],M3=Ma[q,2])
 for row in rows.values():
  for k in ['force','corner','strip','shift']:ctrl.append(row.pop('W'+k))
  print(name,row['group'],*[round(float(row[k]),6) for k in ['force','corner','strip','shift']],flush=True)
  s.append(row)
 save('key10',s);save('keyWitness10',ctrl)
run('high',5,1,2)
run('match',5,.3,.5)
run('axial',5,1,.5)
run('radial',5,.3,2)
run('position',2,1,2)
run('mixed',5,1,2,mixed=True)
run('finematch',5,.3,.5,n=16,p=6)
run('finehigh',5,1,2,n=16,p=6)

