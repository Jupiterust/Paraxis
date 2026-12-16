from base7 import *
labels=readcsv(P/'final.csv')
L=[]
X=np.array([53*turn(j)[:3,0] for j in range(6)])
for idx,(h,j,l,k,F,M) in enumerate(loads()):
 m=mnum(j,l);s=labels[h]['side'];t=scenes[labels[h]['case'] if h>=96 else 'II_L_080']
 T=ms(t,s,m,phase[m])[:3,:3].T@ms(t,s,m,phase[m],spin=True)[:3,:3]
 F=T@F;M=T@M
 P0=M+np.cross([0,31.6,0],F)
 Q=F/6+np.cross([0,P0[1],0],X)/(6*53**2)
 Q[:,1]+=2*(P0[2]*X[:,0]-P0[0]*X[:,2])/(6*53**2)
 assert np.linalg.norm(Q.sum(0)-F)<1e-7 and np.linalg.norm(np.cross(X,Q).sum(0)-P0)<1e-7
 L.append((flag(h),h,m,k,Q))
for name in ['P7A','P7W']:
 rows=readcsv(name+'densebox.csv')
 for tag in ('foot','Q1','450','challenge'):
  c=[z for z in L if z[0]==tag];out=[]
  for v in [dict(q,j=int(q['j'])+dj) for q in rows for dj in (0,2,4)]:
   j=int(v['j']);Q=np.asarray([z[4][j]for z in c])@turn(j)[:3,:3]
   r,y,z,A,Iy,Iz,Iyz,yl,yh,zl,zh=(float(v[i]) for i in ('r','y','z','A','Iy','Iz','Iyz','yl','yh','zl','zh'))
   if r>49:continue
   M=np.cross([53-r,-32.1-y,-z],Q)
   ab=np.stack([-M[:,2],M[:,1]],1)@np.linalg.inv([[Iz,-Iyz],[-Iyz,Iy]])
   nom=abs(Q[:,0])/A+abs(ab)@np.array([max(yh-y,y-yl),max(zh-z,z-zl)])
   ix=int(np.argmax(nom))
   out.append(dict(j=j,r=r,area=A,peak=nom[ix],h=c[ix][1],m=c[ix][2],share=c[ix][3],Mx=M[ix,0],My=M[ix,1],Mz=M[ix,2]))
  tab(name+'dense'+tag+'.csv',out)
  print(name,tag,max(out,key=lambda p:p['peak']))
 p=readcsv(name+'.csv')
 w=sum(float(x['grams'])for x in p)
 print('trial',name,w,'P6F save',116.957+27.813177*1.4+19.853-w)
 for n in [6,12]:print('vs old',n,w-(72.820625*1.4+5.043+.052236*n*8.5))



