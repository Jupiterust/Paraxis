from float5 import *
rows=[];pair=[];cases=[]
for tag in ['I','V3','Ip','V3p']:
 z=np.load(tag+'.npz');S=z['H']+z['Hp'];u=z['u'];q=z['f2']
 for pose,i,j in poses:
  B,T,r,_,W,_=geometry(pose);Z=np.einsum('ij,ijk->ik',r,B.reshape(4,3,48))
  for slot,bits in enumerate(product([0,1],repeat=4)):
   ix=np.arange(i+slot,j,16);C,t=kin(pose,bits)
   SL=Z@u[:,ix];a=q[:,ix];f=loads[:,ix]
   # compute bearing resultant transferred to each J3 eye centre
   for m,name in enumerate(mot):
    n=m//2;arm=89 if m%2==0 else 73
    O=np.array([0,-125 if m<4 else 125,0]);V=shift(P[m]-O-arm*r[n]).T
    M=V@a[6*m:6*m+6];dm=M-V@f[6*m:6*m+6]
    total=norm(M[3:]);gain=norm(dm[3:]);axis=norm(dm[:3]);force=norm(M[:3])
    pair.append(dict(tag=tag,pose=pose,mask=slot,motor=name,dF=axis.max(),F=force.max(),dM=gain.max()/1e3,M=total.max()/1e3,id=ix[total.argmax()],change_axis_torque=abs(r[n]@dm[3:]).max()))
   # with the locating end and separating ring fixed to shaft, each floating branch gets trial +/- gap
   assert abs(SL[[0,2,3]]).max()<.15
   R=S-S@C.T@np.linalg.solve(C@S@C.T,C@S)
   compliance=Z[1]@R@Z[1]
   for gap in [.15,.20]:
    drift=SL[1];N=(drift-np.clip(drift,-gap,gap))/compliance
    f2=a-Z[1,:,None]*N
    f2-=C.T@np.linalg.solve(C@S@C.T,C@S@f2);v2=S@f2;slide=Z@v2
    assert abs(slide).max()<gap+1e-7 and abs(C@v2).max()<1e-7
    assert abs((slide[1]-gap*np.sign(N))*N).max()<1e-6
    assert (N*slide[1]).min()>-1e-8
    rows.append(dict(tag=tag,pose=pose,mask=slot,gap=gap,lo=drift.min(),hi=drift.max(),right=abs(SL[3]).max(),Nmax=abs(N).max(),nplus=int((N>0).sum()),nminus=int((N<0).sum()),E=norm(t@v2).max(),maxF=norm(f2.reshape(8,6,-1)[:,:3]).max(),id=ix[abs(N).argmax()]))
wr('stops',rows);wr('eyes',pair)
for tag in ['I','V3']:
 for mask in [None,14,6]:
  sub=[t for t in rows if t['tag']==tag and t['gap']==.2 and (mask is None or t['mask']==mask)]
  eye=[t for t in pair if t['tag']==tag and (mask is None or t['mask']==mask)]
  e=max(eye,key=lambda x:x['M'])
  print(tag,mask,*[sum(x[k]for x in sub)for k in ['nplus','nminus']],*[max(x[k]for x in sub)for k in ['Nmax','maxF','E']],e['motor'],e['M'],e['id'],max(x['change_axis_torque']for x in eye))


