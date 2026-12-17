from float5 import *
modes=[('stock',''),('near','L1R2'),('outer','L4R3'),('same1','L1R1'),('same4','L4R4'),('four','L1R2L4R3'),('eight','L1L2L3L4R1R2R3R4')]
rows=[];opts=[];account=[]
for a in ['','3']:
 tag='V3' if a else 'I'
 p=rd('L05'+tag);m=sum(float(t['g'])for t in p)-109.87528411650112
 assert abs(m-(554.714 if not a else 563.658)-4.887)<.02
 r=rd('tray/lock')[5:];ms=sum(float(t['g'])for t in r)
 for name,keys in modes:
  credit=sum(float(x['grams_saved'])for x in rd(str(d/'motor/mapP3'))if x['T'] in keys)
  for n in [210,220,230,250]:
   margin=651.4067310517646-m-ms-4*(n-210)+credit
   account.append(dict(tag=tag,option=name,keys=keys,frame=m,tray=ms,credit=credit,drive=n,remaining=margin))
 for h,kn,kt in [(1.85,1e5,1e4),(2.5,1e5,1e4),(1.85,1e4,1e3),(1.85,1e5,1)]:
  H,A,X,K,U=support(a,h,kn,kt)
  for k in [100,1000,10000,np.inf]:
   for name,keys in (modes if h==1.85 and kt==1e4 and k==np.inf else modes[:1]):
    hp0=plate(keys);S=H+hp0
    for slot,bits in enumerate(product([0,1],repeat=4)):
     values=[]
     for pose,i,j in poses:
      ix=np.arange(i+slot,j,16);C,t=kin(pose,bits)
      f=loads[:,ix];lam=np.linalg.solve(C@S@C.T+np.eye(10)/k,C@S@f);f2=f-C.T@lam;u=S@f2
      z=geometry(pose);gap=z[0]@u;wind=np.einsum('ij,ijk->ik',z[2],gap.reshape(4,3,-1))
      ear=A@f2;ax=abs(ear[...,2,:].sum(3));xy=ear[...,:2,:];mean=xy.mean(3,keepdims=True);rr=np.array([[14.25 if mm[1]=='3' or (mm[1]=='2' and b) else 14.65 for b in [0,1]]for mm in mot])[:,:,None,None,None,None]
      W=mean+(xy-mean)*rr/12.2
      if not keys:
       ref=np.load(tag+'.npz') if h==1.85 and kt==1e4 and k==np.inf else None
       if ref is not None:assert abs(f2-ref['f2'][:,ix]).max()<1e-5
      E=t@u
      if name=='stock':
       if slot==0 and i==0:es=np.zeros((2,3,832));fs=np.zeros((48,832))
       es[:,:,ix]=E;fs[:,ix]=f2
      delta=hp0-plate('')
      work=(fs[:,ix]*(delta@fs[:,ix])).sum(0)
      vals=dict(E=norm(E).max(),F=norm(f2.reshape(8,6,-1)[:,:3]).max(),Dslide=abs(wind[1::2]).max(),Cslide=abs(wind[::2]).max(),rad=norm((C@u)[:8].reshape(4,2,-1)).max(),plane=abs(C@u)[8:].max(),axial=ax.max(),wall=norm(W).max()/8.4,df=norm((f2-fs[:,ix]).reshape(8,6,-1)[:,:3]).max(),de=norm(E-es[:,:,ix]).max(),dwork=work.max())
      values.append(vals)
     rows.append(dict(tag=tag,h=h,kn=kn,kt=kt,k=k,option=name,mask=slot,**{q:max(x[q]for x in values)for q in vals}))
    opts.append(dict(tag=tag,h=h,kn=kn,kt=kt,k=k,option=name,**{q:max(x[q]for x in rows[-16:])for q in vals}))
wr('trade',rows);wr('maxima',opts);wr('budget',account)

