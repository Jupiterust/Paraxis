from envelope import *
import math
check(u/'SHA256.txt','CC7AF9A2F3CFDF45E8106922A446D1E6D81CDDC50E9A1B78B1FF38DA9A35B27D')
loads=readcsv(u/'final.csv');raw=json.loads((u/'final.json').read_bytes());aff=readcsv(K/'shaft/affine.csv')
sources={str(f.relative_to(e)):sha(f) for f in [u/'final.csv',u/'final.json',u/'upper_seats.csv',K/'shaft/affine.csv',u/'axes.py',u/'src.py',u/'SHA256.txt']}
(p/'sources.json').write_text(json.dumps(sources,indent=1))
prior=readcsv(u/'upper_seats.csv')[::5]
def data():
 result=[]
 for i,r in enumerate(loads):
  for j,n in enumerate('CD'):
   a=aff[i//2*2+j];s=raw[i*2+j];assert a['arm']==s['j']==n
   t=scenes[r['case'] if i>=96 else 'II_L_080'];side=r['side']
   X=np.array(s['s']);R=np.column_stack([np.zeros(len(X)),s['R']])
   for k in (2,3):
    b=X>81 if k==2 else X<81
    v,_=axis1(n,t,k,side);v=unit(basis(t,side,n)[:3,:3].T@v)
    tr=unit(np.cross(v,[1.,0.,0.]));z=np.cross(v,tr)
    rot2=np.column_stack((tr,z,v))
    M=np.cross(np.outer(X[b],[1,0,0]),R[b]).sum(0)@rot2
    assert abs(M[2])<.0004
    W=np.array([M[1],-M[0]])
    for frac in (0,1):
     F=(R[b].sum(0)-np.array([frac*float(a['axial']),0.,0.]))@rot2
     centre=99.107 if j==0 else 87.6
     before=prior[len(result)]
     assert int(before['i'])==i and before['arm']==n and int(before['k'])==k
     assert abs(np.linalg.norm(F[:2])-float(before['V']))<1.e-4
     assert abs(np.linalg.norm(W-centre*F[:2])/1000-float(before['M']))<1.e-5
     result.append(dict(i=i,case=r['case'],side=side,arm=n,k=k,frac=frac,F1=F[0],F2=F[1],thrust=F[2],W1=W[0],W2=W[1],axis_res_Nmm=M[2]))
 return result
src=data();put('wrench.csv',src)
def dim(tag,j):
 q,S,w,D,d,B,E=opts[tag];pri=q[j=='D']
 order='BABA' if j=='C' else 'ABAB'
 t=np.array([pri,pri+w+.4,pri+S,pri+S+w+.4]);L=S+w*2+4.4
 x=math.pi/4
 row=dict(tag=tag,j=j,order=order,start=pri,S=S,w=w,D=D,d=d,liner=B,outer=E,length=L)
 row.update(gpin=L*x*(D*D-d*d)*.00785,g4liners=4*w*x*(B*B-(D+.04)**2)*.00785,g4eyes=4*w*x*(E*E-B*B)*.0027)
 row['total']=sum(row[k] for k in ('gpin','g4liners','g4eyes'))
 return row,t,np.array([1 if o=='A' else -1 for o in order])
opts={'compact':((84,94),16,5,8,4,10,16),'D10':((84,94),20,6,10,6,12,18),'D12':((84,94),24,6,12,8,14,20),'D10wide':((84,94),24,6,10,6,12,18)}
def load(j):
 rows=[q for q in src if q['arm']==j]
 V=np.array([[r['F1'],r['F2']] for r in rows])
 W=np.array([[r['W1'],r['W2']] for r in rows])
 return rows,V,W
def point(tag,j):
 meta,t,mask=dim(tag,j)
 rows,V,W=load(j)
 f=np.empty((len(rows),4,2))
 details=[]
 for sign in [-1,1]:
  a,b=np.where(mask==sign)[0]
  f[:,b]=sign*(W-t[a]*V)/(t[b]-t[a])
  f[:,a]=sign*V-f[:,b]
  assert np.max(abs(t[a]*f[:,a]+t[b]*f[:,b]-sign*W))<1e-7
  details.extend([np.linalg.norm(W-.5*(t[a]+t[b])*V,axis=-1)*.001,np.max(np.linalg.norm(f[:,[a,b]],axis=-1),axis=-1)])
 assert max(np.max(abs(f.sum(1))),np.max(abs(np.einsum('i,nij->nj',t,f))))<1e-6
 shear=np.max(np.linalg.norm(np.cumsum(f,axis=1),axis=-1),axis=-1)
 M=np.max(np.linalg.norm((np.maximum(0,t[:,None]-t)@f),axis=-1),axis=-1)
 D=meta['D'];d=meta['d'];w=meta['w'];area=math.pi/4*(D**2-d**2);Z=math.pi/32*(D**4-d**4)/D
 tau=4/3*(D*D+D*d+d*d)/(D*D+d*d)*shear/area
 BM,BR,AM,AR=details
 out=[]
 for z,r in enumerate(rows):
  row=dict(tag=tag,i=r['i'],arm=j,k=r['k'],frac=r['frac'],BM=BM[z],BR=BR[z],AM=AM[z],AR=AR[z],mean=max(BR[z],AR[z])/D/w,V=shear[z],pin_M=M[z]/1000,bending=M[z]/Z,shear=tau[z],thrust=abs(r['thrust']))
  out.append(row)
 return out
if __name__=='__main__':
 allr=[];ms=[];items=[]
 for tag in opts:
  for j in 'CD':
   ms.append(dim(tag,j)[0]);r=point(tag,j)
   allr.extend(r)
   for foot in (True,False):
    q=[z for z in r if (z['i']<96)==foot];w=dict(tag=tag,j=j,foot=foot)
    for k in list(r[0])[5:]:
     y=max(q,key=lambda z:z[k]);w[k]=y[k];w[k+'_i']=y['i']
    items.append(w)
    print(tag,j,foot,'g',round(ms[-1]['total'],1),*[round(w[k],2) for k in ('BM','AM','BR','AR','mean','bending','shear','thrust')])
 put('bands.csv',allr);put('mass.csv',ms);put('peaks.csv',items)

