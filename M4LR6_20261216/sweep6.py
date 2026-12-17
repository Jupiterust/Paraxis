from model6 import *
P3={'stock':'','near':'L1R2','outer':'L4R3','four':'L1R2L4R3','all':''.join(mot)}
P3.update({a+b:a+b for a,b in product(mot[:4],mot[4:])})
def options():
 for m in range(16):yield m,'nom',(),.05,.30,0.
 for m in [12,15]:
  yield m,'fixed',(),.05,.30,0.
  for a,b in product([.02384,.07616],[.25384,.34616]):yield m,'tol'+str(a)+'_'+str(b),(),a,b,0.
  for q in [5,15,45,1000]:yield m,'drag'+str(q),(),.05,.30,q
  for name,x in [('coarse',(2.5,)),('soft',(1.85,1e4,1e3)),('softT',(1.85,1e5,1)),('V3',(1.85,1e5,1e4,'3')),('V4',(1.85,1e5,1e4,'4')),('V34',(1.85,1e5,1e4,'34'))]:
   yield m,name,x,.05,.30,0.
def detail(b,a,m):
 H,A,X,K,U=b;G=a['f'];ear=A@G
 p=np.abs(ear[...,2,:].sum(3))
 ph=ear[...,:2,:];avg=ph.mean(3,keepdims=True)
 rr=np.array([[14.25 if mm[1]=='3' or mm[1]=='2' and i else 14.65 for i in range(2)] for mm in mot])[:,:,None,None,None,None]
 wall=avg+(ph-avg)*rr/12.2
 pos=a['u'].reshape(8,6,-1)
 y=dict(E=norm(a['tip']).max(),F=norm(G.reshape(8,6,-1)[:,:3]).max(),slide=abs(a['z']).max(),spare=a['spare'].min(),hit=(a['spare'].min(0)<1e-8).sum(),T=p.max(),bearing=norm(wall).max()/8.4,stick=(abs(a['z'])<1e-9).sum())
 details=[]
 for k in range(4):
  r=a['r'][k];o=np.r_[0,-125 if k<2 else 125,0]
  slot=bool(m&(8>>k))
  groove=[80.75,81.97] if slot else [80.48,81.70]
  for i in (2*k,2*k+1):
   f=G[i*6:i*6+6];x0=73 if i%2 else 89;eye=shift(P[i]-o-x0*r).T@f
   ax=r@f[:3];rad=norm(f[:3]-np.outer(r,ax))
   assert abs(ax-(a['q'][k] if i%2 else a['W'][k]-a['q'][k])).max()<1e-4
   stress=[]
   for s in groove:
    M=shift(P[i]-o-s*r).T@f
    bend=norm(M[3:]-np.outer(r,r@M[3:]));A0=np.pi/4*(13**2-8**2);W0=np.pi/32*(13**4-8**4)/13
    stress.append(np.hypot(bend/W0+np.maximum(abs(ax),abs(a['W'][k]))/A0,2*np.sqrt(3)*rad/A0))
   details.append(dict(motor=mot[i],axMin=ax.min(),axMax=ax.max(),rad=rad.max(),F=norm(f[:3]).max(),M=norm(eye[3:]).max()/1000,mm=norm(pos[i,:3]).max(),deg=np.rad2deg(norm(pos[i,3:])).max(),groove=max(np.max(stress),0) if i%2 else '',T=p[i].max(),bearing=norm(wall[i]).max()/8.4,slide=abs(a['z'][k]).max(),spare=a['spare'][k].min()))
 y['groove']=max(x['groove']for x in details[1::2])
 return y,details
if __name__=='__main__':
 summary=[];ports=[];snap={};history=[]
 for m,tag,args0,loc,free,D in options():
  b=base(*args0)
  for pose,i,j in poses:
   for flip in [0,1]:
    for label,keys in (P3.items() if tag=='nom' and m==12 else [('stock','')]):
     S=b[0]+plate(keys)
     a=run(S,pose,flip,m,loc,free,[D]*4,play=0 if tag=="fixed" else .02)
     if not keys:original=a
     de=norm(a['tip']-original['tip']).max()
     df=norm((a['f']-original['f']).reshape(8,6,-1)[:,:3]).max()
     dw=(original['f']*((plate(keys)-plate(''))@original['f'])).sum(0).max()
     y,det=detail(b,a,m)
     item=dict(mask=m,tag=tag,pose=pose,flip=flip,board=label)
     summary.append(dict(**item,**y,de=de,df=df,dw=dw))
     if m in [12,15] and (label in ['stock','near','four','all']):
      ports.extend(dict(**item,**x)for x in det)
      if tag=='nom' and label=='stock':
       for t,ix in enumerate(a['ix']):
        history.append(dict(**item,source0=ix,scene=v[8*ix]['scene'],fit=v[8*ix]['fit'],E=norm(a['tip'][:,:,t:t+1]).max(),**{key+g:a[key][k,t] for key in ('z','a','b','W','q','spare') for k,g in enumerate(('LC','LD','RC','RD'))}))
     if m in [12,15] and tag in ['nom','soft','drag15','drag1000'] and label=='stock':
      snap.setdefault(str(m)+tag,[]).append(a)
 for name,vals in snap.items():
  z={k:np.concatenate([t[k]for t in vals],axis=-1) for k in vals[0] if k!='r'}
  z['flip']=np.concatenate([np.full(len(t['ix']),j%2)for j,t in enumerate(vals)])
  hp0,B,X,K,U0=base(1.85,1e4,1e3)if 'soft'in name else base()
  np.savez_compressed(name,X=X,D=U0@z['f'],**z)
 wr('results',summary);wr('ports',ports);wr('history',history)
 for m in [12,15]:
  for tag in dict.fromkeys(q['tag']for q in summary):
   t=[q for q in summary if q['mask']==m and q['tag']==tag and q['board']=='stock']
   print(m,tag,*[round(max(q[k]for q in t),4)for k in ['E','F','T','groove','bearing','slide']],round(min(q['spare']for q in t),5),sum(q['hit']for q in t))

