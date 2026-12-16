import offset8 as o
import numpy as np, csv
heads=['near','far','sh1','sh2','X1','X2','Y1','Y2','dog','pinT','pull','phi','q','err','innerB']
def save(n,r):
 with open(n,'w',newline='')as f:
  w=csv.DictWriter(f,list(r[0]));w.writeheader();w.writerows(r)
rows=[];detail=[]
for sign in [1,-1]:
 for name,L,dy,kw,ax,sk in [('offset',.24,.03,2e4,0,0),('longoffset',.32,.03,2e4,0,0),('longinverse',.32,.03,2e4,.01,-.005),('adverse',.24,.03,2e4,-.01,.005),('inverse',.24,.03,2e4,.01,-.005),('long',.32,.03,2e4,-.01,.005),('match',.32,.01,2e4,-.003,.002),('hard',.24,.03,1e5,-.01,.005),('hard_match',.32,.01,1e5,-.003,.002)]:
  o.ax,o.skew=ax,sk
  u=o.run(sign,kw,7,L,.0225,kw,5*kw,2e4,dy)
  assert max(u['err'])<1e-6
  w1,w2=[np.hypot(u['X'+j],u['Y'+j]) for j in '12']
  f=np.maximum(w1,w2)
  for group in ['foot','challenge']:
   G=np.array([x['group']==group for x in o.a])
   t=abs(u['pinT'])
   ent=dict(sign=sign,name=name,group=group,n=int(sum(G)),L=L,dy=dy,kw=kw,ax=ax,sk=sk,wall=max(f[G]),pinNm=max(t[G])/1000,nT=int(sum(t[G]>1e-5)),dog=max(abs(u['dog'][G])),maxErr=max(u['err'][G]))
   rows.append(ent);print(name,group,sign,round(ent['wall'],2),round(ent['pinNm'],4),ent['nT'],flush=True)
   for kind,v in [('wall',f),('torque',t)]:
    i=np.argmax(np.where(G,v,-1))
    detail.append(dict(**ent,kind=kind,idx=i,**{'src_'+j:o.a[i][j] for j in ['i','end','T','N','gap','lead','side','k']},**{'out_'+h:u[h][i]for h in heads}))
  save('offsets.csv',rows);save('detail.csv',detail)

