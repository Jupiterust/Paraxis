from hub8 import *
v=loadold()
for j in ('2','3'):
 v['LAC'+j]=get('../arm/LPC'+j+'.step')[0]
 v['RAC'+j]=g.tx(v['LAC'+j],xf(np.eye(3),[0,250,0]))
new2=dict(zip([r['id']for r in readcsv('J8.csv')],get('J8.step'),strict=True))
if __name__=='__main__':
 allq={**v,**new2}
 boxmap={k:np.array(g.box(q)).reshape(2,3) for k,q in allq.items()}
 rows=[];seen=set()
 for i,q in new2.items():
  for j,t in allq.items():
   if i==j or (j,i) in seen:continue
   a,b=boxmap[i],boxmap[j]
   if max(max(a[0]-b[1]),max(b[0]-a[1]))>0.6:continue
   seen.add((i,j))
   gap0=g.dist(q,t);rows.append(dict(i=i,j=j,V=(common6(q,t) if gap0<1e-6 else 0),gap=gap0))
 out10('touch8P.csv',rows)
 print(len(rows),max(rows,key=lambda x:x['V']),flush=True)
 assert max(x['V']for x in rows)<1e-5



