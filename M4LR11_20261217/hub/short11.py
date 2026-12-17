from hub11 import *
if __name__=='__main__':
 pieces={}
 for s,h in zip('LR',[80.58,80.05]):
  q=local(h)
  q['b2']=simple(g.cut(g.ring(9.,7.02,82.,14.),g.ring(8.51,7.77,81.5,1.)))
  q['b3']=simple(g.union(g.ring(9.,7.02,66.,14.),g.ring(8.37,7.91,79.8,1.88)))
  for group in 'CD':
   T=frame(s,group)[2]
   for k,v in q.items(): pieces[s+group+'_'+k]=g.tx(v,T)
 save('J11S',list(pieces.values()))
 got=get('J11S.step');rows=[];contacts=[]
 for i,(k,v)in enumerate(pieces.items()):
  V,*c=precision(got[i]);dv=V-precision(v)[0]
  assert abs(dv)<1e-6 and valid(got[i])[:2]==(1,True)
  rows.append(dict(id=k,V=V,delta=dv,g=V*.00785,x=c[0],y=c[1],z=c[2]))
  for j in range(i):
   if i//4!=j//4:continue
   contacts.append(dict(i=k,j=rows[j]['id'],V=common6(got[i],got[j]),gap=g.dist(got[i],got[j])))
 out10('J11S.csv',rows);out10('localS.csv',contacts)
 assert max(x['V'] for x in contacts)<1e-6
 print('J11S over J11',sum(x['g']for x in rows)-sum(float(x['g'])for x in readcsv('J11.csv')))

