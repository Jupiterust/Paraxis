from fitL import *
def readframe(tag):return dict(zip([s['id']for s in readcsv('frame.csv')],get('L01'+tag+'_frame.step'),strict=True))
def chk(tag,f):
 rows=[];caps=[]
 for key,a in A.items():
  seat=f['seat'+key]; P=mid(key);s=-a[1,1]
  for n,b in enumerate(local[16:]):
   v=g.tx(b,a)
   h=np.array(g.box(b));x,_,z=(h[3:]+h[:3])/2
   tool=g.tx(bolt(3,[x,0,z],-52.1,-44.1),a)
   rows.append(dict(k=key,j=n,V=common6(v,seat),gap=g.dist(tool,seat),toolV=common6(tool,seat)))
  for i in [14,1,3,5,7,9,11,13]:
   v=g.tx(local[i],a);caps.append(dict(k=key,i=i,V=common6(seat,v)))
  for n,q in f.items():
   if n>'seat'+key or 'rail'in n:
    caps.append(dict(k=key,i=n,V=common6(q,seat)))
 print(tag,len(rows),max(x['V']for x in rows),min(x['gap']for x in rows),max(x['toolV']for x in rows),max(caps,key=lambda x:x['V']),flush=True)
 out10(tag+'tools.csv',rows);out10(tag+'contacts.csv',caps)
if __name__=='__main__':
 f=readframe('B')
 import fitL
 fitL.out10=lambda k,r:out10('B'+k,r)
 service(f);coll(f,sims())
 for tag in ['B','']:chk(tag,readframe(tag))
