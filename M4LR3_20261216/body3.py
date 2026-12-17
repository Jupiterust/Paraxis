from seats import *
from assemble import table
def station(b,k,y,t):
 heavy=strong(k[-1],b)
 h=1.5 if heavy else t
 a=13-h-.04
 f={}
 if heavy:
  for sign,z in enumerate([-13+t,11.5]):
   plate=box(b,62.1,y-6,z,19.8,12,1.5-t)
   for x in rads:plate=g.cut(plate,disk(b,x,y,z-.1,1.7-t,3.01))
   f['liner_%s_%d_%d'%(k,b,sign)]=simple(plate)
 for i,x in enumerate(rads):
  def cylinder(r,l,u):return g.cyl(r,l,u-l,x,y)
  def tube(r,R,l,u):return g.cut(cylinder(r,l,u),cylinder(R,l-.1,u+.1))
  off=.8 if heavy else 0
  bore=1 if heavy else 1.5
  pin=g.union(cylinder(2.25,-16.25+off,17.95-off),cylinder(3.5,-17.75+off,-16.25+off))
  pin=g.cut(g.cut(pin,cylinder(bore,-18,19)),tube(2.6,1.95,16.42-off,17.14-off))
  clip=g.cut(tube(3.5,1.96,16.47-off,17.07-off),g.block(x-1.50,y,16.4-off,3,5,1))
  washer=tube(3.5,2.28,16.15-off,16.35-off)
  sleeve=tube(3,2.27,-12.9,12.9)
  for z in [-a,a-1]:sleeve=g.cut(g.union(sleeve,cylinder(3.4,z,z+1)),cylinder(2.7,z,z+1))
  if (b==170)==(k[0]=='L'):clip=g.tx(clip,xf(np.diag([-1.,-1.,1.]),[2*x,2*y,0]))
  for name,q in zip(['pin','sleeve','clip','washer'],[pin,sleeve,clip,washer]):
   if b==170:q=g.tx(q,xf(np.diag([1.,-1.,-1.]),[0,2*y,0]))
   f[f'{name}_{k}_{b}_{i}']=g.tx(simple(q),orient(b))
 return f
def frame(t):
 d={}
 for j in range(1,5):
  a=get((B/('Cseat1.step' if j==1 else 'Hseat4.step')) if j in [1,4] else 'Dseat%d.step'%j)[0]
  d['seatL%d'%j]=a;d['seatR%d'%j]=g.tx(a,xf(np.eye(3),[0,250,0]))
 for b in angles:
  d['rail%d'%b]=rail2(b,t)
  for k,y in zip(A,stations):d.update(station(b,k,y,t))
 return d
def verify(q,tag):
 rows=[];k='L03'+tag
 w=g.STEPControl_Writer();assert int(w.Transfer(g.compound(list(q.values())),g.STEPControl_AsIs))==1 and int(w.Write(k+'.step'))==1
 for (name,v),x in zip(q.items(),get(k+'.step'),strict=True):
  delta=vol(x)-vol(v);s=valid(x)[:2]
  rows.append(dict(id=name,V=vol(x),delta=delta,valid=int(s==(1,True))))
 out10('read'+tag+'.csv',rows)
 print(tag,len(rows),max(abs(v['delta'])for v in rows),sum(v['valid']for v in rows),flush=True)
 assert all(v['valid'] and abs(v['delta'])<.001 for v in rows)
def rack():
 return {'bay_'+r['id']:q for r,q in zip(readcsv('tray/split.csv'),get('tray/split.step'),strict=True)}
def reload(tag):
 return {r['id']:q for r,q in zip(readcsv('read'+tag+'.csv'),get('L03'+tag+'.step'),strict=True)}
if __name__=='__main__':
 for tag,t in [('S',.8),('T',1.)]:
  d=frame(t);out10('mass'+tag+'.csv',table(d));verify(d,tag)
  if tag=='S':
   d.update(create());d.update(rack());verify(d,'S_E0')
