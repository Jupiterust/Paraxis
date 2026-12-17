from form import *
def stations2(tag):
 d={}
 for i in '1234':
  u=get(tag+'seat'+i+'.step')[0]
  d['seatL'+i]=u;d['seatR'+i]=g.tx(u,xf(np.eye(3),[0,250,0]))
 return d
def fasteners(y,n):
 def tube(r1,r2,a,b):
  return g.cut(g.cyl(r1,a,b-a,n,y),g.cyl(r2,a-1,b-a+2,n,y))
 # shaft head on -t with opposite open clip 
 pin=g.union(tube(2.25,1.5,-16.25,17.95),tube(3.5,1.5,-17.75,-16.25))
 pin=g.cut(pin,tube(2.6,1.95,16.42,17.14))
 clip=g.cut(tube(3.5,1.96,16.47,17.07),g.block(n-1.50,y,16.4,3,5,1))
 return [tube(3,2.27,-13,13),simple(pin),simple(clip)]
def elements(tag):
 f=stations2(tag)
 for b in angles:
  o=orient(b)
  f['rail'+str(b)]=get('beam%d.step'%b)[0]
  for k,y in zip(A,stations):
   for j,n in enumerate(rads):
    sh=fasteners(y,n)
    # local cylinder coordinates (n,y,t), mirror t via 180 about radial through y
    for key,q in zip(('sleeve','pin','clip'),sh):
     if b==170:q=g.tx(q,xf(np.diag([1.,-1.,-1.]),[0,2*y,0]))
     f[key+'_'+k+'_'+str(b)+'_'+str(j)]=g.tx(q,o)
 return f
def table(f):
 rows=[];m=0;C=np.zeros(3)
 for k,x in f.items():
  rho=7.85 if k.startswith(('pin','clip','washer')) else 2.70
  p=props(x);p[0]*=rho/2.70
  m+=p[0];C+=p[0]*p[1:]
  rows.append(dict(key=k,g=p[0],rho=rho,x=p[1],y=p[2],z=p[3],V=vol(x)))
 print('gross/net',m,m-109.8752841165,C/m,flush=True)
 return rows
def verify(q,tag):
 rows=[];k='L02'+tag
 w=g.STEPControl_Writer();assert int(w.Transfer(g.compound(list(q.values())),g.STEPControl_AsIs))==1 and int(w.Write(k+'.step'))==1
 for (name,v),x in zip(q.items(),get(k+'.step'),strict=True):
  delta=vol(x)-vol(v);s=valid(x)[:2]
  rows.append(dict(id=name,V=vol(x),delta=delta,valid=int(s==(1,True))))
 out10('read'+tag+'.csv',rows)
 print(tag,len(rows),max(abs(v['delta'])for v in rows),sum(v['valid']for v in rows),flush=True)
if __name__=='__main__':
 for tag in ['H','C']:
  f=elements(tag)
  out10('mass'+tag+'.csv',table(f));verify(f,tag)

