from geom11 import *
q=loadset('J11N')
old=loadset(d/'L10R_E0')
M={}; checks=[]
for k in ['LC','LD','RC','RD']:
 T=axis(*k);a=65.42 if k[0]=='L' else 65.95
 cap=g.union(g.ring(7.6,5.51,a-6,6),g.ring(10,5.51,a-1.2,1.2))
 cap=simple(g.cut(cap,g.cyl(.68,a-4.8,24,-12,0,(1,0,0))))
 pin=g.cyl(.66,a-4.8,15.6,-7.8,0,(1,0,0))
 for x in [-8.38,7.78]:
  pin=g.union(pin,g.cyl(1.10,a-4.8,.60,x,0,(1,0,0)))
 M[k+'_cap']=g.tx(cap,T);M[k+'_safetyPin']=g.tx(simple(pin),T)
 for n in ('washer','thrust','thrust2','half1','half2','monobloc'):old.pop(k+'_'+n)
 for n in ['monobloc','sleeve']:old[k+'_'+n]=q[k+'_'+n]
 def shift(obj,x=0,z=0):return g.tx(obj,xf(np.eye(3),T[:3,:3]@np.array([x,0,z])))
 for style,stop,rod,ax,dx in [('N',q[k+'_nut'][0],q[k+'_lock'][0],.075,[.54,.624,.626,.65,1,2]),('P',M[k+'_cap'],M[k+'_safetyPin'],.015,[.034,.036,.05,.10,.25])]:
  for u in dx:
   v=common6(shift(stop,z=-u),shift(rod,z=-ax))
   checks.append(dict(station=k,style=style,mode='axial',u=u,pinplay=ax,V=v))
  for u in [.16,.20,.30,1.,20.]:
   checks.append(dict(station=k,style=style,mode='radial',u=u,pinplay=0.,V=common6(stop,shift(rod,x=u))))
out10('withdraw.csv',checks)
assert not (M.keys() & old.keys())
save('J11P',list(M.values()));ar=[]
for (k,shape),v in zip(M.items(),get('J11P.step'),strict=True):
 V,*c=precision(v);err=V-precision(shape)[0]
 assert valid(v)[:2]==(1,True) and abs(err)<1e-6
 old[k]=v,None;ar.append(dict(id=k,V=V,g=V*.00785,err=err))
out10('J11P.csv',ar)
box={k:np.array(g.box(q)).reshape(2,3)for k,(q,x) in old.items()};out=[]
for i,j in combinations(old,2):
 if i not in M and j not in M:continue
 a,b=box[i],box[j]
 if max(max(a[0]-b[1]),max(b[0]-a[1]))>1.e-5:continue
 out.append(dict(i=i,j=j,V=common6(old[i][0],old[j][0])))
out10('capPairs.csv',out)
print(len(out),max(out,key=lambda t:t['V']),sum(t['g'] for t in ar))

