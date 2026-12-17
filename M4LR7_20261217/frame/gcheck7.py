from gdatum7 import *
B=Path('E:/Paraxis/M4LR2_20261216')
a=readcsv(B/'module/bounds.csv')
d={r['id']:v for r,v in zip(readcsv('guide.csv'),get('guide.step'),strict=True)}
def obs(b,y,Y):
 for r in a:
  if int(r['deg'])!=b or r['id'].startswith(('seat','rail')):continue
  n,h,t,N,H,T=[float(r[k])for k in 'n0 y0 t0 n1 y1 t1'.split()]
  if h<Y and H>y:yield r['id'],[n,t,N,T]
 i=280-b
 q=box(i,61,-254,-13,22,508,26)
 n,y,t,N,Y,T=g.box(g.tx(q,np.linalg.inv(orient(b))))
 yield 'rail'+str(i),[n,t,N,T]
out=[]
for k,q in d.items():
 if k.startswith(('under','cap','stand')):
  b=110 if '110'in k else 170
  n,y,t,N,Y,T=g.box(g.tx(q,np.linalg.inv(orient(b))))
  moves=([(15,0)] if not k.startswith('under') else [(0,(-1 if k.endswith('a') else 1)*16),(27,0)]) if b==110 else [(0,16 if k.startswith('under')else -16),(29,0)]
  if k.startswith('stand') and b==170:moves=[(0,-16)]
  for j,(u,v)in enumerate(moves):
   A=n+min(0,u);B1=t+min(0,v);C=N+max(0,u);D=T+max(0,v)
   for name,z in obs(b,y,Y):
    n0,t0,n1,t1=z
    out.append(dict(key=k,j=j,u=u,v=v,host=name,sep=max(A-n1,B1-t1,n0-C,t0-D)))
   n+=u;N+=u;t+=v;T+=v
out10('gpaths.csv',out)
for k in sorted({r['key']for r in out}):print(k,min((r for r in out if r['key']==k),key=lambda q:q['sep']))
tool=[]
for sg in [-1,1]:
 y=sg*88
 for b in [110,170]:
  for s in [-1,1]:
   probe=disk(20,-s*16.15,y,73,32,2.2) if b==110 else disk(170,72+s*14.15,y,-33.5,32,2.2)
   h=g.tx(probe,np.linalg.inv(orient(b)));n,j,t,N,J,T=g.box(h)
   for name,z in obs(b,j,J):
    n0,t0,n1,t1=z;tool.append(dict(key=str((sg,b,s)),n=name,d=max(n-n1,t-t1,n0-N,t0-T)))
   for k,v in d.items():
    if k.startswith(('cap','under','stand')):
     tool.append(dict(key=str((sg,b,s)),n=k,d=g.dist(probe,v)))
out10('gtool.csv',tool)
for k in sorted({r['key']for r in tool}):print(k,min([r for r in tool if r['key']==k],key=lambda q:q['d']))
w=readcsv(B/'bay/bounds.csv')
m=sims();out=[]
for z in w:
 if z['scene']=='frameB':continue
 s=np.array([z[k]for k in 'xyzXYZ'],float).reshape(2,3)
 for k,q in d.items():
  r=np.array(g.box(q)).reshape(2,3)
  b=max(max(r[0]-s[1]),max(s[0]-r[1]))
  if b<1e-5:
   side=z['part'][0];n=z['part'][1:];T=poses(scenes[z['scene']],side,m)[n]
   v=g.tx(m[n],T);b=g.dist(v,q)
   if b<1e-6:print('contact!',k,z);assert common6(q,v)<1e-6
  out.append(dict(k=k,scene=z['scene'],host=z['part'],sep=b))
print('model',len(out),min(out,key=lambda z:z['sep']))
out10('gsweep.csv',out)

