from split import *
a=readcsv(B/'module/bounds.csv')
def obs(b,sgn):
 for r in a:
  if int(r['deg'])!=b or r['id'].startswith(('seat','rail')):continue
  n,y,t,N,Y,T=[float(r[k])for k in 'n0 y0 t0 n1 y1 t1'.split()]
  if y<88*sgn+5 and Y>88*sgn-5:yield r['id'],[n,t,N,T]
 i=280-b
 q=box(i,61,-254,-13,22,508,26)
 n,y,t,N,Y,T=g.box(g.tx(q,np.linalg.inv(orient(b))))
 yield 'rail'+str(i),[n,t,N,T]
def gap(z):
 n,t,N,T=z
 return max(A-N,B-T,n-C,t-D)
out=[]
# Guided motion clear serving rail. Other brackets assumed removed by pair sequence. 
for k,q in split().items():
 if k.startswith(('under','cap','stand')):
  b=110 if '110'in k else 170
  n,y,t,N,Y,T=g.box(g.tx(q,np.linalg.inv(orient(b))))
  sg=-1 if y<0 else 1
  moves=([(15,0)] if not k.startswith('under') else [(0,(-1 if k.endswith('a') else 1)*16),(27,0)]) if b==110 else [(0,16 if k.startswith('under')else -16),(24,0)]
  if k.startswith('stand') and b==170:moves=[(0,-16)]
  for j,(u,v)in enumerate(moves):
   A=n+min(0,u);B1=t+min(0,v);C=N+max(0,u);D=T+max(0,v)
   for name,z in obs(b,sg):
    n0,t0,n1,t1=z
    out.append(dict(key=k,j=j,u=u,v=v,host=name,sep=max(A-n1,B1-t1,n0-C,t0-D)))
   n+=u;N+=u;t+=v;T+=v
out10('paths.csv',out)
for k in {r['key']for r in out}:print(k,min((r for r in out if r['key']==k),key=lambda q:q['sep']))
