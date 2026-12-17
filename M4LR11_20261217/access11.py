from geom11 import *
N=loadset('J11N');C=loadset('J11P');R=loadset(d/'L10R_E0')
for x in readcsv('nutRemoved.csv'):R.pop(x['id'])
q={**{k:v for k,v in N.items()if k.endswith(('_monobloc','_sleeve'))},**C}
assert not q.keys() & R.keys()
parts={**R,**q}
solid={k:x[0] for k,x in parts.items()}
pairs=[]; paths=[]
for key in ['LC','LD','RC','RD']:
 T=axis(*key);a=65.42 if key[0]=='L' else 65.95
 for side in [1,-1]:
  for tag,rad,start,L in [('pin',.66,8.4,17),('tool',2,8.4,22),('tool3',3,8.4,22)]:
   obj=g.tx(g.cyl(rad,a-4.8,L,side*start,0,(side,0,0)),T)
   box=np.array(g.box(obj)).reshape(2,3)
   near=[]
   for k,s in solid.items():
    if k==key+'_safetyPin':continue
    b=np.array(g.box(s)).reshape(2,3)
    if max(max(b[0]-box[1]),max(box[0]-b[1]))>3:continue
    V=common6(obj,s);gap=g.dist(obj,s)
    near.append((gap,k,V))
    pairs.append(dict(key=key,side=side,tag=tag,k=k,gap=gap,V=V))
   paths.append(dict(key=key,side=side,tag=tag,n=len(near),hit=' '.join(k for g0,k,V in near if V>1e-6),closest=min(near)[1],gap=min(near)[0]))
out10('toolPairs.csv',pairs);out10('tools.csv',paths)
print('tools',len(pairs),[x for x in paths if x['hit']],flush=True)
# local assemblies with C2 C3 bushes and eyes
for mode in ['P','N']:
 local={k:v[0]for k,v in (q if mode=='P' else N).items()}
 for key in ['LC','LD','RC','RD']:
  for k in [key+'_b2',key+'_b3',key[0]+'A'+key[1]+'2',key[0]+'A'+key[1]+'3']:local[k]=solid[k]
 tag='J11'+mode+'_fitted'
 save(tag,list(local.values()));data=[]
 for (k,base),s in zip(local.items(),get(tag+'.step'),strict=True):
  V=precision(s)[0];diff=V-precision(base)[0]
  assert valid(s)[:2]==(1,True) and abs(diff)<(1e-4 if k in ['LAC2','RAC2']else 1e-6),(k,diff)
  data.append(dict(id=k,V=V,delta=diff))
 out10(tag+'.csv',data)
 print(mode,len(data),max(abs(z['delta']) for z in data),flush=True)

