from local5 import *
from itertools import combinations
def pack(a):
 s={k:v for k,v in a.items() if k[0] not in 'SH'}
 for j in 'CD':
  for i in (2,3):
   x=min(pair(j));s['H'+j+str(i)]=ax(x-5,x+31.4,8.5)
 for n in range(1,5):s['S'+str(n)]=g.compound(list(screw5().values()))
 return s
def check4(s,tag):
 v={k:np.array(g.mesh(p)).reshape(-1,3) for k,p in s.items()}
 w={k:fmodel(p) for k,p in v.items()};rows=[];ext=[];hits=set()
 for scene,t in scenes.items():
  for side in 'LR':
   d=transforms(t,side,s)
   ob={k:obj(w[k],d[k]) for k in v}
   n=-rot(t,'Body.hip_reference')[:,2];O=frame(t,side)[0];bx={}
   for k in v:
    T=d[k];a=v[k]@(T[:3,:3].T@n)+(T[:3,3]-O)@n
    ext.append(dict(scene=scene,side=side,k=k,lo=a.min(),hi=a.max()))
    bx[k]=a.min(),a.max()
   for a,b in combinations(v,2):
    if a[0] in 'CD' and b[0] in 'CD':continue
    if b in fixed and a.startswith('A') and b==a[1]+'_b'+a[2]:continue
    if a.startswith('M') and b.startswith('M') and a[1]==b[1]:continue
    if a.startswith('M') and b.startswith(('R','S')) and a[1]==b[1] and a[3]==('1' if b[0]=='R' else '0'):continue
    if a[0]=='B' and b in ('M%d_0'%mnum(a[1],int(a[2])),'S%d'%mnum(a[1],int(a[2]))):continue
    if a[0] in 'AB' and b[0]=='H' and b[1:]==a[1:]:continue
    r=max(bx[a][0]-bx[b][1],bx[b][0]-bx[a][1])
    method='axial'
    if r<10:
     r,_=gap(ob[a],ob[b]);method='fcl'
    rows.append(dict(scene=scene,side=side,a=a,b=b,method=method,d=r))
    if r<=0 and (a,b) not in hits:print('hit',scene,side,a,b,flush=True);hits.add((a,b))
 save5(tag+'_fit.csv',rows);save5(tag+'_ext.csv',ext)
 print(len(rows),sum(r['method']=='fcl' for r in rows),len(hits),min(r['lo'] for r in ext),max(r['hi'] for r in ext),flush=True)
 for ch in 'BHWS':
  print(ch,min((x for x in rows if ch in [x['a'][0],x['b'][0]]),key=lambda x:x['d']))
if __name__=='__main__':check4(pack(reload5()),'K05')
