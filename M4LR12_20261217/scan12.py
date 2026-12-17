from baseL import *
import sys
def scan(name):
 f=dict(zip([x['id']for x in readcsv('L12M_E0.csv')],get('L12M_E0.step'),strict=True))
 arms=[s+'A'+x+j for s in 'LR' for x in 'CD' for j in '23']
 if name=='DISABLED':
  for a in arms+locks:
   q=get('arm/LBC'+a[-1]+'.step')[0]
   f[a]=q if a[0]=='L'else g.tx(q,xf(np.eye(3),np.array([0.,250.,0.])))
 def tr0(t):
  d={}
  for s in 'LR':
   raw=trans(t,s)
   for k in f:
    if k[0]!=s:continue
    z=k[1:]
    if z.startswith('H'):z='B'+z[1:3]
    if z.startswith('S'):z='M'+z[1]+'_0'
    if z.endswith(('_cap','_pull','_tab','_sleeve')):z=z[0]+'_monobloc'
    if z in raw:d[k]=inv(t)@raw[z]
  return d
 ini=tr0(ref)
 locks=[s+q+"_"+v for s in "LR" for q in "CD" for v in ["cap","pull","tab","sleeve"]]
 assert set(locks)<=ini.keys()
 mesh={k:np.array(g.mesh(q)).reshape(-1,3)for k,q in f.items()}
 model={};rows=[]
 box={k:np.stack([a.min(0),a.max(0)])for k,a in mesh.items()}
 for key,t in scenes.items():
  mats={k:T@np.linalg.inv(ini[k]) for k,T in tr0(t).items()}
  bd=box.copy()
  for k,T in mats.items():
   p=pts(mesh[k],T);bd[k]=np.stack([p.min(0),p.max(0)])
  ob={}
  def getob(k):
   if k not in model:model[k]=fmodel(mesh[k])
   if k not in ob:ob[k]=obj(model[k],mats.get(k,np.eye(4)))
   return ob[k]
  for a in arms+locks:
   i=bd[a]
   for b,j in bd.items():
    if a in locks and (b.startswith(a[:2]+'_') or b in arms):continue
    if a==b or b==a[0]+a[2]+'_b'+a[3] or b.startswith(a[0]+'H'+a[2:]):continue
    if np.max([i[0]-j[1],j[0]-i[1]])>4:continue
    dist=gap(getob(a),getob(b))[0]
    V=common6(g.tx(f[a],mats[a]),g.tx(f[b],mats[b])if b in mats else f[b]) if dist<.05 else ''
    rows.append(dict(scene=key,a=a,b=b,gap=dist,common=V))
  print(key,min((x for x in rows if x['scene']==key),key=lambda x:x['gap']),flush=True)
 out10('scan'+name+'.csv',rows)
 print('overlaps',[x for x in rows if x['common'] and x['common']>1e-6][:10])
if __name__=='__main__':scan(sys.argv[1])


