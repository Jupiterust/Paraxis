from prep11 import *
from math import pi,sqrt
allr=readcsv('mix.csv');w=json.loads(Path('mix.json').read_bytes());src=json.loads((k9/'forces.json').read_bytes())
e=np.array([0,1,0])
ang=np.arange(6)*pi/3
x,z=np.cos(ang),np.sin(ang)
err=[];num=[]
area=pi*(16-3.44**2)
for v,r in zip(w,allr,strict=True):
 t=src[int(r['row'])];F=t['f'];M=t['M']
 a,b=np.array(v['shear']).T;N=np.subtract(v['normal'],v['bolt'])
 L=np.array(v['moment']).sum(0)
 # rear 6-force balance with moments transported from motor face to y=-33
 err.extend([sum(a)-F[0],sum(b)-F[2],sum(N)-F[1],z@a-x@b-M[1]/53])
 H=M+32.5*np.cross(e,F)
 err.extend([x@N+(L[0]-H[2])/53,z@N+(L[1]+H[0])/53])
 if int(r['id'])in (745,776,326,3635,4275,4274):
  # signed disk quadrature: center + four cardinal points at r/sqrt(2)
  for i,p in enumerate(v['base']):
   force=np.zeros(3)
   for R,off,s in [(4,np.zeros(2),1),(3.44,v['shift'][i],-1)]:
    for ax in np.array([[1,0],[0,1],[-1,0],[0,-1]]):
     u=off+R/sqrt(2)*ax
     force+=pi*R**2/4*s*(p+500000/(4*1.7396)*np.dot(u,v['tilt'][i]))/area*np.r_[1,u]
   num.extend(force-np.r_[v['normal'][i],v['moment'][i]])
print('rear, moment quadrature',max(map(abs,err)),max(map(abs,num)))
assert max(map(abs,err))<1.1e-6 and max(map(abs,num))<1e-7
a=[v for v in allr if v['tag']=='ref']
for q in readcsv(k/'refine.csv')[:15]:
 v=next(v for v in a if v['row']==q['row']and v['ecc']==q['ecc'])
 assert max(abs(float(q[h])-float(v[h]))for h in ['edge','bolt','pmax'])<.001
s=json.loads((k/'sections.json').read_bytes());err=[]
for r in readcsv('arm/arm11.csv'):
 c=next(c for c in s[r['i']]['cuts'] if c['x']==float(r['x']))
 mats=np.array([q['mat']for q in c['section']])
 if int(r['weak']):mats[int(r['weak'])-1]*=.7
 v=np.linalg.solve(mats.sum(0),[float(r[h])for h in ['net','YZ','ZZ']])
 err.append(max(abs(mats[:,0]@v-np.array([float(r[h])for h in ('Npos','Nneg')]))))
print('C arm',len(err),max(err));assert max(err)<1e-6
err=[]
for r in readcsv('arm/pinCheck.csv'):
 t={k:float(v)for k,v in r.items()if k not in ('name','metric','group','slope')}
 err.extend([t['torsion']-t['side']*(t['dog']-t['dog2'])*(sqrt(65)+sqrt(14.25))/2-t['r']*(t['Y2']-t['Y1']),t['axial']*0+abs(t['axial'])*t['sign']-sum(t[k]for k in ['sh1','sh2','X1','X2'])])
print('DP05',max(map(abs,err)));assert max(map(abs,err))<1e-6
for path in [k/'serviceB.step','head/Head11.step','head/Lock11.step']:
 a=get(path)
 assert all(valid(v)[:2]==(1,True) for v in a)
 m=sum(vol(v)*(.0027 if i in [0,14,15]else .0014 if i==1 else .00785)for i,v in enumerate(a)if not 16<=i<22)
 print(path,m,m-vol(a[15])*.0027)
print('A1 checks OK')
