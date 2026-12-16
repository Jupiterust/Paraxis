from rails import *
import hashlib
base=Path('E:/Paraxis/M4K2R11_20261216')
for src in (base,'E:/Paraxis/M4K2R2_20261216'):
 for line in (Path(src)/'SHA256.txt').read_text(encoding='utf-8-sig').splitlines():
  digest,path=line.split('  ',1);assert hashlib.sha256((Path(src)/path).read_bytes()).hexdigest().upper()==digest.upper(),path
print('K12 and K03 source manifests match')
assert hashlib.sha256((base/'K12_review.zip').read_bytes()).hexdigest().upper()=='94F43F2CDE461A33CBCDD403C56F558355D3C67A204453460D546D1ACD75F489'
Path('sources.json').write_bytes((base/'sources.json').read_bytes())
nets=rd('load/net')
F=loads.T.reshape(-1,8,6)
eq=F.sum(1);eq[:,3:]+=np.cross(P,F[:,:,:3]).sum(1)
check=np.array([[float(r[k])for k in ('Fx','Fy','Fz','Mx','My','Mz')]for r in nets])
print('reduction',abs(check-eq).max());assert abs(check-eq).max()<1e-6
mat=json.load(open('motors.json'))
for tag in ('','B'):
 a=np.load(tag+'sol.npz');U=a['D'].reshape(-1,6,832);x=a['nodes']
 # virtual work, balance by explicit direct independent force couples
 S=a['R'].reshape(-1,6,832)
 err=np.vstack((S[:,:3].sum(0),S[:,3:].sum(0)+np.cross(x[:,None,:],S[:,:3].transpose(0,2,1)).sum(0).T))+eq.T
 print(tag,'static balance',abs(err).max());assert abs(err).max()<1e-5
 centered=[]
 for j,k in enumerate(mot):
  b=np.array(mat[k]);v=b[:3,3]-.5*b[:3,1]-P[j]
  c=U[j,:3].T+np.cross(U[j,3:].T,v)
  critical=np.linalg.norm(c,axis=1)
  O=np.array([0,(-125 if k[0]=='L' else 125),0])
  H=U[j,:3].T+np.cross(U[j,3:].T,O-P[j])
  centered.append(H)
  for lo,hi in ((0,768),(768,800),(800,832)):
   q=critical[lo:hi].argmax()+lo
   if j==0 and lo==0:r=[]
   r.append(dict(motor=k,group=lo,worst=q,defl=critical[q],ctrl=nets[q]['scene']))
 wr(tag+'face',r)
 print('output face max',max(r,key=lambda x:x['defl']))
 pairs=[]
 for j in range(0,8,2):
  hm=np.linalg.norm(centered[j]-centered[j+1],axis=1)
  for lo,hi in ((0,768),(768,800),(800,832)):
   q=hm[lo:hi].argmax()+lo;pairs.append(dict(motor=mot[j],second=mot[j+1],group=lo,worst=q,defl=hm[q],ctrl=nets[q]['scene']))
 wr(tag+'hip',pairs)
 print('hip max',max(pairs,key=lambda x:x['defl']))
 for r in rd(tag+'compare'):
  if r['t']=='1'and r['variant']=='pads'and r['fixture']=='center'and r['flex']=='0'and r['group']=='0':
   print('mesh',r['h'],r['disp'],r['angle'],r['rel'],r['jointM'])
 a=sum(float(r['grams'])for r in rd('frame'+tag));b=2*2.7e-3*508*(26*22-24*20)
 print('with plate',a,'rails',b,'net',a-8*5086.818709098418*.0027)
 assert abs(sum(float(r['grams'])for r in rd('frame'+tag)[8:])-b)<1e-6
 print('max vdiff',max(abs(float(x['delta'])) for x in rd('validated'+tag)))

