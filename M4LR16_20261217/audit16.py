from pathlib import Path
import csv,math,hashlib,numpy as np
p=Path('E:/Paraxis/M4LR15_20261217')
def read(k):
 with open(str(k)+'.csv',encoding='utf-8-sig')as f:return list(csv.DictReader(f))
def save(k,t):
 with open(k+'.csv','w',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,t[0]);w.writeheader();w.writerows(t)
num=lambda t,k:float(t[k])
def main():
 lines=(p/'SHA256.txt').read_text().splitlines()
 for line in lines:
  h,f=line.split('  ',1);assert hashlib.sha256((p/f).read_bytes()).hexdigest().upper()==h
 print(len(lines),'L15 SHA256 match')
 a=read('loaded')
 checks=[]
 for file in sorted(Path().glob('trace_*.npz')):
  _,name,tag=file.stem.split('_')
  rec=next(t for t in a if (t['label'],t['tag'],t['key'],t['phase'],t['h'])==(name,tag,'LC','240','5'))
  with np.load(file)as u,np.load(p.parent/'M4LR10_20261217'/(tag+'.npz'))as src:
   assert np.array_equal(src['w'][1,:,int(rec['j'])],u['F'])
   x=u['x'];f=u['f'];R=u['rad'];P=u['P'];y=u['y'];yc=u['yc'];Y=u['Y']
   q=u['p0']*u['da'];c=u['pc']*u['dc'];t=u['pt']*u['dA']
   H=(u['j'][:,None]>=[1,2]).astype(float)
   moment=u['t']@f
   theory=(81.95-73)*u['F'][1:3]-np.array([u['F'][5],-u['F'][4]])
   e=np.r_[q.sum()-P,c.sum()-P,t.sum()-P,R.sum(0)-u['F'][1:3],x@R+q@y-c@yc-moment,c@yc-t@Y,moment-theory,
    u['shrink']/u['D']-t@H,(u['delta']-sum(u['z']))/u['ca']-P]
   b=u['theta'];z=u['z'];d=u['displ'];r=np.linalg.norm(d,axis=1)
   law=np.r_[u['pc']-u['kc']*np.maximum(0,z[1]-yc@b[1]),u['p0']-5e4*np.maximum(0,z[0]+y@b[0]),
       u['pt']-5e4*np.maximum(0,z[2]+Y@u['chi']-H@u['shrink']-u['leadGap']),
       (R-5e4*(x[1]-x[0])*(np.maximum(r-.01,0)/np.maximum(r,1e-30))[:,None]*d).ravel()]
   checks.append(dict(file=file.name,eq=max(abs(e)),law=max(abs(law))))
 for file in sorted(Path().glob('wall_*.npz')):
  with np.load(file)as u:
   X=u['X'];T=u['tri'];q=X[T];M=q[:,1:]-q[:,0:1];v=u['U'].reshape(-1,2);diff=v[T[:,1:]]-v[T[:,0:1]]
   grad=np.linalg.solve(M,diff)
   eps=np.c_[grad[:,0,0],grad[:,1,1],grad[:,0,1]+grad[:,1,0]]
   stress=u['stress']
   law=eps-np.c_[stress[:,0]-.3*stress[:,1],stress[:,1]-.3*stress[:,0],2.6*stress[:,2]]/210000
   F=u['F']+u['R'];mom=X[:,0]@F[:,1]-X[:,1]@F[:,0]
   e=np.r_[F.sum(0),mom,u['F'].ravel()@u['U']-np.sum((eps*stress).sum(1)*u['vol'])]
   checks.append(dict(file=file.name,eq=max(abs(e)),law=abs(law).max()))
 save('audit',checks)
 print('max eq / law',max(t['eq']for t in checks),max(t['law']for t in checks))
 assert max(t['eq']for t in checks)<2e-6 and max(t['law']for t in checks)<1e-7
 b={(t['tag'],t['key'],t['phase'],t['settle']):t for t in read(p/'assembly')if t['Et']=='210000'and t['P0']=='2500'}
 errs=[]
 for t in a:
  if t['label']=='T'and t['h']!='6':
   old=b[t['tag'],t['key'],t['phase'],t['settle']]
   errs.append(max(abs(num(t,k)-num(old,k))for k in ('P','line','peak','cap','root')))
 print('historical rows',len(errs),max(errs));assert len(errs)==288 and max(errs)<1e-6
 for r in read('relief/exit'):
  s=num(r,'slope');d=5.51-num(r,'bore')/2+.005
  need=.5/16+max(d/math.sqrt(3),d/s)
  assert abs(.30-.06-need-num(r,'trialMargin'))<1e-8
 for r in read('center/guide'):
  v=lambda k:num(r,k)
  loss=(v('diam')-10.30)*500-v('tol')-(5150+v('tol')/2)*(v('strain')+1/math.cos(v('slope'))-1)-1000*max(abs(v('end')-v('tc')),abs(v('start')-v('tc')))*math.tan(v('slope'))-1
  assert abs(loss-v('lowE'))<1e-8
 for t in read('spring/axial'):
  assert abs(max(0,2500-1000*(num(t,'h')+num(t,'extra'))/num(t,'C'))-num(t,'ret'))<1e-6
 for t in read('fit16'):
  q=math.radians(.02)+num(t,'theta')
  left=(14+802.5)*math.cos(q)-7600*math.sin(q)-802.5-2-2350*num(t,'theta')-num(t,'z')-max(0,math.hypot(7,5+10/360)-9)
  assert abs(left-num(t,'pin2'))<1e-7
 zones=read('zones')
 for i,t in enumerate(read('pin')):
  u=zones[i*128:(i+1)*128];x=np.array([num(w,'x')for w in u]);f=np.array([num(w,'f')for w in u])
  assert max(abs(f.sum()),abs(x@f),abs(f[:32].sum()+f[-32:].sum()-num(t,'P')),abs(max(abs(np.maximum(x[:,None]-x,0)@f))-num(t,'Mmax')))<1e-7
 for file in ['loaded','fit16','probe','wall','geometry','volume','pin','shock','retention','scanP','scanT']:
  ts=read(file);print(file,len(ts))
if __name__=='__main__':main()
