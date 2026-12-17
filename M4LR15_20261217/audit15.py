from pathlib import Path
import csv,hashlib,numpy as np
from math import sqrt,pi,atan,degrees
from scipy.integrate import quad
import beam14 as old,pinC as new
base=Path("E:/Paraxis/M4LR14_20261217")
def read(k):
 with open(str(k)+'.csv',encoding='utf-8-sig')as f:return list(csv.DictReader(f))
write=new.write
def main():
 n=0
 for l in (base/'SHA256.txt').read_text().splitlines():
  h,f=l.split('  ',1);assert hashlib.sha256((base/f).read_bytes()).hexdigest().upper()==h;n+=1
 print('L14 SHA',n)
 audits=[]
 for pattern in ('elastic/trace*','helix_*','thread/raw*'):
  for path in sorted(Path('.').glob(pattern+'.npz')):
   with np.load(path)as r:
    if 'pts'in r:
     i,t,R,x,y,w=r['pts'].T
     z=r['z'];T=np.c_[np.ones(len(i)),x/5.4,y/5.4,-(i[:,None]>=np.arange(1,len(z)-2)).astype(float)]
     bal=T.T@(w*r['pr'])+r['diag']*z-r['force']
     law=r['pr']-50000*np.maximum(T@z-r['gap'],0)
    else:
     q0=r['da']*r['p0'];q1=r['da']*r['pc'];qt=r['dA']*r['pt']
     F=r['f'];R=r['rad'];P=r['P'];z=r['z'];y=r['y'];Y=r['Y']
     cr=q0@y;cc=-q1@y;ct=-qt@Y
     bal=np.r_[q0.sum()-P,q1.sum()-P,qt.sum()-P,R.sum(0)+(r['rr']if 'rr'in r else 0)-F.sum(0),
               r['x']@R+cr+cc-r['t']@F,cc-ct,P-(r['delta']-sum(z))/r['ca'],F.sum(0)-r['F'][1:3]]
     ext=0
     if 'shrink'in r:
      H=(r['j'][:,None]>=[1,2]).astype(float)
      ext=r['leadGap']+H@r['shrink'];bal=np.r_[bal,H.T@qt-r['shrink']/r['D']]
     law=np.r_[r['p0'],r['pc'],r['pt']]-50000*np.maximum(0,np.r_[z[0]+y@r['theta'][0],z[1]-y@r['theta'][1],z[2]+Y@r['chi']-ext])
     tag='RE' if 'shrink'in r else 'RS'
     with np.load(base.parent/'M4LR10_20261217'/(tag+'.npz'))as data:
      rec=next(t for t in read('assembly')if t['tag']==tag and t['key']=='LC')
      assert np.array_equal(r['F'],data['w'][1,:,int(rec['j'])])
    audits.append(dict(file=path.as_posix(),bal=max(abs(bal)),law=max(abs(law))))
 write('audit',audits)
 for k in ['bal','law']:print(k,max(x[k]for x in audits))
 assert max(x['bal']for x in audits)<2e-6 and max(x['law']for x in audits)<1e-7
 def vols(k):return {t['id']:float(t['V'])for t in read(k)}
 vals=[vols(base/'J14C_fitted')]+[vols('J15'+i+'_fitted')for i in 'ABCD']
 a=pi*(5.20**2-5.155**2)
 b=.05*pi*(5.51**2+5.58**2-2*5.20**2)
 c=pi*(5.58**2-5.20**2)*2.70-8*quad(lambda y:sqrt(.82**2-y*y)*(sqrt(5.58**2-y*y)-sqrt(5.2**2-y*y)),0,.82)[0]
 s=pi*(5.5**2-5.15**2)*.15
 u=pi*.29*(4**2-3.5**2-6**2+5.15**2)
 diff=[];bud=[];V=vols(base/'L14C_E0')
 for name,vo,dv,ds in zip('ABCD',vals[1:],[-a,-a-b,-a-b-c,-a-b],[0,s,s+u,s+u]):
  for key in vals[0]:
   calc=dv if key.endswith('_cap')else ds if key.endswith('_monobloc')else 0
   change=vo[key]-vals[0][key]
   diff.append(dict(tag=name,id=key,actual=change,formula=calc,error=change-calc))
  dm=.00785*(sum(vo.values())-sum(vals[0].values()))
  if name!='A':
   X=vols('L15'+name+'_E0');assert X.keys()==V.keys() and abs(.00785*(sum(X.values())-sum(V.values()))-dm)<1e-6
  for t in read(base/'budget')[-2:]:
   net=float(t['net'])+dm
   bud.append(dict(tag=t['tag'].replace('14C','15'+name),dm=dm,net=net,**{'m'+str(k):651.4067310517646-net-4*(k-210)for k in [210,220,230,250]}))
 write('diff',diff);write('budget',bud)
 print('volume',max(abs(x['error'])for x in diff))
 assert max(abs(x['error'])for x in diff)<1e-6
 print('phase',degrees(atan(.015/5.05)+atan(.020/7.4)))
 rows=[];traces=[]
 for g,m in [('D',old),('C',new)]:
  for K in [1e4,5e4,2e5]:
   for tilt in [0,.001,.004,-.004]:
    tr=[];v=m.solve(K=K,tilt=tilt,trace=tr)
    runs=[('static',v,tr)]
    if tilt==0:
     for gap in [.035,.075,.150]:
      tr=[];p=m.F*(1+sqrt(1+2*gap/(v['withdraw']-.035)))
      r=m.solve(K=K,P=p,trace=tr)
      runs.append((str(gap),r,tr))
    for mode,r,tr in runs:
     x=np.array([t['x']for t in tr]);f=np.array([t['f']for t in tr])
     eq=max(abs(f.sum()),abs(f@x),abs(sum(t['f']for t in tr if t['zone']=='cap')-r['P']))
     ma=max(abs(np.maximum(x[:,None]-x,0)@f))
     assert eq<1e-7 and abs(ma-r['Mmax'])<1e-7
     err=0 if mode=='static'else r['U']-m.F*(float(mode)+r['withdraw']-.035)
     rows.append(dict(ver=g,mode=mode,bal=eq,energy=err,**r))
     traces.extend(dict(ver=g,mode=mode,**t)for t in tr)
 write('catch',rows);write('zones',traces)
 print('energy',max(abs(r['energy'])for r in rows))
if __name__=='__main__':main()
