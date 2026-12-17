from joint12 import table,write,np,p
from math import pi
from pathlib import Path
from scipy.integrate import quad
qs=[]
for f in sorted(Path('.').glob('trace_*.npz')):
 _,s0,g=f.stem.split('_')
 a=next({k:float(y)for k,y in t.items()if k not in ['key','tag']} for t in table('coupled') if t['tag']=='RS'and t['key']=='LC' and t['P0']==s0 and float(t['gap'])==int(g)/1000)
 z=dict(np.load(f))
 F=np.load(p/'RS.npz')['w'][1,:,int(a['j'])]
 q0,q1,q2=z['p0']*z['da'],z['pc']*z['da'],z['pt']*z['dA']
 cr=q0@z['y'];cc=-q1@z['y'];ct=-q2@z['Y']
 mom=(81.95-73)*F[1:3]-[F[5],-F[4]]
 d=z['displ'];r=z['rad'];chi=z['chi'];phi=np.linalg.norm(chi)
 pair=max(0.,phi*2.3-2*a['gap'])/(1/.3+1/.7)*10.3*50000
 P=a['P']
 err=max(abs(np.r_[q0.sum()-P,q1.sum()-P,q2.sum()-P,
     r.sum(axis=0)-F[1:3],cr+cc+z['x']@r-mom,cc-ct+pair*2.3*chi/phi,pair-a['Q']]))
 # area integrals by arc, without discrete thread quadrature
 def v(rad,m):
  t=z['z'][2];alpha=np.arccos(np.clip(-t/(rad*phi),-1,1))
  if m==0:return rad*(2*alpha*t+2*np.sin(alpha)*phi*rad)
  return rad**2*(2*t*np.sin(alpha)+phi*rad*(alpha+np.sin(2*alpha)/2))
 ps,ms=[quad(v,(11-5*3**.5/16)/2,5.5,args=(i,),epsabs=1e-12)[0]*50000*3 for i in range(2)]
 proj=a['pThr']*3*pi/4*(11**2-(11-5*3**.5/16)**2)
 neck=P/(pi*(5.15**2-3.5**2))+np.linalg.norm(cc)*5.15/(pi/4*(5.15**4-3.5**4))
 assert err<2e-6 and P<=proj and abs(neck-a['neck'])<1e-7
 qs.append(dict(trace=f.stem,eq=err,axialArc=ps-P,momentArc=ms-a['thread'],neck=neck))
write('replay',qs);print(qs)
l=p.parent/'M4LR13_20261217'
def mass(k):return {a['id']:float(a['V'])*.00785 for a in table(k)}
u,v=mass(l/'L13C_E0'),mass('L14C_E0')
m=mass('changes14')
assert u.keys()==v.keys()
dif={k:v[k]-u[k]for k in u}
assert all(abs(w)<1e-7 for k,w in dif.items()if k not in m)
dm=sum(dif[i]for i in m)
write('diff',[dict(id=k,old=u[k],new=v[k],delta=dif[k])for k in m])
b={t['name']:float(t['net'])for t in table(l/'budget')}
b.update({'L08P+R5+J14C':b['L08P+R5+J13C']+dm,'L14C':b['L13C']+dm})
write('budget',[dict(tag=k,net=t,vsBase=t-b['L08P+R5'],**{f'm{i}':651.4067310517646-t-4*(i-210)for i in [210,220,230,250]})for k,t in b.items()if '13B'not in k])
print('dm',dm)

