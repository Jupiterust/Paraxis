from float5 import *
out=[]
for tag in ['I','V3']:
 a=rd('L05'+tag);m=sum(float(t['g'])for t in a)
 for r in a:
  assert abs(float(r['g'])-float(r['V'])*(.00785 if r['id'].startswith(('pin','key','shoe'))else .0027))<1e-8
 asm=rd('L05'+tag+'_E0');assert len(asm)==497
 assert abs(sum(float(t['g']or 0)for t in asm)-m-53.584334)<1e-6
 for r in rd('lock/retain')+rd('tray/lock')[5:]:
  key=('bay_' if 'cx'in r else '')+r['id']
  assert abs(float(r['g'])-float(next(t['g'] for t in asm if t['id']==key)))<1e-6
 w0=rd(str(cc/'massI'));m0=sum(float(r['g'])for r in w0)
 print(tag,m-109.8752841165,m-m0,m-109.8752841165+53.584334)
 zz=np.load(tag+'.npz')
 for pose,i,j in poses:
  B,T,r,_,W,_=geometry(pose)
  data=np.einsum('ij,ikjl->ikl',r,loads.reshape(4,2,6,-1)[:,:,:3,i:j])
  mask=np.array([int(z['share'])for z in v]).reshape(-1,4,2)[i:j].transpose(1,2,0)
  assert abs(data*(1-mask)).max()<5e-6
  print(pose,'floating branch axial',abs(data*(1-mask)).max())
 for idx in (None,6,14):
  ix=slice(None) if idx is None else slice(idx,None,16)
  t=(zz['ear'][...,2,:].sum(3)*np.array([1,-1])[None,:,None,None])[...,ix]
  print(tag,idx,'signed',t.min(),t.max())
  bound=abs(t).max()
  for mode,f in [('single',1),('double',2)]:
   b=1.2*f;h=.6;arm=.46
   vm=bound*np.hypot(6*arm/(b*h**2),np.sqrt(3)*1.5/(b*h))
   out.append(dict(tag=tag,mask=idx,mode=mode,T=bound,VM=vm))
wr('locks',out)
rad=.05+.02+.01+13*23e-6*40
print('hot',rad,'engaged',.45-rad-.03-.1,'pressure',6.90216/(6*(.45-rad-.03-.1)))
print('cold',.10-rad,1-.16-.06-.10-176*23e-6*40)
assert max(float(t['hit'])for t in rd('touch'))==0

