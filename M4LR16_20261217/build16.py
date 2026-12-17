from short12 import *
old=d.parent/'M4LR15_20261217'
def readparts(file):return {i:q for i,(q,x)in loadset(old/file).items()}
def mod(k,base,pin,r,spacer=False):
 T=axis(*k);a,b=dims(k);z=a-pin
 def l(i):return g.tx(base[k+'_'+i],np.linalg.inv(T))
 def bore(R,x=-12,L=24):return g.cyl(R,z,L,x,0,(1,0,0))
 # remake turned features, do not fill area outside former axial material
 sh=g.cut(l('monobloc'),g.block(-9,-9,a-6,18,18,3.7))
 sh=g.union(sh,g.ring(5.15,3.5,a-5.35,3.2))
 sh=g.cut(sh,bore(.815))
 cap=g.union(g.ring(7.6,r,a-5,5),g.ring(10,r,a-1.2,1.2))
 for y in [6.6,-12.6]:cap=g.cut(cap,g.block(-12,y,a-5.1,24,6,3.5))
 cap=g.cut(cap,g.cyl(5.51,a-2.05,2.10))
 cap=g.cut(cap,g.cyl(5.58,a-2.35,.30))
 cap=g.union(cap,bore(1.26,7.25,.72))
 cap=g.cut(g.cut(cap,bore(.82)),bore(.95,7.50,.90))
 shift=np.eye(4);shift[2,3]=3.4-pin
 out={'cap':simple(cap),'monobloc':simple(sh),'pull':g.tx(l('pull'),shift),'tab':g.tx(l('tab'),shift)}
 if spacer:
  out['sleeve']=simple(g.cut(l('sleeve'),g.cyl(7.1,a-.1,.46)))
  out['cap']=simple(g.cut(out['cap'],g.ring(7,5.95,a-.18,.20)))
  out['shim']=g.ring(6.95,6.05,a-.18,.54)
 return {k+'_'+i:g.tx(q,T)for i,q in out.items()}
if __name__=='__main__':
 base=readparts('J15D35_fitted')
 for tag,pin,r,spacer in [('ref',3.40,5.2,False),('P',3.45,5.2,False),('G',3.45,5.16,False),('T',3.45,5.17,False),('S',3.45,5.17,True)]:
  mods={}
  for k in keys:mods.update(mod(k,base,pin,r,spacer))
  if tag=='ref':
   rr=[]
   for k,q in mods.items():
    v=precision(q)[0];w=precision(base[k])[0]
    c=common6(base[k],q)
    rr.append(dict(id=k,V=v,W=w,common=c,error=v+w-2*c))
   out10('ref.csv',rr);print('ref',max(abs(t['error'])for t in rr),flush=True)
   assert max(abs(t['V']-t['W'])for t in rr)<1e-6
   assert max(abs(precision(q)[i]-precision(base[k])[i])for k,q in mods.items()for i in range(1,4))<1e-6
   continue
  assembly=export('J16'+tag+'_fitted',{**base,**mods})
  pairs('jointPairs'+tag,assembly,mods)
  if tag in ['T','P']:
   full=export('L16'+tag+'_E0',{**readparts('L15D_E0'),**mods})
   pairs('pairs16'+tag,full,mods)

