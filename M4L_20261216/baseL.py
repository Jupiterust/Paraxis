from loc import *
from kscan12 import pack,gap,obj,fmodel
import merge12
local=get(u11.parent/'M4K2R11_20261216'/'K12S_local.step')
def models():
 merge12.get=lambda p: local if str(p)=='K12R_local.step' else get(p)
 d=merge12.local6()
 for j in '1234':
  d['F'+j+'_0']=local[15]
  d['M'+j+'_2']=g.compound(local[:14])
 return d
def sims():
 d=models()
 for n in '1234':d['R'+n]=g.compound([d.pop('F'+n+'_'+str(i)) for i in range(7)])
 return pack(d)
def poses(t,s,parts):
 return {k:inv(t)@x for k,x in transforms(t,s,parts).items()if k in parts}
def pts(v,T):return v@T[:3,:3].T+T[:3,3]
if __name__=='__main__':
 parts=sims()
 mesh={k:np.array(g.mesh(v)).reshape(-1,3)for k,v in parts.items()}
 d={}
 for s in 'LR':
  for key,t in scenes.items():
   for k,T in poses(t,s,parts).items():
    if s=='L'and k[0]in 'ABCDH' or s=='L'and key=='E0':d[s+'-'+key+'-'+k]=pts(mesh[k],T)
 np.savez_compressed('cloud.npz',**d)
 for k in parts:
  vs=np.concatenate([v for n,v in d.items()if n.endswith('-'+k)])
  if k[0]not in 'RWM' or k[1]=='1':print(k,np.round(vs.min(0),2),np.round(vs.max(0),2))
 print(len(parts))
