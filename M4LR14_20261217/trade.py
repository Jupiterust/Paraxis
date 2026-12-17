from coupled import *
r=[]
for b,F in cases():
 for p in [2000,2500,3000]:
  for u,c,N in [(0.,0.,2),(.005,0.,2),(.005,5e-6,3),(0.,5e-6,3)]+([(.005,0.,3),(.002,0.,3)]if p==2500 else []):
   r.append({**b,**calc(b['key'],F,p,N=N,extraC=c,settle=u)})
write('trade',r)
b,F=next((b,F)for b,F in cases()if b['key']=='LC'and b['tag']=='RS')
r=[]
for p in [500,2000,3000]:
 for g in [0,.001,.005]:
  for span in [2.3,2.8,4,6,8,12,24,40,60]:
   r.append(calc('LC',F,p,gap=g,span=span))
write('span',r)
s=[]
for name in ('coupled','settled','trade'):
 z=read(name+'.csv')
 levels=sorted(set((float(a['P0']),float(a['settle']),float(a['extraC']),float(a['gap']),int(a['N'])) for a in z))
 for p,u,c,g,n in levels:
  v=[a for a in z if (float(a['P0']),float(a['settle']),float(a['extraC']),float(a['gap']),int(a['N']))==(p,u,c,g,n)]
  assert len(v)==24
  s.append(dict(batch=name,P0=p,um=u*1000,extra_um_kN=c*1e6,gap_um=g*1e3,N=n,low=min(float(a['retained'])for a in v),
   high=max(float(a['retained'])for a in v),active=sum(float(a['Q'])>1e-6 for a in v),
   rootLift=sum(float(a['rootOpen'])>1e-9 for a in v),capLift=sum(float(a['capOpen'])>1e-9 for a in v),
   **{j:max(float(a[j])for a in v)for j in ['pThr','pRoot','pCap','neck','cap','Q','phi','share','line','critical_um','res']}))
write('summary14',s)

