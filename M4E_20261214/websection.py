"""First-order support rib at root and immediately above the near bearing. Nominal 5 x 8, no fillets."""
from pathlib import Path
import json,numpy as np,csv,math
d=Path(__file__).parent
G=json.loads((d/'geometry.json').read_bytes())
rows=[]
for k,g in G.items():
 h=k[:-2];h=h if h.endswith('.json') else h+'.json'
 a=json.loads((d.parent/'F0F1_J_01/result'/h).read_bytes())['legs']['LR'.index(k[-1])]['support']
 for l in (1,2):
  e=a['outputs'][l-1]
  r=next(x for x in (d/('F0_'+k[-1]+'.tsv')).read_text().splitlines() if x.split('\t')[1]==f'N{l}_case')
  R=np.array(r.split('\t')[2:11],float).reshape(3,3)
  pairs=[np.array(e[n]) for n in ('near_N','far_N')]
  for z in (0,15):
   stress=0;tau=0
   for q in range(4):
    j=(-1)**q;i=(-1)**(q//2)
    top=bottom=0
    for pos,u in zip([12,30],pairs):
     if pos<=z:continue
     def bend(b):
      v=R@b
      M=np.cross([11.5,0,pos-z],v)
      return v[2]/40+j*M[0]/(5*8**2/6)+i*M[1]/(8*5**2/6)
     vec=np.array(list(map(bend,np.eye(3))))
     top+=np.max(vec[:,None]*u,axis=1).sum()
     bottom+=np.min(vec[:,None]*u,axis=1).sum()
    stress=max(stress,abs(top),abs(bottom))
   f=pairs[-1] if z else sum(pairs)
   torsion=11.5*max(abs(np.min(R[1,:,None]*f,axis=1).sum()),abs(np.max(R[1,:,None]*f,axis=1).sum()))
   rows.append(dict(key=k,channel=l,z_mm=z,bending_axial_MPa=stress,torsion_Nmm=torsion))
for z in (0,15):
 for col in ('bending_axial_MPa','torsion_Nmm'):print(max((a for a in rows if a['z_mm']==z),key=lambda x:x[col]))
with (d/'web.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.DictWriter(f,rows[0]);w.writeheader();w.writerows(rows)
