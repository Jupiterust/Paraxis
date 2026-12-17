from math import pi,asin,sin,cos,radians,degrees
import numpy as np,csv
def save(name,rows):
 with open(name+'.csv','w',newline='')as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def rd(name):
 return list(csv.DictReader(open(name+'.csv',encoding='utf-8-sig')))
# q=F3 from the parent model before numerical projection. q0 removes friction.
eyes=rd('../eyes10'); rows=[];ch=[]
for tag in sorted({r['tag']for r in eyes}):
 e=dict(np.load('../'+tag+'.npz'))
 sub=[r for r in eyes if r['tag']==tag]
 assert len(sub)==8*len(e['ix'])
 for j in range(len(e['ix'])):
  for k,name in enumerate(('LC','LD','RC','RD')):
   r,u=sub[8*j+2*k:8*j+2*k+2]
   assert r['part']==name[-1]+'2' and u['part']==name[-1]+'3' and r['motor'][0]==name[0] and int(r['ix'])==e['ix'][j] and int(r['mirror'])==e['flip'][j]
   q,W,z,drag,a,b,spare=[e[l][k,j] for l in ('q','W','z','drag','a','b','spare')]
   dif=max(abs(float(u['Fx'])-q),abs(float(r['Fx'])-(W-q)))
   assert dif<1e-5
   if abs(z)<1e-8:
    assert spare>0
    q0=0 if k<2 else W
   else:q0=q-drag*np.sign(z)
   assert abs(q-q0)<=drag+1e-7
   Fa=W-q0;Fb=q0
   if spare>1e-8:assert abs(Fb if k<2 else Fa)<1e-7,(k,j,q,z,drag,W,Fb,Fa,spare,tag)
   ring=max(0.,Fa,-Fb);washer=max(Fb,0.);shoulder=max(-Fa,0.)
   rows.append(dict(tag=tag,ix=r['ix'],mirror=r['mirror'],name=name,ring=ring,washer=washer,shoulder=shoulder,F2=Fa,F3=Fb,friction=q-q0,projection_error=dif,ringP=4*ring/(pi*(6.98**2-6.825**2)-.20*.155),ringB=24*ring*3.47/(pi*13*1.36**2),washerB=24*washer*1.8/(pi*16.6*(.50 if k<2 else 1.03)**2)))
save('ring10',rows)
for key in ['ring','washer','shoulder','washerB','projection_error']:
 print(key,max(rows,key=lambda r:r[key]))
