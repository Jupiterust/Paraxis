from shop10 import *
forces=json.loads((k9/'forces.json').read_bytes())
loads=readcsv(k9/'chain.csv')
assert len(forces)==len(loads)==960
s=get('P10A.step')[0]
for j in range(6):
 band=g.tx(ann(2.9,4.4,-4.55,-4.45),turn(j))
 print('band missing',j,vol(band)-V(share(s,band)),flush=True)
q=np.array([v['Q']for v in forces]);m=np.array([v['m']for v in forces]);n=np.array([v['N']for v in forces])
S=np.linalg.norm(q,axis=-1)
rho=(4.4**2+2.9**2)/(4*4.4)
C=abs(n)+np.linalg.norm(m+28.5*q,axis=-1)/rho
print('rho',rho)
out=[]
for mu in [.12,.18,.25]:
 for g1 in ['foot','challenge','Q1','450']:
  mask=[x['group']==g1 for x in loads]
  for mode,t in [('tilt',C),('friction',C+S/mu)]:
   i,j=np.unravel_index(np.argmax(np.where(np.array(mask)[:,None],t,-1)),t.shape)
   out.append(dict(group=g1,mu=mu,mode=mode,P=t[i,j],row=i,j=j,n=n[i,j],peak=S[i,j],M=np.linalg.norm(m[i,j]+28.5*q[i,j])))
   if mu==.18:print(out[-1],flush=True)
tab('split.csv',out)

