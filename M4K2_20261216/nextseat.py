from axes import *
table=readcsv('final.csv');forces=json.loads(Path('final.json').read_text())
raw=readcsv(K/'shaft/affine.csv');out=[]
for i,r in enumerate(table):
 for idx,j in enumerate('CD'):
  t=scenes[r['case'] if i>=96 else 'II_L_080']
  a=raw[i//2*2+idx]
  p=forces[2*i+idx]
  x=np.array(p['s']);g=np.column_stack([np.zeros(len(x)),p['R']])
  side=r['side'];L=4.974 if j=='C' else 5.8;X=99.107 if j=='C' else 87.60
  for k in (2,3):
   U=basis(t,side,j)[:3,:3].T@place(t,j,k,side)[:3,:3];axis0=U@np.r_[np.cos(np.radians(60 if j=='C' else 65)),np.sin(np.radians(60 if j=='C' else 65)),0]
   axis0=unit(axis0)
   b=x>81 if k==2 else x<81
   M=np.cross(np.outer(x[b],[1.,0.,0.]),g[b]).sum(0)
   for frac in (0,1):
    F=g[b].sum(0)-np.r_[float(a['axial'])*frac,0,0]
    Mp=M-np.cross(X*axis0,F);M0=Mp-(Mp@axis0)*axis0
    V=F-(F@axis0)*axis0
    for D,w,S in [(5.1,L,0),(8,L,0),(8,6,16),(10,6,20),(12,6,24)]:
     d=dict(i=i,arm=j,k=k,frac=frac,D=D,w=w,S=S,M=np.linalg.norm(M0)*.001,V=np.linalg.norm(V),axial=abs(F@axis0))
     if S==0:d.update(pressure=4*np.linalg.norm(M0)/(D*w*w),heavy=None)
     else:
      q=np.cross(M0,axis0)/S
      l=V/2-q;h=V/2+q
      assert np.linalg.norm(np.cross(axis0*S/2,h-l)-M0)<1e-6
      m=max(np.linalg.norm(l),np.linalg.norm(h))
      d.update(pressure=m/(D*w),heavy=m)
     out.append(d)
save('upper_seats.csv',out)
for j in 'CD':
 for f in [True,False]:
  seg=[r for r in out if r['arm']==j and (r['i']<96)==f]
  print(j,f,max(s['M'] for s in seg),[(d,s,max(round(r['pressure'],2) for r in seg if r['D']==d and r['S']==s),max(round(r['heavy'] or 0,2) for r in seg if r['D']==d and r['S']==s))for d,s in [(5.1,0),(8,0),(8,16),(10,20),(12,24)]])
q=[]
for j in 'CD':
 for i in (2,3):
  p=B['parts'][B['components'][name(j,i)]['part']]
  q.append(dict(item=name(j,i)[2:],g0=p['mass_kg']/p['density']*2700000,g1=float(next(v['grams'] for v in readcsv('massE.csv') if v['name']==name(j,i)[2:]))))
q.append(dict(item='axis_with_Dseat_excl_Cpilot',g0=sum(float(r['grams']) for r in readcsv(K/'weight.csv') if r['name']!='C_pilot')+24.04198417,g1=sum(float(r['grams']) for r in readcsv('massE.csv')[4:])))
q.append(dict(item='DP',g0=128.247,g1=128.247+8.014))
save('mass_compare.csv',q)
print(q,sum(r['g1']-r['g0'] for r in q))

