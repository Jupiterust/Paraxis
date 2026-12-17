from kit import *
v=dict(zip([r['id'] for r in readcsv('L05V3_E0.csv')],get('L05V3_E0.step'),strict=True))
rows=[]
for side in 'LR':
 o=np.array([0,-125 if side=='L' else 125,0])
 for group in 'CD':
  a=(ref[side+'.'+('C'if group=='C'else'DP')][9:12]-ref[side+'.OD'][9:12]);a/=np.linalg.norm(a)
  for part in ['b2','b3','thrust','washer','monobloc','A2','A3']:
   k=side+('A'+group+part[-1] if part[0]=='A'else group+'_'+part)
   mesh=np.array(g.mesh(v[k])).reshape(-1,3)-o
   s=mesh@a;r=np.linalg.norm(mesh-np.outer(s,a),axis=1)
   ix=(r>7.01)&(r<12.02)&(s>60)&(s<105)
   low=s[ix].min() if ix.any()else None;high=s[ix].max() if ix.any()else None
   rows.append(dict(key=k,start=s.min(),end=s.max(),r=r.min(),lo=low,hi=high))
   if side=='L':print(k,*[round(v,6)if v is not None else '-'for v in [s.min(),s.max(),r.min(),low,high]])
out10('travel.csv',rows)


