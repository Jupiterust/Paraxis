from core10 import *
import kernel10 as h
chain=readcsv(k9/'chain.csv')
rows=[]
for r in readcsv('stiff.csv'):
 if r['name']!='long' or float(r['k'])!=300000 or float(r['dia'])!=3:continue
 h.kb=float(r['kb'])
 vals=[h.solve_part(j,chain[j],24,float(r['P']),ecc)for j in (392,398,401,408,414)for ecc in (0,1,-1)]
 rows.extend(vals)
 print(r['P'],max(x['bolt'] for x in vals),max(x['pmax']for x in vals),min(x['edge']for x in vals),max(x['res']for x in vals))
out10('refine.csv',rows)

