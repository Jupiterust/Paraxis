from design import *
for folder,h in [('M4J_20261216','EAC2B11303F06FF52659ED3104A6DF7FB6AA8656E36BB0A44735089B7421AAFD'),('M4J2_20261216','780275D8F5E1480E469204E8DC977E479E3FF3870946F895FD3931CC27459A0A')]:
 p=e/folder;check(p/'SHA256.txt',h)
refrows=[r for r in readcsv(e/'M4J2_20261216/balance/share.csv') if r['scenario']=='ref']
wheel=readcsv(e/'M4J_20261216/load/wheel.csv')
def group(i):
 if i<96:return 'foot'
 w=wheel[i//2-48];r=refrows[i//2];assert r['case']==w['case'] and r['side']==w['side'] and abs(float(r['Qn'])-float(w['Qn_N']))<1e-6
 return 'challenge' if any(float(w[k])!=0 for k in ('T_Nm','Z_N','e_m')) else w['case']
a=readcsv('flange.csv');z=[]
for j in 'CD':
 for k in ['foot','Q1_K012','Wheel_450','challenge']:
  cases=[r for r in a if r['j']==j and group(int(r['i']))==k]
  q=dict(j=j,group=k,rows=len(cases))
  for key in ['torque','overturn','radial','axial','plate']:
   v=max(cases,key=lambda r:float(r[key]))
   q.update({key:v[key],key+'_i':v['i'],key+'_motor':v['m'],key+'_share':v['share']})
  z.append(q)
save('groups.csv',z)
for tag in ['K03','K03R']:
 print(tag,sum(float(v['grams']) for v in readcsv(tag+'_structure_parts.csv')))
for n in ['fitD','rib']:
 a=readcsv(n+'.csv')
 for q in ['A','B']:
  z=[r for r in a if r['a'][0]==q and r['b'].startswith('M')]
  print(n,q,min(z,key=lambda r:float(r['gap'])))
print('motor',sha(motor),motor.stat().st_size)
