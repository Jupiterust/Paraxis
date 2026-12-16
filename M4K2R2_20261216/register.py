from design import *
rows=[]
for scene,t in scenes.items():
 for side in 'LR':
  o,R,_=frame(t,side);H=np.linalg.inv(xf(R,o));n=-rot(t,'Body.hip_reference')[:,2]
  assert abs((frame(t,'L')[0]-frame(t,'R')[0])@n-250)<1e-7
  for m in range(1,5):
   for typ in ['fixed','output']:
    T=H@ms(t,side,m,phase[m],spin=typ=='output')
    assert abs(np.linalg.det(T[:3,:3])-1)<1e-6
    rows.append(dict(scene=scene,side=side,m=m,typ=typ,phaseE0=phase[m],**{'T%d%d'%(i,k):T[i,k] for i in range(3) for k in range(4)}))
save('mount_T.csv',rows)
b=readcsv('Backring_parts.csv')[0]
save('ring_material.csv',[dict(volume_mm3=float(b['volume']),density_g_cm3=x,grams=float(b['volume'])*.001*x) for x in (2.7,7.85)])
def mid(v):return int(v['i'])
a=readcsv('shift/contact.csv')
print(max(float(r['eq']) for r in a),max(float(r['stationarity']) for r in a))
for j in 'CD':
 for tag in ['foot','wheel_base','Q1load']:
  keys=[s for s in a if s['n']=='24' and s['j']==j and ('foot' if mid(s)<96 else 'Q1load' if 98<=mid(s)<170 else 'wheel_base')==tag]
  print(j,tag,len(keys),max(float(v['strip_peak']) for v in keys))
for f in ['fitD.csv','rib.csv']:
 print(f,min(float(r['gap']) for r in readcsv(f) if r['a'].startswith('B') and r['b'].startswith('B')))
print('OK',len(rows))
