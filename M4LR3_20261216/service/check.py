"""L03 upper E0 service limits. Standard library, mm and degrees."""
import math as m, csv, hashlib, json
from pathlib import Path
L=Path('E:/Paraxis/M4LR2_20261216')
p=Path(__file__).resolve().parent
def write(name,d):
 with (p/(name+'.csv')).open('w',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,list(d[0]));w.writeheader();w.writerows(d)
def read(name):
 return list(csv.DictReader((L/name).open(encoding='utf-8-sig')))
manifest={f:h for h,f in (r.split('  ',1)for r in (L/'SHA256.txt').read_text().splitlines())}
mot=L.parent/'M4L_20261216/motors.json'
assert hashlib.sha256(mot.read_bytes()).hexdigest().upper()=='A131D94D9C671F4953A095573F713EF2D6956BC4DFA12A6CDA55A3F73B85DD8D'
for k in ['module/guide.csv','module/bounds.csv','clear.csv','assemble.py']:
 assert hashlib.sha256((L/k).read_bytes()).hexdigest().upper()==manifest[k]
y={k:q[1][3]-41.1*q[1][1]for k,q in json.loads(mot.read_bytes()).items()}
def strong(k,b):return k[1]=='3'or k[1]=='2'and b==170
def ear(k,b):return 15.35 if strong(k,b)else 16.15
def sign(k):return -1 if k[0]=='L'else 1
rows=[]
for k,Y in y.items():
 for b in (110,170):
  for label,sg in [('old',-1 if b==110 else 1),('revised',sign(k))]:
   for j,Z in y.items():
    if j==k or (Z-Y)*sg<0:continue
    x=abs(Z-Y)
    rows.append(dict(version=label,motor=k,beam=b,to=j,dy=x,exit_sign=sg,heel_land=66.5-3.5-62.5,ear_y_clear=x-6-7-3.5,ear_t_clear=ear(k,b)+.32-ear(j,b),pin_y_clear=x-7-7,expanded_y_clear=x-6-7-4.2))
write('clip',rows)
bad=[q for q in rows if q['ear_y_clear']<0 and q['ear_t_clear']<0]
assert len(bad)==1 and bad[0]['motor']=='L3' and bad[0]['beam']==170
print('rejected',bad)
print('revised neighbor Y',min(q['expanded_y_clear']for q in rows if q['version']=='revised'))
print('clip motion corner',m.sqrt(1.96**2-1.5**2)+m.sqrt(1.95**2-1.5**2))
# C ring bending proxy, neutral arc to first groove contact vs geometric end
R=(3.5+1.96)/2; half=(3.5-1.96)/2;a=m.acos(1.5/R)
for Y in [m.sqrt(1.96**2-1.5**2),R*m.sin(a)]:
 J=R*((Y**2+R**2/2)*(a+m.pi/2)+2*Y*R*m.cos(a)-R*R*m.sin(2*a)/4)
 print('ring lever, approx strain',Y,.45*(Y+R)*half/J)
A=lambda D,d:m.pi*(D**2-d**2)/4
print('area0 area1 ratio draw_length elongation mass diff per 32',A(6,4.54),A(6.8,5.4),A(6.8,5.4)/A(6,4.54),25.8+2*(A(6.8,5.4)/A(6,4.54)-1),m.log(6.8/6),32*.0027*((25.8-2)*A(6,4.54)+2*A(6.8,5.4)-26*A(6,4.54)))
print('equal volume ID',m.sqrt(6.8**2-6**2+4.54**2))
print('annular shoulder land area nominal,offset-limited trial',A(6.8,6.02),A(6.75-.04,6.04))
out=[]
for h in [1.,.8]:
 for strong_ in (0,1):
  H=1.5 if strong_ else h
  for mode,loss in [('flat_counterbore',.32),('swell_center',.1),('swell_shift',.14),('swell_stack',.17)]:
   out.append(dict(wall=h,liner=H-h,mode=mode,shoulder=13-H-.04 if mode!='flat_counterbore' else '',H_use=H-loss,H_if_liner_inactive=h-loss,min_wall_area=(h-loss)*6,p_ratio_same_F=H/(H-loss),b_center=13-(H+loss)/2))
write('overlap',out)
# prior STEP oriented bounds over the upper module 
a=read('module/bounds.csv')
sl=[]
for side,sg in [('L',-1),('R',1)]:
 for b in (110,170):
  v=[i for i in a if i['deg']==str(b)and i['id'].startswith(side)]
  assert len(v)==180
  s=min(max(float(i['n0'])-83,61-float(i['n1']),float(i['t0'])-13,-13-float(i['t1']))for i in v)
  cut=min(sg*float(i['y0'if sg>0 else 'y1'])for i in v)
  g=min(float(i['gap'])for i in read('module/guide.csv')if i['b']==str(b)and i['ear']!=i['b'])
  sl.append(dict(side=side,beam=b,parts=len(v),xz_sep=s,axis_after_255=cut+255-254,seat_after_255=min(abs(y[k])-6 for k in y if k[0]==side)+255-254,cross_ear=g))
write('slide',sl)
print('sweep',sl)
# fixed carrying carriage, guide error and budget; actual fixture not built
out=[]
for d in [.06,.110]:
 for alpha in [0,.004,.010]:
  gn=d*m.sqrt(.75);gt=.15-d*.5
  bias=.025+.010+.010+.005
  at=bias+255*m.tan(m.radians(alpha))
  out.append(dict(d=d,alpha=alpha,gn=gn,gt=gt,total_error=at,margin_n=gn-at,margin_t=gt-at,beta_max=m.degrees(m.atan((min(gn,gt)-bias)/255))))
write('fixture',out)
print(out[4])
print('pin stack at 0.020deg, 0.005 location, 0.004 form',.02-.005-.004-16.15*m.tan(m.radians(.02)))
