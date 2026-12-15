"""F3R engineering screens. N mm MPa, demonstration temperatures. No robot solve."""
import math,csv,hashlib,json,numpy as np
from pathlib import Path
from math import pi,sqrt,acos,degrees,hypot
d=Path(__file__).resolve().parent;f=d.parent/'M4F_followup_20261215'
def H(b):return hashlib.sha256(b).hexdigest()
def dump(name,rows):
 with (d/name).open('w',encoding='utf-8-sig',newline='') as o:
  w=csv.DictWriter(o,list(rows[0]));w.writeheader();w.writerows(rows)
def mag(q):return np.linalg.norm(abs(q).max(axis=1))
def W(D,h):return pi*(D**4-h**4)/(32*D)
def vm(M,D,h,F,T=10000):return hypot(M/W(D,h)+4*F/pi/(D*D-h*h),sqrt(3)*T/(2*W(D,h)))
assert __debug__
db=json.loads((f/'checks.json').read_bytes())['database']
assert H(Path(db['path']).read_bytes())==db['sha256']
old=list(csv.DictReader((f/'loads.csv').open(encoding='utf-8-sig')))
loads=[];seats=[];temps=[];summary={}
for path,sha in json.loads((d/'J_inputs.json').read_bytes()).items():
 b=(d.parent/path).read_bytes();assert H(b)==sha.lower()
 for side,leg in zip('LR',json.loads(b)['legs']):
  key=(Path(path).name if 'leaf_' in path else Path(path).stem)+'_'+side
  for j,o in enumerate(leg['support']['outputs'],1):
   prev=next(v for v in old if v['key']==key and int(v['ch'])==j)
   F,M=np.split(np.array(o['O_on_support']),2);T=mag(np.array(o['holding_Nm']))*1000
   R,A,m=mag(F[::2]),mag(F[1:2]),mag(M[::2])*1000
   near,far=np.array(o['near_N']),np.array(o['far_N'])
   n,p=mag(near[::2]),mag(far[::2])
   for k,v in zip(['Fr','Fa','Mr','near','far','T'],[R,A,m,n,p,T]):assert abs(float(prev[k])-v)<1e-7
   tr=np.array(next(r.split('\t')[2:11] for r in (d/'R'/('r_F0_'+side+'.tsv')).read_text().splitlines() if r.split('\t')[1]==f'N{j}_case'),float).reshape(3,3)
   for site,q in [('near',near),('far',far)]:
    X,Y,Z=abs(tr@q.mean(1))+abs(tr)@(np.ptp(q,axis=1)/2)
    # both signs, no credit for cancellation. M_y via face compression only.
    for mode,g in [('F3',6.4),('F3R',6.65)]:
     # edge = 2.4; half depth 6. t=4.3, 1.51 radius bore removed at +/-g in web
     S=pi*1.5**2
     B0=X/2+Y*9.65/(2*g)
     B1=X/2+Y*8.45/(2*g)
     axial=Z*9.65/(2*3)
     seats.append(dict(key=key,ch=j,site=site,model=mode,X=X,Y=Y,Z=Z,
      one_wall_p=Y/(2.4*6),wall_root_mean=Y*1.2/(4.3**2),wall_root_edge=Y*2.4/(4.3**2),
      shear_wall_max=1.5*Y/(4.3*6),B_before=B0,B_seated=B1,B_with_axial=B0+axial,
      bolt_smooth_VM=hypot(B0+axial,sqrt(3)*hypot(Y,Z)/2)/S,
      bolt_area5_VM=hypot(B0+axial,sqrt(3)*hypot(Y,Z)/2)/5,
      bolt_one_shear_area5_VM=hypot(B0+axial,sqrt(3)*hypot(Y,Z))/5,
      journal_projected=mag(q[::2])/54,thin_mm=g-4.53-1.5))
   M0=m+R*6.86;M9=max(M0,18*p)
   loads.append(dict(key=key,ch=j,T=T,R=R,A=A,M=m,near=n,far=p,
     shaft_bend=M9/W(9,5.7),shaft_VM10=vm(M9,9,5.7,A),
     head_seat_MPa=A/(pi*(4.5**2-2.5**2)),washer_MPa=A/(pi*(6.6**2-6.012**2)),
     cap_stop_MPa=A/(pi*(6.1**2-4.53**2)),shoulder_MPa=A/(pi*(6.8**2-6.012**2)),
     baseline_VM10=float(prev['F2_VM10'])))
assert len(loads)==96 and len(seats)==384
dump('drive.csv',loads);dump('support.csv',seats)
def peak(rows,skip):return {k:max(r[k] for r in rows) for k in list(rows[0])[skip:]}
summary['drive']=peak(loads,2)
for mode in ['F3','F3R']:
 for site in ['near','far']:
  summary[mode+'_'+site]=peak([r for r in seats if r['site']==site and r['model']==mode],4)
for mode,ri,ai in [('F3',6.015,4.565),('F3R',6.012,4.561)]:
 for al,st in [(0,0),(-40,-40),(40,40),(-40,0),(40,0),(0,40),(0,-40),(-40,40),(40,-40)]:
  h=1+24e-6*al;s=1+11.5e-6*st
  # size-error terms are total diametral uncertainty, adverse signed, not statistical
  for tol in (0,6,10):
   for sign in ([-1,1] if tol else [0]):
    a=ai*h+sign*tol/2000;r=ri*h+sign*tol/2000
    df=2*(a-4.55*s);dr=2*(r-6*s)
    angle=2*(acos(4.55/6)-acos(a/(6*s))) if min(df,dr)>=0 else None
    # coaxial, rectangular flats, clearance rotation to either corner
    temps.append(dict(version=mode,al_K=al,steel_K=st,signed_diameter_um=sign*tol,
      flat_um=df*1000,circle_um=dr*1000,centered_reverse_deg=degrees(angle) if angle is not None else None,
      crank_arc_mm=24*angle if angle is not None else None,
      journal_um=1000*(9.06*h-9*s),shaft_seat_stop_mm=33.1*s-33*h,
      inboard_stop_mm=9*h-8.86*s,washer_hub_space_mm=9*h-2*s-6.8*h,
      hub_axial_total_mm=9*h-6.8*h-2*s,
      rear_gap_mm=10.1*h-10*s))
dump('temperature.csv',temps)
w=sqrt(36-4.55**2)
summary['torque']=[dict(usable_length=L,working_faces=N,half_width=w,p_uniform=20000/(N*L*w*w),p_triangle=30000/(N*L*w*w),p_outer_10pct=20000/(N*L*w*w*.19)) for L in [13.4,12.4] for N in [2,1]]
summary['shaft_sensitivity']=[dict(bore=b,VM=max(vm(max(r['M']+6.86*r['R'],18*r['far']),9,b,r['A']) for r in loads),delta_g=pi*(5.7**2-b*b)/4*32.5*.00785) for b in [4.4,5,5.4,5.7]]
summary['database']=db
(d/'review.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf8')
print(summary['drive'],summary['F3R_near'],summary['shaft_sensitivity'],summary['torque'][:2])
for r in temps:
 if r['version']=='F3R' and r['signed_diameter_um']==0:print([round(v,5) for v in list(r.values())[1:]])


