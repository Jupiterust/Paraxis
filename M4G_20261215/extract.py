"""Read only Paraxis evidence. Run python -X utf8 extract.py ROOT NEW_OUTPUT."""
import sys,json,csv,math,hashlib
from pathlib import Path
from decimal import Decimal as D, getcontext,ROUND_CEILING
getcontext().prec=60
getcontext().rounding=ROUND_CEILING
e,out=map(Path,sys.argv[1:])
out.mkdir(exist_ok=False)
src={}
def h(p):return hashlib.sha256(p.read_bytes()).hexdigest().upper()
def track(p,ref=None):
 k=p.relative_to(e).as_posix()
 sha=h(p)
 if ref:assert sha==ref.upper(),k
 src[k]=dict(file=k,bytes=p.stat().st_size,sha256=sha,matched=bool(ref) or src.get(k,{}).get('matched',False))
 return p
def read(p,ref=None):return json.loads(track(p,ref).read_bytes())
def rows(p):
 with track(p).open(encoding='utf-8-sig',newline='') as q:return list(csv.DictReader(q))
def save(n,v):
 with (out/(n+'.csv')).open('w',encoding='utf-8-sig',newline='') as q:
  w=csv.DictWriter(q,fieldnames=list(v[0]));w.writeheader();w.writerows(v)
def col(d,key,v):
 if isinstance(v[0],list):
  for i,x in enumerate(v):col(d,key+'_'+('XYZ'[i%3] if len(v)==3 else ('Fx_N','Fy_N','Fz_N','Mx_Nm','My_Nm','Mz_Nm')[i]),x)
 else:d.update({key+'_lo':v[0],key+'_hi':v[1]})
def ma(v):return max(map(abs,v))
def rad(v):return math.nextafter(math.hypot(ma(v[0]),ma(v[2])),math.inf)
def limits(data,keys):
 for k in keys:
  a=min(data,key=lambda r:r[k]);b=max(data,key=lambda r:r[k])
  print(k,round(a[k],7),a['case'],round(b[k],7),b['case'],end=' / ')
 print()
f=e/'M4F3_20261215'
for line in track(f/'SHA256.txt').read_text('utf-8-sig').splitlines():
 sha,n=line.split('  ',1);track(f/n,sha)
print('F3 SHA',len(src)-1)
c=f/'S/CAD_110239'
assert h(c/'source.cs')==h(f/'S/make.cs')
ev=[json.loads(l) for l in (c/'events.jsonl').read_text('utf-8-sig').splitlines()]
ps=[x['data'] for x in ev if x['op']=='position']
rb=[x['data'] for x in ev if x['op']=='readback']
print(len(ps),len(rb))
ct=read(e/'F0F1_resume04/run/G0/context.json','7BCFCF372D85C3C0269F73BE519D742B7E6D501E9D4523A9A35CDF7BAAD53DF2')['seeds']
seen=[]
for stage in dict.fromkeys(t['stage'] for t in rb):
 sub=[t for t in rb if t['stage']==stage]
 assert len(sub)==79
 for a in sub:
  r=a['tr']
  p=next(t for t in ps if t['name']==a['name'] and max(abs(x-y) for x,y in zip(r,t['real']))<1e-12)
  if p['role'].endswith(('_case','_near','_far','_shaft')):
   channel=int(p['role'][1])-1
   seed=ct[stage[-8]]
   s=seed['axis_sign'][channel]
   w={'case':-16,'near':9,'far':27,'shaft':0}[p['role'].split('_')[1]]
   assert max(abs(r[9+i]-seed['o'][channel][i]-(s*w/1000 if i==1 else 0)) for i in range(3))<1e-10 and abs(r[7]-s)<1e-12
  seen.append(dict(stage=stage,role=p['role'],file=Path(a['file']).name,instance=a['name'],status='计算得到',E_basis_X_Y_Z_origin_m=r[:12]))
assert len(seen)==237
save('CAD_237',seen)
g,s,j=[e/('F0F1_'+t+'_01')/'result' for t in ('G2','S','J')]
for p in [g.parent/'core.py',g.parent/'drive.py',j.parent/'wrench.md',g.parent/'REPORT.md',s.parent/'REPORT.md',j.parent/'REPORT.md']:track(p)
gc=read(g/'cover.json')['leaves'];sc=read(s/'cover.json')['records'];jc=read(j/'certificate.json')
jm=read(f/'J_inputs.json')
sa=read(s.parent/'audit.json')['records']
ref={(r['key'],int(r['ch'])):r for r in rows(f/'drive.csv')}
assert len(gc)==len(sc)==len(sa)==len(jc['moving'])==17 and gc[0][0]==0 and gc[-1][1]==1 and all(x[1]==y[0] for x,y in zip(gc,gc[1:]))
motion=[];load=[];bridge=[]
for a,b,t,m in zip(gc,sc,sa,jc['moving']):
 assert a[:2]==b[:2]==t['s'] and a[:3]==m[:3]
 G=read(g/a[2],a[3]);S=read(s/b[2],b[3]);assert S['g2']==a[2]
 for i,foot in enumerate('LR'):
  k=G['kinematics'][i];dr=G['drive'][i];q=D(k['contraction']);d=list(map(D,k['anchor_du']))
  # q converted from binary64. 1-q downward by 1e-50 to protect subtraction.
  assert q<1
  err=max(sum(D(abs(y))*D(ma(v)) for y,v in zip(row,k['path_derivative'])) for row in k['preconditioner'])/(D(1)-q-D('1e-50'))
  for l in range(2):
   assert dr['cranks'][l]['axis_sign']==ct[foot]['axis_sign'][l]
   B=sum(D(ma(w))*(abs(d[4+n])+err) for n,w in enumerate(dr['transmission'][l]))
   rpm=B*30/D('3.14159265358979323846')
   r=dict(case=a[2],axis=foot+str(l+1),s0=a[0],s1=a[1],status='计算得到',du_err_upper=err,rpm_per_abs_sdot=rpm)
   col(r,'deg',dr['crank_deg'][l]);col(r,'S_Nm',S['legs'][i]['tau_Nm'][4+l]);col(r,'A1_Nm',t['tau'][i*6+4+l]);motion.append(r)
for lo,hi,name,sha in jc['moving']+[[None,None,t+'.json',v] for t,v in jc['same_pose'].items()]:
 p=j/name
 assert jm[p.relative_to(e).as_posix()].upper()==sha.upper()
 J=read(p,sha)
 for i,foot in enumerate('LR'):
  l=J['legs'][i];sp=l['support'];case=name if lo!=None else name[:-5]
  z=dict(case=case,foot=foot,s0=lo,s1=hi,status='计算得到');col(z,'F_m',sp['F_m']);col(z,'bridge',sp['F_on_CPE']);bridge.append(z)
  for n,w in enumerate(sp['outputs']):
   sign=ct[foot]['axis_sign'][n];o=w['O_on_support'];hold=sorted(sign*x for x in w['holding_Nm'][1])
   r=dict(case=case,axis=foot+str(n+1),s0=lo,s1=hi,status='计算得到',axis_E_y=sign,Fr_N=rad(o),Fa_abs_N=ma(w['axial_N']),Mt_Nm=rad(o[3:]),near_r_N=rad(w['near_N']),far_r_N=rad(w['far_N']))
   col(r,'J_Nm',l['tau_Nm'][4+n]);col(r,'hold_Nm',hold);col(r,'rod_N',l['rod_load_N'][n]);col(r,'O',o)
   for k in ['O_m','U_m','V_m','axial_N','near_N','far_N']:col(r,k,w[k])
   v=ref[case+'_'+foot,n+1]
   for tag,y in zip(['R','A','M','near','far','T'],[r['Fr_N'],r['Fa_abs_N'],r['Mt_Nm']*1000,r['near_r_N'],r['far_r_N'],ma(hold)*1000]):
    assert abs(y-float(v[tag]))<1e-7,(case,tag,y,v[tag])
   assert max(hold[0],r['J_Nm_lo'])<=min(hold[1],r['J_Nm_hi'])
   load.append(r)
assert (len(load),len(bridge),len(motion))==(96,48,68)
save('G2_S_68',motion);save('J_O_96',load);save('J_F_48',bridge)
for axis in ['L1','L2','R1','R2']:
 print(axis)
 for data,keys in [(motion,'deg_lo deg_hi S_Nm_lo S_Nm_hi A1_Nm_lo A1_Nm_hi rpm_per_abs_sdot'),(load,'J_Nm_lo J_Nm_hi hold_Nm_lo hold_Nm_hi Fr_N axial_N_lo axial_N_hi Mt_Nm near_r_N far_r_N rod_N_hi')]:
  sub=[r for r in data if r['axis']==axis]
  print(*[round(float((min if key.endswith('_lo') else max)(r[key] for r in sub)),8) for key in keys.split()])
u=e/'first_stage_Spherical_5R_mechanism/足轮双构型联合优化/方案B/第六轮_N16专用双驱动执行器设计需求反求'
hist=read(u/'专项交付_SHA256.json')
for name,entry in hist.items():
 p=track(u/name,entry['sha256']);assert p.stat().st_size==entry['bytes']
print('history',len(hist))
angles=rows(u/'B_460行双通道需求.csv')
wren=rows(u/'C_O1_O2_F六维扳手.csv');sr=rows(u/'C_两站反力逐行及作用端.csv')
lookup={(r['post_id'],r['channel']):r for r in sr}
assert (len(angles),len(wren),len(sr))==(460,792,528)
def trim(r):return dict(status='计算得到',**{k:v for k,v in r.items() if k!='source'})
save('H_angle_460',[trim(r) for r in angles])
save('H_wrench_792',[trim(r) for r in wren])
save('H_bearing_528',[trim(r) for r in sr])
for n,t0 in [('A_双通道共用分区包络控制行','H_zone'),('B_条件转速系数极值','H_speed'),('A_接口点与两外向轴','H_datum')]:save(t0,[trim(r) for r in rows(u/(n+'.csv'))])
print(set((r['group'],r['load_class']) for r in angles))
for gr in set(r['group'] for r in sr):
 t=[]
 for x in wren:
  if x['group']!=gr or x['reference']=='F':continue
  y=lookup[x['post_id'],x['channel']]
  t.append(dict(case=x['call']+x['reference'],**{k:float(x[k]) for k in ('radial_N','signed_axial_N','overturn_Nm','actuator_hold_on_crank_Nm')},near=float(y['near_combined_N']),far=float(y['far_radial_N'])))
 print(gr,len(t));limits(t,list(t[0])[1:])
save('sources',list(src.values()))

for x in [s.parent/'mass.py',j.parent/'wrench.py']:track(x)
save('sources',list(src.values()))
a=read(f/'S/verification.json')['mass']['F3S']
budget=[]
for rod in ('rod','rod_high'):
 for motor in (220,225,230):
  net=2*(motor+a[rod]+a['crank'])+110
  budget.append(dict(status='计算得到',case=rod,drive_incl_shaft_g=motor,shaft_inside_g=a['shaft'],other_drive_g=motor-a['shaft'],case_proxy_inside_g=a['cases']/2,net_after_proxy_and_shaft_g=motor-a['shaft']-a['cases']/2,rod_each_g=a[rod],crank_set_each_g=a['crank'],bridge_g=80,clamp_g=30,total_g=net,free_g=650-net,equal_drive_cap_g=270-a[rod]-a['crank']))
  assert abs(net-float(next(row for row in rows(f/'S/budget_all.csv') if row['model']=='F3S' and row['shaft_included']=='True' and row['motor']=='220')['high' if rod=='rod_high' else 'g'])-2*(motor-220))<1e-9
save('mass',budget)
