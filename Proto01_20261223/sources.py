from pathlib import Path
import numpy as np,csv,hashlib
if not __debug__:raise RuntimeError
root=Path('E:/Paraxis')
def read(p):return list(csv.DictReader(Path(p).open(encoding='utf-8-sig')))
def out(n,v):
 with open(n+'.csv','w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,v[0]);w.writeheader();w.writerows(v)
reg={}
def add(p,h='',group='A1'):
 p=Path(p)
 if not p.is_absolute():p=root/p
 k=p.relative_to(root).as_posix()
 if k not in reg:reg[k]=dict(relative=k,original=str(p),sha256=hashlib.sha256(p.read_bytes()).hexdigest(),bytes=p.stat().st_size,origin='')
 r=reg[k]
 if h:assert r['sha256']==h.lower(),k
 if group not in r['origin'].split():r['origin']=(r['origin']+' '+group).strip()
for g in ['bench','mech','drive']:
 for x in read(g+'/sources.csv'):add(x['path'],x['sha256'],g)
for x in read('delta.csv'):add(x['delta_source'],x['sha256'])
for k in '''M4MR7_20261217/baseline/BOM.csv M4MR7_20261217/baseline/readback.csv M4MR17_20261218/mass/BOM.csv M4N06_20261218/flow.csv M5F3_20261218/ankle/sources.csv M5F3_20261218/combined.py M5F4_20261218/mix.py M5E2_20261218/replacement.csv M5F_20261218/mesh/trial.csv M5F4_20261218/replacement.csv M5F29_20261219/REPORT.md M5F30_20261219/REPORT.md M5F36_20261219/REPORT.md M5F38_20261219/REPORT.md M5F65Freeze_20261220/REPORT.md M4MR7_20261217/baseline/poses.json'''.split():add(k)
J=root/'Joint28_20261223'
for n in ['gate.py','review28.py','SHA256.txt','power/results/inputs.csv','power/results/audit.csv','comparisons.csv','engine28.py','Joint28_review.zip']:add(J/n)
for p in (J/'base').glob('*28[PU].csv'):add(p)
A=read('drive/axes.csv')
ctrl=read('control.csv')
for r in ctrl:
 p=r['plan'];n=r['code']+'_ref.npz';f=J/n
 if not f.exists():f=Path('F:/Paraxis_Work')/J.name/n
 assert hashlib.sha256(f.read_bytes()).hexdigest()==r['ref_sha256']
 with np.load(f,allow_pickle=False) as a:sy=a['sy']
 fields=[p+'_Jref_kgm2','sy_half_deg',p+'_ratio','Kt_model','R_model_ohm','L_H','Ke_model','pole_pairs','sy_A','sy_rpm']
 ref=sy[:,1:11].copy();ref[:,1]=np.rad2deg(ref[:,1])
 np.testing.assert_allclose([[float(x[k]) for k in fields]for x in A],ref,rtol=1e-6,atol=1e-9)
for t in read('axis_checks.csv'):
 if t['code'] not in ['Pair_main28P8','U27_main28U8']:continue
 a=next(x for x in A if x['axis']==t['axis']);prefix=t['code'][-2:]
 assert int(a[prefix+'_tick0'])==int(t['tick']) and abs(float(a[prefix+'_peak_rpm'])-float(t['peak_rpm']))<.00051
old=[]
for s,i,d,c,where in [
 ('M4MR17_20261218/records.csv','item','reading','result','B04/B14'),
 ('M4N06_20261218/tests.csv','key','scope','state','图样与试片'),
 ('M5F_20261218/E7_hardware.csv','编号','保留项','执行状态','B13/B14'),
 ('M5F3_20261218/phase/measure.csv','id','nominal_front_to_face','result','B01/B14'),
 ('N16D12_20261221/validation.csv','id','对象','状态','B04/B05/B11'),
 ('N16E14_20261222/validation.csv','id','item','status','按界面复核')]:
 add(s)
 for n,x in enumerate(read(root/s),1):
  k=x[i];t=x[d];link=''
  if c=='status' and k.startswith('D12-'):
   link='N16D12_20261221/validation.csv#'+k[4:]
   assert next(m for m in old if m['source']+'#'+m['key']==link)['item']==t
  if c=='status' and k=='E7-01':assert '自由销' in t
  if d=='nominal_front_to_face':t='电机基准面名义值 '+t
  old.append(dict(source=s,row1=n,key=k,item=t,original=x[c],review=where if k!='质量' else 'B01',alias=link))
out('legacy',old)
out('external',[reg[k] for k in sorted(reg)])
print('sy agreement',len(ctrl)*12,'references',len(reg),sum(r['bytes']for r in reg.values()),'old rows',len(old),'aliases',sum(bool(t['alias'])for t in old))

