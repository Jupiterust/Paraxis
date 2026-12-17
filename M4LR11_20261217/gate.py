from pathlib import Path
import hashlib,re,csv
if not __debug__: raise SystemExit('assertions required')
p=Path(__file__).resolve().parent
def read(n):
 with (p/(n+'.csv')).open(encoding='utf-8-sig')as f:return list(csv.DictReader(f))
for k,n in {'L11M_E0':501,'assembly_pairs':420,'scanM':2849,'audit':105,'arm/contact':105,'arm/stress':735,'hub/assembly11':96,'hub/loads11':7904,'hub/J11':16,'hub/J11S':16,'hub/touch11':100,'hub/localS':24,'frame/wing':190,'frame/contact':328,'frame/retain':64,'frame/access':160,'J11N':16,'J11P':8,'J11P_fitted':32,'J11N_fitted':32,'nutPairs':114,'capPairs':58,'tools':24,'toolPairs':228,'withdraw':84,'budget':7,'fit':45,'shaft':76,'pins':8}.items():
 assert len(read(k))==n,(k,len(read(k)))
r=read('L11M_E0')
assert len({t['id']for t in r})==501 and sum(int(t['replacement'])for t in r)==80
assert all(abs(float(t['delta']))<(1e-4 if t['id']in ('LAC2','RAC2')else 1e-7)for t in r)
for k in ('assembly_pairs','nutPairs','capPairs','toolPairs','frame/contact','hub/localS','hub/touch11'):
 assert max(abs(float(t['V']))for t in read(k))<1e-6,k
assert all(float(t['common']or 0)<1e-6 for t in read('scanM')) and len({t['scene']for t in read('scanM')})==11
for k in ['N','P']:
 z=read('J11'+k+'_fitted')
 assert len({t['id']for t in z})==32 and max(abs(float(t['delta'])) for t in z)<1e-6
for t in read('withdraw'):
 u=float(t['u']);a=t['style']=='P'
 hit=u>(.035 if a else .625) if t['mode']=='axial' else a and .16<u<20
 assert (float(t['V'])>1e-7)==hit,t
for t in read('audit'):
 assert max(float(t[k]) for k in ('eq','contact'))<1e-6
assert 222.67<max(float(t['p'])for t in read('audit'))<222.68
b={t['name']:float(t['net'])for t in read('budget')}
assert abs(b['L11M']-b['L10R']-sum(float(t['change_g'])for t in r)+sum(float(t['g'])for t in read('hub/deleted')))<1e-6
assert abs(b['L10R_P']-b['L10R_N']-sum(float(t['g'])for t in read('J11P'))+sum(float(t['g'])for t in read('J11N') if t['id'].endswith(('_nut','_lock'))))<1e-6
for t in read('budget'):
 assert abs(float(t['m220'])-float(t['m230'])-40)<1e-8
for f in p.rglob('*.md'):
 for k in re.findall(r'\]\(([^)]*)\)',f.read_text(encoding='utf-8-sig')):
  v=(f.parent/k).resolve()
  if p in v.parents:assert v.is_file(),k
if (p/'SHA256.txt').exists():
 lines=(p/'SHA256.txt').read_text().splitlines()
 for s in lines:
  h,f=s.split('  ',1)
  assert hashlib.sha256((p/f).read_bytes()).hexdigest().upper()==h,f
 print(len(lines),'SHA256 match')
print('PASS L11 archive checks')
