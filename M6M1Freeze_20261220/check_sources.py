from pathlib import Path
import csv,hashlib,json,sys
root=Path(sys.argv[1] if len(sys.argv)>1 else 'E:/Paraxis')
def path(k):return root/(k+'_20261220')
sources=[]
for k,files in {'M6M1R2':'REPORT.md trace.csv identity/identity.csv shaft/gap.csv shaft/measurement.csv support/stations.csv support/raw.csv outputs/M6M1R2_20261220/Paraxis_M6M1.xlsx','M6M1':'REPORT.md records/test_plan.csv geometry/geometry_measurement.csv thermal/thermal_log.csv','M6LR2':'REPORT.md key/bench_template.csv fit_record.csv','M6I':'REPORT.md path/REPORT.md path/ticks.csv path/pressure.csv path/seams.csv dynamic.csv','M5F59':'REPORT.md audit59.csv'}.items():
 p=path(k)
 manifest={key:h.upper() for h,key in [s.split('  ',1)for s in (p/'SHA256.txt').read_text('utf-8-sig').splitlines()]}
 for f in files.split()+['SHA256.txt']:
  t=p/f; h=hashlib.sha256(t.read_bytes()).hexdigest().upper()
  if f!='SHA256.txt':assert manifest[f]==h,f
  sources.append([t.relative_to(root).as_posix(),t.as_posix(),h,t.stat().st_size])
def read(k,f):
 with (path(k)/f).open(encoding='utf-8-sig')as a:yield from csv.DictReader(a)
def o(f):return {int(t['tick']):t for t in read('M6I','path/'+f+'.csv') if t['tag']=='O2'}
a,b=o('ticks'),o('pressure')
assert len(a)==123 and a.keys()==b.keys()
for r in a.values():
 for n in (15,17):
  m=min(.99*(9.99998 if 'N16' in key else .93*n*.8)-1.01*abs(float(v)) for key,v in r.items() if key.startswith(('L_','R_')))
  assert abs(m-float(r['all'+str(n)]))<1e-8
counts=[sum(float(a[i][cap])>=0 and float(b[i][col])<=80 for i in a)for cap,col in [('all15','orig'),('all17','orig'),('all15','adjusted'),('all17','adjusted')]]
assert counts==[19,70,72,123]
seams=[t for t in read('M5F59','audit59.csv') if t['tick']=='1929' and t['branch'] in ('normal','edges','slow')]
assert len(seams)==3 and all(float(t['df'])>.0001 and float(t['dh'])>.01 for t in seams)
assert {t['tag'] for t in read('M6I','path/seams.csv') if float(t['df'])>.0001 and float(t['dh'])>.01}=={'T','T2','U'}
print('Verified sources',len(sources),'O2 totals',counts,'1929 best df,dh',[(r['df'],r['dh'])for r in seams if r['branch']=='slow'])
if '--save' in sys.argv:
 with open('inputs.csv','x',encoding='utf-8-sig',newline='')as f:
  w=csv.writer(f);w.writerow(['relative','original','sha256','bytes']);w.writerows(sources)
