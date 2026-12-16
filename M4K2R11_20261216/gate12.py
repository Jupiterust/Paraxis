from pathlib import Path
import csv,hashlib,math,re,subprocess,sys
base=Path(__file__).resolve().parent
def get(k,n):
 with (base/(k+'.csv')).open(encoding='utf-8-sig',newline='')as f:r=list(csv.DictReader(f))
 assert len(r)==n,(k,len(r));return r
def vals(r,k):
 v=[float(x[k]) for x in r];assert all(map(math.isfinite,v));return v
for k,n,w in [('Apairs',753,'volume'),('Spairs',749,'volume'),('corepairs',195,'v'),('Avolume',176,'delta'),('Svolume',176,'delta'),('pairs12',462,'hit'),('lock/pairs',140,'v'),('lock/fit',108,'v'),('wire',160,'hit')]:
 assert max(map(abs,vals(get(k,n),w)))<1e-6,k
for version in ['K12R','K12S']:
 w=get(version+'_fit',26576)
 assert min(vals(w,'d'))>.09999 and len(set((x['scene'],x['side'])for x in w))==22 and sum(x['method']=='fcl' for x in w)==6743
 get(version+'_ext',1144)
assert min(vals(get('driver',132),'d'))>.04999
assert min(vals(get('wire',160),'gap'))>3.07
assert {(q['name'],int(q['r']))for q in get('service',318) if q['part']=='wire' and float(q['hit'])>1e-5}=={(n,j)for n in 'SRL'for j in [-4,-5,-7]}
for u in get('tool12',12):assert (float(u['toolhit'])>1e-6)==(u['name']=='S')
for k,n in [('thread/cases',5),('thread/bounds',48),('thread/influence',11),('thread/inverse',18),('bounds/remote',1408),('bounds/limits',48),('bounds/pinForce',120),('bounds/chord',139),('modes',90),('net',30),('envelope',40)]:get(k,n)
for j in range(6):
 q=[t for t in get('line',19)if int(t['j'])==j]
 assert abs(float(q[0]['end'])-.0955723)<1e-6 and abs(float(q[-1]['start'])-.91120488)<1e-6
for path in ['REPORT.md','lock/REPORT.md','thread/REPORT.md','bounds/REPORT.md']:
 for k in re.findall(r'\]\(([^)]+)\)',(base/path).read_text(encoding='utf-8-sig')):
  if not k.startswith(('../','https://')):assert ((base/path).parent/k).exists(),k
assert '66 renders OK' in (base/'render.log').read_text(encoding='utf-8-sig')
assert (base/'audit.log').read_text(encoding='utf-8-sig').strip().endswith('OK')
def out(*args):return subprocess.check_output([sys.executable,'-B','-X','utf8',*args],cwd=base).decode().splitlines()
print(*out('identity12.py'));print(*out('sample12.py','--selftest'))
assert out('sample12.py','synthetic.csv')==(base/'synthetic_output.csv').read_text(encoding='utf-8-sig').splitlines()
assert subprocess.run([sys.executable,'-B','sample12.py','sample_form.csv'],cwd=base,capture_output=True).returncode!=0
print('K12 records, references and synthetic results OK')
if (base/'SHA256.txt').exists():
 lines=(base/'SHA256.txt').read_text().splitlines()
 for a in lines:
  h,f=a.split('  ',1);assert hashlib.sha256((base/f).read_bytes()).hexdigest().upper()==h,f
 print('SHA256 OK',len(lines))
