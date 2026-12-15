from pathlib import Path
import json,zipfile,hashlib,subprocess,csv,xml.etree.ElementTree as ET
d=Path(__file__).parent
e=d.parent
b=Path('D:/Paraxis_Backups/git_20261215T085003+0800_767511911d_M4F_incremental')
r={}
def h(x):return hashlib.sha256(x).hexdigest()
def git(*a):return subprocess.check_output(['git','-C',str(e),*map(str,a)]).decode('utf8','replace')
m=json.loads((b/'changed_manifest.json').read_bytes())
with zipfile.ZipFile(b/'changed_files.zip') as z:
 assert set(z.namelist())==set(m) and len(m)==len(z.namelist())==106 and z.testzip() is None
 for n,x in m.items():
  q=z.read(n)
  assert h(q)==x['sha256'].lower() and len(q)==x['bytes']
r['prior_backup']={'source':str(b),'crc_sha256_count':len(m),'bundles':{x.name:git('bundle','verify',x) for x in b.glob('*.bundle')}}
mat=Path('E:/Apps/Solidwork/SOLIDWORKS/lang/english/sldmaterials/solidworks materials.sldmat')
r['database']={'path':str(mat),'sha256':h(mat.read_bytes()),'cards':{x.get('name'):{y.tag:y.get('value') for y in x.iter() if y.tag in ['EX','NUXY','ALPX','SIGYLD','DENS']} for x in ET.parse(mat).iter() if x.get('name') in ['6061-T6 (SS)','AISI 1045 Steel, cold drawn']}}
c=d/'CAD_102526'
a=[json.loads(x) for x in (c/'events.jsonl').read_bytes().splitlines()]
assert len(list(c.glob('*.STEP')))==2
assert all(Path(v['data']['file']).parent==c for v in a if v['op']=='readback')
assert [v['data']['n'] for v in a if v['op']=='hits']==[0]*3
r['cad']=[a[0],a[-1]]+[v for v in a if v['op'] in ('reopen','regen','hits','mass')]
pairs=list(csv.DictReader((c/'pairs.csv').open(encoding='utf-8-sig')))
assert len(pairs)==5691 and len(set(q['case'] for q in pairs))==38
r['nonpositive']={}
for q in pairs:
 if float(q['screen_mm'])<=0:
  key=q['A']+'/'+q['B']
  r['nonpositive'][key]=r['nonpositive'].get(key,0)+1
r['seat_min']=min((q for q in pairs if q['A']=='footplate' and q['B'].endswith('_V_Seat')),key=lambda q:float(q['screen_mm']))
g=json.loads((d/'mass.json').read_bytes())['F2']
r['budget']={}
for motor in [220,235,250]:
 base=2*(motor+g['rod']+g['crank'])+110
 r['budget'][motor]={'inc':base,'exc':base+2*g['shaft'],'inc_high':base+2*(g['rod_high']-g['rod']),'inc_old_crank_reserve_high':2*(motor+g['rod_high'])+150}
r['inputs']={n:h((e/n).read_bytes()) for n in ['M4F_20261214/SHA256.txt','M4F_20261214/drive.csv','M4F_20261214/JP.md','M3_M4_Engineering_20261214/review_v1/data/M3_cases.csv','M4E_20261214/contact_risk.csv','M4E_20261214/BOM.csv','M4C_20261214/template.html.in','F0F1_S_01/contact.py']}
print(r['nonpositive'],r['budget'])
(d/'checks.json').write_text(json.dumps(r,ensure_ascii=False,indent=2),encoding='utf8')
