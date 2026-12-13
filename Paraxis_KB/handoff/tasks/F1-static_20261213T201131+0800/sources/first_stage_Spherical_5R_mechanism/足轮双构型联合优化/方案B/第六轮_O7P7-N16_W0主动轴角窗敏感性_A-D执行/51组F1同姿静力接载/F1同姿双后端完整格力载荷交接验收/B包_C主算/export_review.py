"""Read-only export from B output. No execution of the certificate."""
import csv,json,hashlib,zipfile,sys
from pathlib import Path
if not __debug__:raise RuntimeError
b=Path(__file__).resolve().parent
j=lambda n:json.loads((b/n).read_bytes())
def fp(p):
    x=p.read_bytes();return dict(bytes=len(x),sha256=hashlib.sha256(x).hexdigest().upper())
d=j('B包验收结果.json');assert d['passed']
tokens=[json.loads(r) for r in (b/'B包持久流水.jsonl').read_bytes().splitlines()]
assert tokens[-1]['sha256']==fp(b/'B包验收结果.json')['sha256']
for key in ['reserve_segment','reserve_snapshot','reserve_review']:assert sum(t['operation']==key for t in tokens)==1
for t in 'ZPH':
    assert d['records'][t]==j('C_'+t+'_验收.json')
    for name,n in [('work',11553),('contact',1440),('bounds',4321)]:
        with (b/(t+'_'+name+'.csv')).open() as f:
            data=list(csv.reader(f))[1:]
            assert len(data)==n and all(int(row[0])==i for i,row in enumerate(data))
    for foot in d['records'][t]['feet']:
        assert all(a<=t0 for a,t0 in foot['residual_upper_and_tolerance'].values())
        assert all(max(abs(v) for v in pair)<10 for pair in foot['ports']['tau'])
with (b/'C_十二轴全段.csv').open('x',newline='',encoding='utf-8-sig') as f:
    w=csv.writer(f);w.writerow(['axis','capacity_Nm','Z_Nm','P_Nm','H_Nm','Z_guard','P_guard','H_guard','segment_margin_lower_Nm','control_endpoint'])
    for i,m in enumerate(d['segment_axis_margin_lower_Nm']):
        a=[d['records'][t]['axes'][i] for t in 'ZPH']
        w.writerow([a[0]['name'],a[0]['cap'],*[v['tau'] for v in a],*[v['guard'] for v in a],m,'Z' if m==a[0]['margin_lo'] else 'P'])
deps=j('B包输入指纹.json')
for p,v in deps['inputs'].items():assert fp(Path(p))==v['actual']
for p,v in deps['code'].items():assert fp(b/p)==v
paths=sorted(p for p in b.iterdir() if p.is_file())
with (b/'B包交付指纹.json').open('x',encoding='utf8') as f:json.dump({p.name:fp(p) for p in paths},f,ensure_ascii=False,indent=2)
out=b.parent/'F1_B包_C主算_独立复核资料_v1.0.zip'
with zipfile.ZipFile(out,'x',compression=zipfile.ZIP_DEFLATED) as z:
    for p in paths+[b/'B包交付指纹.json']:z.write(p,'B/'+p.name)
    mapping={}
    for i,(p,v) in enumerate(deps['inputs'].items()):
        name='inputs/'+str(i).zfill(2)+'_'+Path(p).name
        z.write(p,name);mapping[name]=p
    z.writestr('input_paths.json',json.dumps(mapping,ensure_ascii=False,indent=2))
with zipfile.ZipFile(out) as z:
    assert not z.testzip()
    for k,p in mapping.items():assert z.read(k)==Path(p).read_bytes()
    for k in j('B包交付指纹.json'):assert z.read('B/'+k)==(b/k).read_bytes()
    print(len(z.namelist()),len(mapping),fp(out))

