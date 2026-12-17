from pathlib import Path
import csv
import re, hashlib, sys, os, collections
os.chdir(Path(__file__).resolve().parent)
p=Path(sys.argv[1] if len(sys.argv)>1 else "E:/Paraxis")
def save(fn,rows):
    with open(fn+'.csv','w',encoding='utf-8-sig',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=rows[0].keys())
        wr.writeheader()
        wr.writerows(rows)
sources=[]
for folder,files in {
    'M4L_20261216':['mass/parts.csv','mass/REPORT.md','mass/sources.csv','mass/budget.csv'],
    'M4LR5_20261216':['build5.py'],
    'M4LR6_20261216':['budget.csv'],
    'M4LR18_20261217':['L18C_E0.csv','L18C_E0.step','budget.csv','audit18.py']
}.items():
    chk={line.split(maxsplit=1)[1].replace('\\','/'):line.split()[0] for line in (p/folder/'SHA256.txt').read_text(encoding='utf-8-sig').splitlines() if line.strip()}
    for fn in files:
        file=p/folder/fn
        h=hashlib.sha256(file.read_bytes()).hexdigest().upper()
        assert h==chk[fn].upper(),fn
        sources.append(dict(path=file.relative_to(p).as_posix(),size=file.stat().st_size,sha256=h))

read=lambda f:list(csv.DictReader(f.open(encoding="utf-8-sig")))
fn='M3_M4_Engineering_20261214/review_v1/data/M3_groups.csv'
h=hashlib.sha256((p/fn).read_bytes()).hexdigest().upper()
assert h==next(x['sha256'] for x in read(p/'M4L_20261216/mass/sources.csv') if x['source'].replace('\\','/')==fn)
sources.append(dict(path=fn,size=(p/fn).stat().st_size,sha256=h))
save('sources',sources)
mat={x['group']:float(x['math_g']) for x in read(p/fn)}
l=read(p/"M4L_20261216/mass/parts.csv")
a={t['side']+t['id']:t for t in l if t['group']!='drive_proxy' and not t['group'].startswith('old_')}
b={t['id']:t for t in read(p/'M4LR18_20261217/L18C_E0.csv')}
assert len(a)==352 and len(b)==len(read(p/'M4LR18_20261217/L18C_E0.csv'))==505
rows=[]
extra=[]
for k,t in b.items():
    status='density'
    rho=m=''
    src='M4L/mass/parts.csv'
    if k in a:
        group=a[k]['group']
        rho=float(a[k]['rho'])
    elif re.fullmatch('[LR][CD]_(sleeve|cap|clip)',k):
        group='OC_OD'
        src='LR18/audit18.py'
        if k.endswith('clip'):
            status='DSH9_nominal'
            m=.30
        else:
            rho=7.85
    elif re.fullmatch('[LR]M[1-4]_3',k):
        group='encoder'
        status='in_drive_residual'
        src='M4L/mass/REPORT.md'
    elif k=='bay_BAT':
        group='battery'
        m=650.0
        status='budget_proxy'
        src='M4L/mass/REPORT.md'
    elif k in ('bay_CPU','bay_PWR','bay_trunk1','bay_trunk-1') or re.fullmatch('[LR]W[1-4]',k):
        group='electronics' if k in ('bay_CPU','bay_PWR') else 'loom'
        src='LR18/L18C_E0.csv'
        status='unknown'
    else:
        assert k.startswith(('seat','rail','pin','sleeve','key','shoe','bay_')),k
        group='tray' if k.startswith('bay_') else 'frame'
        src='LR5/build5.py:7-8'
        rho=7.85 if k.startswith(('pin','key','shoe','bay_bolt')) else 2.70
    if rho:
        m=float(t['V'])*rho/1000.
    material={7.85:'steel',1.4:'print',2.70:'Al','':''}[rho]
    if status=='DSH9_nominal': material='steel'
    rows.append(dict(id=k,grams=m,category=group,source=src,status=status,material=material,rho_g_cm3=rho,V=t['V'],**{j:t[j] for j in 'xyz'}))
for d in l:
    if d['group']!='drive_proxy':
        continue
    old=[x for x in l if x['id']==d['id'] and x['group'].startswith('old_')]
    assert len(old)==3
    m=float(d['grams'])-sum(float(x['grams']) for x in old)
    xyz={c:(float(d[c])*float(d['grams'])-sum(float(x[c])*float(x['grams']) for x in old))/m for c in 'xyz'}
    extra.append(dict(id='residual_'+d['id'],grams=m,category='drive_residual',source='M4L/mass/parts.csv',status='point_proxy',**xyz,**{'old_'+j:d[j] for j in 'xyz'}))
assert len(set(x['id'] for x in rows+extra))==513
save('bom',rows)
save('extra',extra)
groups=[]
for group in sorted(set(x['category'] for x in rows+extra)):
    members=[r for r in rows+extra if r['category']==group]
    mass=[r['grams'] for r in members if r['grams']!='']
    groups.append(dict(category=group,n=len(members),included=len(mass),grams=sum(mass) if mass else ''))
save('groups',groups)
print('mass',sum(r['grams'] or 0 for r in rows+extra))
print('old',sum(float(x['grams']) for x in a.values() if x['group']=='OC_OD'))
print('check',collections.Counter(x['status'] for x in rows))
drives=[]
for residual in extra:
    site=residual['id'][-2:]
    solid=[x for x in rows if re.fullmatch(site[0]+'[XM]'+site[1]+'_[0-9]+', x['id']) and x['status']=='density']
    assert len(solid)==16
    old={x['group']:float(x['grams']) for x in l if x['id']==site and x['group'].startswith('old_')}
    m=sum(x['grams'] for x in solid)+residual['grams']
    xyz={j:sum(x['grams']*float(x[j]) for x in solid+[residual])/m for j in 'xyz'}
    drives.append(dict(site=site,**old,residual=residual['grams'],new_sum=m,net=m-780,**xyz,solid_ids='|'.join(x['id'] for x in solid)))
save('drives',drives)
M=sum(r['grams'] or 0 for r in rows+extra)
U=sum(float(x['grams']) for x in a.values() if x['group']=='OC_OD')
margin=next(float(t['integrated220']) for t in read(p/'M4LR18_20261217/budget.csv') if t['tag']=='C')
oldA=read(p/'M4L_20261216/mass/budget.csv')[0]
assert oldA['case']=='A'
oc_credit=float(oldA['allow_after_OCD'])-float(oldA['allow_frame_etc'])
assert abs(M-(mat['body']+mat['battery']+mat['leg_drive']+U+margin-40))<1e-6
centroid={j:sum(r['grams']*float(r[j]) for r in rows+extra if r['grams']!='')/M for j in 'xyz'}
print('mass crosscheck',M, 'credit',oc_credit,'drives',sum(r['new_sum'] for r in drives),'E0',centroid)
sensitivity=[]
for rho in (1.4,2.7,7.85):
    dV=sum(float(r['V']) for r in rows if r['rho_g_cm3']==rho)-sum(float(r['volume']) for r in l if r['group'].startswith('old_') and float(r['rho'])==rho)
    sensitivity.append(dict(rho_g_cm3=rho,net_volume_mm3=dV,common_plus_01_delta_g=dV*1e-4))
save('sensitivity',sensitivity)

