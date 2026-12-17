from pathlib import Path
from OCP.STEPControl import STEPControl_Reader
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_SOLID
from OCP.GProp import GProp_GProps
from OCP.BRepGProp import BRepGProp
import numpy as np, csv,os,hashlib
from collections import Counter
base=Path(os.getenv("PARAXIS_ROOT","E:/Paraxis"))
out=Path(__file__).resolve().parent
sources={}
def src(name):
 p=base/name
 if name not in sources:
  sources[name]=dict(path=name,size=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest())
 return p
def rows(name):
 with src(name).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def put(name,rows):
 with (out/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
k='M4K_20261216/'
ji='M4J2R3_20261216/'
d='M4K2_20261216/'
u='M4I2_20261216/'
pe='M4I2R6_20261216/'
path=d+'K02E_II_L_080.step'
def props(name):
 r=STEPControl_Reader()
 assert int(r.ReadFile(str(src(name))))==1 and r.TransferRoots()
 it=TopExp_Explorer(r.OneShape(),TopAbs_SOLID)
 v=[]
 while it.More():
  p=GProp_GProps()
  BRepGProp.VolumeProperties_s(it.Current(),p)
  v.append([p.Mass(),*p.CentreOfMass().Coord()])
  it.Next()
 return np.asarray(v)
s=props(path);q=props(k+'K01_F0_L.step');dogs=props(d+'dogs/DP05.step')
print('shapes',len(s),len(q),len(dogs),flush=True)
assert len(q)==167 and len(dogs)==13 and len(s)==148+len(rows(d+'massE.csv'))
ix=[126,127,128]+[i for i in range(148) if i not in(126,127,128,139)]+[158]
idx=dict(zip(ix,range(len(s)-148,len(s))))
assert np.max(abs(q[ix[3:]]-s[-145:]))<.002
assert np.max(abs(dogs[:,0]-s[[idx[j] for j in range(126,139)],0]))<.002
assert np.max(abs(q[129:139,0]-dogs[3:,0]))<.002
assert abs((dogs[:3,0]-q[126:129,0]).sum()*.0027-8.013699)<.001
raw=rows(u+'BOM.csv')
seq=[i for i in range(106) if i not in (1,28,29,30,33,34,97,9,0,2,3,4,5,6,10,11)]
pe0=rows(pe+'solids.csv');dp=rows(ji+'dp.csv');cp=rows(ji+'updates_c.csv')
def t(x):
 a=np.eye(4);a[:3,:3]=np.array(x[2:11],float).reshape(3,3).T;a[:3,3]=np.array(x[11:14],float)*1000;return a
poses=[list(csv.reader(src(u+f'r_{v}.tsv').open(),delimiter='\t')) for v in ('F0_L','F0_R','S1_R')]
for name in (d+'assemblyE.py',ji+'build.py',ji+'model.py',pe+'REPORT.md',d+'dogs/REPORT.md','M4F3_20261215/REPORT.md','M4H3_CP_20261216/BOM.csv'):src(name)
groups={'OC':[0,140,158],'DP':[4,*range(126,139)],'plate':[18],'carrier':[19,85,87,88,89],'support':[20,21,22,23,24,25,51,52,53,54,55,56]}
for z in range(2):
 for n,ids in [('rod',[26,*range(37,41),*range(47,51)]),('crank',range(27,37)),('V',range(41,47))]:
  groups[n+str(z+1)]=[i+31*z for i in ids]
def grp(i):return next((n for n,ids in groups.items() if i in ids),'CPE')
def diff(n,a):return t(a[n])@np.linalg.inv(t(poses[0][n]))
for i,n in enumerate(seq):
 for a in poses[1:]:
  ref=groups.get(grp(i),[1])[0]
  assert np.max(abs(diff(n,a)-diff(seq[ref],a)))<1e-6,(i,n,ref)
def cat(i):
 if i in [4,5,146,147] or 126<=i<=138:return 'DP05'
 if 6<=i<=9 or 20<=i<=81:return 'F3S'
 if 10<=i<=17:return 'W0'
 if i==18:return 'plate'
 if i==19 or 82<=i<=89:return 'ankle'
 if 90<=i<=105:return 'wheel'
 if 106<=i<=125:return 'PE07'
 if i==158:return 'OC_insert'
 return 'CP09'
data=[]
for i in sorted(ix):
 n=idx[i];v,x,y,z=s[n]
 assert v>0
 code='';basis='材料试算';g='';link='';mat='';mapped='';history='';delta='';den='';trace=''
 if i<90:
  r=raw[seq[i]];code=r['role'];mat=r['material'];g=r['g'];trace=u+'BOM.csv'
  assert poses[0][seq[i]][1]==code
  assert max(abs(np.array([x,y,z])-np.array([r[h+'_mm'] for h in 'xyz'],float)))<.005,(i,code,x,y,z,r)
  if i==12: basis='轮体材料未知，禁用默认SW质量'
  if r['basis']=='override':
   basis='历史覆盖试算'
   mat=next((m for k0,m in [('Tube','碳管'),('Bond','胶'),('Ball','球头'),('Race','座圈')] if k0 in code),'待定')
  mapped=seq[i]
 elif i<=125:
  r=pe0[i-90];code=r['name'];g=r['trial_mass_g'];trace=pe+'solids.csv'
  assert abs(v-float(r['volume_mm3']))<max(.002,2e-6*v),(i,v,r)
  if i==90:basis='电驱随主轮电机整套计';link='091'
  if i==91:basis='主轮电机含电驱整套规格，质心仅代理';g=335;trace=pe+'REPORT.md'
  if i==105:basis='Ø24开孔胎密度未知'
  if i>91 and g:mat='铝 2.70' if 106<=i<=110 or i==104 else '钢 7.85'
  if code.startswith('KeeperProxy'):basis='止退代理试算'
 elif i<=138:
  r=dp[i-126];code=r['name'];mat='铝 2.70' if i<129 else '钢 7.85';history=float(r['g'])
  g=v*float(r['rho'])*.001;delta=g-history;trace=d+'dogs/DP05.step' if i<129 else ji+'dp.csv'
 elif i<=147:
  r=cp[i-140];code=r['name'];g=r['new_g'];mat='铝 2.70' if i<=142 else '钢 7.85';trace=ji+'updates_c.csv'
 else:
  r=next(a for a in rows(k+'weight.csv') if a['name']=='C_pilot');g=r['grams'];code=r['name'];mat='铝 2.70';trace=k+'weight.csv'
 if g!='':
  g=float(g)
  if mat.startswith(('6061','铝','AISI','钢')):
   den=2.7 if mat.startswith(('6061','铝')) else 7.85
   assert abs(v*den*.001-g)<.005,(i,v,g,mat,code)
 data.append(dict(id='low%03d'%i,grams=g,category=cat(i),source=trace,status=basis,name=code,material=mat,k01=i,k02=n,tsv=mapped,move=grp(i),volume_mm3=v,x_mm=x,y_mm=y,z_mm=z,rho_g_cm3=den,accounted_by=link,dp04_g=history,delta_dp_g=delta))
put('map.csv',data)
put('bom.csv',[{**r,'id':side+r['id'],'accounted_by':side+'low'+r['accounted_by'] if r['accounted_by'] else '', 'side':side} for side in 'LR' for r in data])
summary=Counter()
for r in data:
 if r['grams']!='':summary[r['category']]+=r['grams']
print(summary,sum(summary.values()))
print('missing',[(r['id'],r['name']) for r in data if r['grams']==''])
put('sources.csv',list(sources.values()))

gm=rows('M4G_20261215/data/mass.csv')
src('M4H3_CP_20261216/REPORT.md')
src('M3_M4_Engineering_20261214/review_v1/data/M3_groups.csv')
h=dict((r['k01'],r) for r in data)
records=[];scens=[]
for side in 'LR':
 for ch in (1,2):
  a,b=(7,6)[(ch-1)^(side=='R')],(28,59)[ch-1]
  records.append(dict(id=side+'N'+str(ch)+'_drive_remaining',category='N16',status='无独立实体，含轴驱动扣现壳与轴',source='M4G_20261215/data/mass.csv',grams='',case=side+h[a]['id'],shaft=side+h[b]['id'],z_mm=h[a]['z_mm'],**{'net'+str(x):x-h[a]['grams']-h[b]['grams'] for x in (220,225,230)}))
for x in (220,225,230):
 gross=sum(summary.values())
 rem=sum(r['net'+str(x)] for r in records[:2])
 limit=next(r for r in gm if int(r['drive_incl_shaft_g'])==x and r['case']=='rod')
 scens.append(dict(target_each_g=x,one_side_listed_g=gross,two_drive_remainder_g=rem,one_side_conditional_g=gross+rem,bilateral_conditional_g=2*(gross+rem),each_tyre_multiplier_cm3=h[105]['volume_mm3']/1000,M4G_old_budget_g=limit['total_g'],M4G_old_case_each_g=limit['case_proxy_inside_g']))
assert len(set(r['id'] for r in data))==148 and set(idx)==set(h)
assert len(set(r['case'] for r in records))==len(set(r['shaft'] for r in records))==4
assert abs(summary['DP05']-136.26)<.01 and abs(summary['W0']-134.747847)<1e-5
for j in [0,1,2,3,4,5,*range(6,18)]:
 r=h[j]
 hc=next(v for v in rows('M4H3_CP_20261216/BOM.csv') if v['role']==r['name'])
 if j!=12:assert abs(float(hc['g'])-r['grams'])<.001
for r in records:print(r)
put('drive.csv',records);put('scenario.csv',scens)
put('sources.csv',list(sources.values()))
print(scens[0])

