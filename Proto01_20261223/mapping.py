from pathlib import Path
import hashlib,csv,collections
root=Path("E:/Paraxis")
def read(s):return list(csv.DictReader((root/s).open(encoding="utf-8-sig")))
def out(s,rows):
 with open(s+'.csv','w',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,rows[0]);w.writeheader();w.writerows(rows)
def sha(p):return hashlib.sha256((root/p).read_bytes()).hexdigest()
M="M4MR7_20261217/baseline/"
B=read(M+"BOM.csv");Q=read('M4MR17_20261218/mass/BOM.csv');F=read("M4N06_20261218/flow.csv")
assert len(B)==len(Q)==len(F)==len(set(x['id']for x in B))==813
for x in read('M5F3_20261218/ankle/sources.csv')[:4]:assert sha(x['path'])==x['sha256']
v={x['id']:x['index'] for x in read(M+'readback.csv')if x['valid']=='True'}
assert len(v)==801
delta={}
def mark(k,rev,path,action,digest=''):
 assert k not in delta and k in v,k
 h=sha(path)
 if digest:assert h==digest
 delta[k]=(rev,path,action,h)
F3='M5F3_20261218/';F4='M5F4_20261218/'
for x in read(F3+'rail/reassign.csv'):
 k=x['id'];m=x['method']
 if m=='R(-25)':mark(k,'145°',F3+'rail/reassign.csv','按 combined.py 的装配局部坐标转位，保留旧编号170')
 else:mark(k,'145° v2',F3+'rail/'+m,'需换件，配对接触及受载另核')
for x in read('M5E2_20261218/replacement.csv'):
 if x['id'].endswith('X2_0'):mark(x['id'],'C3 E2','M5E2_20261218/'+x['path'],'C3 前件让位',x['sha256'])
for x in read('M5F_20261218/mesh/trial.csv'):mark(x['id'],'C3 P37/A15',x['path'],'试装替换',x['sha256'])
for x in read(F4+'replacement.csv'):
 k=x['k'];a=x['path']
 if a.startswith('arm/B8/'):mark(k,'A85',F3+'A85/'+k+'.step','不使用 F4 B8 对照')
 elif a.startswith('c2/'):mark(k,'C2 F4',F4+a,'销、前件和让位组',x['sha'])
 else:
  assert k=='low127'
  for side in 'LR':mark(side+k,'D15',F4+a,'共用定义，按侧定位',x['sha'])
for side in 'LR':mark(side+'low110','N14',F3+'ankle/N14.step','局部文件，按 combined.py 映射，H6 留档')
for seat in ['L3','R4']:
 for i in [0,1]:mark('pin_'+seat+'_110_'+str(i),'实心销对照','M5F7_20261218/REPORT.md','仅质量承载对照，无换件签图')
rows=[]
for a,b,c in zip(B,Q,F):
 k=b['id']
 assert a['id']==k==c['id'] and a['STEP_index']==b['STEP_index']==c['index']==v.get(k,'') and b['state']==c['state'] and c['release']=='HOLD',k
 rev,path,act,h=delta.get(k,('继承索引','','待核同版装配',''))
 if b['state']=='unknown':act+='，缺实际物料或质量'
 if b['state']=='included':
  assert b['accounted_by'] in [x['id']for x in Q]
  act+='，随套核销'
 if b['model']=='point':act+='，残量点须用真实无重复分项替代'
 rows.append(dict(id=k,index0=b['STEP_index'],name=b['name'],family=c['family'],M17_state=b['state'],accounted_by=b['accounted_by'],model=b['model'],N06_route=c['route'],N06_batch=c['batch'],review=rev,action=act,delta_source=path,sha256=h,release='HOLD'))
out('configuration',rows)
out('delta',[x for x in rows if x['id'] in delta])
out('mass_pending',[dict(id=x['id'],name=x['name'],status=x['M17_state'],model=x['model'],included_in=x['accounted_by'],revision='',serial='',net_g='',com_xyz_mm='',inertia_kgm2_frame='',uncertainty='',raw_file='',reviewer='')for x in rows if x['model']=='point'or x['M17_state']!='estimated'])
print(len(delta),collections.Counter(x['review']for x in rows))

