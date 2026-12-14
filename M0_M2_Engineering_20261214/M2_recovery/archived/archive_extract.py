from pathlib import Path
import csv,hashlib,json,collections
r=Path("E:/Paraxis")
b=r/"M0_M2_Engineering_20261214"
d=next(r.glob("first_stage*/足轮双构型联合优化/方案B/*N16整机SolidWorks冻结*/D_独立复开与最终交付"))
a=next(d.glob("*正式交付"))

from decimal import Decimal as D
out=Path(__file__).resolve().parent
def read(p):return p.read_text('utf-8-sig')
def js(p):return json.loads(read(p))
def table(p):return list(csv.DictReader(read(p).splitlines()))
def dump(n,z):(out/n).write_text(json.dumps(z,ensure_ascii=False,indent=None)+'\n',encoding='utf8')
def tocsv(n,rows):
 with (out/n).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest().upper()
def src(p):return dict(path=p.relative_to(r).as_posix(),bytes=p.stat().st_size,sha256=sha(p))
mf=a/'D/交付文件指纹.json'
sources=[src(mf),src(d/'D_发布勘误_v1.0a/复开警告勘误.md'),src(b/'bom_read.json')]
for row in js(mf):
 u=src(a/row['path'])
 assert u['sha256']==row['sha256'] and u['bytes']==row['bytes']
 sources.append(u)
tocsv('sources.csv',sources)
mcp=js(b/'bom_read.json')
assert mcp['assembly']=='Paraxis_O7P7_N16_W0_11配置.SLDASM'
parent, *items=mcp['lines']; assert parent['file']=='Paraxis_O7P7_N16_W0.SLDASM'
assert all(x['file'].endswith('.SLDPRT') for x in items)
qty={x['file']:x['qty'] for x in items}
assert len(qty)==len(items)==78
active={x['实例']:x for x in table(a/'交付资料/E0_CAD实体BOM.csv')}
summary=[]; transforms={}; instances=[]
for check in table(a/'D/复开验收表.csv'):
 key=check['config']; state=js(a/f'D/原始读回/D_状态_{key}_reopen.json')
 assert state['active']==state['key']==key and state['read']=='reopen'
 top=[x for x in state['top'] if not x['suppressed']]
 assert len(top)==1 and len(state['top'])==11 and top[0]['reference_configuration']==key
 assert top[0]['path']==state['parent_path'] and top[0]['name']==state['parent']
 assert Path(state['parent_path']).name== (parent['file'] if key=='E0' else f'Pose_{key}.SLDASM')
 leaves=state['instances']
 assert len(leaves)==len({s['name'] for s in leaves})==len({s['role'] for s in leaves})==113
 assert {s['role'] for s in leaves}==set(active)
 assert collections.Counter(Path(s['path']).name for s in leaves)==qty
 origin='源记录/E0/B_同版定姿与原生引用终检.json' if key=='E0' else f'源记录/C/C_逐实例实测_{key}.json'
 tf=js(a/origin)
 if key=='E0':tf=tf['components']
 select=js(a/f'D/原始读回/D_逐实例实测_{key}.json')
 assert len(select)==61 and len(tf)==113
 transforms[key]={}
 for row in leaves:
  role=row['role']; ref=active[role]
  assert row['fixed_instance'] and row['suppression']==2 and row['name'].startswith(state['parent']+'/')
  leaf=Path(row['path']); assert leaf.relative_to(d/'独立复开/Native')==Path(ref['相对引用'])
  assert Path(tf[role]['path']).name==leaf.name
  t=tf[role]['tf' if key=='E0' else 'T']
  assert len(t)==16 and t[12:]==[1,0,0,0]
  if role in select:assert t==select[role]['T'] and row['path']==select[role]['path']
  transforms[key][role]=t
  instances.append(dict(config=key,role=role,file=leaf.name,category=ref['物理类别'],instance=row['name'],cad_mass_kg=ref['CAD体质量kg'],native_path='Native/'+Path(ref['相对引用']).as_posix(),transform_source=origin,D_reopen_T_verified=role in select))
 summary.append(dict(config=key,source_key=check['source_key'],parent=Path(state['parent_path']).name,count=len(leaves),files=len(qty),suppressed=10,T_count=len(tf),D_T_matched=len(select),reopen_warning=check['reopen_warning'],needs_rebuild=state['needs_rebuild'],rebuild_retest=check['additional_diagnostic_status'],cad_mass_kg=sum(D(x['CAD体质量kg']) for x in active.values())))
assert len(summary)==11
dump('transforms.json',transforms)
tocsv('instances.csv',instances)
tocsv('configurations.csv',summary)
bom=[]
for item in items:
 file=item['file']; refs=[x for x in active.values() if Path(x['相对引用']).name==file]
 assert len(refs)==item['qty']
 total=sum(D(i['CAD体质量kg']) for i in refs)
 assert abs(total*1000-D(str(item['total_mass_g'])))<=D('0.005')*len(refs)
 bom.append(dict(file=file,qty=len(refs),roles='|'.join(i['实例'] for i in refs),categories='|'.join(sorted(set(i['物理类别'] for i in refs))),material='|'.join(sorted(set(i['材料'] for i in refs))),cad_mass_kg=total,mcp_mass_g=item['total_mass_g'],sha256=sha(a/'Native/Parts'/file)))
tocsv('dedup_bom.csv',bom)
print(len(sources),len(instances),summary[0])
