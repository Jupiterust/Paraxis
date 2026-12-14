from verify import *
from xml.etree import ElementTree as ET
import re
db=Path('E:/Apps/Solidwork/SOLIDWORKS/lang/english/sldmaterials/solidworks materials.sldmat')
geom=next(root.glob("first_stage*/足轮双构型联合优化/方案B/*N16整机SolidWorks冻结*/B_共同E0/B_简化几何.tsv"))
geo={}
for line in geom.read_text('utf-8-sig').splitlines():
 a1=line.split('\t')
 if a1[0]=='part':cur=a1[1];geo[cur]=[]
 elif a1:geo[cur].append(a1)
cards={x.get('matid'):dict(name=x.get('name'),density=float(x.find('physicalproperties/DENS').get('value'))) for x in ET.parse(db).iter('material') if x.get('matid') in ('164','89')}
assert cards=={'164':{'name':'6061-T6 (SS)','density':2700.},'89':{'name':'AISI 1045 Steel, cold drawn','density':7850.}}
dump('cards.json',dict(database=str(db),sha256=h(db),cards=cards,geom=geom.relative_to(root).as_posix(),geom_sha256=h(geom),units='kg/m3',scope='JP trial only; no source CAD edits'))
T=js('archived/transforms.json')
proj=[]
for u in rows('archived/dedup_bom.csv'):
 r=u['roles'].split('|')[0];k=r.split('.')[1];card=None;status='未选材';group=u['file'];note='需材料、几何与误差依据'
 if re.fullmatch('N[12]_[UV](pin|eye)',k):
  eye=k.endswith('eye')
  card='164' if eye else '89'
  group='rho_'+card
  status='仅试算';note='Joint 仅取环形代理，不含轴承' if eye else 'N16 杆端销'
  plan=geo[Path(u['file']).stem]
  assert plan==([['+','cyl','0.0','0.0','-4','0','0','1','7','8'],['-','cyl','0.0','0.0','-5','0','0','1','3','10']] if eye else [['+','cyl','0.0','0.0','0','0','0','1','3','12.0']])
 elif re.fullmatch('N[12]_rod',k):
  status='中空碳管待定';group='tube_batch';note='归档实心占位，需外内径、净管长、线密度及接头重合量'
  assert len(geo[Path(u['file']).stem])==1 and geo[Path(u['file']).stem][0][-2]=='4'
 elif 'bearing' in k:status='标准轴承待定';note='眼座不等于轴承，型号、数量、质量待定'
 elif re.fullmatch('M[1-4]',k):status='包络';note='约780 g/台待绑定，不与包络累加'
 elif re.fullmatch('N[12]_case',k):status='包络';note='220–250 g/台为目标，待确认驱动总成边界'
 elif u['categories'] in ['占用包络','数学代理']:status=u['categories'];note='不可直接作为实物质量'
 elif k in ['C','P','Pitch_axis','Roll_axis','aux_axle']:note='非 N16 杆端实例，未扩大赋材范围'
 proj.append(dict(file=u['file'],qty=u['qty'],roles=u['roles'],category=u['categories'],source_kg=u['cad_mass_kg'],status=status,trial_material=cards[card]['name'] if card else '',rho_kg_m3=cards[card]['density'] if card else '',trial_kg=float(u['cad_mass_kg'])*cards[card]['density']/1000 if card else '',source_group=group,uncertainty='',real_kg='',note=note,sha256=u['sha256']))
save('material_BOM.csv',proj)
sel=[u for u in proj if u['trial_material']]
assert len(sel)==16 and len(proj)==78 and sum(int(x['qty']) for x in proj)==113
def P(r):return np.eye(3)*np.dot(r,r)-np.outer(r,r)
def state(s):
 A=np.array(s['I_kgm2']).reshape(3,3)
 return s['kg'],np.array(s['com_m']),2*np.diag(A.diagonal())-A
out=[];contrib=[]
for row in cfgs:
 key=row['config'];m,c,I=state(js(a/(key+'.json')))
 M=m;Q=m*c;H=I+m*P(c);terms=[]
 for u in sel:
  role=u['roles'];eye=role.endswith('eye')
  t=T[key][role];R=np.reshape(t[:9],(3,3)).T
  assert np.linalg.norm(R.T@R-np.eye(3))<1e-11 and abs(np.linalg.det(R)-1)<1e-11
  ro,ri,L,z=(.007,.003,.008,0) if eye else (.003,0,.012,.006)
  r=np.array(t[9:12])+R[:,2]*z
  vol=math.pi*(ro**2-ri**2)*L
  assert abs(vol*1000-float(u['source_kg']))<1e-14
  dm=vol*(u['rho_kg_m3']-1000)
  A=(3*(ro**2+ri**2)+L**2)/12
  Ji=R@np.diag([A,A,(ro**2+ri**2)/2])@R.T
  M+=dm;Q+=r*dm;H+=dm*(Ji+P(r))
  terms.append((dm,r,Ji))
  contrib.append(dict(role=role,group=u['source_group'],volume_m3=vol,**fields(key,dm,r,Ji*dm)))
 C=Q/M;J=H-M*P(C)
 check=I+m*P(c-C)+sum(dm*(Ji+P(r-C)) for dm,r,Ji in terms)
 assert np.max(abs(J-check))<1e-13 and np.linalg.eigvalsh(J)[0]>0
 out.append(dict(**fields(key,M,C,J),delta_g=(M-m)*1000,**{'delta_G'+x+'_mm':v*1000 for x,v in zip('xyz',C-c)},unknown_instances=97))
save('trial_mass.csv',out)
save('trial_terms.csv',contrib)
print(len(out),len(contrib),out[0])
for g in ['rho_164','rho_89']:
 print(g,[sum(float(u[k]) for u in sel if u['source_group']==g)*1000 for k in ['source_kg','trial_kg']])
