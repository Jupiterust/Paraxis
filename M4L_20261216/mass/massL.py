from merge12 import *
import json,csv,hashlib
root=Path('E:/Paraxis');S=root/'M4K2R11_20261216';m=root/'M3_M4_Engineering_20261214/review_v1/data'
def put(n,d):
 with open(n+'.csv','w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,list(d[0]));w.writeheader();w.writerows(d)
def mass(v):
 p=g.GProp_GProps();g.BRepGProp.VolumeProperties_s(v,p,1e-9)
 return p.Mass(),np.array([*p.CentreOfMass().Coord(),1])
def digest(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest().upper()
a=next((root/'first_stage_Spherical_5R_mechanism').rglob('CAD电机中心映射.json'))
assert digest(a)=='C23FA0757E6C31901E1FED32145804C586E3CFB4B79E76C56B89BA3DB0BD5FDE'
model={x['instance'].replace('.M',''):x['math_body_center_mm'] for x in json.loads(a.read_bytes())['motors']}
M={x:np.array(t)for x,t in json.loads(Path('../motors.json').read_bytes()).items()}
assert digest(motor)=='53081DDA6B658D335CDD0239FF37F549FC382D89BBE9FB9F06E28BFE05F64AE2'
sources=[a,root/'F0F1_S_01/mass.py',m/'M3_groups.csv',motor,k8/'K08_key.step',root/'M4K2R2_20261216/K03_structure_parts.csv',root/'M4K2R4_20261216/DU_K05DU_parts.csv',S/'Svolume.csv',S/'K12S.step',Path('../motors.json')]
put('sources',[dict(source=str(f.relative_to(root) if root in f.parents else f),sha256=digest(f))for f in sources])
base={x['group']:float(x['math_g'])for x in readcsv(m/'M3_groups.csv')}
assert abs(sum(base.values())-15000)<1e-6 and base['leg_drive']==6240
rho={x['key']:float(x['rho'])for x in readcsv(sources[6])}
rho.update({x['key']:float(x['rho'])for x in readcsv(sources[5])})
V={r['k']:float(r['V'])for r in readcsv(S/'Svolume.csv')}
bodies=get(S/'K12S.step');assert len(bodies)==len(V)==176
d=dict(zip(V,bodies))
for i in '1234':d['M'+i+'_0']=None
T={q:transforms(ref,q,d)for q in 'LR'}
parts=[]
for k,v in zip(V,bodies):
 vol0,p=mass(v);assert abs(vol0-V[k])<1e-4
 if k.startswith('M') and k.endswith('_0'):
  group='new_flange';key=k;rho[k]=2.7
 elif k[0]=='X':
  f=int(k.split('_')[1]);rho[k]=2.7 if f==0 else 1.4 if f==1 else 7.85
  group='front' if f==0 else 'shell' if f==1 else 'ties'
  key='M'+k[1]+'_2'
 else:
  group={'A':'arms','B':'arms','H':'hinges','C':'OC_OD','D':'OC_OD','M':'backplate','S':'output_head','F':'adapter' if k.endswith('_0') else 'frame_head'}[k[0]]
  key='M'+k[1]+'_1' if k[0]=='F' else k
 for side in 'LR':
  pt=(T[side][key]@np.linalg.inv(T['L'][key])@H6@p)[:3]-[0,0,800]
  parts.append(dict(side=side,id=k,group=group,rho=rho[k],volume=vol0,grams=rho[k]*.001*vol0,x=pt[0],y=pt[1],z=pt[2]))
old=readmotor()
for k,v in [('old_plate',old[1]),('old_shell',old[2]),('old_flange',old[0])]:
 vol0,p=mass(v);r=1.4 if k=='old_shell' else 2.7
 for n,tm in M.items():
  pt=(tm@p)[:3] if not k.endswith('flange') else (T[n[0]]['M'+n[1]+'_0']@p)[:3]-[0,0,800]
  parts.append(dict(side=n[0],id=n,group=k,rho=r,volume=vol0,grams=r*.001*vol0,x=pt[0],y=pt[1],z=pt[2]))
maprows=[]
for n,A in M.items():
 assert np.max(abs(T[n[0]]['M'+n[1]+'_2'][:3]-A[:3]-np.array([[0,0,0,0],[0,0,0,0],[0,0,0,800]])))<1e-6
 p=(A@[0,-19,0,1])[:3]
 h=min(model,key=lambda k:np.linalg.norm(p-model[k]))
 assert np.linalg.norm(p-model[h])<.001
 maprows.append(dict(station=n,nearest_math=h,nominal_y=model[h][1],same_name_y=model[n][1],proxy_y=p[1],sens_10g_mm=p[1]*10/15010))
 parts.append(dict(side=n[0],id=n,group='drive_proxy',rho='',volume='',grams=780,x=p[0],y=p[1],z=p[2]))
assert len(set(q['nearest_math'] for q in maprows))==8
put('stations',maprows);put('parts',parts)
gr={}
for x in parts:
 k=x['group']
 gr[k]=gr.get(k,np.zeros(4))+np.array([1,x['x'],x['y'],x['z']])*x['grams']
put('groups',[dict(group=n,grams=m,per_drive_eq_g=m/8,x=x/m,y=y/m,z=z/m)for n,(m,x,y,z)in gr.items()])
def zsum(names):return sum((gr[x] for x in names.split()),np.zeros(4))
new=zsum('front shell ties backplate adapter')
assert abs(new[0]/8-251.3225648)<1e-5
old=zsum('old_plate old_shell old_flange')
delta=new+gr['new_flange']-old
heads=zsum('frame_head output_head')
arms=zsum('arms hinges')
oc=.52*2*(381.295425+150)
rows=[]
for case,chg in [('A',delta),('B',np.zeros(4)),('C',new+gr['new_flange'])]:
 for extra in [0,40,80,160]:
  body=base['body']-chg[0]-heads[0]-arms[0]-extra
  rows.append(dict(case=case,n16_extra_total=extra,drive_delta_g_each=chg[0]/8,allow_frame_etc=body,allow_after_OCD=body+oc-gr['OC_OD'][0],allow_no_credit=body-gr['OC_OD'][0]))
put('budget',rows)
print(rows[0],rows[4],rows[8])
for name,v in [('drive_delta',delta),('motor8',delta+gr['drive_proxy']),('heads',heads),('arms',arms),('OC_OD',gr['OC_OD'])]:
 print(name,v[0],v[1:]/v[0])
# substitution of previously unallocated body mass for the known subset in case A, target total fixed
for n,t in [('A',delta+heads+arms),('Aplus',delta+heads+arms+gr['OC_OD'])]:
 print(n,t,(t[1:]-np.array([0,0,75])*t[0])/15000)

