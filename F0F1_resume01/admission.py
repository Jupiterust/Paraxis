import numpy as np, hashlib,io,json,csv,zipfile,sys,os
from pathlib import Path
from ports import save,digest
from static_fields import base_inputs
def H(x):return hashlib.sha256(x).hexdigest().upper()
def table(b):return list(csv.reader(io.StringIO(b.decode('utf-8-sig'))))[1:]
def obj(b):return json.loads(b.decode('utf-8-sig'))
class Archive:
 def named(self,name,role):
  cand={x for x in self.blobs if x.name==name}
  if len(cand)>1:cand={x for x in cand if b'O7P7' in self.blobs[x] and b'geometries' in self.blobs[x]}
  assert len(cand)==1,(name,cand)
  return next(iter(cand)),self.blobs[next(iter(cand))]
 def read(self,x,h,role):
  b=x.read_bytes();assert H(b)==h
  self.more[str(x)]=[len(b),h,role]
  return b
 def archived(self,x,role):
  x=x.resolve()
  if x not in self.blobs:
   w=self.trans.get(x)
   if not w:raise ValueError(("unregistered",str(x)))
   return self.read(x,w['sha256'],role)
  return self.blobs[x]
 def source_json(self,k,role='source'):return obj(self.D[k])
def enter(ctx):
 a=Archive();a.D={};a.blobs={};a.more={}
 root=Path(ctx['root']);src=Path(ctx['src']);a.base=src.parent.parent
 m=(src/'规范附件指纹.csv').read_bytes()
 assert H(m)==ctx['norm']
 for name,n,h,_ in table(m):
  b=(src/name).read_bytes();assert H(b)==h and len(b)==int(n)
 keys=table((src/'节点与执行槽清单.csv').read_bytes())
 assert [row[2] for row in keys]==['R6/O7P7-N16/W0/F0-F1/v1/51/K%02d'%i for i in [0,8,1,2,3,4,5,6,7]]
 index=table((src/'输入依赖及SHA256清单.csv').read_bytes())
 assert len(index)==len({row[0] for row in index})==292
 reads=[];other=[]
 archive=src/'Paraxis_F0-F1_首批阶段0及1_提案补正及任务书v1.0_三方独立审核.zip'
 assert H(archive.read_bytes())=='B968E3234564BA6311FF2BA10377BC1693E71DA732DB4134F3E5B898A03A41AC'
 with zipfile.ZipFile(archive) as z:
  for k,origin,rel,pn,ph,n,h,ln,lh,status,member in index:
   path=root/rel
   live=path.read_bytes()
   if H(live)!=lh:
    assert k.startswith(('live-','KB-')),(k,path,H(live),lh)
    other.append([k,lh,H(live)])
   b=z.read(member) if member.startswith('sources/') else live
   assert H(b)==h and len(b)==int(n) and (not ph or h==ph.upper()) and (not pn or int(pn)==len(b)),k
   reads.append([k,rel,len(live),H(live),h,member])
   if member.startswith('sources/') and path.suffix.lower() not in ('.pkl','.bin'):
    a.blobs[path]=b;a.D[k]=b
 save('input_fingerprints',dict(rows=reads,activity_delta=other))
 j=a.source_json
 d0=j('path-D-F0')
 a.trans={Path(v['path']).resolve():v for v in j("B-正式入口空验与导入放行")["transmitted"].values()}
 a.a=dict(pose=d0['original_body'],kinds={'F0':dict(sole=[[0,-.125,.05],[0,.125,.055]]),'F1':dict(sole=[[0,-.125,.05],[.016,.125,.05]])})
 # Signs use stored chart normals and material triangles; no new circle intersections
 endpoints={}
 for i in (0,1):
  key='F'+str(i);b=j('path-B-'+key);d=j('path-D-'+key)
  vd=j('D%d-D-F%d_独核裁定'%(i,i))
  hx=H(a.D['path-D-'+key])
  assert hx==vd['raw_sha256'].upper(),key
  assert d['physical_key']=='D-'+key and b['key']==key
  assert d['physical_leg_order']==[f['side'] for f in d['geom']['frames']]==['L','R']
  legs=[s+'_M'+str(n) for s in 'LR' for n in range(1,5)]
  ankles=[s+'_N16_'+str(n) for s in 'LR' for n in (1,2)]
  assert d['axis_order']==b['axes']==legs and d['n16_channel_order']==ankles
  assert d['twelve_axis_order']==legs+ankles
  for field,shape in [(d['material_world'],(2,8,3)),(d['foot_plate_R'],(2,3,3)),
       (d['spherical']['theta_deg'],(2,2)),(d['twelve_axis_deg'],(12,)),(d['original_body'],(6,)),
       ([f['xyz'] for f in d['geom']['frames']],(2,6,3)),(d['footprint_world'],(2,3))]:
   assert np.shape(field)==shape and np.isfinite(field).all(),(key,shape)

  assert vd['passed'] and not vd['issues'] and not d['geometry_passed']
  assert np.allclose(d['original_body'],a.a['pose'],atol=1e-13,rtol=0)
  assert np.allclose(d['footprint_world'],a.a['kinds'][key]['sole'],atol=1e-12,rtol=0)
  assert np.max(abs(np.array(d['foot_plate_R'])-np.eye(3)))<1e-10
  assert np.max(abs(np.r_[np.ravel(b['original_angles']),np.ravel(b['N16_deg'])]-d['twelve_axis_deg']))<1e-6
  for r,fr in enumerate(d['geom']['frames']):
   c,g,p,e=np.asarray(fr['xyz'])[:4]-d['geom']['origins'][r];n=fr['chart_normal']
   signs=tuple(int(np.sign(np.dot(n,q))) for q in [np.cross(e,c),np.cross(p,g),np.cross(g-c,p-c)])
   assert all(signs) and (not hasattr(a,'signs') or signs==a.signs)
   a.signs=signs
  endpoints[key]=dict(axes=d['twelve_axis_deg'],theta=d['spherical']['theta_deg'],points=[r['xyz'] for r in d['geom']['frames']],plates=d['material_world'],raw=hx,verdict_keys=list(vd),B=b['key'],raw_flag=d['geometry_passed'],disposition='K: no archived J/H_s full inverse and velocity enclosure')
 save('KK_sources',endpoints)
 pack=base_inputs(a)
 frozenrest=np.array(j('B-REST双侧冻结基准')['rest'])
 assert H(np.asarray(frozenrest,dtype='<f8').tobytes())=='2DC8EE86E2E501429E3F28F2B209756819853491F31C7AC69C6316E6B0043E5E'
 assert np.max(abs(pack['rest']-frozenrest))<1e-14
 assert np.max(abs(frozenrest@frozenrest.transpose(0,2,1)-np.eye(3)))<1e-13
 pack['rest']=frozenrest
 pose0=np.asarray(j('TR117')['proof']['rows'][0]['pose']).reshape(-1)
 assert len(pose0)>=5 and np.max(abs(pose0[:5]))<1e-12 and (len(pose0)==5 or abs(pose0[5]-.8)<1e-12)
 assert j('TR118')['paths']['L']['selected'][0]['frame_id']=='C-L-balanced-2/L/000'
 assert any('12530' in a.D[k].decode('utf-8-sig').replace(',','').replace('，','').replace(' ','') for k in ('dual-final','dual-bcd-joint','live-CURRENT_STATE','KB-CURRENT_STATE'))
 for side,sg in zip('LR',(1,-1)):
  g=pack['seeds'][side]
  assert list(g['branch'])==[1,1] and list(g['axis_sign'])==[sg,-sg]
  assert max(abs(g['L']-.3157064308802319))<1e-12
  assert np.max(abs(np.linalg.norm(g['e'],axis=1)-.024))<1e-12
  assert np.max(abs(g['a']@g['e'].T))<1e-12
 # historical B1 comparison uses the physical reference embodied in B0; both endpoints use identical reference
 refs=[]
 for k in ('F0','F1'):
  b=j('path-B-'+k)
  refs.append({name:b[name] for name in ('body_translation_mm','body_rotvec_rad','foot_signed_XYZ_mm')})
  assert np.max(abs(np.asarray(b['body_translation_mm'])))<=20 and np.max(abs(np.rad2deg(b['body_rotvec_rad'])))<=3
  assert np.max(abs(np.array(b['foot_signed_XYZ_mm'])-(np.array(a.a['kinds'][k]['sole'])-np.array(a.a['kinds']['F0']['sole']))*1000))<1e-7
 save('source_links',dict(extra=a.more,X04_stop=j('X04').get('stop_angles'),S13_pose=j('S13')['x_world_m_rad'],refs=refs,proof='E0 TR117/118 + S14, seed original eyes, directed offset, T15 attachment, F1 S06; archive only',account=[12530,11470]))
 save('context',dict(des=pack['design'],rest=pack['rest'],rest_source=pack['rest_source'],body=a.a['pose'],seeds=pack['seeds'],ends=endpoints,refs=refs))
 save('G0',dict(gate='G0 structural only',K00='K',K08='K',N='N-A',stage0_real=0,signs=a.signs,
   plan='T1 original 3 translations + projected SO(3) 3, row scales CE² CE² CE rad, u=(phi theta)*2,r,p. Eliminate signed upper and two N16 branches. T4 existence then T2 inverse, velocity and forward substitution, T3. Numerical gates deferred to K.',
   blocked=['G2','S','J','LP','roots','new E0','CAD']))
