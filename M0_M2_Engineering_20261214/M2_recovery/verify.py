from pathlib import Path
import csv, json, hashlib, math
import numpy as np
wd=Path(__file__).resolve().parent
def rows(f):
 with (wd/f).open(encoding='utf-8-sig',newline='') as h:return list(csv.DictReader(h))
def js(f):return json.loads((wd/f).read_text('utf-8-sig'))
def h(p):return hashlib.sha256(p.read_bytes()).hexdigest().upper()
def save(f,items):
 with (wd/f).open('w',encoding='utf-8-sig',newline='') as s:
  w=csv.DictWriter(s,list(items[0]));w.writeheader();w.writerows(items)
def dump(f,obj):(wd/f).write_text(json.dumps(obj,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
def fields(key,m,c,I):
 return dict(config=key,mass_kg=m,**{f'G{x}_mm':v*1000 for x,v in zip('xyz',c)},**{'I'+q+'_kgm2':I[i,j] for q,(i,j) in zip(['xx','yy','zz','xy','xz','yz'],[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)])})
a=wd/'SW_160801'
root=Path('E:/Paraxis')
source=rows('archived/sources.csv')
ins=rows('archived/instances.csv')
cfgs=rows('archived/configurations.csv')
if __name__=='__main__':
 assert __debug__ and len(cfgs)==11
 verified=[]
 for x in source:
  f=root/x['path']
  assert f.stat().st_size==int(x['bytes']) and h(f)==x['sha256'],f
  if f.suffix.upper() in ('.SLDASM','.SLDPRT'):verified.append(f)
 assert len(verified)==90
 out=[]
 for row in cfgs:
  key=row['config'];s=js(a/(key+'.json'));n=Path(s['path']).parent
  assert Path(s['path']) in verified and s['key']==key and Path(s['parent'])==n/row['parent'] and s['readonlyDoc'] and not s['overridden']
  actual={(x['name'],Path(x['file'])) for x in s['children'] if x['supp']==2}
  leaves=[x for x in ins if x['config']==key]
  assert actual=={(x['instance'],n/'Parts'/x['file']) for x in leaves}
  assert len(actual)==len(s['children'])==len(leaves)==113
  m=s['kg'];delta=m-math.fsum(float(x['cad_mass_kg']) for x in leaves)
  assert abs(delta)<1e-6 and abs(m/s['m3']-1000)<1e-6
  A=np.array(s['I_kgm2']).reshape(3,3); I=2*np.diag(A.diagonal())-A
  ev=np.linalg.eigvalsh(I)
  err=max(abs(ev-np.sort(s['principal'])))
  assert np.isfinite(s['com_m']).all() and np.allclose(I,I.T) and ev[0]>0 and ev[2]<ev[0]+ev[1] and err<1e-11
  out.append(dict(**fields(key,m,s['com_m'],I),principal_max_diff=err,leaf_delta_kg=delta,needs_rebuild=s['rebuild'],raw='SW_160801/'+key+'.json'))
 save('SW_mass.csv',out)
 src=[]
 for r in rows(root/'M0_M2_Engineering_20261214/materials_agent/source_manifest.csv'):
  f=root/r['relative_path'];src.append(dict(id=r['id'],path=r['relative_path'],bytes=f.stat().st_size,sha256=h(f)))
 save('materials_sources_verified.csv',src)
 print('verified',len(verified),len(out),max(q['principal_max_diff'] for q in out),out[0]['leaf_delta_kg'])
