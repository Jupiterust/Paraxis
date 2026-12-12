from meter import *
from legacy import indexed,probe
def get(n):
 p=next(Path(v['path']) for v in indexed.values() if Path(v['path']).name==n)
 probe(p);return read(p)
with reserve('read','定位E0转轴和杆端冻结量，不重建E0姿态'):
 h=get('实体_路径变换同帧扳手和轮式定姿.json')
 for k in ('L','R'):
    y=h['paths'][k];print(k,type(y).__name__)
    if isinstance(y,list):print([v.get('frame_id') for v in y[:5]],str(y[0])[:2000])
    else:print(y.keys(),str(y)[:2700])
 for f in h['critical_frames']:
    if f['frame_id'] in (0,'000','0'):
       print('critical',f['path_id'], f['frame_id'],f['after'].keys())
       print('actual', {k:list(v) for k,v in f['after'].get('actual',{}).items()})
       print('E0 structure',str(f['after'])[:4400])
 for v in indexed.values():
    p=Path(v['path'])
    if p.name=='A_C_000.json':
        probe(p);x=read(p);print('A_C_000 geometry foot',str([{a:b for a,b in y.items() if a not in ('spatial',)} for y in x['geometry']['feet']])[:1600])
