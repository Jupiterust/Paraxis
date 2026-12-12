from meter import *
from legacy import indexed,probe
with reserve('read','原E0 Pitch原点和R97动力矩装配索引'):
 p=next(Path(v['path']) for v in indexed.values() if Path(v['path']).name=='实体_路径变换同帧扳手和轮式定姿.json');probe(p)
 a=read(p)['paths']['L']['selected'][0]
 print(a.keys())
 for k,v in a.items():
    if k not in ('actual','ref'):print(k,str(v)[:360])
 for name in ('n16_model.py','hp_geometry_audit.py'):
    p=next(Path(v['path']) for v in indexed.values() if Path(v['path']).name==name);probe(p)
    b=p.read_text('utf-8-sig').splitlines()
    for i,l in enumerate(b):
       if l.startswith(('def rigid(', 'def foot_geometry(', 'def val(')):
          print('\n'.join(b[i:i+35]))
