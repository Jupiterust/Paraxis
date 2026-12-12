from meter import *
import numpy as np
s=read('A_签批与直接原件.json')
def rlookup(suffix):
    all=[v for k,v in s['files'].items() if k.endswith('/'+suffix) or k==suffix]
    assert len(all)==1,(suffix,len(all));return all[0]
with reserve('read','既有接触事件逐行读取与旧静力接口审计'):
 f=Path(rlookup('BC_首选两向粗扫_零偏差.json')['path'])
 x=read(f)
 for k,y in x.items():
    print(k,type(y).__name__,list(y)[:8] if isinstance(y,dict) else len(y))
    if isinstance(y,dict):
     for a,b in y.items():
        print(' ',a,type(b).__name__,len(b) if hasattr(b,'__len__') else str(b)[:200])
        if isinstance(b,list) and b: print(str(b[0])[:2300])
    else: print(str(y[0])[:2700])
 ground=Path(rlookup('phase3.py')['path']).parent
 for k in ['phase3.py','phase3_check.py']:
    p=ground/k;t=p.read_text('utf8').splitlines()
    log('source_register',path=str(p),bytes=p.stat().st_size,sha256=digest(p),purpose='接触接口及力学复核原公式')
    if k=='phase3.py':print('\n'.join(t[t.index('def all_wheels(st,des):'):][:90]))
    else:
        for i,l in enumerate(t):
            if l.startswith(('def verify_solution','def wheel_load','def supported','def assemble_load','def mixed','def ')):
                print(i+1,l)
 for k in ['A_四轮物理卡.json','A_063点5跨版本全格力及凸组合.json','A_450端点原键重建.json']:
    z=read(Path(rlookup(k)['path']))
    print(k, list(z[0]) if isinstance(z,list) else list(z))
    if k=='A_四轮物理卡.json':print(str(z[0])[:2800])
    if k=='A_450端点原键重建.json':print(str(z['wheels'][0])[:1400])
