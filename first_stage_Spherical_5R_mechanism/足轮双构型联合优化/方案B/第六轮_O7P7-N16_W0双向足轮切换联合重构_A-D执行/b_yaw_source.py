from meter import *
from legacy import indexed,probe
with reserve('read','解析锁Yaw原几何式与正向'):
 for v in indexed.values():
    p=Path(v['path'])
    if p.name not in ('r62_model.py','optimize_footwheel_b2.py','hp_load.py','r62_detailed.py','paraxis_stage_d_common.py'):continue
    probe(p);s=p.read_text('utf-8-sig').splitlines()
    print(p.name)
    for i,l in enumerate(s):
        if l.startswith(('def geometry(','def stance_geometry','def best_yaw_twists','def build(','def state(')) and p.name in ('optimize_footwheel_b2.py','r62_model.py'):
            print('\n'.join(s[i:i+55]))
        if l.startswith(('import ','from ')) and (p.name=='r62_model.py' or 'geo' in l):print(l)
