from meter import *
from legacy import indexed,probe
def p(n):
 q=[Path(v['path']) for v in indexed.values() if Path(v['path']).name==n]
 assert len(q)==1,(n,q);p=q[0];probe(p);return p.read_text('utf-8-sig').splitlines()
def cut(n,k,N):
 s=p(n);i=next(i for i,x in enumerate(s) if x.startswith(k));print('\n'.join(s[i:i+N]))
with reserve('read','辨认几何与旧弹性字段的实际数据依赖'):
 for n,k,c in [('center_core.py','def pose_at',27),('r62_detailed.py','def state',82),
       ('hp_load.py','def temporary_model',48),('phase3_a.py','def replay_wheel',29)]:
    try:print(n);cut(n,k,c)
    except (StopIteration,AssertionError) as e:print(str(e))
 for name in ['center_core.py','unload_model.py','r62_detailed.py','hp_load.py']:
    print(name,p(name)[:30])
