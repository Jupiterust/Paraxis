from meter import *
from legacy import indexed,probe
with reserve('read','原腿面旋转轴和解析谐波投影'):
 p=next(Path(v['path']) for v in indexed.values() if Path(v['path']).name=='paraxis_round4_lateral.py')
 probe(p);s=p.read_text('utf-8-sig').splitlines()
 for i,l in enumerate(s):
    if l.startswith(('def geometry','def world_','def rotation','def rotate')):print('\n'.join(s[i:i+85]))
