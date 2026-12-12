from meter import *
from legacy import indexed,probe
with reserve('read','中立闭式圆交系与主动传动参考符号'):
 for n in ('paraxis_stage_b_geometry.py','center_core.py'):
  p=next(Path(v['path']) for v in indexed.values() if Path(v['path']).name==n);probe(p)
  s=p.read_text('utf-8-sig').splitlines();print(n)
  for i,l in enumerate(s):
    if l.startswith(('def geometry','def build','def centered_state')):print('\n'.join(s[i:i+80]))
