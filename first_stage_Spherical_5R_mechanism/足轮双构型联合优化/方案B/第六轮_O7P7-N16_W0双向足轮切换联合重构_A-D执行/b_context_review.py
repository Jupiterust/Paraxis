from meter import *
from legacy import indexed,probe
root=BASE.parent
def get(n):
    got=[Path(v['path']) for k,v in indexed.items() if Path(v['path']).name==n]
    assert len(got)==1,(n,got)
    p=got[0];probe(p);return p.read_text('utf-8-sig').splitlines()
def lines(n,keys):
    s=get(n); print(n)
    for k,r in keys:
        i=next(i for i,v in enumerate(s) if v.startswith(k))
        print('\n'.join(f'{j+1}: {s[j]}' for j in range(i,min(i+r,len(s)))))
with reserve('read','F1 初始化隐藏历史扭簧求根诊断，不启物理'):
 lines('unload_model.py',[('def setup',22),('def state',24)])
 lines('center_core.py',[('def case_setup',33)])
 lines('n16_model.py',[('def configuration',43),('def foot_chart',15)])
 lines('paraxis_stage_e_ankle.py',[('def references',28)])
 lines('r62_detailed.py',[('def setup',12)])
 for fname in ('A0_签批附录34项指纹.json','A_状态与指纹.json'):
   try:
    s=json.loads('\n'.join(get(fname)))
    if 'appendix' in s:
        data=[(x['id'],Path(x['path']).name) for x in s['appendix']]
    else:data=s.get('frozen_geometry')
    print(fname,data)
   except Exception as e:print(type(e).__name__,str(e)[:450])
