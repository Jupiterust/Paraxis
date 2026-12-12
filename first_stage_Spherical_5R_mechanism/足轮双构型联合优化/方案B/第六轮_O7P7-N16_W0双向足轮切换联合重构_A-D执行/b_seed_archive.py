from meter import *
from legacy import indexed,probe
def p(n):
 out=[Path(v['path']) for v in indexed.values() if Path(v['path']).name==n]
 assert len(out)==1,(n,out);probe(out[0]);return out[0]
with reserve('read','F1起点主动闭合归档E0刚体与原件证据'):
 for n in ('实体_路径变换同帧扳手和轮式定姿.json','A_安装模型.json','A0_两层原始回归与新质量固定格力诊断.json','B_冻结种子杆长与分支.csv'):
    a=p(n)
    if n.endswith('csv'):
       from csv import DictReader
       with a.open(encoding='utf-8-sig') as h:
           xs=list(DictReader(h))
       row=next(r for r in xs if r.get('seed')=='N16' and r.get('side')=='L')
       print(n,list(row),{k:row[k] for k in row if 'E0' in k or 'plate' in k})
       continue
    x=read(a)
    print(n,list(x) if isinstance(x,dict) else len(x))
    if isinstance(x,dict):
        for k,v in x.items():
            if isinstance(v,list) and v:
               print(k,len(v),list(v[0]) if isinstance(v[0],dict) else str(v[0])[:200])
            elif isinstance(v,dict):
               print(k,list(v)[:28])
