from meter import *
reserve('A','read signed appendix + allocated inputs manifest');task=one('A',BASE/'第六轮_任务书待联合审核','*辅助轮接触约束释放*阶段I*正式执行任务书*'); md=txt('A',task)
items=re.findall(r'^- \[(.*?)\]\(<(.*?)>\)　([\d,]+) 字节，`([A-F0-9]{64})`',md,flags=re.M);assert len(items)==11,len(items);sources={}
for label,rel,n,sha in items:
 p=(task.parent/rel).resolve();b=src('A',p);assert len(b)==int(n.replace(',','')) and hashlib.sha256(b).hexdigest().upper()==sha;sources[label]=str(p)
save('A',P/'sources.json',sources)
for k,p in sources.items():
 if 'json' not in p:continue
 obj=j('A',Path(p))
 def show(z,dep=0):
  if isinstance(z,dict):
   print(' '*dep,list(z)[:80])
   if dep<1:
    for k in z: 
     v=z[k];print(' ',k,str(v)[:220])
  else:print(len(z),str(z[0])[:210] if z else '')
 print(k);show(obj)
authfiles=[P.parent/'JP_计量补正与恢复授权关联.md',one('A',task.parent,'*阶段I_v1.0_三方签批与JP原始执行授权关联.md')]
for p in authfiles: print(p.name,txt('A',p)[:400])
q=Path(sources['Q₁几何与滚动']); w=Path(sources['六输入、秩、配载与物理速度']);reserve('A','find only extra dependencies');print('Q dir', [z.name for z in q.parent.glob('*')][:100]);print('W dir',[z.name for z in w.parent.glob('*')][:100]);print('cad dir', list(Path(sources['W0 v1.0a 发布校验']).parent.glob('*')))
