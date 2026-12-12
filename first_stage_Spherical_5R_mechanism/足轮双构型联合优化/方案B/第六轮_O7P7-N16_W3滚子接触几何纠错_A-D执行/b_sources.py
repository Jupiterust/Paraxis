from meter import *
r=read(O/'A_授权及冻结源原件.json')['index'];p=Path(r['physical.py']['path']).parent
s=Path(r['engine.py']['path']).parent
physical=[p/'certificates.py',p/'run_b.py',p/'lp_worker.py',p/'run_c.py',s/'statics.py']
with op('read','B真实使用的传递依赖与原任务行定义'):
  expected={}
  # Compare with existing archived references when this file was a previous input.
  for root in (p,s):
    for doc in sorted(root.glob('*finger*.json'))+sorted(root.glob('*指纹*.json')):
        if doc.stat().st_size<250000:
            obj=doc.read_text('utf-8-sig')
            expected[str(doc)]=[digest(doc),obj]
            emit0('source_read',path=str(doc),digest=digest(doc),bytes=doc.stat().st_size,source='查找传递冻结指纹')
  out={}
  for doc in physical:
    h=digest(doc); body=doc.read_text('utf-8-sig')
    hits=[k for k,v in expected.items() if h in v[1] or h.lower() in v[1]]
    out[doc.name]=dict(path=str(doc),sha256=h,size=doc.stat().st_size,expected_matches=hits,
      expected_status='上游文档匹配' if hits else '执行现场指纹，送签未给单独预期指纹')
    (O/('ref_'+doc.name+'.txt')).write_text(body,encoding='utf8')
    emit0('source_read',path=str(doc),digest=h,bytes=doc.stat().st_size,source='传递依赖公式回读；不导入执行')
  write('B_传递源指纹.json',out)
  for n in ('certificates.py','lp_worker.py','statics.py'):
     print(n)
     for i,l in enumerate((O/('ref_'+n+'.txt')).read_text('utf8').splitlines(),1):
         if l.startswith('def ') or n=='lp_worker.py':print(i,l)