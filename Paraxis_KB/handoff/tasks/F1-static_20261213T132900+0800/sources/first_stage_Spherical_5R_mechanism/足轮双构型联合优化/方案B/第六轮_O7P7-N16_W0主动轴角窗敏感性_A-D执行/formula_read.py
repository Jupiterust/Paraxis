from meter import *
j=read('A_冻结直接原件.json');d=j['direct'];idx=read('A_允许依赖预期索引.json')
def ps(name):
 if name.startswith('T'):
  return Path(d[name])
 return next(Path(v['path']) for v in idx.values() if Path(v['path']).name==name)
with op('read','D独立圆交、衍生态及曲柄闭式源'):
 for f,names in [('T14',('def constants','def intersect_from_origin')),('paraxis_round4_support.py',('def static_state',)),
                 ('T19',('def inverse','def points')),('T03',('def all_wheels',))]:
    p=ps(f);t=p.read_text('utf8').splitlines()
    e=idx[str(p.resolve()).casefold()];assert hx(p)==e['sha256']
    log('source',path=str(p),size=p.stat().st_size,sha256=hx(p),use='D几何解析原方程')
    for i,r in enumerate(t):
      if r.startswith(names):print(p.name,i+1,'\n'.join(t[i:i+(43 if f!='T19' else 72)]))
