import geom as g, numpy as np,csv,json,re
from pathlib import Path
p=Path('D:/桌面/摆线关节电机——开源文件1')
a=p/'关节电机-装配体.STEP';b=Path('D:/下载/joint motor.step')
d=Path(__file__).resolve().parent
def rows(name,li):
 with (d/name).open('w',encoding='utf-8-sig',newline='') as s:
  w=csv.DictWriter(s,list(li[0]));w.writeheader();w.writerows(li)
def step(a):return list(g.walk(g.read(a),g.TopAbs_SOLID))
def info(A):
 return [dict(i=i,volume=g.mass(s),**dict(zip(('x0','y0','z0','x1','y1','z1'),g.box(s)))) for i,s in enumerate(A)]
if __name__=='__main__':
 files=[a,b,*[z for z in p.glob('*.xlsx') if not z.name.startswith('~')],*list((p/'cnc').glob('*.STEP'))]
 (d/'source.json').write_text(json.dumps({str(f):g.file(f) for f in files},ensure_ascii=False,indent=2),encoding='utf8')
 full=step(a);r=info(full)
 rows('full.csv',r);print(len(r),flush=True)
 rows('simple.csv',info(step(b)))
 for t in r:
  if max(t['x1']-t['x0'],t['y1']-t['y0'],t['z1']-t['z0'])>12:print(t,flush=True)

