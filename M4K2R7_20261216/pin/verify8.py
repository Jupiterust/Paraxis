from pathlib import Path
import csv,math
r=Path('E:/Paraxis/M4K2R6_20261216/dp')
def rows(p):return list(csv.DictReader(open(p,encoding='utf-8-sig')))
a=rows('offsets.csv')
assert len(a)==36
for x in a:
 assert float(x['maxErr'])<1.e-6
 if x['name']=='offset':
  y=next(y for y in rows(r/'summary.csv')if y['label']=='offset' and y['sign']==x['sign'] and y['group']==x['group'])
  assert abs(float(y['wall'])-float(x['wall']))<.005 and abs(float(y['pinNm'])-float(x['pinNm']))<.00005
for t in rows('detail.csv'):
 f=lambda j:float(t[j]);u=lambda j:f('out_'+j)
 X=Y=0
 for i,s in [('1',-1),('2',1)]:
  x=u('pull')+s*7*u('phi')+f('ax')+s*f('sk')/2
  y=(-(u('Y1')+u('Y2'))/2.e4)+s*7*u('q')+f('dy')
  y-=max(-f('L'),min(f('L'),y))
  mul=f('kw')*max(0,1-.0225/max(1.e-9,math.hypot(x,y)))
  assert abs(u('X'+i)-x*mul)<1.e-6 and abs(u('Y'+i)-y*mul)<1.e-6
  X+=x*mul;Y+=s*y*mul
 assert abs(X+u('sh1')+u('sh2')-f('sign')*abs(f('src_N')))<1e-6
 assert abs(7*Y+f('src_side')*u('dog')*(math.sqrt(65)+math.sqrt(14.25))/2-f('src_T'))<1e-6
print(len(a),len(rows('detail.csv')),max(float(x['maxErr'])for x in a))

