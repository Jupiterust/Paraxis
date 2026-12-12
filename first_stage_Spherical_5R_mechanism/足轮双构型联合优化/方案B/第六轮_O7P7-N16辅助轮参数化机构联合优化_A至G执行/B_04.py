from engine import *
db=snapshot('B');out={}
for typ in ('W1','W2','W3'):
 out[typ]=[pair('B',typ,i,gen(typ,i),db) for i in [0,1,2]]
 print(typ,[(r['id'],r['h'],[x['gap_mm'] for x in r['rows']],[x['problems'] for x in r['rows']]) for r in out[typ]])
save('B',P/'B_三轮型模板支点和力对偶.json',out)
