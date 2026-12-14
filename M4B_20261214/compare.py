"""Generate the four integrated cases. New destination only."""
from math import pi
from pathlib import Path
import sys,csv
w=Path(__file__).resolve().parent/'result'
src=list(csv.DictReader((w/'budget.csv').open(encoding='utf-8-sig')))
def disk(d):return pi*d*d/4
cases=[]
for code,od,eye in [('A10',10,18),('A12',12,18),('B12',12,17),('C12',12,16)]:
 x=next(r for r in src if int(r['od'])==od)
 light=eye<18
 width,thick,reach,flange,wall,lap=(9,4,5,1.5,.8,16) if light else (10,4,4,2,1,18)
 insert=od-1.3
 al=.0027
 values=dict(tube=float(x['tube_g']),bearings=6.0,pins=float(x['pins_g_pair']),collars=float(x['spacers_g_four']),
             rings=2*al*(disk(eye)-disk(12))*4,webs=2*al*width*thick*reach,shoulders=2*al*disk(od)*flange,
             inserts=2*al*lap*(disk(insert)-disk(insert-2*wall)),ears=4*al*2.5*(10*12-disk(4)),allocation=1.8)
 M=sum(values.values())
 if not light:assert abs(M-values['ears']-float(x['total_g']))<1e-10
 cases.append(dict(case=code,OD_mm=od,eye_OD_mm=eye,**{k+'_g':v for k,v in values.items()},total_g=M,residual_g=30-M,
               max_line_g_m=(30-M+values['tube'])/(float(x['cut_mm'])/1000),tube_plus5pct_total_g=M+.05*values['tube']))
 print(code,M,30-M)
with Path(sys.argv[1]).open('x',encoding='utf-8-sig',newline='') as f:
 w=csv.DictWriter(f, list(cases[0]));w.writeheader();w.writerows(cases)
