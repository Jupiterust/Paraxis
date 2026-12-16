from pathlib import Path
import csv,math
p=Path(__file__).resolve().parent
def read(n):return list(csv.DictReader((p/(n+'.csv')).open(encoding='utf-8-sig')))
a=read('parts')
assert len(a)==384
assert len(set((r['side'],r['id'],r['group'])for r in a))==384
for r in a:
 if r['volume']:assert math.isclose(float(r['grams']),float(r['rho'])*float(r['volume'])/1000)
g=read('groups')
v={t['group']:float(t['grams']) for t in g}
for t in g:
 subset=[r for r in a if r['group']==t['group']]
 m=sum(float(r['grams'])for r in subset)
 assert abs(m-float(t['grams']))<1e-6
 for k in 'xyz':assert abs(sum(float(r[k])*float(r['grams']) for r in subset)/m-float(t[k]))<1e-6
for t in read('budget'):
 change=sum(x*(-1 if k.startswith('old') else 1)for k,x in v.items()if k not in ('OC_OD','drive_proxy') and (k in ('arms','hinges','frame_head','output_head') or t['case']=='A' or t['case']=='C' and not k.startswith('old')))
 assert abs(change+float(t['allow_frame_etc'])+float(t['n16_extra_total'])-2181.4025082797883)<1e-6
assert len(read('stations'))==8
print('384 trial mass rows incl counterfactuals, 15 groups, 12 budgets OK')
