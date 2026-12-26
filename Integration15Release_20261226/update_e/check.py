from pathlib import Path
import csv
if not __debug__:raise RuntimeError()
def tab(n):
 with (Path(__file__).parent/(n+'.csv')).open(encoding='utf-8-sig')as f:t=list(csv.DictReader(f))
 assert all(r['status']=='OPEN'and r['valid']==r['enable']=='0'for r in t)
 return t
p=tab('sys_package');assert len(p)==1 and p[0]['payload']=='445'and p[0]['sha256']=='2ece6b6791d31b041cd6597b34fa71ea1ac46f985d9438892adac7be9541a0f4'
a=tab('sys_axes')
assert len(a)==12==len(set(r['axis']for r in a)) and {r['board'] for r in a if r['physical']!=r['logical']}=={'R1','R2','R3'}
assert all(r['polarity_verified']=='0'for r in a) and {r['board']for r in a if r['pcb']=='retained'}=={'R1','R3'}
d=tab('sys_delta')
assert {r['FX'] for r in d}=={'F103','F106','F109','F112'} and len(d)==4
assert all(r['SYS20_net']==r['board']+'_FXIN'and r['PX19_net']==r['board']+'_AFTER_R'for r in d)
q=tab('q_preview')
assert len(q)==8 and sum(r['P_hash']==r['Q_work_hash']for r in q)==7 and all(x['scope']=='PREVIEW_ONLY'for x in q)
print('SYS20 | 12 axes, 4 FX mismatches, 7 Q draft matches | OPEN')
