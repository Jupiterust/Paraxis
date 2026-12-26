"""I15 offline check. Inputs only local CSV. No device or network operations."""
from pathlib import Path
import csv,collections,math
if not __debug__:raise RuntimeError('enable assertions')
d=Path(__file__).resolve().parent
def table(name):
 with (d/(name+'.csv')).open(encoding='utf-8-sig',newline='')as f:rows=list(csv.DictReader(f))
 assert rows and all(r['status']=='OPEN'and r['valid']==r['enable']=='0' and None not in r and None not in r.values()for r in rows),name
 return rows
for file in d.glob('*.csv'):table(file.stem)
if (d/'payload.csv').exists():
 p={(r['archive'],r['file']):r['sha256']for r in table('payload')}
 assert len(p)==3663 and collections.Counter(k[0]for k in p)=={r['archive'][:-4]:int(r['payload'])for r in table('packages')}
 if (d/'sources.csv').exists():
  assert all(p[r['archive'],r['member']]==r['sha256']for r in table('sources')if r['archive']!='I14')
assert len(table('delta'))==8 and sum(int(x['same'])for x in table('delta'))==6
r=table('mapping')
assert len(r)==len(set((a['CX19_ref'],a['pin'])for a in r))==408
assert all(a['CX19_part']==a['PX19_part']for a in r)
assert {(a['CX19_ref'],a['pin'])for a in r if a['CX19_net']!=a['PX19_net']}=={(a['fuse_pin'].split('.')[0],'1') for a in table('fx')}
assert {x['CX19_ref']for x in r if x['NX18_part']!=x['PX19_part']}=={f'R{j}'for j in range(101,109)}
assert all(float(a['model_ohm'])==2*6.04/4 and a['input_net']==a['board']+'_FXIN'and a['output_net']==a['board']+'_AFTER_R' for a in table('fx'))
assert len(table('controller'))==34 and all(a['schematic']==a['PCB']==a['pad']for a in table('controller'))
assert len(table('power_ports'))==40 and all(a['population']=='DNP'and a['physical_proof']=='TBD'for a in table('power_ports'))
assert sum(int(a['rows'])for a in table('replay'))==21056
assert len(table('cut'))==48 and {r['fault']for r in table('cut')if r['A']==r['B']=='0'and r['conducts']=='1'}=={'A_B_OK_HIGH','DRIVER_HIGH','Q139_SHORT','SENSE_COMMON'}
assert all(r['clear']==r['selectivity']=='TBD'for r in table('protection'))
assert sum(int(a['over'])for a in table('cold'))==392 and sum(int(a['rows'])for a in table('cold'))==1792
assert len(table('unmeasured'))==23 and collections.Counter(r['source_level']for r in table('requirements'))=={'OPEN':12,'TBD':6}
assert {int(a['mask'])for a in table('ef')if a['EF_no_fault']=='0'}=={767,2815}
assert all((int(a['mask'])>>8)&1==int(a['EF_no_fault'])for a in table('ef'))
assert len(table('ankle'))==40 and sum(not a['supply_mate']for a in table('ankle'))==24
assert len(table('permit'))==256
for a in table('permit'):
 g=all(a[k]=='1'for k in 'FP FR HW_OK LAT BR_ON'.split())
 assert int(a['GO'])==g and (g and (a['A_SRC']=='0'or a['B_SRC']=='0'))==int(a['contradict'])
assert sum(int(r['contradict'])for r in table('permit'))==6
tests=table('cases');req=table('return')
def key(r):return r['test_id'],r['board'],r['physical_A'],r['physical_B']
assert len(tests)==len(req)==len(set(map(key,tests)))==122 and list(map(key,tests))==list(map(key,req))
assert all(a['verdict']=='MISSING'and not any(list(a.values())[5:-3])for a in req)
assert len(set(a['test_id']for a in tests))==102
assert collections.Counter(a['board'] for a in tests)==dict(F1=17,F2=17,F3=17,R1=27,R2=17,R3=27)
print('I15 electric PASS | 408 mappings, 4 FX changes, 122 open cases, no authorization')

