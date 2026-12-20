from pathlib import Path
import hashlib,json,csv
def rows(x):return list(csv.DictReader(open(x,encoding='utf-8-sig')))
k=Path("E:/Paraxis/Paraxis_KB")
before=[hashlib.sha256((k/p).read_bytes()).hexdigest().upper()for p in ['CURRENT_STATE.md','index/events.jsonl','index/evidence.jsonl','index/authorizations.jsonl']]
assert json.loads((k/'index/events.jsonl').read_bytes().strip().splitlines()[-1])['event_id']=='event:m5f64-20261220'
s=Path('../publish_m5f64.py').read_text(encoding='utf-8-sig').replace('m5f64','m5f65').replace('M5F64','M5F65').replace('F64.html','F65.html').replace('m5f63','m5f64')
def line(a,b):
 global s
 assert sum(r.startswith(a)for r in s.splitlines())==1
 s='\n'.join(b if r.startswith(a)else r for r in s.splitlines())+'\n'
line('assert [sha(b)',"assert [sha(b)for b in before.values()]=="+repr(before))
line("assert set('REPORT","assert set('REPORT.md JP.md REPRO.md gate.py F65.html inputs.csv corrected.csv summary.csv highspin.csv'.split())<=set(payload)")
line("assert len(orig)","assert len(orig)=="+str(len(rows('inputs.csv'))))
line("scope=","scope='M5-F65 双减速比真实承载基准统一与右足接载可靠性研究'")
line("keys=","keys='REPORT.md JP.md REPRO.md F65.html gate.py inputs.csv audit65.py check65.py continuity.py whole17.csv whole19.csv distribution.csv corrected.csv highspin.csv physical.csv neighbor.csv summary.csv calls65.csv meter.csv baseline/REPORT.md touch/REPORT.md center/REPORT.md touch/overall.csv SHA256.txt'.split()+[zipname]")
line("msg=","msg="+repr(Path('status.txt').read_text('utf-8-sig').strip()))
el,steps,fail,poses=[sum(int(r[k])for r in rows('meter.csv'))for k in ('elastic','steps','failed','poses')]
s=s.replace("elastic=2861,steps=7144,fail=0,explicit=2861",f'elastic={el},steps={steps},fail={fail},explicit={poses},aborted=26,abort_dx_logged=180,tangent=12,touch_cases=2268')
assert f'elastic={el}' in s and "prior='event:m5f64-" in s
with open('../publish_m5f65.py','x',encoding='utf8')as f:f.write(s)

