"""Offline source/plan verifier. Does not import subject modules or open run directories."""
import ast,hashlib,json,csv,inspect,sys
from collections import Counter
from pathlib import Path
d=Path(__file__).resolve().parent
def read(name):return (d/name).read_text(encoding='utf-8-sig')
def obj(name):return json.loads(read(name))
def H(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def enc(x):return json.dumps(x,separators=(',',':'),ensure_ascii=True,sort_keys=True).encode()
def ok(cond,label):
 if not cond:raise ValueError(label)
prog=obj('04_program.json')
root=d/'03_program'
ok(set(prog)=={p.relative_to(root).as_posix() for p in root.rglob('*') if p.is_file()},'source inventory')
for n,h in prog.items():ok(H(root/n)==h,n)
with (d/'20_规范附件指纹.csv').open(encoding='utf-8-sig') as f:rows=list(csv.DictReader(f))
ok(len(set(x['path'] for x in rows))==len(rows)==34,'norm')
for r in rows:
 p=d/r['path']
 ok(p.resolve().is_relative_to(d) and H(p)==r['sha256'] and p.stat().st_size==int(r['bytes']),p.name)
task='19_首批正式执行任务书_V1.2.md'
for name in ['04_program.json','20_规范附件指纹.csv','08_launch.ps1']:
 ok(H(d/name).upper() in read(task),name)
text={p[:-3]:read('03_program/'+p) for p in prog}
tr={p:ast.parse(t) for p,t in text.items()}
def node(m,n):
 return next(a for a in ast.walk(tr[m]) if isinstance(a,ast.FunctionDef) and a.name==n)
def assigned(m,n):
 return next(a.value for a in ast.walk(tr[m]) if isinstance(a,ast.Assign) and ast.unparse(a.targets[0])==n)
ok(ast.dump(assigned('authority','POLICY'))==ast.dump(assigned('evidence','policy')),'policy parity')
for name in ['authority','evidence']:
 ok(task in text[name] and 'v322' in text[name] and "edition='1.2'" in text[name] and "'3.2.2'" in text[name],'joined version')
ok('prior attempt' in text['runner'] and 'not root.exists() and not backup.exists()' in text['runner'],'old slot protection')
env=obj('08_environment.json')
ok(env['primary'].endswith('Supervisor_E01_v322') and env['backup'].endswith('Paraxis_E01_v322'),'proposed output roots')
ok(all(k in read('08_执行环境与命令.md') and k in read('15_验收判据与独立复核.md') for k in [env['primary'],env['backup']]),'scope')
ok('v3.2.2_任务书送审' in env['code'] and env['code'].endswith('03_program'),'source')
ok(all(s in text['runner'] for s in ['prefix_only=True',"a.both('P01.release')==gate"]),'prior proof')
ok('observe_census' in text['winwatch'] and 'check_censuses(outside,slot,s[' in text['evidence'],'census linkage')
# Classify names at the one dictionary-unpacking call. No run identity created.
reserved={'event','self','ns','seq','previous','deadline','code'}
identity=set('run key slot mode version program pid tid'.split())
bind=identity|set('i kind tag side turn parent_index parent_type op_id parent input_sha'.split())
ok(not bind&reserved,'journal binding')
commit=[x for x in ast.walk(node('protocol','transition')) if isinstance(x,ast.Call) and ast.unparse(x.func)=='self.commit']
ok(len(commit)==7,'transitions')
for c in commit:
 kw={k.arg for k in c.keywords}
 ok(not kw&(bind|reserved) and None not in kw,'collision')
shape=ast.literal_eval(assigned('protocol','FIELDS'))
out={}
for n,child in [('09',False),('10',True)]:
 plan=obj(n+'_events.json');wire=plan['wire'];rows=plan['rows']
 expected=['loaded']+(['child'] if child else [])
 left=[];prefix=['reserve','start','entered'];suffix=['return','ack','received']
 def emit(i,ops):expected.extend([[op,i] for op in ops])
 for i in range(0,24,3):
  emit(i,prefix)
  for u in (i+1,i+2):emit(u,prefix+suffix)
  emit(i,suffix)
 for i in range(24,31):
  if i in [29,30]:expected.append(['raw','original' if i==29 else 'derivatives'])
  emit(i,prefix+suffix)
 expected.extend([['raw','bounds'],['raw','verdict'],'end'])
 ok(wire==expected,'nested plan '+n)
 ok([r['i'] for r in rows]==list(range(31)) and all(r['parent']==(i-i%3 if i<24 and i%3 else -1) for i,r in enumerate(rows)),'parent')
 # Worst JSON size for the first response, no credential or live data.
 argv=ast.literal_eval(ast.List(elts=assigned('worker','CHILD').elts[1:],ctx=ast.Load()))
 slot=plan['slot']; key='EMPTY/E01/'+slot
 files={k:v for k,v in prog.items() if k in ('protocol.py','ports.py','payload.py') or k.startswith('empty/')}
 model=dict(capture=env['primary']+'\\'+slot+'\\profile.jsonl',argv=[env['exe']]+argv,python=env['python_sha'],runtime=env['version'],
  binding=dict(run='x'*64,program=prog['supervisor.py'],key=key,pid=4294967295,tid=4294967295,mode='EMPTY',slot=slot,version='3.2.2'),
  key=key,due=2**63-1,read=files,mode='EMPTY',child='normal' if child else 'none')
 size=len(enc(model))+1
 ok(size<=4096,'config size')
 ok(all((x if type(x)==str else x[0]) in shape for x in wire),'wire')
 out[slot]=dict(requests=len(wire),theoretical_journal_rows=14+3*len(wire)+31*7+6+2*int(child),
               max_config_bytes_for_declared_field_widths=size,actual_execution=None)
# Negative check against accidental reuse of integrated configuration.
prior=obj('依据/旧身份.json')
ok(prior['04']!=H(d/'04_program.json') and prior['19']!=H(d/task) and prior['20']!=H(d/'20_规范附件指纹.csv'),'new identity')
print(json.dumps(dict(mode='offline',source_files=len(prog),norm_files=34,unit_plans=out,bind_keys=sorted(bind),expansions=len(commit),new_jobs=0),indent=2))
