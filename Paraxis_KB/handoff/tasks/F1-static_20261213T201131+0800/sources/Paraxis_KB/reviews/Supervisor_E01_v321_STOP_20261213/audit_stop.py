"""Offline original-site audit. Run with Python -B from E:/Paraxis. No imports from the subject."""
from pathlib import Path
import ast,json,hashlib,csv,zipfile
from decimal import Decimal
if not __debug__:raise RuntimeError('Assertions must be enabled')
root=Path.cwd()
k=root/'Paraxis_KB'
def rd(p):return p.read_text('utf-8-sig')
def only(pairs):
 d=dict(pairs)
 assert len(pairs)==len(d)
 return d
def reject(x):raise ValueError(x)
def j(p):return json.loads(rd(p),object_pairs_hook=only,parse_constant=reject)
def rows(p):return list(csv.DictReader(rd(p).splitlines()))
def dig(b):return hashlib.sha256(b).hexdigest()
def sha(p):return dig(p.read_bytes())
def enc(o):return json.dumps(o,sort_keys=True,separators=(',',':')).encode()
idx={x['id'].split(':',1)[1]:root/x['relative_path'] for x in map(json.loads,rd(k/'index/evidence.jsonl').splitlines())}
u=idx['infra321-task'].parent
src=u/'03_program'
st=u.parent/'第六轮_监督器独立专项_E0E1_v3.2.1_单次执行交审'
az=u/'JP_AUTH'
base=root/'Supervisor_E01_v32'
bk=Path('C:/Users/TX/Paraxis_E01_v32')
zd=Path('C:/Users/TX/OneDrive/文档/ChatGPT/Paraxis')
z=u.parent/'Paraxis_E01_v321_P01_STOP_20261213.zip'
rc=z.with_suffix('.json')
man=st/'原件与交付清单.csv'
assert sha(z)=='c6ec789bc7f3e3928d70444be77d4959f5b974d448e3bab578dcf10bc17414c9'
assert sha(rc)=='d8ebce3152f007b1f197ab32e133d87a34dea89ba7b2dc9bf5a6b334a838906a'
for p in [z,rc]:assert sha(p)==sha(zd/p.name)
files=j(rc)['files']
assert set(map(Path,files))=={z,man,st/'首批停点报告.md'}
for p,v in files.items():assert [Path(p).stat().st_size,sha(Path(p)).upper()]==v
with zipfile.ZipFile(z) as f:
 assert f.testzip() is None and len(f.namelist())==len(set(f.namelist()))==40
 listed=rows(man)
 assert len(listed)==39 and set(f.namelist())=={x['ZIP相对路径'] for x in listed}|{man.name}
 assert f.read(man.name)==man.read_bytes()
 for x in listed:
  b=f.read(x['ZIP相对路径'])
  assert b==Path(x['原件绝对路径']).read_bytes() and len(b)==int(x['bytes']) and dig(b)==x['SHA256'].lower()
 for prefix,folder in [('auth',az),('primary',base),('backup',bk)]:
  assert {p.relative_to(folder).as_posix() for p in folder.rglob('*') if p.is_file()}=={n.split('/',1)[1] for n in f.namelist() if n.startswith(prefix+'/')}
frozen=idx['infra321-zip']
assert sha(frozen)==sha(next(Path(x['原件绝对路径']) for x in listed if x['ZIP相对路径'].startswith('frozen/') and x['ZIP相对路径'].endswith('.zip')))
assert sha(frozen)=='df47ae53d3783e8045eaf9cae74f41e15e45d3ab214263eb5a322d838c506fac'
with zipfile.ZipFile(frozen) as f:
 assert f.testzip() is None and len(set(f.namelist()))==len(f.namelist())==73
 for n in f.namelist():assert f.read(n)==(u/n).read_bytes()
 for key,num in [('manifest',72),('norm',34)]:
  table=rows(idx['infra321-'+key])
  assert len(table)==len({x['path'] for x in table})==num
  for x in table:
   b=f.read(x['path'])
   assert len(b)==int(x['bytes']) and dig(b)==x['sha256'].lower()
prog=j(u/'04_program.json')
assert len(prog)==13 and all(sha(src/p)==h for p,h in prog.items())
pina=sha(az/'record.json')
pinp=sha(u/'04_program.json')
raw=rd(st/'JP_本条原文.md').replace('\\\n','\n').splitlines()
assert '\n'.join(raw[:6]).encode()==(az/'JP.txt').read_bytes()
assert raw[6:]==['RecordPin='+pina,'ProgramPin='+pinp]
assert raw[2:6]==[n+'='+sha(idx['infra321-'+name]) for n,name in zip(['19','20','04','08'],['task','norm','programs','launcher'])]
assert sha(az/'A1.txt')==sha(idx['infra321-review-text'])
pol=next(x.value for x in ast.parse(rd(src/'authority.py')).body if isinstance(x,ast.Assign) and x.targets[0].id=='POLICY')
policy={x.arg:ast.literal_eval(x.value) for x in pol.keywords}
record=json.loads(rd(az/'record.json'),object_pairs_hook=only,parse_float=reject,parse_constant=reject)
assert enc(record)==enc(dict(JP=sha(az/'JP.txt'),review=sha(az/'A1.txt'),norm=sha(idx['infra321-norm']),task=sha(idx['infra321-task']),decision='JP_AUTHORIZE_E0_E1_ONCE',programs=pinp,policy=policy))
names='authority.json E0.seal E0.json E0.confirm P01.root P01.redeemed'.split()
for name in names:assert (base/name).read_bytes()==(bk/name).read_bytes()
a,se,e0,co,r,re=[j(base/name) for name in names]
assert enc(a['grant'])==enc(record) and a['pin']==e0['pin']==pina
assert a['argv'][-3:]==[pina,pinp,str(a['qpc']['S']//100)]
assert se['status']=='admitted' and se['report']['domain']==e0['domain'] and e0['seal_sha']==sha(base/'E0.seal')
assert co['E0_sha']==sha(base/'E0.json')==r['spec']['chain_tail']
deps=j(u/'08_dependencies.json')
loaded=se['report']['loaded']
assert len(deps)==425 and len(loaded)==76 and len(loaded.items() & deps.items())==69 and loaded.items()<=(deps|{str(src/p):h for p,h in prog.items()}).items()
for p,h in deps.items():assert sha(Path(p))==h,p
rt=se['report']['runtime']
assert sha(Path(rt['exe']))==rt['python_sha'] and rt==j(u/'08_environment.json')
shell=j(u/'08_shell.json')
assert sha(Path(shell['host']))==shell['exe_sha'].lower()
fail,other=[j(p/'failed.json') for p in (base,bk)]
assert [x for x in fail if fail[x]!=other[x]]==['observed'] and fail.keys()==other.keys()
assert fail['stage']=='P01' and fail['dispatch'] is False and fail['trace'].strip().endswith('ValueError: census')
assert all('winwatch.py", line '+n in fail['trace'] for n in ('77','104'))
ev=fail['events']
assert [x[0] for x in ev]==['live','terminate','direct','direct','wait','wait','abort_census','closed_after_stop']
assert ev[1][1]=='abort' and ev[1][3]==1 and [x[1:3] for x in ev[4:6]]==[['boss',0],['worker',0]]
ac=ev[6]
boss,worker=ac[4]['boss'],ac[4]['worker']
assert ac[2]['active']==0 and ac[2]['total']==3 and ac[3]==[] and ac[5]=={}
assert ev[0][2]==[boss['pid']] and ev[0][3]['active']==ev[0][3]['total']==1
assert se['entry']==r['pid']==re['parent']==boss['parent'] and re['pid']==boss['pid']==worker['parent']
assert j(base/'P01/worker.ready')['pid']==worker['pid']
inner=base/'P01/inner'
rawlines=(inner/'journal.jsonl').read_bytes().splitlines(True)
tab=rows(st/'流水核对.csv')
L=[json.loads(b,object_pairs_hook=only) for b in rawlines]
assert len(rawlines)==len(tab)==9 and [x['event'] for x in L]=='unit armed created_suspended assigned tree_check resumed hello root_reserved root_started'.split()
sp=r['spec']
assert dig(enc(sp))==r['spec_sha']==re['sha']==L[0]['input_sha']
assert sp['files']==L[0]['dependencies'] and sp['files'].items()<=prog.items()
assert L[0]['before']==1 and L[0]['after']==0 and L[0]['start']==sp['unit_start']
prev=co['E0_sha']
for i,(x,b,t) in enumerate(zip(L,rawlines,tab),1):
 assert x['seq']==i==int(t['seq']) and x['previous']==prev==t['previous']
 assert x['run']==pina and x['slot']=='P01' and x['mode']=='EMPTY' and x['ns']==int(t['ns'])
 assert x['event']==t['event'] and (i==1 or x['ns']>L[i-2]['ns'])
 prev=dig(b)
 assert prev==t['SHA256含行尾'].lower()
assert L[2]['pid']==L[3]['pid']==L[5]['pid']==L[6]['who']['pid']==worker['pid'] and L[2]['creation']==worker['created']
assert L[4]['ids']==[worker['pid']] and L[4]['account']['total']==L[4]['account']['active']==1
host=j(st/'host.json')
ext=j(st/'外部返回.json')
assert json.loads(ext['output'])==host and host['exit']==1
for key,name in [('consoleError','stderr.txt'),('error','exception.txt')]:
 assert (st/name).read_bytes().decode('utf-8-sig')==host[key]
assert 'EOF outer1' in host['error'] and 'ValueError: census' in host['consoleError']
assert not any(p.stat().st_size for p in [st/'stdout.txt',az/'outer.console',inner/'stderr.txt'])
q=a['qpc']
assert host['frequency']==q['hz']==e0['domain']['frequency']==10**7
N=10**9
t0=q['A']-(q['B']-q['S'])
T=co['E1start']
anchor=sp['unit_start']
assert t0==a['origin']==e0['origin']==fail['start']
assert a['deadline']==dict(stage=t0+120*N,batch=t0+240*N,total=t0+2450*N)
assert se['seal']<e0['prepared']<T<co['deadline']==t0+120*N
assert r['D']==anchor+36*N==L[0]['deadline'] and L[0]['due']==anchor+29*N
ph=json.loads(host['consoleError'].strip().splitlines()[-1])
assert [x['phase'] for x in ph]==['E0','outer0','P01']
assert [x['limit'] for x in ph]==[co['deadline'],T+44*N,r['D']]
assert all(x['at']<=x['arrival']<x['limit'] for x in ph)
obs=[t0,T,anchor,r['at'],re['at'],L[-1]['ns'],worker['observed'],ev[1][2],ev[4][3],ev[5][3],ac[1],ev[7][1],other['observed'],fail['observed'],host['endTicks']*100]
times=rows(st/'时间表.csv')
assert len(times)==len(obs)==15 and sorted(obs)==obs and obs[-1]<L[0]['due']
for row,x in zip(times,obs):
 assert int(row['原始ns'])==x and Decimal(row['距保守原点s'])*N==x-t0
 if x>=anchor:assert Decimal(row['距P01起点s'])*N==x-anchor
def seconds(ns):return format(Decimal(ns)/N,'.7f')
roots={p.name for p in base.glob('*.root')}
assert roots=={'P01.root'} and not any((base/n).exists() for n in ['P01/worker.ok','P01.close','P01.clock','P01.release','P02','batch.seal','tail.json'])
assert host['host_path']==shell['host'] and host['version']==shell['version']
assert se['deadline']==co['deadline']
assert host['startTicks']*100<q['S']<q['A']<q['B']<q['post']<T
assert obs[8]<obs[9]<obs[10]<obs[11]
print(json.dumps(dict(scope='V1.1/EMPTY31 P01 failed, read-only original site, no execution of subject',stop_zip=sha(z),receipt=sha(rc),frozen=sha(frozen),authorization_pin=pina,program_pin=pinp,checked=dict(members=40,frozen=73,norm=34,programs=13,dependencies=425,loaded=76,matching_pairs=6,ledger_rows=len(L),time_rows=len(times)),tail=prev,identities={n:[x['pid'],x['created'],x['parent']] for n,x in ac[4].items()},abort_account=ac[2],live_at_failure=None,failure_window_ns=obs[7]-obs[6],abort_to_close_sample_ns=obs[11]-obs[7],seconds=dict(E0=seconds(T-t0),outer0=seconds(anchor-T),P01_to_abort=seconds(obs[7]-anchor),through_host_observation=seconds(obs[-1]-t0),formal_u1=None,formal_batch=None),P01_root=int('P01.root' in roots),P02_root=int('P02.root' in roots),release=(base/'P01.release').exists()),ensure_ascii=False,indent=2))
