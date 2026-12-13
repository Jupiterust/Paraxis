"""A1 offline review of v3.2.2. Run with Python 3.12 -I -B -X utf8 from project root.
Read-only. No target modules imported. Absolute external copy checks are separate."""
from pathlib import Path
import ast,collections,csv,hashlib,json,zipfile
if not __debug__:raise RuntimeError("Assertions required")
def rd(p):return p.read_text('utf-8-sig')
def j(p):return json.loads(rd(p))
def rows(p):return list(csv.DictReader(rd(p).splitlines()))
def dig(b):return hashlib.sha256(b).hexdigest().upper()
def sha(p):return dig(p.read_bytes())
root=Path.cwd()
idx={x['id']:root/x['relative_path'] for x in map(json.loads,rd(root/'Paraxis_KB/index/evidence.jsonl').splitlines())}
old=idx['evidence:infra321-task'].parent
u=next(old.parent.glob('*E0E1_v3.2.2_任务书送审'))
import inspect,sys
def pick(i,s=''):return next(u.glob(f'{i:02}_*'+s))
src=pick(3)
def uniq(pairs):
 d=dict(pairs)
 assert len(d)==len(pairs)
 return d
def j(p):return json.loads(rd(p),object_pairs_hook=uniq)
import difflib,itertools,io
zp=u.parent/'Paraxis_E01_v322_V12_review_20261213.zip'
rc=zp.with_suffix('.json')
r=j(rc)
assert sha(rc)=='C810F74278E907FBCDCF6E7EFB9833ED20040AC39FB1A7F8187C6CE394E7814F'
assert sha(zp)=='E98BC9FA4A28D8CE8333B42577C9DA8ED26EF3420D94A5CB3E51538C54D22C4B'
assert sha(pick(19))=='59E27C3620C641AEAC0F373EDB08E3A36794543BC84DAF74ED588DF2A24CD0C8'
assert Path(r['zip']['path'])==zp and r['zip']['members']==62
files={p.relative_to(u).as_posix():p for p in u.rglob('*') if p.is_file() and 'JP_AUTH' not in p.relative_to(u).parts}
def fact(p,h,n):assert sha(p)==h.upper() and p.stat().st_size==int(n),p
for x,p in [(r['manifest'],pick(21)),(r['zip'],zp)]+[(r['files'][a],b) for a,b in zip(['19','20','04','08'],[pick(19),pick(20),u/'04_program.json',u/'08_launch.ps1'])]:
 fact(p,x['SHA256'],x['bytes'])
assert all(r['files'][key]['SHA256'] in rd(pick(19)) for key in ('04','08','20'))
with zipfile.ZipFile(zp) as Z:
 assert Z.testzip() is None and len(Z.namelist())==len(set(n.casefold() for n in Z.namelist()))==62
 assert set(Z.namelist())==set(files) and all(Z.read(n)==p.read_bytes() for n,p in files.items())
for f,n in [(u/'21_全包清单.csv',61),(pick(20),34)]:
 m=rows(f);paths={x['path'] for x in m}
 assert len(m)==len(paths)==n
 if n==61:assert paths==set(files)-{f.name}
 else:assert paths=={p for p in files if p.startswith('03_') or p=='04_program.json' or '06_'<=p<'19_'}
 for x in m:fact(files[x['path']],x['sha256'],x['bytes'])
changed=[];patch=[]
mapping=rows(pick(4,'.csv'))
assert len(mapping)==36 and {x['文件'] for x in mapping}==paths|{pick(19).name,pick(20).name}
for x in mapping:
 n=x['文件'];a=old/n.replace('V1.2','V1.1');b=u/n
 assert sha(a)==x['v321 SHA256'] and sha(b)==x['v322 SHA256']
 assert (sha(a)!=sha(b))==(x['状态']=='变更')
 if sha(a)!=sha(b):
  changed.append(n)
  patch.extend(difflib.unified_diff(rd(a).splitlines(True),rd(b).splitlines(True),'v321/'+a.relative_to(old).as_posix(),'v322/'+n))
assert ''.join(patch)==rd(u/'04_原批至修订版.diff')
assert len(changed)==15
prior=j(u/'依据/旧身份.json')
for key,name in [('19','task'),('20','norm'),('04','programs'),('08','launcher')]:
 assert prior[key]==sha(idx['evidence:infra321-'+name]).lower()
 assert (prior[key].upper()==r['files'][key]['SHA256'])==(key=='08')
prev=u/'依据/旧批失败原件.zip'
assert sha(prev)==sha(idx['evidence:infra321stop-zip'])==r['prior_zip_sha256']
assert sha(u/'依据/旧批失败包回执.json')==sha(idx['evidence:infra321stop-receipt'])
with zipfile.ZipFile(prev) as h:
 assert h.testzip() is None and len(h.namelist())==40
 with zipfile.ZipFile(io.BytesIO(h.read(next(n for n in h.namelist() if n.startswith('frozen/') and n.endswith('.zip'))))) as q:
  assert q.testzip() is None and len(q.namelist())==73 and all(q.read(n)==(old/n).read_bytes() for n in q.namelist())
fix=u/'依据/首轮离线补丁.zip'
assert sha(fix)==sha(idx['evidence:infra322pending-zip'])
with zipfile.ZipFile(fix) as f:
 assert f.testzip() is None
 assert sorted(n for n in files if n.startswith('03_program/') and f.read(n)!=files[n].read_bytes())==['03_program/authority.py','03_program/evidence.py']
env=j(u/'08_environment.json')
assert str(src)==env['code'] and str(u) in rd(pick(8,'.md'))
assert all(env[n] in rd(pick(8,'.md')) and env[n]!=j(old/'08_environment.json')[n] for n in ('primary','backup'))
assert len({Path(env[n]) for n in ('primary','backup')})==2
results=dict(scope='offline only, no subject execution',identities={p.name:sha(p) for p in (pick(19),pick(20),u/'04_program.json',u/'08_launch.ps1',zp,rc)},zip_files=len(files),norm=len(paths),versions=len(mapping))
if '--local' in sys.argv:
 dep=j(u/'08_dependencies.json');shell=j(u/'08_shell.json')
 assert len(dep)==425 and all(sha(Path(p))==h.upper() for p,h in dep.items())
 assert sha(Path(shell['host']))==shell['exe_sha'] and sha(Path(env['exe']))==env['python_sha'].upper()
 results.update(dependency_bytes_matched=len(dep),shell_hash_match=True,existing_at_review=[str(q) for q in (u/'JP_AUTH',Path(env['primary']),Path(env['backup'])) if q.exists()])
prog=j(u/'04_program.json');stat=j(u/'05_static.json')
assert prog=={p.relative_to(src).as_posix():sha(p).lower() for p in src.rglob('*') if p.is_file()}
assert {n[:-3]:h for n,h in prog.items()}==stat['files']
trees={n[:-3]:ast.parse((src/n).read_bytes()) for n in prog}
calls=collections.defaultdict(list);defs={}
for mod,t in trees.items():
 for obj in t.body:
  if isinstance(obj,ast.FunctionDef):defs[mod+'.'+obj.name]=(obj,0)
  if isinstance(obj,ast.ClassDef):
   for fun in obj.body:
    if isinstance(fun,ast.FunctionDef):defs[mod+'.'+obj.name+'.'+fun.name]=(fun,1)
 for x in ast.walk(t):
  if isinstance(x,ast.Call):calls[mod,x.lineno,ast.unparse(x.func)].append(x)
mapped=0;partial=[]
for mod,l,caller,target,ln,status,*rest in stat['calls']:
 f,skip=defs[target];assert f.lineno==ln
 c=calls[mod,l,caller].pop()
 if any(k.arg is None for k in c.keywords) or any(isinstance(v,ast.Starred) for v in c.args):
  partial.append([mod,l]);continue
 params=[];a=f.args;assert not a.posonlyargs
 P=inspect.Parameter
 for i,v in enumerate(a.args):
  if i>=skip:params.append(P(v.arg,P.POSITIONAL_OR_KEYWORD,default=None if i>=len(a.args)-len(a.defaults) else P.empty))
 if a.vararg:params.append(P(a.vararg.arg,P.VAR_POSITIONAL))
 for v,d in zip(a.kwonlyargs,a.kw_defaults):
  if v.arg!='_v3_permit':params.append(P(v.arg,P.KEYWORD_ONLY,default=None if d else P.empty))
 if a.kwarg:params.append(P(a.kwarg.arg,P.VAR_KEYWORD))
 kw={k.arg:k.value for k in c.keywords}
 if target.startswith('empty/'):kw.pop('_slot')
 inspect.Signature(params).bind(*c.args,**kw);mapped+=1
assert partial==[['protocol',119]] and mapped==845
ncall=sum(isinstance(x,ast.Call) for t in trees.values() for x in ast.walk(t))
assert ncall==2099 and len(stat['checks'])==168 and all(x is True for _,x in stat['checks'])
dyn=rows(u/'05_动态引用处置.csv')
assert [[x['模块'],int(x['行']),x['调用'],x['推定']] for x in dyn]==stat['needs_review']
assert len(dyn)==43 and all(calls[m,l,f] for m,l,f,_ in stat['needs_review'])
results.update(python_sources=len(trees),AST_calls=ncall,mapped_signature_rebind=mapped,partial=partial,dynamic_rows=len(dyn),reported_checks_only=len(stat['checks']))

def make(dual):
 ops=[];wire=['loaded']+(['child'] if dual else [])
 def op(name,tag,parent=-1):
  n=len(ops);ops.append(dict(i=n,kind=name,tag=str(tag),parent=parent))
  wire.extend([[s,n] for s in ['reserve','start','entered']])
  if name=='lower_closed':
   op('planar_inverse',tag,n);op('proxy_from_points',tag,n)
  wire.extend([[s,n] for s in ['return','ack','received']])
 for i in range(8):op('lower_closed',i)
 op('analytic_state','LR')
 for name in ('n16_inverse','n16_proxy'):
  for tag in 'LR':op(name,tag)
 wire.append(['raw','original'])
 for name,key in [('assemble','derivatives'),('bound','bounds')]:
  op(name,'LR');wire.append(['raw',key])
 wire.extend([['raw','verdict'],'end'])
 return dict(slot='P02' if dual else 'P01',rows=ops,wire=wire,terminal=1,alias_index=0 if dual else None)
for dual in [0,1]:
 plan=make(dual)
 assert plan==j(pick(9+dual,'.json'))
 results[plan['slot']]=dict(ordered_requests=len(plan['wire']),classes=dict(collections.Counter(x['kind'] for x in plan['rows'])),expected_entries=len(plan['rows']),actual=None)
def var(m,n):return next(x.value for x in ast.walk(trees[m]) if isinstance(x,ast.Assign) and ast.unparse(x.targets[0])==n)
assert ast.dump(var('worker','CHILD'))==ast.dump(var('supervisor','argv'))==ast.dump(defs['authority.child_command'][0].body[0].value)
assert ast.unparse(defs['empty/proof.bound'][0].args)=='z, w, report, *, _v3_permit'
for m in ['protocol','evidence']:
 assert 'dict(z={}, w={}, report={})' in ast.unparse(trees[m])
policy={x.arg:ast.literal_eval(x.value) for x in var('authority','POLICY').keywords}
assert policy['units']=={'P01':[1,1,0,31,192,36],'P02':[1,1,1,31,193,40]} and policy['seconds']==[2450,240,120,120,44] and policy['lead']==7
mat=rows(pick(17,'.csv'));full=[x for x in mat if x['方案']!='仅条件']
assert len(set(x['新编号'] for x in mat))==len(mat)==86 and len(full)==78
assert [x['新编号'] for x in mat if x['本批范围']!='关闭']==['P01','P02']
assert sum(int(x['受测树上限']) for x in full)==65 and sum(int(x['估计秒']) for x in full)==599
stages=[sum(int(x['上限秒']) for x in full if x['阶段']=='E'+str(i)) for i in range(8)]
totals=[x+y for x,y in zip(stages,[120,44,60,82,70,50,72,120])]
assert totals==[120,120,570,500,570,270,180,120] and sum(totals)==2450
from decimal import Decimal
pp=r['P'];ns=pp['end_ns']-pp['start_ns']
assert ns==346033391900==Decimal(str(pp['elapsed_s']))*10**9
assert r['M']==[12530,24000] and r['E']==dict(new_batches=0,new_roots=0,old_P01=1,old_P02=0)
results.update(full_units=len(full),planned_trees=65,conditional_units=len(mat)-len(full),unit_seconds=stages,stage_seconds=totals,planning_sum_s=sum(totals),provisional_after_two_caps_s=sum(totals)-480,offline_ns=ns,offline_observed_subtotal_ns=3395528056100+ns,reported_engineering=r['E'],reported_math=r['M'])
# Independent design checks only. Reconstruct expected journal, never feed it to subject code.
def getval(node,s):
 return next(t.value for t in ast.walk(node) if isinstance(t,ast.Assign) and ast.unparse(t.targets[0])==s)
batch=defs['evidence.batch'][0];unit=defs['evidence.unit'][0]
assert ast.dump(getval(batch,'policy'))==ast.dump(var('authority','POLICY'))
assert policy['edition']=='1.2' and policy['project']=='Paraxis-Supervisor-E01-v322'
assert ast.dump(defs['authority.strict'][0])==ast.dump(defs['evidence.strict'][0])
parser=ast.unparse(defs['authority.strict'][0])
assert all(x in parser for x in ('if key in obj:', 'object_pairs_hook=distinct','parse_constant=reject','parse_float=reject'))
assert ast.unparse(getval(defs['authority.grant'][0],'g'))=='strict(raw)'
def at(mod,func):
 return sorted((c.lineno,ast.unparse(c)) for c in ast.walk(trees[mod]) if isinstance(c,ast.Call) and ast.unparse(c.func)==func)
def order(mod,items):
 lines=rd(src/(mod+'.py')).splitlines()
 cursor=-1;proof=[]
 for s in items:
  cursor=next(i for i,x in enumerate(lines) if i>cursor and s in x);proof.append(cursor+1)
 return proof
results['anchor_checks']=order('runner',["a.pair('E0.json'","a.both('E0.json')","e1=clock()","a.pair('E0.confirm'",'prefix_only=True',"a.pair('P01.release',gate)","a.both('P01.release')==gate","anchor=clock()","a.approve(spec)","a.pair(slot+'.root'","a.pair(slot+'.close'", "a.both(slot+'.close')","finished=clock()","a.pair(slot+'.clock'"])
pairs=[ast.unparse(c.args[0]) for c in ast.walk(batch) if isinstance(c,ast.Call) and ast.unparse(c.func)=='pair']
prefix=sorted(ast.literal_eval(x.replace("slot + ","")) if not x.startswith("slot + ") else "P01"+ast.literal_eval(x[7:]) for x in pairs if x!="'P01.release'")
assert prefix==sorted('authority.json E0.json E0.seal E0.confirm P01.root P01.close P01.clock P01.boss P01.redeemed P01.outer P01.audit'.split())
results['prefix_dual']=prefix
assert 'end_ns < D' in ast.unparse(trees['evidence'])
ps=rd(u/'08_launch.ps1')
assert ps.index('$fd2.Dispose()')<ps.index('$sealHash =')<ps.index('$observed = Confirm-E01Time $limit')
assert 'if ($now -ge $LimitNs)' in ps and '$r.deadline-$r.origin' not in ps
assert ast.unparse(getval(batch,'t'))=="a['origin']"
assert [x[0] for x in at('runner','announce')]==[96,108,133,171]
assert ast.unparse(getval(unit,'order')).split("'")[1].split()=='unit armed created_suspended assigned tree_check resumed hello root_reserved root_started prepared write_return'.split()
state={'reserve':['RESERVED'],'start':['START_DECIDED'],'entered':['ENTERED'],'return':['RETURNED_DURABLE'],'ack':['ACKNOWLEDGED','SEALED'],'received':['DELIVERED']}
control={'loaded':['loaded'],'child':['descendant','tree_check'],'raw':['raw_durable'],'end':['CALLS_SEALED']}
assert state==ast.literal_eval(getval(unit,'seqs')) and control==ast.literal_eval(getval(unit,'control'))
assert [ast.literal_eval(x.args[1]) for x in sorted(ast.walk(trees['protocol']),key=lambda q:getattr(q,'lineno',0)) if isinstance(x,ast.Call) and ast.unparse(x.func)=='self.commit']==sum(state.values(),[])
for d in [0,1]:
 plan=make(d);tally=collections.Counter(x['kind'] for x in plan['rows'])
 assert dict(tally)=={k.arg:ast.literal_eval(k.value) for k in getval(unit,'limits').keywords}
 seq='unit armed created_suspended assigned tree_check resumed hello root_reserved root_started prepared write_return'.split()
 for msg in plan['wire']:
  op=msg[0] if isinstance(msg,list) else msg
  if op=='reserve':
   name=plan['rows'][msg[1]]['kind'];assert tally[name]>0;tally[name]-=1
  seq+=['worker_seen']+(state|control)[op]+['prepared','write_return']
 seq+=['terminal','tree_close','inner_sealed']
 assert not any(tally.values()) and len(seq)==813+d*5
 results[plan['slot']].update(journal_expected=len(seq),profile_expected=33+d,design_only_order_digest=dig('\n'.join(seq).encode()))
results['changed_in_04']=changed
assert ast.unparse(var('winwatch','BOSS_FLAGS'))=='524288 | 4 | 8'
assert len(at('winwatch','createproc'))==1 and 'False, BOSS_FLAGS,' in at('winwatch','createproc')[0][1]
results['outer_order']=order('winwatch',["pi=new_process","observe_census(job,handles,identities,events,'boss'","pid in j.members","metadata(h,job,pid","observe_census(job,handles,identities,events,role)","publish(base/","last=observe_census","return dict(members="])
results['inner_order']=order('jobguard',['creationflags=0x0000000C','ok(assign(self.job,h))',"self.emit('assigned'","demand(resume("])
assert 'census_error' in rd(src/'winwatch.py') and 'census_rejected' in rd(src/'winwatch.py')
assert "closed_after_stop" in rd(src/'winwatch.py')
checks=j(u/'05_offline_check.json')
assert len(set(checks['cases']))==checks['targeted']==31
total=accepted=0
for end,t,a,term,n in itertools.product([0,1],range(5),range(5),[0,1],range(4)):
 for m in itertools.product([11,12,13],repeat=n):
  total+=1
  allowed=not term and t==2 and a==len(m) and (not m if end else collections.Counter(m)==collections.Counter([11,12]))
  accepted+=allowed
assert (total,accepted,total-accepted)==(checks['enumerated'],checks['accepted'],checks['rejected'])==(4000,3,3997)
results.update(domain_only=[total,accepted,total-accepted],reported_targeted_only=31)
print(json.dumps(results,ensure_ascii=False,indent=2))
