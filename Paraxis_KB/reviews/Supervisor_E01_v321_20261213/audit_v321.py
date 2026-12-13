"""A1 offline review of v3.2.1. Run with Python 3.12 -I -B -X utf8 from project root.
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
u=next(idx['evidence:g0-01-ports'].parents[1].glob('第六轮_监督器*v3.2.1*'))
import inspect,sys
def pick(i,s=''):return next(u.glob(f'{i:02}_*'+s))
src=pick(3)
def uniq(pairs):
 d=dict(pairs)
 assert len(d)==len(pairs)
 return d
def j(p):return json.loads(rd(p),object_pairs_hook=uniq)
pre='Paraxis_E0E1_v3.2.1_首批任务书V1.1_'
rc=u.parent/(pre+'包外回执.json');zp=u.parent/(pre+'独立复审.zip')
r=j(rc)
assert sha(rc)=='83AD6ACF7599FD91C4A0DDCEE46564EE9DC9BD39B86BA18C7E1E76A0D22B9656'
assert sha(zp)=='DF47AE53D3783E8045EAF9CAE74F41E15E45D3AB214263EB5A322D838C506FAC'
files={p.relative_to(u).as_posix():p for p in u.rglob('*') if p.is_file()}
def fact(p,h,n):assert sha(p)==h.upper() and p.stat().st_size==int(n),p
for key,p in zip(['task','norm','programs','manifest','zip','workspace_zip'],[pick(19),pick(20),u/'04_program.json',u/'21_全包清单.csv',zp,zp]):
 x=r[key];fact(p,x['SHA256'],x['bytes'])
assert all(r[z]['SHA256'] in rd(pick(19)) for z in ['norm','programs'])
with zipfile.ZipFile(zp) as Z:
 assert Z.testzip() is None and len(Z.namelist())==len(set(n.casefold() for n in Z.namelist()))==73
 assert set(Z.namelist())==set(files) and all(Z.read(n)==p.read_bytes() for n,p in files.items())
for f,n in [(u/'21_全包清单.csv',72),(pick(20),34)]:
 m=rows(f);paths={x['path'] for x in m}
 assert len(m)==len(paths)==n
 if n==72:assert paths==set(files)-{f.name}
 else:assert paths=={p for p in files if p.startswith('03_') or p=='04_program.json' or '06_'<=p<'19_'}
 for x in m:fact(files[x['path']],x['sha256'],x['bytes'])
mapping=rows(u/'21_来源映射.csv')
for x in mapping:fact(files[x['包内']],x['SHA256'],x['字节'])
import difflib
old19=idx['evidence:infra32-task'];old=old19.parent
def delta(a,b,left,right):
 return ''.join(difflib.unified_diff(rd(a).splitlines(True),rd(b).splitlines(True),left,right))
deltas=[];changed=[]
for x in rows(u/'04_版本差异.csv'):
 n=x['路径'];fact(old/n,x['v3.2 SHA256'],x['v3.2字节']);fact(u/n,x['v3.2.1 SHA256'],x['v3.2.1字节'])
 change=sha(old/n)!=sha(u/n)
 assert change==(x['判定']=='已改')
 if change:changed.append(n)
 deltas.append(delta(old/n,u/n,'v32/'+n,'v321/'+n))
assert ''.join(deltas)==rd(u/'04_逐行.diff')
assert delta(old19,pick(19),'V1.0/'+old19.name,'V1.1/'+pick(19).name)==rd(u/'04_任务书逐行.diff')
assert all(sha(old/n)==sha(u/n) for n in ['09_events.json','10_events.json','17_修订矩阵.csv','08_dependencies.json','08_shell.json'])
assert len(mapping)==len({x['包内'] for x in mapping})==24
assert sha(u/'08_launch.ps1')==r['launcher']['SHA256']==j(u/'05_PS_parse.json')['scriptSHA']
assert [sha(p) for p in [pick(19),pick(20),u/'04_program.json']]==['E200418DF91B546256BDF4FB82BFACA9B0E36598C5101B76D0F9EB265347395C','9F07E45C8C180431627CDBA517B3104A4ED667721278EC02D9F0558CFD6CF59A','7010DFD4A48C4DF8A2275E8928B948F5AD1A6CC3974E91C5704DDA1A899041A8']
with zipfile.ZipFile(idx['evidence:infra32-zip']) as prior:
 assert prior.testzip() is None and len(prior.namelist())==68 and all(prior.read(n)==(old/n).read_bytes() for n in prior.namelist())
results=dict(scope='offline only, no subject execution',identities={p.name:sha(p) for p in (pick(19),pick(20),u/'04_program.json',u/'08_launch.ps1',zp,rc)},zip_files=len(files),norm=len(paths),sources=len(mapping))
if '--local' in sys.argv:
 for x in mapping:fact(Path(x['源路径']),x['SHA256'],x['字节'])
 basis=[r[key] for key in ['prior','review_original','launcher']]
 for x in basis:fact(Path(x['path']),x['SHA256'],x['bytes'])
 dep=j(u/'08_dependencies.json');shell=j(u/'08_shell.json')
 assert len(dep)==425 and all(sha(Path(p))==h.upper() for p,h in dep.items())
 assert sha(Path(shell['host']))==shell['exe_sha']
 assert sha(Path(r['workspace_zip']['path']))==sha(zp)
 assert sha(Path(r['workspace_zip']['path']).with_name(rc.name))==sha(rc)
 results.update(local_source_matches=len(mapping),basis=len(basis),dependency_bytes_matched=len(dep),shell_hash_match=True,workspace_copies=2)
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
assert partial==[['protocol',119]] and mapped==827
ncall=sum(isinstance(x,ast.Call) for t in trees.values() for x in ast.walk(t))
assert ncall==2038 and len(stat['checks'])==168 and all(x is True for _,x in stat['checks'])
dyn=rows(u/'05_v321动态引用处置.csv')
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
p=r['P'];ns=p['last_ns']-p['first_ns']
assert ns==560849147200 and ns+748119136900+886899386200+1199660385800==3395528056100
assert r['M']['total']-r['M']['used']==r['M']['remaining']==11470
results.update(full_units=len(full),planned_trees=65,conditional_units=len(mat)-len(full),unit_seconds=stages,stage_seconds=totals,planning_sum_s=sum(totals),offline_ns=ns,offline_cumulative_ns=3395528056100,reported_engineering=r['E'],reported_math=r['M'])

# Independent design checks only. Reconstruct expected journal, never feed it to subject code.
def getval(node,s):
 return next(t.value for t in ast.walk(node) if isinstance(t,ast.Assign) and ast.unparse(t.targets[0])==s)
batch=defs['evidence.batch'][0];unit=defs['evidence.unit'][0]
assert ast.dump(getval(batch,'policy'))==ast.dump(var('authority','POLICY'))
assert policy['edition']=='1.1' and policy['project']=='Paraxis-Supervisor-E01-v321'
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
results['old_D1_counterexample_ms']=dict(delta=20,late=5,old_accepts=(5<20),new_accepts=(5<0))
print(json.dumps(results,indent=2,ensure_ascii=False))
