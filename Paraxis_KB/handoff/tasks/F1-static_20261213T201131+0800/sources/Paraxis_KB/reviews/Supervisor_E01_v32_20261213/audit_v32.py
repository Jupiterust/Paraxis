"""A1 offline review of v3.2. Run with Python 3.12 -I -B -X utf8 from project root.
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
u=next(idx['evidence:g0-01-ports'].parents[1].glob('第六轮_监督器*v3.2*'))
import inspect,sys
def pick(i,s=''):return next(u.glob(f'{i:02}_*'+s))
src=pick(3)
def uniq(pairs):
 d=dict(pairs)
 assert len(d)==len(pairs)
 return d
def j(p):return json.loads(rd(p),object_pairs_hook=uniq)
pre='Paraxis_E0E1_v3.2_首批任务书V1.0_'
rc=u.parent/(pre+'包外回执.json');zp=u.parent/(pre+'独立审核.zip')
r=j(rc)
assert sha(rc)=='5C5BC7BEE5F4AE49D304CD1DF9E983B6EC9F53CAC7864499EC2E6A5F749DCEFB'
assert sha(zp)=='2D093282A9BE3810C042E3B731D840D6A759EAA04CE540B8B900B34BBE9C6680'
files={p.relative_to(u).as_posix():p for p in u.rglob('*') if p.is_file()}
def fact(p,h,n):assert sha(p)==h.upper() and p.stat().st_size==int(n),p
for key,p in zip(['task','norm','programs','manifest','zip','workspace_zip'],[pick(19),pick(20),u/'04_program.json',u/'21_全包清单.csv',zp,zp]):
 x=r[key];fact(p,x['SHA256'],x['bytes'])
assert all(r[z]['SHA256'] in rd(pick(19)) for z in ['norm','programs'])
with zipfile.ZipFile(zp) as Z:
 assert Z.testzip() is None and len(Z.namelist())==len(set(n.casefold() for n in Z.namelist()))==68
 assert set(Z.namelist())==set(files) and all(Z.read(n)==p.read_bytes() for n,p in files.items())
for f,n in [(u/'21_全包清单.csv',67),(pick(20),34)]:
 m=rows(f);paths={x['path'] for x in m}
 assert len(m)==len(paths)==n
 if n==67:assert paths==set(files)-{f.name}
 else:assert paths=={p for p in files if p.startswith('03_') or p=='04_program.json' or '06_'<=p<'19_'}
 for x in m:fact(files[x['path']],x['sha256'],x['bytes'])
mapping=rows(u/'21_来源映射.csv')
for x in mapping:fact(files[x['包内']],x['SHA256'],x['字节'])
for x in rows(u/'04_版本差异.csv'):
 n=x['相对路径']
 if x['旧字节']:fact(u/'依据/v31'/n,x['旧SHA256'],x['旧字节'])
 if x['新字节']:fact((u if n.endswith('.ps1') else src)/n,x['新SHA256'],x['新字节'])
results=dict(scope='offline only, no subject execution',identities={p.name:sha(p) for p in (pick(19),pick(20),u/'04_program.json',u/'08_launch.ps1',zp,rc)},zip_files=len(files),norm=len(paths),sources=len(mapping))
if '--local' in sys.argv:
 for x in mapping:fact(Path(x['源路径']),x['SHA256'],x['字节'])
 basis=rows(u/'04_编制依据复核.csv')
 for x in basis:fact(Path(x['原路径']),x['期望SHA256'],x['实际字节'])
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
assert partial==[['protocol',119]] and mapped==754
ncall=sum(isinstance(x,ast.Call) for t in trees.values() for x in ast.walk(t))
assert ncall==1880 and len(stat['checks'])==154 and all(x is True for _,x in stat['checks'])
dyn=rows(u/'05_v32动态引用处置.csv')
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
assert ns==1199660385800 and ns+748119136900+886899386200==2834678908900
assert r['M']['total']-r['M']['used']==r['M']['remaining']==11470
results.update(full_units=len(full),planned_trees=65,conditional_units=len(mat)-len(full),unit_seconds=stages,stage_seconds=totals,planning_sum_s=sum(totals),offline_ns=ns,offline_cumulative_ns=2834678908900,reported_engineering=r['E'],reported_math=r['M'])
print(json.dumps(results,indent=2,ensure_ascii=False))
