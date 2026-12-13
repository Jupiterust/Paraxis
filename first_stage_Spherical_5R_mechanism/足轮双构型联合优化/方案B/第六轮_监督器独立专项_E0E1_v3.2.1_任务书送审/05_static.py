"""Read source bytes only. Python >=3.10. Prints JSON. Never imports the subjects."""
import ast as a, json, hashlib, sys, inspect
from pathlib import Path
root=Path(__file__).resolve().parent
def run(base,new):
 trees={p.relative_to(base).as_posix()[:-3]:a.parse(p.read_bytes(),filename=p.name) for p in sorted(base.rglob('*.py'))}
 defs={};aliases={};classes=set();rows=[];issues=[];checks=[];partial=[]
 def check(name,test):
  checks.append([name,bool(test)])
  if not test:issues.append(name)
 for mod,t in trees.items():
  aliases[mod]={}
  for x in a.walk(t):
   if isinstance(x,a.ImportFrom):
    for n in x.names:aliases[mod][n.asname or n.name]=str(x.module)+'.'+n.name
   if isinstance(x,a.Import):
    for n in x.names:aliases[mod][n.asname or n.name]=n.name
  for x in t.body:
   if isinstance(x,a.FunctionDef):defs[mod+'.'+x.name]=(x,0)
   if isinstance(x,a.ClassDef):
    classes.add(mod+'.'+x.name)
    for y in x.body:
     if isinstance(y,a.FunctionDef):
      defs[mod+'.'+x.name+'.'+y.name]=(y,int('staticmethod' not in [a.unparse(d) for d in y.decorator_list]))
 def bind(node,skip,n,kw,gate):
  args=node.args;P=inspect.Parameter;parts=[];pos=args.posonlyargs+args.args
  def add(y,k,required):
   if gate and y.arg=='_v3_permit':return
   parts.append(P(y.arg,k,default=P.empty if required else None))
  for i,y in enumerate(pos):
   if i>=skip:add(y,P.POSITIONAL_ONLY if i<len(args.posonlyargs) else P.POSITIONAL_OR_KEYWORD,i<len(pos)-len(args.defaults))
  if args.vararg:add(args.vararg,P.VAR_POSITIONAL,True)
  for y,d in zip(args.kwonlyargs,args.kw_defaults):add(y,P.KEYWORD_ONLY,d is None)
  if args.kwarg:add(args.kwarg,P.VAR_KEYWORD,True)
  sig=inspect.Signature(parts)
  sig.bind(*[None]*n,**{k:None for k in kw})
  return str(sig)
 wire={};sites=set()
 for mod,t in trees.items():
  parents={c:x for x in a.walk(t) for c in a.iter_child_nodes(x)}
  for c in a.walk(t):
   if not isinstance(c,a.Call):continue
   scope=c
   while scope in parents and not isinstance(scope,a.ClassDef):scope=parents[scope]
   f=a.unparse(c.func);prefix,sep,tail=f.partition('.')
   if f=='alias' and mod=='payload':prefix='go';sep='.';tail='lower_closed'
   alias=aliases[mod].get(prefix,prefix)
   if alias in ('geometry_ops','legacy_terms','proof'):alias=('guarded/' if mod.startswith('guarded/') else 'empty/')+alias
   maps={'self':mod+'.'+getattr(scope,'name','?')}
   if mod=='runner':maps.update(ceiling='runner.Ceiling')
   if mod=='supervisor':maps.update(g='jobguard.Guard',k='protocol.Kernel',j='protocol.Journal')
   if mod=='protocol':maps.update({'self.j':'protocol.Journal','self.abort':'jobguard.Guard.fire'})
   if mod=='jobguard':maps.update({'self.emit':'protocol.Journal.emit'})
   if mod=='ports':maps.update(session='ports.Session',**{'self.body':'ports.dispatch'})
   dest=maps.get(f,maps.get(f.rpartition('.')[0],'')+'.'+f.rpartition('.')[2] if f.rpartition('.')[0] in maps else maps.get(prefix,alias)+sep+tail)
   if mod+'.'+dest in defs or mod+'.'+dest in classes:dest=mod+'.'+dest
   if dest in classes:dest+='. __init__'.replace(' ','')
   if dest=='ports.ask' and isinstance(c.args[0],a.Constant):wire[c.args[0].value]=sorted(k.arg for k in c.keywords)
   if dest not in defs:
    if f in ('approve','claim','authorizer','consume','protected','marker[5]','exec','op','resume','self.abort') or dest.startswith(('jobguard.Guard.','protocol.Kernel.','protocol.Journal.','ports.Session.')):
     partial.append([mod,c.lineno,f,dest])
    continue
   node,skip=defs[dest];sites.add(dest)
   gate=any(a.unparse(d).startswith('native(') for d in node.decorator_list)
   kw=[k.arg for k in c.keywords];n=len(c.args)
   if None in kw or any(isinstance(i,a.Starred) for i in c.args):
    status='部分静态确认';sig='dynamic unpack'
   else:
    try:
     if gate:kw.remove('_slot')
     sig=bind(node,skip,n,kw,gate);status='已静态确认'
    except (TypeError,ValueError) as err:
     sig=str(err);status='未解析，禁止放行';issues.append([mod,c.lineno,f,sig])
   rows.append([mod,c.lineno,f,dest,node.lineno,status,sig,a.unparse(node.args)])
 if new:
  def assigns(mod,key):
   return [x.value for x in a.walk(trees[mod]) if isinstance(x,a.Assign) and a.unparse(x.targets[0])==key]
  def calls(mod,f):return [x for x in a.walk(trees[mod]) if isinstance(x,a.Call) and a.unparse(x.func)==f]
  check('13 sources',len(trees)==13)
  check('Guard and Kernel call coverage',{'jobguard.Guard.'+k for k in ['__init__','arm','spawn','child','finish','fire','launch']}|{'protocol.Kernel.'+k for k in ['__init__','begin','transition','save','complete','fail']}<=sites)
  check('8 empty public calls',len([x for x in sites if x.startswith('empty/')])==8)
  check('guard lead',a.unparse(assigns('supervisor','lead')[0])=="max(GUARD, spec['guard'])" and a.unparse(assigns('supervisor','due')[0])=='D - lead' and a.unparse(assigns('jobguard','self.due')[0])=='deadline - max(lead, GUARD)' and a.unparse(calls('supervisor','Guard')[0])=='Guard(D, j.emit, lead)')
  check('argv parity',a.dump(assigns('worker','CHILD')[0])==a.dump(assigns('supervisor','argv')[0]))
  fields=a.literal_eval(assigns('protocol','FIELDS')[0])
  check('request schemas',wire=={k:sorted(v.split()) for k,v in fields.items() })
  check('response validator used twice',all(len(calls(m,'response'))==1 for m in ['supervisor','ports']))
  for mod,key,fn,fields in [('ports','req','request','op pid tid seq previous checked received_ns')]:
   check(key+' header',{k.arg for k in assigns(mod,key)[0].keywords if k.arg}==set(fields.split()))
  for call,keys in zip(sorted(calls('supervisor','reply'),key=lambda c:c.lineno),['capture argv python runtime binding key due read mode child','seq op due request_sha value']):
   check('reply fields L'+str(call.lineno),{k.arg for k in call.args[0].keywords}==set(keys.split()))
  for m,f,n in [('supervisor','approve',1),('supervisor','claim',3),('runner','a.approve',1)]:
   got=calls(m,f);check('callback '+f,len(got)==1 and len(got[0].args)==n and not got[0].keywords)
  check('two reply envelopes',len(calls('supervisor','reply'))==2)
  for mod,target,want in [('worker','cfg','capture argv python runtime binding key due read mode child'),('ports','ans','seq op due request_sha value')]:
   check(target+' receiver',any(isinstance(x,a.Compare) and a.unparse(x.left)=='set('+target+')' and isinstance(x.comparators[0],a.Set) and a.literal_eval(x.comparators[0])==set(want.split()) for x in a.walk(trees[mod])))
  # check('guarded source frozen',all((base/'guarded'/p.name).read_bytes()==p.read_bytes() for p in (root/'原件/v3源码/guarded').glob('*.py')))
 return dict(files={f:hashlib.sha256((base/(f+'.py')).read_bytes()).hexdigest() for f in trees},calls=rows,issues=issues,checks=checks,needs_review=partial,wire=wire)

check_result=run(root/'03_program',True)
trees={p.relative_to(root/'03_program').as_posix()[:-3]:a.parse(p.read_bytes()) for p in (root/'03_program').rglob('*.py')}
def cod(m):return a.unparse(trees[m])
def check(k,v):
 check_result['checks'].append([k,bool(v)])
 if not v:check_result['issues'].append(k)
def names(m):return {n.name:n for n in a.walk(trees[m]) if isinstance(n,a.FunctionDef)}
for n,count in [('approve',1),('claim',3)]:
 f=names('authority')[n]
 check('authority.'+n,len(f.args.args)==count and not f.args.vararg and not f.args.kwonlyargs)
for n in ['new_process','watch','domain','metadata','publish']:
 check('outer '+n,n in names('winwatch'))
for n in ['grant','pair','both','environment','make_spec','deadline','verify_sources','loaded']:
 check('gate '+n,n in names('authority'))
check('boss callbacks','s.serve(spec, a.approve, a.claim)' in cod('runner'))
check('first terminal','terminal' in cod('worker') and "j.emit('terminal'" in cod('supervisor'))
check('profile', 'sys.setprofile(profile)' in cod('worker') and 'sys.getprofile() is profile' in cod('worker'))
check('alias0',len([x for x in check_result['calls'] if x[:3]==['payload',21,'alias'] and x[3]=='empty/geometry_ops.lower_closed'])==1)
for mod in ['jobguard','winwatch']:
 specs={x.targets[0].id:len(x.value.args)-2 for x in trees[mod].body if isinstance(x,a.Assign) and isinstance(x.value,a.Call) and a.unparse(x.value.func)=='api'}
 for x in a.walk(trees[mod]):
  if isinstance(x,a.Call) and a.unparse(x.func) in specs:
   check(mod+' native argc '+str(x.lineno),sum(4 if isinstance(z,a.Starred) else 1 for z in x.args)==specs[a.unparse(x.func)])
for name in ['geometry_ops','legacy_terms','proof']:
 m='empty/'+name
 check('frozen '+m,(root/'03_program'/(m+'.py')).read_bytes()==(root/'依据/v32/03_program'/(m+'.py')).read_bytes())
 for f in names(m).values():
  params=[arg.arg for arg in f.args.args]
  for mod,method in [('protocol','fixture_input'),('evidence','fixture')]:
   templates=[[kw.arg for kw in q.keywords] for q in a.walk(names(mod)[method]) if isinstance(q,a.Call) and a.unparse(q.func)=='dict']
   check(mod+' digest signature '+f.name,params in templates)
  check(f.name+' guard',f.args.kwonlyargs[-1].arg=='_v3_permit' and f.args.kw_defaults[-1] is None and
   a.unparse(f.body[0])==f"consume({f.decorator_list[0].args[0].value!r}, '{name}.{f.name}', _v3_permit)")
check('isolated modules',not any(isinstance(x,a.ImportFrom) and x.module=='guarded' for t in trees.values() for x in a.walk(t)))
check('no obvious stubs',not any(isinstance(x,a.FunctionDef) and isinstance(x.body[0],a.Pass) for t in trees.values() for x in a.walk(t)))
check_result['AST_calls']=sum(isinstance(x,a.Call) for t in trees.values() for x in a.walk(t))
check_result['prediction']={}
for n,dual in [('09',0),('10',1)]:
 d=json.loads((root/(n+'_events.json')).read_text(encoding='utf8'))
 w=d['wire'];rows=d['rows']
 check('plan'+n,len(rows)==31 and len(w)==192+dual and w[0]=='loaded' and w[-1]=='end' and w.count('child')==dual)
 for i in range(31):
  check('pair'+n+'-'+str(i),[x[0] for x in w if isinstance(x,list) and x[1]==i]==['reserve','start','entered','return','ack','received'])
 check_result['prediction'][n]=dict(operations=len(rows),requests=len(w),actual=None)
# v3.2.1 acceptance checks: source syntax and control-flow landmarks only.
def ordered(source,*parts):
 at=0
 for part in parts:
  i=source.find(part,at)
  if i<0:return False
  at=i+len(part)
 return True
r,e,t=[(root/'03_program'/(n+'.py')).read_text(encoding='utf8') for n in ('runner','evidence','authority')]
ps=(root/'08_launch.ps1').read_text(encoding='utf8')
check('D1 bridge',ordered(r,'S=int(extra[0])*100,A=START,B=tick.value*100',"bridge['S']<=START<=bridge['B']<=bridge['post']","START-=bridge['B']-bridge['S']"))
check('D1 E0 read',ordered(r,"a.pair('E0.json'","a.both('E0.json')==receipt","e1=clock()","a.pair('E0.confirm'"))
check('D1 unit read',ordered(r,"a.both(slot+'.close')==proof","finished=clock()","unit_ns+=finished-anchor","a.pair(slot+'.clock'"))
check('D1 absolute close',ordered(ps,'$fd.Flush($true)','Console readback','readback_ns=(Confirm-E01Time $limit)','$fd2.Flush($true)','Seal readback','$observed = Confirm-E01Time $limit','E01_SHELL_EXIT_OK qpc_ns=') and 'deadline-$r.origin' not in ps)
check('D1 bounded wait',ps.count('Get-E01WaitMs $limit')==4 and 'ReadLineAsync' in ps and '240000 -' not in ps)
check('D1 replay',all(w in e for w in ['t==A-(B-S)','<=end_ns<D','min(prior,limit)','receipt[\'stderr\']==','sys.argv[5]']))
check('D2 before root',ordered(r,"if slot=='P02':",'prefix_only=True',"a.pair('P01.release'","a.both('P01.release')","anchor=clock()","a.approve(spec)","a.pair(slot+'.root'"))
check('D2 shared replay',all(x in e for x in ["pair(slot+'.root')","pair(slot+'.close')","pair(slot+'.clock')","pair(slot+'.boss')","pair(slot+'.redeemed')","pair(slot+'.outer')","pair(slot+'.audit')","result=unit(home,doc,slot)","gate['hashes']"]))
check('D2 re-pin', "all(digest(path/name)==h" in t and "else both('P01.release')" in t)
check('D3 strict parser equality',a.dump(names('authority')['strict'])==a.dump(names('evidence')['strict']))
check('D3 reject',all(k in t for k in ['if key in obj:raise','object_pairs_hook=distinct','parse_constant=reject','parse_float=reject','g=strict(raw)']) and 'def read(p):return strict(' in e)
check('D3 policy equality',a.dump(next(x.value for x in trees['authority'].body if isinstance(x,a.Assign) and a.unparse(x.targets[0])=='POLICY'))==a.dump(next(x.value for x in a.walk(names('evidence')['batch']) if isinstance(x,a.Assign) and a.unparse(x.targets[0])=='policy')))
check('D4 independent quotas',all(s in e for s in ['[1,0]','quota>0','left[k]-=1','all(x==0 for x in left.values())','entire journal order']))
check('D4 terminal & configuration',all(s in e for s in ['initial identity','binding=identity','profile order',"terminal['verified']<=witness[-1]['ns']<=one('terminal')['ns']"]))
print(json.dumps(check_result,ensure_ascii=False,indent=1))
if check_result['issues']:sys.exit(1)
