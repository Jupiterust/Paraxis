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
   alias=aliases[mod].get(prefix,prefix)
   if alias in ('geometry_ops','legacy_terms','proof'):alias=('guarded/' if mod.startswith('guarded/') else 'empty/')+alias
   maps={'self':mod+'.'+getattr(scope,'name','?')}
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
 for m in ('geometry_ops','legacy_terms','proof'):
  for name,(x,_) in defs.items():
   if not name.startswith('empty/'+m+'.') or not x.decorator_list:continue
   y=defs[name.replace('empty/','guarded/')][0]
   check(name+' @native+signature+guard',all(a.dump(i)==a.dump(j) for i,j in ((x.args,y.args),(x.decorator_list[0],y.decorator_list[0]),(x.body[0],y.body[0])))
    and a.unparse(x.body[0])==f"consume({x.decorator_list[0].args[0].value!r}, '{m}.{x.name}', _v3_permit)" and x.args.kwonlyargs[-1].arg=='_v3_permit' and x.args.kw_defaults[-1] is None)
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
  for call,keys in zip(sorted(calls('supervisor','reply'),key=lambda c:c.lineno),['argv python runtime binding key due read mode child','seq op due request_sha value']):
   check('reply fields L'+str(call.lineno),{k.arg for k in call.args[0].keywords}==set(keys.split()))
  for m,f,n in [('supervisor','approve',1),('supervisor','claim',3),('continuity','authorizer',2),('continuity','consume',4)]:
   got=calls(m,f);check('callback '+f,len(got)==1 and len(got[0].args)==n and not got[0].keywords)
  check('two reply envelopes',len(calls('supervisor','reply'))==2)
  for mod,target,want in [('worker','cfg','argv python runtime binding key due read mode child'),('ports','ans','seq op due request_sha value')]:
   check(target+' receiver',any(isinstance(x,a.Compare) and a.unparse(x.left)=='set('+target+')' and isinstance(x.comparators[0],a.Set) and a.literal_eval(x.comparators[0])==set(want.split()) for x in a.walk(trees[mod])))
  check('guarded source frozen',all((base/'guarded'/p.name).read_bytes()==p.read_bytes() for p in (root/'原件/v3源码/guarded').glob('*.py')))
 return dict(files={f:hashlib.sha256((base/(f+'.py')).read_bytes()).hexdigest() for f in trees},calls=rows,issues=issues,checks=checks,needs_review=partial,wire=wire)
old=run(root/'原件/v3源码',False);new=run(root/'03_监督器v3.1',True)
print(json.dumps(dict(v3=old,v31=new),ensure_ascii=False,indent=1))
if new['issues'] or not any('g.arm' in str(x) for x in old['issues']):sys.exit(1)
