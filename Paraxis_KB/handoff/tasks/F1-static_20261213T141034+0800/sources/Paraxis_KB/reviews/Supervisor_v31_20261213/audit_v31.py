"""A1 offline review of v3.1. Run with Python 3.12 -I -B -X utf8 from project root.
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
u=next(idx['evidence:g0-01-ports'].parents[1].glob('第六轮_监督器*v3.1*'))
def pick(i,s=''):return next(u.glob(f'{i:02}_*'+s))
def cs(i):return pick(i,'.csv')
src=pick(3);o=u/'原件';rc=pick(19,'.json');r=j(rc);zp=u/r['archive']
assert sha(rc)=='CF371CDE411351141CC218957F536AF1CDC93DD7F20C011A733CBAFF59063907'
assert sha(zp)==r['SHA256']=='5FFD864594D51812298AB98E16615EE87E05113D3B1F99D3C0118A0FFA142ADE'
assert r['bytes']==zp.stat().st_size==1338381 and rc.stat().st_size==1690
assert sha(pick(12))==r['proposal_sha256']=='AFCC1BBF00C535851C9F322CBEAE319EB49F12F3715A0FC82015F045A95B681C'
assert sha(o/'JP指令.txt')==r['auth_sha256'] and sha(cs(19))==r['manifest_sha256']
with zipfile.ZipFile(zp) as z:
 m=rows(cs(19));assert len(m)==78 and z.testzip() is None and len(set(z.namelist()))==len(z.namelist())==79
 assert set(z.namelist())=={x['relative'] for x in m}|{cs(19).name}
 assert z.read(cs(19).name)==cs(19).read_bytes()
 for x in m:
  b=z.read(x['relative'])
  assert b==(u/x['relative']).read_bytes() and len(b)==int(x['bytes']) and dig(b)==x['SHA256']
mapping=rows(pick(19,'原件路径映射.csv'))
assert len({x['包内'] for x in mapping})==len(mapping)==39
for x in mapping:
 p=u/x['包内']
 assert sha(p)==x['SHA256'] and p.stat().st_size==int(x['字节'])
 if x['包内']!='原件/JP指令.txt':
  old=Path(x['原路径']);assert old.resolve().is_relative_to(root) and sha(old)==sha(p)
out=dict(zip=sha(zp),receipt=sha(rc),proposal=sha(pick(12)),payload=len(m),mapping=len(mapping),project_originals=38)
h=j(pick(10,'.json'));heads={};starts=[];ends=[]
for key in ['01/run01','02/run02','03/v1/debug01','03/v2/debug02','03/formal']:
 p=o/'历史'/key
 prev='0'*64;last=0
 for i,b in enumerate((p/'journal.jsonl').read_bytes().splitlines(True),1):
  x=json.loads(b)
  assert (x['seq'],x['previous'])==(i,prev) and x['ns']>=last
  prev=dig(b).lower();last=x['ns']
  if i==1:starts.append(x['start'])
 heads[key]=dict(lines=i,head=prev)
 if key.startswith('03/'):
  c=j(p/'close.json');assert c['final_hash']==prev
  ends.append(c['after_flush_ns'])
 if key.startswith('02/'):t2=last
assert heads==h['verified_chains'] and sum(x['lines'] for x in heads.values())==1159
a,b,c,d,f=starts
t1=j(o/'历史/01/run01/stop.json')['account']['ns']
cut=j(next((o/'历史/03/审核').glob('06*')))['review_cutoff_ns']
marks=[a,t1,b,t2,c,ends[0],d,ends[1],f,ends[2],cut]
assert [y-x for x,y in zip(marks,marks[1:])]==h['parts_ns']
assert cut-a==h['continuous_ns'] and cut-c+90*10**9==h['segmented_ns']
assert c-a-90*10**9==h['not_approved_wait_ns']
v3=j(next(o.glob('15*.json')))
assert v3['end_observed_ns']-v3['start_observed_ns']==r['v3_preparation_ns']==h['prep3']
assert r['start_ns']-v3['end_observed_ns']==r['unclassified_since_prev_if_same_domain_ns']==h['unclassified_if_same_clock_ns']
assert r['end_ns']-r['start_ns']==r['observed_ns']==886899386200
assert r['combined_preparation_observed_ns']==h['prep3']+r['observed_ns']
out.update(history=heads,segmented=h['segmented_ns'],continuous=cut-a,prep_ns=r['combined_preparation_observed_ns'],wait_applied=r['approved_wait_deducted_ns'])
def parse(p):return ast.parse(rd(p))
trees={p.relative_to(src).as_posix()[:-3]:parse(p) for p in src.rglob('*.py')}
assert len(trees)==len(rows(cs(4)))==13
for x in rows(cs(4)):
 for pre,folder in [('旧',o/'v3源码'),('新',src)]:
  p=folder/x['文件'];assert sha(p)==x[pre+'SHA256'] and p.stat().st_size==int(x[pre+'字节'])
old=parse(o/'v3源码/supervisor.py')
assert [ast.unparse(x) for x in ast.walk(old) if isinstance(x,ast.Call) and ast.unparse(x.func)=='g.arm']==['g.arm(due)']
defs={};calls=collections.defaultdict(list)
for mod,t in trees.items():
 for n in t.body:
  if isinstance(n,ast.FunctionDef):defs[mod+'.'+n.name]=(n,0)
  if isinstance(n,ast.ClassDef):
   for fn in n.body:
    if isinstance(fn,ast.FunctionDef):defs[mod+'.'+n.name+'.'+fn.name]=(fn,1)
 for x in ast.walk(t):
  if isinstance(x,ast.Call):calls[mod,x.lineno,ast.unparse(x.func)].append(x)
audit=j(pick(5,'.json'))['v31']
assert len(audit['checks'])==26 and all(x[1] for x in audit['checks'])
assert len(audit['needs_review'])==44
for mod,hsh in audit['files'].items():assert sha(src/(mod+'.py'))==hsh.upper()
tab=rows(cs(5))
assert [list(x.values()) for x in tab]==[[str(v) for v in x] for x in audit['calls']]
# Independently count positional and keyword binding against each stated target.
def bind(fn,skip,call):
 a=fn.args;pos=[i.arg for i in a.posonlyargs+a.args];mandatory=set(pos[:len(pos)-len(a.defaults)])
 slots=pos[skip:];mandatory-=set(pos[:skip])
 kwonly={x.arg for x in a.kwonlyargs};mandatory|={x.arg for x,v in zip(a.kwonlyargs,a.kw_defaults) if v is None}
 n=len(call.args);assert n<=len(slots) or a.vararg
 keys=[x.arg for x in call.keywords]
 if fn.decorator_list and ast.unparse(fn.decorator_list[0]).startswith('native('):
  keys.remove('_slot');mandatory.remove('_v3_permit')
 assert len(keys)==len(set(keys)) and set(keys).isdisjoint(slots[:n])
 assert (not set(keys)-set(slots)-kwonly) or a.kwarg
 assert not mandatory-set(keys)-set(slots[:n])
seen=collections.Counter();partial=[]
for x in tab:
 key=(x['文件'],int(x['行']),x['调用']);seq=seen[key];seen[key]+=1
 fn,skip=defs[x['定义']];assert fn.lineno==int(x['行号'])
 call=calls[key][seq]
 if any(k.arg is None for k in call.keywords) or any(isinstance(a,ast.Starred) for a in call.args):
  partial.append(key);continue
 bind(fn,skip,call)
assert len(tab)==795 and partial==[('protocol',119,'self.j.emit')]
def finds(mod,name):return [x for (m,_,f),xs in calls.items() if (m,f)==(mod,name) for x in xs]
assert ast.unparse(finds('supervisor','g.arm')[0])=='g.arm()'
assert [len(finds(m,k)[0].args) for m,k in [('supervisor','approve'),('supervisor','claim'),('continuity','authorizer'),('continuity','consume')]]==[1,3,2,4]
def assign(mod,name):
 return next(x.value for x in ast.walk(trees[mod]) if isinstance(x,ast.Assign) and ast.unparse(x.targets[0])==name)
assert ast.dump(assign('supervisor','argv'))==ast.dump(assign('worker','CHILD'))
assert ast.unparse(assign('supervisor','due'))=='D - lead' and ast.unparse(assign('jobguard','self.due'))=='deadline - max(lead, GUARD)'
assert ast.unparse(assign('supervisor','lead'))=="max(GUARD, spec['guard'])"
wire={}
for x in finds('worker','ports.ask')+finds('ports','ask'):
 op=ast.literal_eval(x.args[0]);assert op not in wire
 wire[op]=sorted(k.arg for k in x.keywords)
assert wire==audit['wire']=={k:sorted(v.split()) for k,v in ast.literal_eval(assign('protocol','FIELDS')).items()}
pairs=[]
for mod,(fn,_) in defs.items():
 if mod.startswith('empty/') and fn.decorator_list:
  real=defs[mod.replace('empty/','guarded/')][0]
  assert all(ast.dump(x)==ast.dump(y) for x,y in [(fn.body[0],real.body[0]),(fn.args,real.args),(fn.decorator_list[0],real.decorator_list[0])])
  pairs.append(mod)
assert len(pairs)==8
out['static']=dict(files=len(trees),all_call_nodes=sum(map(len,calls.values())),mapped=len(tab),bound=len(tab)-len(partial),partial=partial,review_list=len(audit['needs_review']),pairs=pairs,wire=wire)
units=rows(cs(14));assert len(units)==len(set(x['新编号'] for x in units))==86
assert all(x['独立单元']=='1' and 0<int(x['估计秒'])<=int(x['上限秒'])<=120 for x in units)
old=rows(next((o/'v3计量').glob('13*')))
before={x['编号']:int(x['单元数']) for x in old};new=collections.Counter(x['旧编号'] for x in units[:78])
assert sum(before.values())==44 and all(new[t]>=n for t,n in before.items())
assert [x['新编号'] for x in units if x['阶段']=='E1']==['P01','P02']
budget=j(pick(16,'.json'));assert sha(cs(14))==budget['hash']
out['budgets']=[]
for i,alt in enumerate(budget['alternatives']):
 selected=[x for x in units if x['方案'] in ['最小及完整','完整','仅条件'][:i+1]]
 stages={}
 for phase in sorted({x['阶段'] for x in selected}):
  group=[x for x in selected if x['阶段']==phase]
  stages[phase]=[len(group)]+[sum(int(x[k]) for x in group) for k in ('上限秒','估计秒','受测树上限')]
 n,cap,estimate,trees1=map(sum,zip(*stages.values()))
 extra=sum([120,44,30,42,40,20,44,80] if i==0 else [120,44,60,82,70,50,72,120])+(68 if i==2 else 0)
 assert (n,trees1,cap,extra,cap+extra,estimate+[210,309,343][i])==tuple(alt[k] for k in ['units','trees','unit_caps_s','extra_caps_s','cap_s','estimate_s'])
 out['budgets'].append(dict(**alt,stages=stages))
assert 120+44+sum(int(x['上限秒']) for x in units[:2])==240
assert len(finds('supervisor','g.arm'))==1 and len(defs['jobguard.Guard.arm'][0].args.args)==1
assert {ast.unparse(x.func) for x in finds('payload','go.lower_closed')}=={'go.lower_closed'}
assert all('child' not in ast.unparse(n) for n in [defs['payload.launch'][0]])
assert ast.literal_eval(assign('protocol','GUARD'))==7000000000
assert len(finds('supervisor','reply'))==2
for call in finds('supervisor','reply'):
 fields={x.arg for x in call.args[0].keywords}
 assert fields in [set('argv python runtime binding key due read mode child'.split()),set('seq op due request_sha value'.split())]
assert {n:len(finds(m,n)[0].args) for n,m in [('approve','supervisor'),('claim','supervisor'),('authorizer','continuity'),('consume','continuity')]}=={'approve':1,'claim':3,'authorizer':2,'consume':4}
out['request_counts']={'P01':1+31*6+4+1,'P02':1+1+31*6+4+1}
print(json.dumps(out,ensure_ascii=False,indent=2))