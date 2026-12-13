"""A1 read-only audit. From original project root, Python -I -B -X utf8. No code from submission is executed."""
from pathlib import Path
import ast,csv,json,hashlib,zipfile,collections
if not __debug__: raise RuntimeError("assertions required")
root=Path.cwd()
def rd(p):return p.read_text('utf-8-sig')
def j(p):return json.loads(rd(p))
def rows(p):return list(csv.DictReader(rd(p).splitlines()))
def dig(b):return hashlib.sha256(b).hexdigest().upper()
def sha(p):return dig(p.read_bytes())
def tree(p):return ast.parse(rd(p))
idx={x['id']:root/x['relative_path'] for x in map(json.loads,rd(root/'Paraxis_KB/index/evidence.jsonl').splitlines())}
w=idx['evidence:g0-01-ports'].parent
u=next(w.glob('G0*v3*'));src=next(u.glob('07_*'));o=u/'原件'
def cs(n):return next(u.glob(f'{n:02}_*.csv'))
ext=next(u.glob('15*.json'));r=j(ext);zz=u/r['archive'];N=10**9
assert sha(zz)==r['SHA256']=='B2C4DEBEE305BA37E95D0C9638D6E059D5074458BB3008216DF8AC3ABB641AC1'
assert zz.stat().st_size==r['bytes'] and sha(cs(15))==r['manifest_sha256']
man=rows(cs(15));orig=rows(cs(1))
with zipfile.ZipFile(zz) as z:
 assert len(z.namelist())==len(set(z.namelist()))==93 and z.testzip() is None
 assert len(man)==92 and set(z.namelist())=={x['relative'] for x in man}|{cs(15).name}
 for row in man:
  name=row['relative'];b=z.read(name)
  assert b==(u/name).read_bytes() and dig(b)==row['SHA256'] and len(b)==int(row['bytes'])
 assert z.read(cs(15).name)==cs(15).read_bytes()
assert sha(next(u.glob('01*txt')))=='73A41C9A959AD2EC26ACCFBCD84F4AA94F9768E2DA146FDCEE344C4D4E96ACA9'
assert len(orig)==len({x['包内'] for x in orig})==59
for row in orig:
 p=Path(row['来源']);assert p.resolve().is_relative_to(root)
 assert (u/row['包内']).read_bytes()==p.read_bytes() and sha(p)==row['SHA256'] and p.stat().st_size==int(row['字节'])
with zipfile.ZipFile(next((o/'03').rglob('*.zip'))) as h:
 m=json.loads(h.read('manifest.json'));assert len(m)==338 and not h.testzip()
 for key,item in m.items():assert dig(h.read(key))==item['sha256'].upper()
data={'version':'G0 v3','zip':sha(zz),'receipt':sha(ext),'manifest':sha(cs(15)),'registered':len(man),'orig':len(orig),'history':{}}
runs=['01/run01','02/run02','03/v1/debug01','03/v2/debug02','03/formal']
evidence={};books=[];flush=[]
for name in runs:
 p=o/name;log=[];head='0'*64
 for i,rawline in enumerate((p/'journal.jsonl').read_bytes().splitlines(True),1):
  evt=json.loads(rawline);assert (evt['previous'],evt['seq'])==(head,i)
  assert not log or log[-1]['ns']<=evt['ns']
  head=dig(rawline).lower();log.append(evt)
  for field in ['start','ns','request_ns','api_return_ns','confirmed_ns','observed_ns']:
   if field in evt:evidence[f'{name}/journal.jsonl#{i}.{field}']=evt[field]
  if name==runs[1] and evt['event']=='tree_empty':
   t,=evt['termination'];evidence[f'{name}/journal.jsonl#{i}.termination']=t['request_ns']
 assert head==j(o/'A1/checks.json')['chains'][p.name]['head']
 data['history'][name]=dict(lines=len(log),head=head)
 books.append(log)
 if name.startswith('03/'):
  cl=j(p/'close.json');assert cl['final_hash']==head
  evidence[name+'/close.json.after_flush_ns']=cl['after_flush_ns'];flush.append(cl['after_flush_ns'])
a,b,c,d,f=[log[0]['start'] for log in books]
t1=evidence['01/run01/stop.json.account.ns']=j(o/'01/run01/stop.json')['account']['ns']
t2=books[1][-1]['ns'];cut=evidence['03/审核/06.review_cutoff_ns']=j(next((o/'03/审核').glob('06*')))['review_cutoff_ns']
table=rows(cs(2));assert len(table)==1413
timed=[x for x in table if x['原单调ns']]
assert len(timed)==len(evidence)==1405 and sum(map(len,books))==1159
assert {x['原件相对位置']:int(x['原单调ns']) for x in timed}==evidence
for x,y in zip(timed,timed[1:]):
 assert int(y['原单调ns'])-int(x['原单调ns'])==int(y['与前一有钟事件间隔ns'])>=0
for x in table[-8:-6]:assert j(o/x['原件相对位置'][:-3])['at']==x['原墙钟ISO或锚定推算(+08)']
formal=books[-1];last=[x for x in formal if x['unit']=='formal.empty.tree']
zero=next(x['confirmed_ns'] for x in last if x['event']=='tree_empty')
marks=[a,t1,b,t2,c,flush[0],d,flush[1],f,flush[2],cut]
parts=[y-x for x,y in zip(marks,marks[1:])]
derived=[b-a,c-b,b-a-70*N,c-b-20*N,cut-c,cut-c+90*N,cut-a,c-a-90*N,flush[2]-a,last[0]['start']-a,zero-a,zero-a-900*N,cut-a-900*N,2700*N-(cut-a)]
assert parts+derived==[int(x['整数纳秒']) for x in rows(cs(3))]
assert sum(parts)==cut-a and r['previous_06_cutoff_ns']==cut
E=r['end_observed_ns'];T=r['start_observed_ns']
assert E-T==r['preparation_observed_ns'] and T-cut==r['pre_start_unclassified_ns_same_domain'] and E-a==r['continuous_from_run01_ns_if_same_domain_no_exclusions']
data['times_ns']=dict(raw_events=1159,links=len(table),timed=len(timed),parts=parts,old06_segmented=derived[5],old06_continuous=cut-a,late=zero-a-900*N,gap=T-cut,work=E-T,continuous=E-a,min_if_work_charged=derived[5]+E-T,min_g0_over_if_work_charged=derived[5]+E-T-900*N,continuous_total_over=E-a-2700*N)
for x in rows(cs(12)):
 logs=[s for s in formal if s['unit']=='formal.empty.'+x['03场景']]
 assert json.loads(x['原行'])==[logs[0]['seq'],logs[-1]['seq']]
tests=rows(cs(13));assert [x['编号'] for x in tests]==[f'C{i:02}' for i in range(1,23)]
data['batches']=[]
for group,limit in zip([tests[:16],tests[16:18],tests[18:]],[285,166,300]):
 count=cost=0
 for row in group:
  n=int(row['单元数']);dur=list(map(int,row['单元最长期限s'].split('+')))
  if len(dur)==1:dur*=n
  assert len(dur)==n and sum(dur)==int(row['总上限s']) and max(dur)<=120
  count+=n;cost+=sum(dur)
 data['batches'].append(dict(n=count,sum_s=cost,cap_s=limit,overhead_s=limit-cost,max_room_after_ns_before_tails=900*N-derived[5]-limit*N))
files=rows(next(u.glob('08_静*.csv')))
assert {s['文件'] for s in files}=={p.relative_to(src).as_posix() for p in src.rglob('*.py')}
for row in files:
 p=src/row['文件'];assert sha(p)==row['SHA256'] and p.stat().st_size==int(row['字节'])
 tree(p)
for row in rows(cs(8)):
 for path,base in [('旧',w),('新',src)]:
  if row[path+'路径']=='/dev/null':continue
  p=base/row[path+'路径'];assert sha(p)==row[path+'SHA'] and p.stat().st_size==int(row[path+'字节'])
def functions(t):return {n.name:n for n in t.body if isinstance(n,ast.FunctionDef)}
def dump(t):return ast.dump(t,include_attributes=False)
checked=[]
for p in sorted((src/'guarded').glob('*.py')):
 m=tree(p);empty=functions(tree(src/'empty'/p.name));old=tree(w/p.name)
 assert ast.unparse(m.body.pop(0))=='from ports import consume'
 for fn,g in functions(m).items():
  if not g.decorator_list:continue
  h=empty[fn]
  kind=ast.literal_eval(g.decorator_list[0].args[0])
  assert dump(g.args)==dump(h.args) and dump(g.decorator_list[0])==dump(h.decorator_list[0])
  assert dump(g.body[0])==dump(h.body[0])
  assert ast.unparse(g.body.pop(0))==f"consume('{kind}', '{p.stem}.{fn}', _v3_permit)"
  assert g.args.kwonlyargs.pop().arg=='_v3_permit' and g.args.kw_defaults.pop() is None
  checked.append((p.stem,fn,kind))
 assert dump(m)==dump(old),p.name
assert len(checked)==8 and set(checked)=={(x['模块'],x['函数'],x['类型']) for x in rows(cs(9))}
data['protected']=checked;data['parsed']=len(files)
guard=next(x for x in tree(src/'jobguard.py').body if isinstance(x,ast.ClassDef) and x.name=='Guard')
methods=functions(guard)
serve=functions(tree(src/'supervisor.py'))['serve']
issues=[]
for call in ast.walk(serve):
 if isinstance(call,ast.Call) and isinstance(call.func,ast.Attribute) and ast.unparse(call.func.value)=='g' and call.func.attr in methods:
  m=methods[call.func.attr];argc=len(m.args.args)-1
  if len(call.args)>argc and not m.args.vararg:
   issues.append(dict(call=ast.unparse(call),line=call.lineno,formal=ast.unparse(m.args),definition=m.lineno))
data['arity_issues']=issues
print(json.dumps(data,ensure_ascii=False,indent=2))