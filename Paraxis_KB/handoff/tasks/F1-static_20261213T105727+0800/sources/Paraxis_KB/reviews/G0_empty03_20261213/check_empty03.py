"""Read-only A1 audit. Run from the project root with the frozen Python, -I -B -X utf8.
Requires original Windows paths for archived manifests. No research imports."""
from pathlib import Path
import json,csv,hashlib,zipfile,collections,subprocess,sys,re
root=Path.cwd()
k=root/'Paraxis_KB'
def rd(p):return p.read_text('utf-8-sig')
def j(p):return json.loads(rd(p))
def jl(p):return [json.loads(x) for x in rd(p).splitlines() if x.strip()]
def rows(p):return list(csv.DictReader(rd(p).splitlines()))
def dig(b):return hashlib.sha256(b).hexdigest().upper()
def sha(p):return dig(p.read_bytes())
def show(p):print(rd(p))
def lines(p,i=1,h=10000):print('\n'.join(str(n)+' '+x for n,x in enumerate(rd(p).splitlines(),1) if i<=n<=h))
e={x['id'].split(':',1)[1]:root/x['relative_path'] for x in jl(k/'index/evidence.jsonl')}
job=e['batch01-book']; w=next(job.parents[2].glob('*F0至F1首批*执行准备'))
d=next(w.glob('G0*03'));a=d/'审核'
def af(n):return next(a.glob(f'{n:02}_*'))
zf=next(d.rglob('*.zip'));z=zipfile.ZipFile(zf)
v=d/'v2';fo=d/'formal';v1=d/'v1';w2=next(w.glob('G0*02'));r1=w/'run01';r2=w2/'run02';fr=j(v/'freeze.json');J=jl(fo/'journal.jsonl')
import ast
if not __debug__: raise RuntimeError("assertions required")
receipt=j(af(6))
assert sha(zf)==sha(next(d.rglob('*.zip')))==receipt['sha256']=='1914D8BAC7344D7E9B18C4320C429AA5E30935DD186D86FB40B8EE276629FED8'
assert sha(af(5))==receipt['hashlist'] and sha(d/'audit.py')==receipt['audit_py']
man=json.loads(z.read('manifest.json'))
assert len(man)==338 and len(z.namelist())==339 and set(z.namelist())==set(man)|{'manifest.json'} and z.testzip() is None
for n,m in man.items():
 b=z.read(n)
 assert len(b)==m['bytes'] and dig(b).lower()==m['sha256'] and Path(m['source']).read_bytes()==b,n
assert len(rows(af(5)))==340
for m in rows(af(5)):
 p=Path(m['路径'])
 assert sha(p)==m['SHA-256'].upper() and p.stat().st_size==int(m['字节数'])
assert sha(job)==fr['task_sha']=='B6016AFAF7D01E64C8C726B78A2CF41E5EF04FA950AD333BF6AE2D6333177184'
assert sha(e['batch01-norm'])=='F82CCFEFAB2268B0BDB57F44833C12C42406621B153443808E52A629D604F4A7'
assert sha(Path(sys.executable)).lower()==fr['interpreter']
for n,h in {**fr['files'],**fr['history']}.items():assert sha(v/n)==h.upper()
def signatures(p):
 return {node.name:(ast.dump(node.args),ast.dump(node.decorator_list[0])) for node in ast.parse(rd(p)).body if isinstance(node,ast.FunctionDef) and node.decorator_list and 'native(' in ast.unparse(node.decorator_list[0])}
cnt=0
for n,(orig,out,_) in j(v/'transform.json').items():
 a1=w/n;a2=v/'entries'/n
 assert sha(a1)==orig and sha(a2)==out and signatures(a1)==signatures(a2)
 cnt+=len(signatures(a1))
assert cnt==8
out={'sha256':{x.name:sha(x) for x in [zf,af(5),af(6),job,e['batch01-norm'],v/'freeze.json',v/'supervisor.py']},'payload':len(man),'signatures':cnt,'chains':{},'checks':{}}
for folder in [r1,r2,v1/'debug01',v/'debug02',fo]:
 prev='0'*64;last=0
 for i,b in enumerate((folder/'journal.jsonl').read_bytes().splitlines(True),1):
  x=json.loads(b)
  assert (x['seq'],x['previous'])==(i,prev) and x['ns']>=last,(folder,i)
  prev=dig(b).lower();last=x['ns']
 info=out['chains'][folder.name]={'lines':i,'head':prev}
 if folder==r1:assert prev==j(r1/'stop.json')['account']['head']
 if folder in [r1,r2]:continue
 cl=j(folder/'close.json');jj=jl(folder/'journal.jsonl')
 assert cl['final_hash']==prev and cl['after_flush_ns']>=last
 info.update(elapsed_ns=cl['after_flush_ns']-jj[0]['start'],sealed=sum(x['event']=='sealed' for x in jj))
assert sha(r2/'empty_result.json').lower()==jl(r2/'journal.jsonl')[-1]['output_sha']
assert J[1]['decision']==j(d/'release.json')
plan=[(kind,str(i)) for i in range(8) for kind in ('lower_closed','planar_inverse','proxy_from_points')]+[('analytic_state','LR'),('n16_inverse','L'),('n16_inverse','R'),('n16_proxy','L'),('n16_proxy','R'),('assemble','LR'),('bound','LR')]
modes=['nul_denied','first_query','both_queries','abort_tree','test']+['fault_'+t+'_'+f for t in ('reserve','return') for f in ('write','truncated','readback','collision','lost')]+['normal_tree','short','tree']
def hashobj(o):return dig(json.dumps(o,separators=(',',':')).encode()).lower()
for folder,gate in [(v/'debug02','release'),(fo,'verified')]:
 rid=folder.name;label=folder.relative_to(d).as_posix()
 jj=jl(folder/'journal.jsonl');g=j(d/(gate+'.json'));b=jj[0];er=j(folder/'empty_result.json')
 assert b['authorization']==fr['JP'] and b['freeze_sha']==sha(v/'freeze.json').lower()==g['sha']
 assert all(x['program']==sha(v/'supervisor.py').lower() for x in jj)
 assert g['events']==len(jj) and g['head']==out['chains'][rid]['head'] and g['journal']==sha(folder/'journal.jsonl').lower()
 assert g['elapsed_ns']==out['chains'][rid]['elapsed_ns'] and er['previous']==jj[-1]['previous']
 assert er['passed']==modes==g['cases']==b['planned'] and not any(er[k] for k in ['stop','real_slots','real_primitives','LP','roots','CAD','G0_release'])
 assert [x['unit'].split('.')[-1] for x in jj if x['event']=='unit']==modes
 tests=out['checks'][rid]={}
 def hits(name):return [x for x in rec if x['event']==name]
 def one(name):
  x,=hits(name)
  return x
 for mode in modes:
  slot=rid+'.empty.'+mode;rec=[x for x in jj if x['unit']==slot];here=folder/mode
  u=one('unit');end=one('tree_empty');seal=one('sealed');D=u['deadline'];ct=end['confirmed_ns']
  assert D==min(u['start']+120000000000,u['parent_limit'],b['stage_limit'],b['total_limit'])==u['start']+(13 if mode=='short' else 120)*10**9
  assert u['due']==D-7000000000 and ct<=end['ns']<=seal['ns']<D
  pp=end['processes'];n=1+int(mode in ('abort_tree','normal_tree','tree','short'))
  assert end['ids']==one('census_before_check')['ids']==[] and end['account']==one('census_before_check')['account']
  assert (end['account']['active'],end['account']['bytes'],end['account']['total'],len(pp))==(0,48,n,n)
  assert {(x['pid'],x['creation']) for x in hits('created_suspended')+hits('descendant')}=={(p['pid'],p['created']) for p in pp}
  assert len(hits('handle_exit'))==n
  if n==2:assert set(hits('tree_check')[-1]['ids'])=={p['pid'] for p in pp} and one('ready_from_worker')['child']==one('descendant')['pid']
  normal=mode in ('test','normal_tree','nul_denied')
  assert len(hits('termination_issued'))==len(end['termination'])==int(not normal)
  req=None
  if not normal:
   term=end['termination'][0];req=term['request_ns']
   assert all(one('termination_issued')[k]==v0 for k,v0 in term.items()) and term['result']==1 and term['winerr']==0
   assert u['start']<=req<=term['api_return_ns']<=ct and req<=D-5000000000
   if mode in ('short','tree'):assert req>=u['due']
  pr=[x for x in rows(af(3)) if x['运行']==label and x['场景']==mode]
  assert len(pr)==n
  for p in pp:
   assert any(all(x[k]==val for k,val in p.items()) for x in hits('handle_exit'))
   assert p['observed_ns']<=ct and p['exit']==(0 if normal else 123),(mode,p)
   assert any([int(x[k]) for k in ('PID','创建标识_FILETIME','退出码','退出观察ns','归零确认ns','截止ns')]==[*[p[k] for k in ('pid','created','exit','observed_ns')],ct,D] for x in pr)
  cr,=[x for x in rows(af(2)) if x['运行']==label and x['场景']==mode]
  assert [int(cr[k]) for k in ('流水起','流水止','启动','确认返回','退出确认ns','有效截止ns','单元封账ns')]==[u['seq'],seal['seq'],end['starts'],end['returns'],ct,D,seal['ns']]
  assert cr['终止请求ns']==str(req or '')
  assert len(hits('first_query_injected'))==int(mode in ['first_query','both_queries']) and len(hits('cleanup_query_injected'))==int(mode=='both_queries')
  if mode=='nul_denied':one('nul_denied_as_expected')
  tests[mode]=dict(pids=n,request_to_zero_ns=ct-req if req else None,zero_to_deadline_ns=D-ct,starts=end['starts'],ack=end['returns'])
  assert sha(here/'stderr.txt').lower()==end['stderr_sha']
  if mode.startswith('fault_'):
   _,step,fault=mode.split('_');inj=one('injected_failure');guard=one('fault_guard_verified')
   assert (inj['step'],inj['fault'],inj['permit_sent'],inj['subsequent_permit'],guard['next_permit'])==(step,fault,False,False,False)
   assert end['starts']==len(hits('native_start'))==(2 if step=='return' else 0) and end['returns']==guard['acknowledged']==0
   assert guard['in_flight']==[x['op_id'] for x in hits('native_start')]
   assert not any(x['seq']>inj['seq'] for x in hits('reserve')+hits('native_start')+hits('return'))
   art=here/inj['artifact']
   if fault=='collision':assert not art.exists() and not inj['persisted']
   else:
    assert sha(art).lower()==inj['persisted']
    if fault=='write':assert not art.stat().st_size
    elif fault=='truncated':assert json.loads(art.read_bytes()+b'}')['op_id']
    else:assert j(art)['op_id']
   frow,=[x for x in rows(af(4)) if x['运行']==label and x['故障环节']==step and x['注入']==fault]
   assert int(frow['流水序号'])==inj['seq'] and frow['后继许可']=='False' and frow['故障文件摘要']==(inj['persisted'] or '')
  if mode!='test':continue
  assert end['starts']==end['returns']==len(hits('reserve'))==len(hits('native_start'))==len(hits('return'))==31
  assert len(hits('body_blocked'))==25 and all(x['delta']==0 for x in hits('body_blocked')) and len(hits('blocked'))==27
  assert one('raw_durable')['output_sha']==one('raw_preserved')['output_sha']==sha(here/'raw_dry.json').lower() and j(here/'raw_dry.json')=={'normal':['left','right'],'passed':False}
  assert collections.Counter(x['reason'] for x in hits('blocked'))=={'replay':1,'quota':5,'order/key/hash/parent/limit':21}
  assert [(x['kind'],x['tag']) for x in hits('native_start')]==plan
  assert len({x['op_id'] for x in hits('reserve')})==31
  stack=[slot];pending=None
  for x in rec:
   ev=x['event'];op=x['op_id']
   if ev in ['reserve','return']:
    path=here/(ev+'_'+op+'.json')
    assert sha(path).lower()==x['durable_sha'] and all(x[k]==val for k,val in j(path).items())
   if ev=='reserve':
    idx=int(op.split('.')[-1])-1;kind,tag=plan[idx]
    assert not pending and (kind,tag,31-idx,30-idx,stack[-1])==(x['kind'],x['tag'],x['before'],x['after'],x['parent'])
    assert x['input_sha']==hashobj([kind,tag,idx,'EMPTY/'+rid+'/test',slot,stack[-1],[]])
    pending=x
   elif ev=='native_start':
    assert pending['op_id']==op and pending['input_sha']==x['input_sha']
    stack.append(op);pending=None
   elif ev=='return':
    assert stack.pop()==op and x['output_sha']==hashobj([op,x['kind'],x['tag'],{}])
  assert stack==[slot] and pending is None
start=j(d/'clock.json')['start']
prior=[j(r1/'stop.json')['account']['ns']-jl(r1/'journal.jsonl')[0]['start'],jl(r2/'journal.jsonl')[-1]['ns']-jl(r2/'journal.jsonl')[0]['start']]
assert prior==J[0]['old_snapshot_ns'] and sum(prior)+J[0]['extra_ns']==90000000000
assert start==receipt['clock_start_ns']==J[0]['clock_start']
assert j(fo/'close.json')['after_flush_ns']==receipt['after_formal_flush_ns']==receipt['review_cutoff_ns']-receipt['after_formal_through_package_ns']
assert receipt['review_cutoff_ns']-start+90000000000==receipt['cumulative_including_guard_ns']==404739110100
out['cutoff_ns_including_guard']=receipt['cumulative_including_guard_ns']
assert len({(x['PID'],x['创建标识_FILETIME']) for x in rows(af(3)) if x['运行']=='formal'})==22
first=jl(r1/'journal.jsonl')[0];second=jl(r2/'journal.jsonl')[0]
assert all('time.perf_counter_ns' in rd(p/'supervisor.py') for p in [w,w2,v])
assert first['deadline']==first['start']+900000000000
points={'formal_begin':J[0]['start'],'tree_start':next(x['start'] for x in J if x['event']=='unit' and x['unit']=='formal.empty.tree'),'tree_zero':next(x['confirmed_ns'] for x in J if x['event']=='tree_empty' and x['unit']=='formal.empty.tree'),'formal_flushed':receipt['after_formal_flush_ns'],'receipt':receipt['review_cutoff_ns']}
out['continuous_ns_from_run01']={key:t-first['start'] for key,t in points.items()}
out['stage_deadlines_ns']=[x['deadline'] for x in (first,second,J[0])]
out['total_deadlines_ns']=[first['total'],second['total_limit'],J[0]['total_limit']]
out['cutoff_gap_ns']=out['continuous_ns_from_run01']['receipt']-out['cutoff_ns_including_guard']
assert out['cutoff_gap_ns']==J[0]['deadline']-first['deadline']==J[0]['total_limit']-first['total']
print(json.dumps(out,ensure_ascii=False,indent=2))