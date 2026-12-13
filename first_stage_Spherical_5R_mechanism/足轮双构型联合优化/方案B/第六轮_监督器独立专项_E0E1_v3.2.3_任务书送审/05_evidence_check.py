"""Pure data only. Extract selected definitions. No subject import or real handles."""
import ast,hashlib,json,io,types
from pathlib import Path
root=Path(__file__).resolve().parent
defs={}
for key in ['evidence','runner','winwatch','jobguard','worker']:
 src=(root/'03_program'/(key+'.py')).read_bytes()
 assert hashlib.sha256(src).hexdigest()==json.loads((root/'04_program.json').read_bytes())[key+'.py']
 defs[key]=ast.parse(src)
def sn(k,n):
 return next(v for v in ast.walk(defs[k]) if isinstance(v,ast.FunctionDef) and v.name==n)
def ordered(k,n,*items):
 text=ast.unparse(sn(k,n));i=0
 for word in items:i=text.index(word,i)+len(word)
ordered('winwatch','new_process','init(mem, 2','131085, jobs','set_handle_inheritable','131074, std','dwords[7] = 256','si.base.std = std','createproc(sys.executable, cmd, None, None, True, BOSS_FLAGS')
ordered('winwatch','watch',"boss.stderr.bin","new_process(job, argv, base, (sin, sout, err))","metadata(pi.proc","start_thread(pi.thread)")
ordered('worker','isolated',"child.stderr.bin","sys.addaudithook","stderr=child_err","p.communicate","child_err.closed","child_stream=child_stream")
ordered('runner','active','prefix_only=True',"a.pair('P01.release'","a.both('P01.release')","a.pair(slot + '.root'","winwatch.watch(","finish_stderr(f, spec, obs)","evidence.unit(","a.pair(slot + '.audit'","a.pair(slot + '.close'","result = evidence.batch(")
ordered('evidence','unit','check_inner(','boss fd2','check_streams(','stderr_sha=stream_hash','artifact_hashes=inventory(f)')
ordered('evidence','batch','if prefix_only','P01.release','result = unit(','stderr before close','unit replay')
# Isolated namespace with no imports or external storage.
ns=dict(json=json,hashlib=hashlib)
pure=[sn('evidence',n) for n in ['check','E','H','strict','read','check_inner','check_streams']]
collect=sn('runner','finish_stderr')
assert len([a for a in ast.walk(collect) if isinstance(a,ast.ImportFrom)])==1
collect.body=[s for s in collect.body if not isinstance(s,ast.ImportFrom)]
mod=ast.Module(pure+[collect],[])
assert not any(isinstance(t,(ast.Import,ast.ImportFrom)) for t in ast.walk(mod))
exec(compile(mod,'pure-definitions','exec'),ns)
E,H=ns['E'],ns['H']
class Mem:
 def __init__(self,name=''):self.name=name
 def __truediv__(self,k):return Mem(k)
 def is_file(self):return self.name in data
 def exists(self):return self.is_file()
 def is_symlink(self):return False
 def absolute(self):return self
 def resolve(self):return self
 def read_bytes(self):return data[self.name]
 def open(self,mode,buffering):
  assert mode=='r+b' and buffering==0
  class Handle(io.BytesIO):
   def fileno(inner):return self.name
  return Handle(self.read_bytes())
def store(p,b):
 assert not p.exists()
 data[p.name]=b
def stat(k):
 return types.SimpleNamespace(st_dev=1,st_ino=inodes[k],st_size=len(data[k]))
ns.update(os=types.SimpleNamespace(fsync=lambda k:None,fstat=stat),clock=lambda:next(ticks),enc=E,demand=ns['check'],store=store)
f=Mem()
def setup(dual):
 global ticks,data,inodes,spec,obs,lines,ex,witness,receipt
 ticks=iter(range(70,99));data={};inodes={}
 spec=dict(slot='P02' if dual else 'P01',run='synthetic',key='empty',version='3.2.3')
 obs=dict(members={},exits={},confirmed=65,boss_stderr_id=[1,10])
 for i,(role,path) in enumerate([('boss','boss.stderr.bin'),('worker','inner/stderr.txt'),('child','child.stderr.bin')][:2+dual]):
  obs['members'][role]=dict(pid=10+i,created=40+i,observed=10+i*10,parent=9+i)
  obs['exits'][role]=dict(created=40+i,at=60-i,code=0)
  data[path]=b'';inodes[path]=10+i
 witness=[dict(stderr_id=[1,11]),dict(child_stream=dict(pid=12,file_id=[1,12],closed=True,length=0) if dual else None)]
 lines=[]
 def log(event,ns,**kw):lines.append(dict(event=event,ns=ns,**kw))
 def count(n,a):return dict(active=a,total=n,terminated=0,bytes=48)
 log('armed',11,initial=count(0,0));log('created_suspended',12,pid=11,creation=41,stderr_id=[1,11])
 log('assigned',13,pid=11);log('tree_check',14,ids=[11],account=count(1,1))
 log('resumed',15,pid=11);log('hello',16,who=dict(pid=11))
 if dual:
  log('descendant',21,pid=12,parent=11,creation=42);log('tree_check',22,ids=[12,11],account=count(2,2))
 log('tree_close',55)
 exits=[dict(pid=11+i,created=41+i,initial=41+i,joined=True,exit=0,observed_ns=42+i) for i in range(1+dual)]
 final=dict(ids=[],account=count(1+dual,0),expected=1+dual,at=47)
 ex=dict(exits=exits,census=final,termination=[],evidence=dict(census=final,exits=exits,errors=[],receipts=[],confirmed_ns=50))
 ns['finish_stderr'](f,spec,obs)
 receipt=json.loads(data['stderr.complete.json'])
def test():
 ns['check_inner'](lines,ex,obs,90)
 assert ns['check_streams'](f,spec,obs,lines,witness,100)==H(data['stderr.complete.json'])
results=[]
def reject(name,change,dual=True):
 setup(dual)
 change()
 if 'stderr.complete.json' in data:data['stderr.complete.json']=E(receipt)
 try:test()
 except (ValueError,KeyError) as exc:
  results.append([name,str(exc)]);return
 raise AssertionError(name)
for dual in (False,True):
 setup(dual);test()
 for role,r in receipt['streams'].items():
  assert r['eof'] is True and r['length']==0 and r['sha256']==H(b'')
  key=spec['slot']+'/'+role+'/'
  reject(key+'missing',lambda:data.pop(r['path']),dual)
  def noise():
   data[r['path']]=b'X'
   receipt['streams'][role].update(length=1,sha256=H(b'X'))
  reject(key+'nonempty with matching hash',noise,dual)
  for k,v in [('pid',99),('created',999),('eof',False),('length',1),('sha256','x'),('file_id',[1,77]),('path','other'),('begin',61),('done',100)]:
   reject(key+k,lambda:receipt['streams'][role].update({k:v}),dual)
 for k in ['run','slot','version','key']:reject(spec['slot']+'/'+k,lambda:receipt.update({k:'bad'}),dual)
 reject('no receipt',lambda:data.pop('stderr.complete.json'),dual)
 reject('worker fd2',lambda:witness[0].update(stderr_id=[1,99]),dual)
 for n in range(1+dual):
  ix=[3,7][n]
  reject('missing scan '+str(n),lambda:lines.pop(ix),dual)
  reject('duplicate pid '+str(n),lambda:lines[ix].update(ids=[11,11]),dual)
  reject('wrong prefix '+str(n),lambda:lines[ix].update(ids=[10]+[11]*n),dual)
  for field in ('active','total','terminated','bytes'):
   reject('scan '+str(n)+'/'+field,lambda:lines[ix]['account'].update({field:10}),dual)
 reject('exit generation',lambda:ex['exits'][0].update(created=42),dual)
 reject('terminal count',lambda:ex['census']['account'].update(terminated=1),dual)
reject('wrong parent',lambda:lines[6].update(parent=13))
reject('wrong worker generation',lambda:lines[1].update(creation=42))
reject('wrong child generation',lambda:lines[6].update(creation=41))
reject('unexpected child',lambda:data.update({'child.stderr.bin':b''}),False)
reject('child still open',lambda:witness[-1]['child_stream'].update(closed=False))
reject('wrong child',lambda:witness[-1]['child_stream'].update(pid=13))
reject('wrong first scan time',lambda:lines[3].update(ns=19))
reject('wrong last scan time',lambda:lines[7].update(ns=33))
print(json.dumps(dict(mode='pure memory',positive=2,negative=len(results),rejections=results,formal_runs=0,jobs=0),indent=1))
