"""Offline data tests only. No import of the subject, subprocess, Win32 or launcher."""
from pathlib import Path
import ast, hashlib, json, copy, itertools
here=Path(__file__).resolve().parent
def require(ok,label):
 if not ok:raise AssertionError(label)
def E(x):return json.dumps(x,sort_keys=True,separators=(',',':')).encode()
def clock():
 global t
 t+=1
 return t
class Read:
 def count(self,job):return self.account
 def members(self,job):
  if self.ids is None:raise RuntimeError('partial data')
  return self.ids
read=Read()
def check(ok,label):
 if not ok:raise ValueError(label)
env={'j':read,'clock':clock,'check':check,'E':E}
files=json.loads((here/'04_program.json').read_bytes())
asts={}
for name,h in files.items():
 data=(here/'03_program'/name).read_bytes()
 require(hashlib.sha256(data).hexdigest()==h,name)
 asts[name]=ast.parse(data)
 compile(data,name,'exec')
selected=[]
for name in ['winwatch.py','evidence.py']:
 for node in asts[name].body:
  if (isinstance(node,ast.FunctionDef) and node.name in ('observe_census','check_censuses')) or (
     isinstance(node,ast.Assign) and isinstance(node.targets[0],ast.Name) and node.targets[0].id=='BOSS_FLAGS'):
   selected.append(node)
require(len(selected)==3,'offline extraction')
for n in ast.walk(ast.Module(body=selected,type_ignores=[])):
 if isinstance(n,ast.Call):
  require(ast.unparse(n.func) in ('j.members','j.count','clock','repr','sorted','x','len','set','enumerate','dict','all','ValueError','E','check','events.append','expected.values','handles.values','identities.items','tests.items','ids.values',"outside['exits'].values()".rstrip('()')),'unexpected call '+ast.unparse(n.func))
exec(compile(ast.Module(body=selected,type_ignores=[]),'pure-data','exec'),env)
take=env['observe_census'];verify=env['check_censuses']
require(env['BOSS_FLAGS']==0x8000C,'boss flags')
call,=[n for n in ast.walk(asts['winwatch.py']) if isinstance(n,ast.Call) and ast.unparse(n.func)=='createproc']
require(ast.unparse(call.args[5])=='BOSS_FLAGS' and ast.unparse(call.args[4])=='False','flag binding')
checks=[]
def snap(total,active,pids,term=0):
 read.account=dict(total=total,active=active,bytes=48,terminated=term)
 read.ids=pids
def valid(roles):
 global t
 t=0
 members={};events=[]
 for k,r in enumerate(roles,1):
  members[r]=dict(pid=k+10,created=100+k,observed=clock())
  snap(k,k,list(range(10+k,10,-1)))
  take(None,dict(members),members,events,r)
 exits={r:dict(at=clock()) for r in reversed(roles)}
 snap(len(roles),0,[])
 final=take(None,dict(members),members,events,'exit',True)
 return dict(members=members,events=events,final_snapshot=final,account=final[3],ids=final[2],exits=exits,confirmed=clock())
for slot,roles in [('P01',['boss','worker']),('P02',['boss','worker','child'])]:
 result=valid(roles);verify(result,slot,0,100)
 checks.append(slot+' valid live + exit')
 for key,fn in [
  ('wrong cumulative',lambda d:d['events'][1][3].update(total=3)),
  ('unexpected pid',lambda d:d['events'][1][2].__setitem__(0,99)),
  ('missing sample',lambda d:d['events'].pop(0)),
  ('changed creation',lambda d:d['members']['worker'].update(created=0)),
  ('old flags',lambda d:d['events'][0][4].update(flags=0x8080004)),
  ('wrong phase',lambda d:d['events'][1][4].update(phase='other')),
  ('deadline',lambda d:d.update(confirmed=100)),
  ('invalid order',lambda d:d['events'][1][4].update(counted=0)),
  ('residual pid on exit',lambda d:d['final_snapshot'][2].append(10)),
  ('wrong total on exit',lambda d:d['final_snapshot'][3].update(total=9))]:
  x=copy.deepcopy(result);fn(x)
  try:verify(x,slot,0,100)
  except ValueError:checks.append(slot+' rejected '+key)
  else:raise AssertionError(key)
members=valid(['boss','worker'])['members']
for label,total,active,pids,term,failed,end in [
 ('cumulative only',3,2,[11,12],0,['total'],False),
 ('extra member',3,3,[11,12,13],0,['total','active','length','pids'],False),
 ('active only',2,1,[11,12],0,['active'],False),
 ('missing',2,2,[11],0,['length','pids'],False),
 ('duplicate',2,2,[11,11],0,['pids'],False),
 ('substitution',2,2,[11,13],0,['pids'],False),
 ('limit violation',2,2,[11,12],1,['terminated'],False),
 ('terminal 3 v 2',3,0,[],0,['total'],True),
 ('read error',2,2,None,0,None,False)]:
 snap(total,active,pids,term);events=[]
 try:take(None,dict(members),members,events,'exit' if end else 'worker',end)
 except (ValueError,RuntimeError):
  require(len(events)==1 and events[0][2]==pids and events[0][3]==read.account,label)
  require((events[0][0]=='census_error' and 'partial data' in events[0][4]['error']) if failed is None else
          (events[0][0]=='census_rejected' and events[0][4]['failed']==failed),label)
  checks.append('snapshot retained '+label)
 else:raise AssertionError(label)
cases=0;accepted=0
for final,total,active,n,term in itertools.product([False,True],range(5),range(5),range(4),range(2)):
 for ids in itertools.product([11,12,13],repeat=n):
  snap(total,active,list(ids),term);log=[]
  target=total==2 and not term and ((final and active==0 and not ids) or
       (not final and active==2 and ids in ((11,12),(12,11))))
  try:take(None,dict(members),members,log,'exit' if final else 'worker',final)
  except ValueError:
   require(len(log)==1 and log[0][0]=='census_rejected','trace lost')
   ok=False
  else:ok=True
  require(target==ok,'exhaustive comparison')
  cases+=1;accepted+=int(ok)
print(json.dumps(dict(source_files=len(files),targeted=len(checks),cases=checks,enumerated=cases,accepted=accepted,rejected=cases-accepted,formal_runs=0,win32_jobs=0),indent=1))
