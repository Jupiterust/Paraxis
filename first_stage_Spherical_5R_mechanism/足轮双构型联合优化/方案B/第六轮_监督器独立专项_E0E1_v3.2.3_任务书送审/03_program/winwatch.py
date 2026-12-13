"""One disposable outer Job per approved unit. Observer is outside the Job."""
import msvcrt,os,sys,time,threading,subprocess
import ctypes as c
import jobguard as j
from protocol import demand,clock,enc,store,sha
P=j.P;U=j.U;Z=c.c_size_t;B=j.w.BOOL
api=j.api
createproc=api("CreateProcessW",B,c.c_wchar_p,P,P,P,B,U,P,c.c_wchar_p,P,P)
init=api("InitializeProcThreadAttributeList",B,P,U,U,P)
update=api("UpdateProcThreadAttribute",B,P,U,Z,P,Z,P,P)
delete=api("DeleteProcThreadAttributeList",None,P)
start_thread=api("ResumeThread",U,P)
included=api("IsProcessInJob",B,P,P,P)
image=api("QueryFullProcessImageNameW",B,P,U,P,P)
perf=api("QueryPerformanceFrequency",B,P)
nt=c.WinDLL('ntdll')
queryproc=nt.NtQueryInformationProcess
queryproc.argtypes=[P,U,P,U,P];queryproc.restype=c.c_long
bootinfo=nt.NtQuerySystemInformation
bootinfo.argtypes=[U,P,U,P];bootinfo.restype=c.c_long
class Startup(c.Structure):
 _fields_=[('cb',U),('strings',P*3),('dwords',U*8),('w',c.c_ushort*2),('extra',P),('std',P*3)]
class Extended(c.Structure):_fields_=[('base',Startup),('attrs',P)]
class Info(c.Structure):_fields_=[('proc',P),('thread',P),('pid',U),('tid',U)]
class Unicode(c.Structure):_fields_=[('n',c.c_ushort),('cap',c.c_ushort),('address',P)]
def domain():
 q=c.c_int64();j.ok(perf(c.byref(q)))
 b=c.create_string_buffer(128)
 demand(bootinfo(90,b,len(b),None)==0 and any(b.raw[:16]),'boot id')
 demand([c.sizeof(x) for x in (Startup,Extended,Info,j.Accounting,j.Limits)]==[104,112,24,48,144],'ABI')
 demand(Startup.dwords.offset+7*c.sizeof(U)==60 and Startup.std.offset==80,'STARTUPINFO ABI')
 demand(q.value==10000000,'frequency')
 return dict(boot_id=b.raw[:16].hex(),frequency=q.value,clock=time.get_clock_info('perf_counter').implementation)
def metadata(h,job,pid,parent,argv):
 flag=B();j.ok(included(h,job,c.byref(flag)));demand(flag.value,'outside job')
 basic=(Z*6)();n=U()
 demand(queryproc(h,0,basic,c.sizeof(basic),c.byref(n))==0 and basic[4]==pid and basic[5]==parent,'lineage')
 p=c.create_unicode_buffer(32768);size=U(len(p))
 j.ok(image(h,0,p,c.byref(size)))
 demand(os.path.samefile(p.value,sys.executable),'executable')
 buf=c.create_string_buffer(131072)
 demand(queryproc(h,60,buf,len(buf),c.byref(n))==0,'command query')
 line=Unicode.from_buffer(buf)
 demand(line.n%2==0 and c.addressof(buf)<=line.address<=c.addressof(buf)+len(buf)-line.n,'command bounds')
 cmd=c.wstring_at(line.address,line.n//2)
 demand(cmd==subprocess.list2cmdline(argv),'command')
 return dict(pid=pid,parent=parent,created=j.birth(h),image=p.value,command=cmd,observed=clock())
def publish(p,obj):
 tmp=p.with_suffix('.tmp');store(tmp,enc(obj));tmp.rename(p)
# No console for boss. Keep the suspended start and atomic Job-list attachment.
# The worker already receives explicit stdin/stdout/stderr through Guard.spawn.
BOSS_FLAGS=0x00080000 | 0x00000004 | 0x00000008
def new_process(job,argv,cwd,stdio):
 # Only these three handles may cross the process boundary. Never the Job.
 n=Z();init(None,2,0,c.byref(n));demand(n.value>0,'attr size')
 mem=c.create_string_buffer(n.value);j.ok(init(mem,2,0,c.byref(n)))
 try:
  jobs=(P*1)(job)
  j.ok(update(mem,0,0x2000D,jobs,c.sizeof(jobs),None,None))
  raw=[msvcrt.get_osfhandle(f.fileno()) for f in stdio]
  demand(len(set(raw))==len(raw)==3 and job not in raw and
         all(h>0 and not os.get_handle_inheritable(h) for h in raw),'stdio handles')
  std=(P*3)(*raw)
  for h in raw:os.set_handle_inheritable(h,True)
  j.ok(update(mem,0,0x20002,std,c.sizeof(std),None,None))
  si=Extended();si.base.cb=c.sizeof(si);si.attrs=c.addressof(mem)
  si.base.dwords[7]=0x100 # STARTF_USESTDHANDLES
  si.base.std=std
  pi=Info();cmd=c.create_unicode_buffer(subprocess.list2cmdline(argv))
  j.ok(createproc(sys.executable,cmd,None,None,True,BOSS_FLAGS,None,str(cwd),c.byref(si),c.byref(pi)))
  return pi
 finally:delete(mem)
def observe_census(job,handles,identities,events,phase,final=False):
 # Do not do file I/O or open unrecognised PIDs on the emergency path.
 # The existing outer abort path writes events to both failed.json copies.
 expected={r:[m['pid'],m['created']] for r,m in identities.items()}
 want=[] if final else sorted(x[0] for x in expected.values())
 info=dict(phase=phase,started=clock(),flags=BOSS_FLAGS,expected=expected,
           handles=sorted(handles),want=want,failed=[])
 a=None;m=None
 try:
  a=j.count(job)
  info['counted']=clock()
  m=j.members(job)
  info['listed']=clock()
 except BaseException as exc:
  info['error']=repr(exc)
  events.append(['census_error',clock(),m,a,info])
  raise
 n=len(handles)
 tests={'handles':set(handles)==set(identities),'unique':len(set(x[0] for x in expected.values()))==n,
        'total':a['total']==n,'active':a['active']==len(want),'length':len(m)==len(want),
        'pids':sorted(m)==want,'terminated':a['terminated']==0}
 info['failed']=[k for k,ok in tests.items() if not ok]
 info['additional']=sorted(set(m)-set(want))
 info['missing']=sorted(set(want)-set(m))
 row=['final' if final else 'live',clock(),m,a,info]
 if info['failed']:
  row[0]='census_rejected'
  events.append(row)
  raise ValueError(('census',phase,info['failed']))
 if not final:events.append(row)
 return row
def watch(base,argv,childcmd,worker,deadline,lead,events):
 due=deadline-lead;job=j.ok(j.create(None,None));handles={};identities={};exits={}
 done=threading.Event();expired=threading.Event();mu=threading.Lock()
 def fire(reason):
  with mu:
   expired.set()
   try:events.append(['terminate',reason,clock(),j.kill(job,173),clock()])
   finally:
    for role,h in list(handles.items()):
     if j.wait(h,0)!=0:events.append(['direct',role,clock(),j.terminate(h,174),clock()])
 def alarm():
  while not done.wait(max(0,(due-clock())/1e9)):
   if clock()>=due:fire('lead');return
 def check():
  demand(clock()<due and not expired.is_set(),'outer deadline')
 timer=threading.Thread(target=alarm,daemon=True)
 try:
  check();timer.start()
  lim=j.Limits();lim.flags=0x2008;lim.max=2+int(bool(childcmd))
  j.ok(j.setinfo(job,9,c.byref(lim),c.sizeof(lim)))
  r=j.Limits();n=U();j.ok(j.query(job,9,c.byref(r),c.sizeof(r),c.byref(n)))
  demand(r.flags&0x3808==0x2008 and r.max==lim.max and j.count(job)['total']==0,'outer limits')
  check();pi=None
  try:
   with open(os.devnull,'rb') as sin,open(os.devnull,'wb') as sout,(base/'boss.stderr.bin').open('xb',buffering=0) as err:
    st=os.fstat(err.fileno());boss_id=[st.st_dev,st.st_ino]
    check();pi=new_process(job,argv,base,(sin,sout,err))
    handles['boss']=pi.proc
   identities['boss']=metadata(pi.proc,job,pi.pid,os.getpid(),argv)
   observe_census(job,handles,identities,events,'boss');check();demand(start_thread(pi.thread)==1,'resume supervisor')
  finally:
   if pi is not None:j.ok(j.close(pi.thread))
  import json
  for role,cmd,parent in [('worker',worker,'boss'),('child',childcmd,'worker')]:
   if not cmd:continue
   ready=base/(role+'.ready')
   while not ready.exists():
    check();demand(j.wait(pi.proc,3)==258,'supervisor vanished')
   pid=json.loads(ready.read_bytes())['pid']
   demand(pid in j.members(job),'member')
   h=j.ok(j.op(0x101401,False,pid))
   # No direct termination authority until IsProcessInJob has confirmed the generation.
   try:identities[role]=metadata(h,job,pid,identities[parent]['pid'],cmd)
   except BaseException:j.close(h);raise
   handles[role]=h;observe_census(job,handles,identities,events,role);check()
   publish(base/(role+'.ok'),dict(pid=pid))
  for role in reversed(handles):
   h=handles[role]
   while j.wait(h,5)==258:check()
   check();rc=U();j.ok(j.status(h,c.byref(rc)))
   ts=[c.c_uint64() for _ in range(4)]
   j.ok(j.times(h,*[c.byref(x) for x in ts]))
   exits[role]=dict(created=ts[0].value,ended=ts[1].value,code=rc.value,at=clock())
   demand(j.wait(h,0)==0 and rc.value==0 and ts[0].value==identities[role]['created'] and ts[1].value,'exit')
  a=j.count(job)
  while a['active']:
   check();time.sleep(.002);a=j.count(job)
  last=observe_census(job,handles,identities,events,'exit',True)
  order=[x['ended'] for x in exits.values()]
  demand(all(a<b for a,b in zip(order,order[1:])),'exit order')
  check()
  return dict(boss_stderr_id=boss_id,members=identities,exits=exits,account=last[3],ids=last[2],final_snapshot=last,events=events,confirmed=clock())
 except BaseException:
  fire('abort')
  for role,h in handles.items():events.append(['wait',role,j.wait(h,500),clock()])
  try:
   while clock()<deadline and j.count(job)['active']:time.sleep(.002)
   events.append(['abort_census',clock(),j.count(job),j.members(job),identities,exits])
  except BaseException as exc:events.append(['unknown',repr(exc)])
  raise
 finally:
  done.set()
  if timer.ident:timer.join()
  closed=[j.close(h) for h in handles.values()];closed.append(j.close(job))
  demand(all(closed),'close handles')
  if expired.is_set():events.append(['closed_after_stop',clock()])
  if expired.is_set() and sys.exc_info()[0] is None:raise TimeoutError('outer stopped')
