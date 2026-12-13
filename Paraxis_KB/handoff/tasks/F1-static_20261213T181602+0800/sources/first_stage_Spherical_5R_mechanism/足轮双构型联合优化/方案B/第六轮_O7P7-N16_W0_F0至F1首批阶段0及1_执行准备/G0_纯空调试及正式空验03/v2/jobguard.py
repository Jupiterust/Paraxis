"""Windows job supervision, fail closed. No study imports."""
import ctypes as c, time, threading, subprocess, sys
from ctypes import wintypes as w
now=time.perf_counter_ns
DLL=c.WinDLL("kernel32",use_last_error=True)
P=c.c_void_p
U=w.DWORD
def api(name,ret,*args):
 f=getattr(DLL,name);f.restype=ret;f.argtypes=args;return f
create=api("CreateJobObjectW",P,P,P)
query=api("QueryInformationJobObject",w.BOOL,P,c.c_int,P,U,P)
setinfo=api("SetInformationJobObject",w.BOOL,P,c.c_int,P,U)
assign=api("AssignProcessToJobObject",w.BOOL,P,P)
close=api("CloseHandle",w.BOOL,P)
kill=api("TerminateJobObject",w.BOOL,P,U)
terminate=api("TerminateProcess",w.BOOL,P,U)
status=api("GetExitCodeProcess",w.BOOL,P,P)
times=api("GetProcessTimes",w.BOOL,P,P,P,P,P)
wait=api("WaitForSingleObject",U,P,U)
op=api("OpenProcess",P,U,w.BOOL,U)
resume=c.WinDLL("ntdll").NtResumeProcess
resume.restype=c.c_long;resume.argtypes=[P]
class Accounting(c.Structure):
 _fields_=[(n,c.c_int64) for n in ('user','kernel','period_user','period_kernel')]+[(n,U) for n in ('page_faults','total','active','terminated')]
class Limits(c.Structure):
 _fields_=[('user',c.c_int64),('job',c.c_int64),('flags',U),('low',c.c_size_t),('high',c.c_size_t),('max',U),('mask',c.c_size_t),('priority',U),('sched',U),('io',c.c_uint64*6),('mem',c.c_size_t*4)]
class Members(c.Structure):
 _fields_=[('assigned',U),('listed',U),('ids',c.c_size_t*8)]
def ok(value):
 if not value:raise c.WinError(c.get_last_error())
 return value
def count(job):
 a=Accounting();n=U()
 ok(query(job,1,c.byref(a),c.sizeof(a),c.byref(n)))
 if n.value!=c.sizeof(a):raise ValueError(('accounting length',n.value))
 return dict(active=a.active,total=a.total,terminated=a.terminated,bytes=n.value)
def members(job):
 m=Members();n=U()
 ok(query(job,3,c.byref(m),c.sizeof(m),c.byref(n)))
 if m.assigned!=m.listed or m.listed>8:raise RuntimeError('partial job list')
 return list(m.ids[:m.listed])
def birth(h):
 t=[c.c_uint64() for _ in range(4)]
 ok(times(h,*[c.byref(x) for x in t]))
 return t[0].value
class Guard:
 def __init__(self,deadline,emit):
  self.emit=emit;self.job=ok(create(None,None));self.procs={};self.lock=threading.Lock()
  self.sent=[];self.assigned=False;self.done=threading.Event();self.deadline=deadline
  self.worker=None;self.p=None;self.timer=None
 def arm(self,due):
  assert c.sizeof(Accounting)==48 and Accounting.active.offset==40 and c.sizeof(Limits)==144
  limits=Limits();limits.flags=0x2000
  ok(setinfo(self.job,9,c.byref(limits),c.sizeof(limits)))
  back=Limits();n=U()
  ok(query(self.job,9,c.byref(back),c.sizeof(back),c.byref(n)))
  assert back.flags&0x2000 and not (back.flags&0x1800)
  self.emit('armed',flags=back.flags,account=count(self.job),offset=Accounting.active.offset,fire=due)
  def watchdog():
   while not self.done.wait(max(0,(due-now())/1e9)):
    if now()>=due:
     self.fire('watchdog');return
  self.timer=threading.Thread(target=watchdog,daemon=True);self.timer.start()
 def fire(self,reason):
  with self.lock:
   if self.sent:return
   ts=now()
   result=kill(self.job,123)
   err=0 if result else c.get_last_error()
   self.sent.append(dict(reason=reason,request_ns=ts,api_return_ns=now(),result=result,winerr=err))
   self.emit('termination_issued',**self.sent[-1])
   if not result or not self.assigned:
    for h,stamp in self.procs.values():
     if wait(h,0)!=0:terminate(h,123)
 def spawn(self,worker,err):
  self.p=p=subprocess.Popen([sys.executable,'-I','-S','-B','-X','utf8',str(worker)],creationflags=0x0000000C,stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=err,cwd=worker.parent)
  h=int(p._handle);self.worker=p.pid
  self.procs[p.pid]=(h,0)
  self.procs[p.pid]=(h,birth(h))
  self.emit('created_suspended',pid=p.pid,creation=self.procs[p.pid][1])
  with self.lock:
   if self.sent:raise TimeoutError('before job assignment')
   ok(assign(self.job,h));self.assigned=True
  self.emit('assigned',pid=p.pid)
  return p
 def verify(self):
  a=count(self.job);m=members(self.job)
  self.emit('tree_check',ids=m,account=a,registered=list(self.procs))
  assert a['active']==len(m)==len(self.procs) and set(m)==set(self.procs)
 def launch(self):
  with self.lock:
   if self.sent:raise TimeoutError('before resume')
   if resume(self.procs[self.worker][0])!=0:raise RuntimeError('resume')
  self.emit('resumed',pid=self.worker)
 def child(self,pid):
  assert pid not in self.procs and pid in members(self.job)
  handle=ok(op(0x1000|0x100000,False,pid))
  self.procs[pid]=(handle,birth(handle))
  self.emit('descendant',pid=pid,creation=self.procs[pid][1])
  self.verify()
 def finish(self,abnormal,inject_second=False):
  # termination must precede any query for exceptions
  if abnormal:self.fire('exception')
  codes=[];second=False
  try:
   if inject_second:
    try:raise c.WinError(24)
    except OSError as e:
     second=e.winerror==24
     self.emit('cleanup_query_injected',error=e.winerror,after_termination=bool(self.sent))
   for pid,(h,b) in self.procs.items():
    if wait(h,2000)!=0:
     self.fire('wait_failed')
     ok(wait(h,2500)==0)
    rc=U();ok(status(h,c.byref(rc)))
    assert b and birth(h)==b and rc.value!=259
    codes.append(dict(pid=pid,created=b,exit=rc.value,observed_ns=now()))
    self.emit('handle_exit',**codes[-1])
   if self.p:self.p.wait(timeout=1)
   # independent membership enumeration plus typed accounting
   limit=min(self.deadline,now()+2_000_000_000)
   while True:
    m=members(self.job);a=count(self.job)
    if not m and not a['active']:break
    if now()>=limit:raise TimeoutError('remaining members')
    time.sleep(.002)
   snap=now()
   self.emit('census_before_check',account=a,ids=m,registered=list(self.procs),processes=codes,at_ns=snap,termination=self.sent)
   assert a['total']==len(codes),(a,codes)
   assert not m and not a['active'] and snap<=self.deadline
   self.done.set()
   if self.timer:self.timer.join()
   return dict(termination=self.sent,confirmed_ns=now(),account=a,ids=m,processes=codes,second=second)
  finally:
   self.done.set()
   if self.timer:self.timer.join()
   if self.p:
    self.p.stdin.close();self.p.stdout.close()
   for pid,(h,b) in self.procs.items():
    if pid!=self.worker:close(h)
   ok(close(self.job))
