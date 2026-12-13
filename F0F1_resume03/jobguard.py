"""Windows job supervision, fail closed. No study imports."""
import os, ctypes as c, time, threading, subprocess, sys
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
 if m.assigned!=m.listed or m.listed>8:raise RuntimeError(('partial job list',m.assigned,m.listed,n.value,list(m.ids[:min(8,m.listed)])))
 return list(m.ids[:m.listed])
def birth(h):
 t=[c.c_uint64() for _ in range(4)]
 ok(times(h,*[c.byref(x) for x in t]))
 return t[0].value
from protocol import demand,GUARD
class Guard:
 def __init__(self,deadline,emit,lead=GUARD):
  self.deadline=deadline;self.due=deadline-max(lead,GUARD);self.emit=emit
  self.stop=threading.Event();self.done=threading.Event();self.mu=threading.RLock()
  self.closed=False;self.timer=None;self.job=None;self.p=None;self.members={};self.primary=None
  self.assigned=False;self.receipts=[];self.errors=[];self.exits=[];self.evidence=None
 def note(self,category,exc):
  self.errors.append((category,type(exc).__name__,now()))
 def check(self):
  demand(not self.stop.is_set() and now()<self.due,'closing or timeout')
 def arm(self):
  self.check()
  demand(c.sizeof(Accounting)==48 and Accounting.active.offset==40 and c.sizeof(Limits)==144,'ABI')
  self.job=ok(create(None,None))
  a=Limits();a.flags=0x2000|8;a.max=2
  ok(setinfo(self.job,9,c.byref(a),c.sizeof(a)))
  b=Limits();n=U()
  ok(query(self.job,9,c.byref(b),c.sizeof(b),c.byref(n)))
  demand(b.flags&0x3808==0x2008 and b.max==2,'breakaway')
  def timer():
   while not self.done.wait(max(0,(self.due-now())/1e9)):
    if now()>=self.due:
     self.fire('watchdog');return
  self.timer=threading.Thread(target=timer,daemon=True);self.timer.start()
  self.emit('armed',flags=b.flags,due=self.due,initial=count(self.job))
 def direct(self,pid,h):
  try:
   if wait(h,0)!=0:
    t=now();rc=terminate(h,123);err=0 if rc else c.get_last_error()
    self.receipts.append(('direct',pid,t,now(),rc,err))
    if not rc and wait(h,0)!=0:raise c.WinError(err)
  except BaseException as e:self.note('direct',e)
 def fire(self,reason):
  # No file, pipe or user callback on this path. Each call sweeps *current* handles.
  with self.mu:
   self.stop.set()
   if self.closed:return
   signalled=False
   if self.job:
    try:
     t=now();rc=kill(self.job,123);err=0 if rc else c.get_last_error()
     self.receipts.append(('job',reason,t,now(),rc,err))
     if not rc:raise c.WinError(err)
     signalled=True
    except BaseException as e:self.note('job',e)
   for pid,(h,_,joined) in tuple(self.members.items()):
    # Job termination is asynchronous. Joined handles get bounded
    # confirmation before direct fallback. Never forgive an API failure.
    if joined and signalled:
     t=now();result=wait(h,200)
     self.receipts.append(('post_job_wait',pid,t,now(),result))
     if result==0:continue
     if result!=258:self.note('post_job_wait',c.WinError(c.get_last_error()))
    self.direct(pid,h)
   if self.p is not None and self.p.pid not in self.members:
    self.direct(self.p.pid,int(self.p._handle))
 def spawn(self,worker,err):
  self.check()
  # Timer can fire during Popen. No resume allowed until identity + assignment.
  self.p=subprocess.Popen([sys.executable,'-I','-S','-B','-X','utf8',str(worker)],
     close_fds=True,creationflags=0x0000000C,cwd=worker.parent,stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=err)
  p=self.p;h=int(p._handle);pid=p.pid
  with self.mu:
   self.primary=pid;self.members[pid]=(h,0,False)
   if self.stop.is_set() or now()>=self.due:self.direct(pid,h)
   stamp=birth(h);self.members[pid]=(h,stamp,False)
   self.check()
  st=os.fstat(err.fileno())
  self.emit('created_suspended',pid=pid,creation=stamp,stderr_id=[st.st_dev,st.st_ino])
  with self.mu:
   self.check()
   ok(assign(self.job,h))
   self.assigned=True;self.members[pid]=(h,stamp,True)
   self.check()
  self.emit('assigned',pid=pid);self.verify()
  return p
 def verify(self):
  a=count(self.job);m=members(self.job)
  self.emit('tree_check',account=a,ids=m)
  demand(a['terminated']==0 and a['total']==a['active']==len(m)==len(self.members) and set(m)==set(self.members),'census')
 def launch(self):
  with self.mu:
   self.check();demand(self.assigned,'not in job')
   demand(resume(self.members[self.primary][0])==0,'resume')
   self.check()
  self.emit('resumed',pid=self.primary)
 def child(self,pid,parent):
  with self.mu:
   demand(parent==self.primary and len(self.members)==1 and pid not in self.members and pid in members(self.job),'unknown child')
   h=ok(op(0x1000|0x100000|0x0001,False,pid))
   self.members[pid]=(h,0,True)
   b=birth(h);self.members[pid]=(h,b,True)
   if self.stop.is_set() or now()>=self.due:self.fire('late descendant')
   self.check()
  self.emit('descendant',pid=pid,creation=b,parent=parent,access=0x101001);self.verify()
 def finish(self,abnormal):
  # Emergency cleanup never requires successful serialization or a healthy log.
  if abnormal or self.stop.is_set():self.fire('finally')
  if self.p is not None and self.p.pid not in self.members:
   self.note('registration_gap',RuntimeError())
   self.primary=self.p.pid;h=int(self.p._handle)
   self.members[self.primary]=(h,0,self.assigned);self.direct(self.primary,h)
  try:
   for pid,(h,b,joined) in list(self.members.items()):
    try:
     if wait(h,1200)!=0:
      self.fire('wait');self.direct(pid,h)
      demand(wait(h,1800)==0,'exit missing')
     r=U();ok(status(h,c.byref(r)));actual=birth(h)
     self.exits.append(dict(pid=pid,created=actual,initial=b,joined=joined,exit=r.value,observed_ns=now()))
     demand(actual==b and b and r.value!=259,'creation or status')
    except BaseException as e:
     self.note('handle_exit',e);self.direct(pid,h);self.fire('handle failure')
   if self.job:
    end=min(now()+1_500_000_000,self.deadline)
    while True:
     try:
      m=members(self.job);a=count(self.job)
      self.evidence=dict(ids=m,account=a,at=now(),expected=sum(int(x[2]) for x in self.members.values()))
      if not m and a['active']==0:break
     except BaseException as e:
      self.note('final_census',e);self.fire('no census')
      if now()>=end or sum(x[0]=='final_census' for x in self.errors)>=3:break
      continue
     self.fire('remaining')
     if now()>=end:self.note('remaining',TimeoutError());break
     time.sleep(.005)
  finally:
   self.done.set()
   if self.timer and self.timer.ident:
    try:
     self.timer.join(1);demand(not self.timer.is_alive(),'timer')
    except BaseException as e:self.note('timer',e)
   if self.p:
    try:self.p.wait(timeout=.4)
    except BaseException as e:self.note('wait',e);self.fire('unconfirmed')
   with self.mu:self.closed=True
   for pid,(h,b,_) in self.members.items():
    if pid!=self.primary:
     try:ok(close(h))
     except BaseException as e:self.note('close child',e)
   if self.job:
    try:ok(close(self.job))
    except BaseException as e:self.note('close job',e)
   self.job=None
   if self.p and self.p.returncode is not None:
    try:self.p._handle.Close()
    except BaseException as e:self.note('primary_handle',e)
  confirm=now()
  a=self.evidence
  proved=bool(a and not self.errors and not a['ids'] and a['account']['active']==0 and
     a['account']['terminated']==0 and a['expected']==a['account']['total'] and len(self.exits)==len(self.members) and confirm<=self.deadline)
  return dict(receipts=self.receipts,exits=self.exits,census=a,errors=list(self.errors),
      exit_proved=proved,confirmed_ns=confirm,stopped=self.stop.is_set())
