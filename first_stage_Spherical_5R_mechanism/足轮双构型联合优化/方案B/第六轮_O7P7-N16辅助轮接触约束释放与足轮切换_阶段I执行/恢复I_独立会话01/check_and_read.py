from meter import *
import ctypes
pid=int((P/'test_child.pid').read_text('utf8'));k=ctypes.windll.kernel32;h=k.OpenProcess(0x1000,False,pid)
if h:
 code=ctypes.c_ulong();assert k.GetExitCodeProcess(h,ctypes.byref(code));k.CloseHandle(h);assert code.value!=259,code.value
assert (P/'A_02.done').read_text()=='124'
reserve('A','tail of dry-run + clock + zero-limit validation','test',1,12);emit('A','preflight_passed',child=pid,child_stopped=True)
p=one('A',BASE/'第六轮_任务书待联合审核','*辅助轮接触约束释放*阶段I*正式执行任务书*');b=src('A',p);assert hashlib.sha256(b).hexdigest().upper()=='BDD98102BB476117B7361A2C8F6C4F096B4ED26200A8A1540B06CF376E2CB482';print(b.decode('utf-8-sig'))
