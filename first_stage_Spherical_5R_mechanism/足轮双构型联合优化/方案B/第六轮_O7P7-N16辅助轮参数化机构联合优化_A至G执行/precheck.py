from meter import *
import ctypes
pid=int((P/'test_child.pid').read_text('utf8'));k=ctypes.windll.kernel32;h=k.OpenProcess(0x1000,False,pid)
if h:
 code=ctypes.c_ulong();assert k.GetExitCodeProcess(h,ctypes.byref(code));k.CloseHandle(h);assert code.value!=259
assert (P/'A_02.done').read_text()=='124';reserve('A','verify killed descendant, durable timestamp and preflight complete','test',1,12);emit('A','preflight_passed',child=pid,child_stopped=True)
reserve('A','locate signed original');d=BASE/'第六轮_任务书待联合审核';cands=list(d.glob('*辅助轮参数化机构联合优化*正式执行任务书*'));matches=[]
for p in cands:
 raw=src('A',p)
 if hashlib.sha256(raw).hexdigest().upper()=='0A844519393117510507602F3B052A058A0FD73D42AADE1A3FA978F1E757EBA1':matches.append((p,raw))
assert len(matches)==1
p,raw=matches[0];print(str(p));print(raw.decode('utf-8-sig'))
