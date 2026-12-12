from meter import *
import ctypes
with reserve('check','空数据计量启动验收'):
    def fail():
        with reserve('dummy','retry'):
            raise ValueError('deliberate empty failure')
    try:fail()
    except ValueError:pass
    with reserve('dummy','retry'):pass
    for key in ('retry','zero'):
        try:
            with reserve('dummy',key):raise AssertionError('budget not enforced')
        except PermissionError:pass
    assert len([r for r in rows() if r['event']=='reserve' and r['kind']=='dummy'])==2
    out,err,rt=watched(PACK,RUN,'empty_tree.py',[],min(DEAD,clock()+2_500_000_000),STACK[-1])
    proc=int((BASE/'空数据后代PID.txt').read_text('ascii'))
    lib=ctypes.windll.kernel32
    handle=lib.OpenProcess(0x1000,0,proc)
    if handle:
        code=ctypes.c_ulong()
        assert lib.GetExitCodeProcess(handle,ctypes.byref(code)) and code.value!=259
        lib.CloseHandle(handle)
    assert rt['timeout'] and rt['action']['code']==0 and rt['exit_code']!=0
    write('A0_空数据计量验收.json',dict(pass_=True,empty_only=True,physical_calls=0,
      reservation_replay=True,deliberate_failure=True,retry_counted=True,zero_cap_blocked=True,
      parent_test=rt,descendant_pid=proc,descendant_dead=True))
print('A0 preflight passed, no research input read')