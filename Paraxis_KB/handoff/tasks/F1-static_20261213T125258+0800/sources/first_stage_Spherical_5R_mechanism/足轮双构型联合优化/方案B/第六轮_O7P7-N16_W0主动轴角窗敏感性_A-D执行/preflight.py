from meter import *
import ctypes
def denies(kind,key):
    try:
        with op(kind,key):raise RuntimeError('bad test passed')
    except PermissionError:return True
    return False
with op('arithmetic','空数据开机') as k:
    try:
        with op('test','retry',parent=k):raise ValueError('empty expected')
    except ValueError:pass
    with op('test','retry',parent=k):pass
    assert denies('test','retry') and denies('root','zero') and denies('LP','Z') and denies('geom','49-8')
    hold('read','testsealed','empty verification')
    assert denies('read','testsealed')
    c=child(P,S,R,'dummy.py',[],min(DL,tick()+2_500_000_000),k)
    pid=int((BASE/'空数据后代PID.txt').read_text('ascii'))
    lib=ctypes.windll.kernel32;handle=lib.OpenProcess(0x1000,0,pid)
    if handle:
        z=ctypes.c_ulong();assert lib.GetExitCodeProcess(handle,ctypes.byref(z)) and z.value!=259
        lib.CloseHandle(handle)
    assert c['termination'] and c['termination']['code']==0 and c['code']!=0
    begin=tick();p=BASE/'空数据尾段回执.json'
    store(p,dict(source='empty',ledger=hx(LOG),begin_ns=begin))
    val=obj(p);h=hx(p)
    end=tick();log('empty_tail_reopened',begin_ns=begin,end_ns=end,receipt=h)
    assert val['source']=='empty'
    write('A0_空数据启动验收.json',dict(pass_=True,empty_only=True,descendant=pid,tree_result=c,
          op_replayed=True,test_retries=2,zero_and_sealed_and_wrong_group=True,tail_ns=[begin,end],tail_sha=h))
print('空数据验收通过，研究读取 0')
