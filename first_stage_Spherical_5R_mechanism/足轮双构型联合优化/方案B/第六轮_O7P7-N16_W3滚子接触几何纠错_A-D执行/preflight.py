from meter import *
with op('test','落盘回读') as x:
    assert json.loads(LOG.read_text('utf8').splitlines()[-1])['id']==x
try:
    with op('forbidden','零额度空调用'):
        raise AssertionError('zero quota entered')
except PermissionError:pass
try:
    with op('test','模拟失败'):
        raise ValueError('empty failure rehearsal')
except ValueError:pass
with op('test','另开空数据重试'):pass
with op('test','25秒进程树') as x:
    a=child(PACK,RUN,x,'dummy.py',[],min(25.,(DEAD-now())/1e9))
    c=int((O/'A_空数据后代PID.txt').read_text(encoding='ascii'))
    assert a.get('timeout') and a['seconds']>=25 and str(c) in a['action'] and str(a['pid']) in a['action']
    q=subprocess.run(['tasklist.exe','/FI',f'PID eq {c}','/FO','CSV','/NH'],capture_output=True,timeout=6,creationflags=HIDE)
    assert q.returncode==0 and not any(y.split(',')[1].strip('" ')==str(c) for y in q.stdout.decode('mbcs','replace').splitlines() if ',' in y)
    write('A_启动验收.json',dict(passed=True,model_sources_read=0,LP=0,descendant=c,**a))
