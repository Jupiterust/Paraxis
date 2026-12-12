from supervise import *
def main():
    m=Meter('A')
    with m.package('空输入零额度及同后端监督入口越过25秒'):
        with m.op('test',None,'预占后回读'):
            assert events()[-1]['event']=='start'
        try:
            with m.op('physical',None,'零额度伪调用'):
                raise AssertionError('should never execute')
        except PermissionError:
            pass
        try:
            with m.op('test',None,'空数据故障测试'):
                raise ValueError('empty retry rehearsal')
        except ValueError:
            pass
        with m.op('test',None,'空数据重试通过'):
            pass
        with m.op('test',None,'25秒实际进程树终止'):
            cmd=child(m,O/'empty_worker.py',[],25)
            leaf=int((O/'A_空数据后代PID.txt').read_text(encoding='ascii'))
            assert cmd['timeout'] and cmd['seconds']>=25
            assert str(leaf) in cmd['taskkill'] and str(cmd['pid']) in cmd['taskkill']
            check=subprocess.run(['tasklist.exe','/FI',f'PID eq {leaf}','/FO','CSV','/NH'],capture_output=True,creationflags=CREATE_NO_WINDOW,timeout=8)
            assert not any(line.split(',')[1].strip('" ')==str(leaf) for line in check.stdout.decode('mbcs','replace').splitlines() if ',' in line)
            save('A_计量空数据验收.json',dict(passed=True,physical=0,research_inputs=0,leaf=leaf,all_processes_exited=True,**cmd))
if __name__=='__main__':main()
