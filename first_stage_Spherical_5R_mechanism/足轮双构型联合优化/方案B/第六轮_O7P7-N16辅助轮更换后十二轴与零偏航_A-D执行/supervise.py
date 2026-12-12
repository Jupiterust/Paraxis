"""Single supervised entrance used for the timeout test and any later LP."""
import sys, time, subprocess
from ledger import *
CREATE_NO_WINDOW=0x08000000
def child(m,path,args,seconds=25):
    before=NOW()
    # Each worker runs with buffered output. Timeout terminates the tree
    # and wait confirms the original worker exited before leaving scope.
    p=subprocess.Popen([sys.executable,'-B',str(path),*args],cwd=O,
        stdout=subprocess.PIPE,stderr=subprocess.PIPE,creationflags=CREATE_NO_WINDOW)
    m.emit('worker_launch',pid=p.pid,command=[path.name,*args],limit_s=min(seconds,m.left()),parent=m.parents[-1])
    try:
        out,err=p.communicate(timeout=min(seconds,m.left()))
        return dict(code=p.returncode,out=out.decode('utf8','replace'),err=err.decode('utf8','replace'))
    except subprocess.TimeoutExpired:
        action=subprocess.run(['taskkill.exe','/PID',str(p.pid),'/T','/F'],capture_output=True,creationflags=CREATE_NO_WINDOW,timeout=8)
        out,err=p.communicate(timeout=8)
        m.emit('worker_tree_termination',pid=p.pid,seconds=(NOW()-before)/1e9,worker_return=p.returncode,
               taskkill_return=action.returncode,taskkill=action.stdout.decode('mbcs','replace'))
        assert p.poll() is not None and action.returncode==0
        return dict(timeout=True,pid=p.pid,exit=p.returncode,seconds=(NOW()-before)/1e9,
                    taskkill=action.stdout.decode('mbcs','replace'))
