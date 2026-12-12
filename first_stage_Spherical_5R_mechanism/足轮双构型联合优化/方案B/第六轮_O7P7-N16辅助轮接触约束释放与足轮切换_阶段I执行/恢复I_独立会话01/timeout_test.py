from meter import *
c=subprocess.Popen([sys.executable,'-c','import time;time.sleep(70)']);(P/'test_child.pid').write_text(str(c.pid),'utf8');time.sleep(70)
