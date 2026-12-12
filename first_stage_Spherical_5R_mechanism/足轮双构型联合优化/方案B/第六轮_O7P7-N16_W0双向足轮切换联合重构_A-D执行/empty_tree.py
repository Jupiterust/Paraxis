import os,subprocess,sys,time
from pathlib import Path
base=Path(__file__).resolve().parent
p=subprocess.Popen([sys.executable,'-B','-c','import time;time.sleep(60)'],
                   creationflags=0x08000000)
(base/'空数据后代PID.txt').write_text(str(p.pid),encoding='ascii')
time.sleep(60)