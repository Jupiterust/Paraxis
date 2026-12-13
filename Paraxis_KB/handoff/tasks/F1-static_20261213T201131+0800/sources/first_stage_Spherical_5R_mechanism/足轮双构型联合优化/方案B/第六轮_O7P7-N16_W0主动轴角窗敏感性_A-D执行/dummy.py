from pathlib import Path
import time,sys,subprocess
p=subprocess.Popen([sys.executable,'-c','import time; time.sleep(50)'], creationflags=0x08000000)
Path('空数据后代PID.txt').write_text(str(p.pid),encoding='ascii')
time.sleep(50)
