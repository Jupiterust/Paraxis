from pathlib import Path
import subprocess,time,sys
if len(sys.argv)==1:
    c=subprocess.Popen([sys.executable,'-B',__file__,'child'])
    Path(__file__).with_name('A_空数据后代PID.txt').write_text(str(c.pid),encoding='ascii')
time.sleep(120)
