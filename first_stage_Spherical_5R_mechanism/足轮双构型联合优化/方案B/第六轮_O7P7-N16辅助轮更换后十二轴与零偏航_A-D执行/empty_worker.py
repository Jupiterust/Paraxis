import sys,subprocess,time
from pathlib import Path
if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]=='leaf':
        time.sleep(120)
    else:
        c=subprocess.Popen([sys.executable,'-B',__file__,'leaf'])
        Path(__file__).with_name('A_空数据后代PID.txt').write_text(str(c.pid),encoding='ascii')
        time.sleep(120)
