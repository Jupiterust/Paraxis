from pathlib import Path
import csv,hashlib
base=Path("E:/Paraxis/M4LR13_20261217")
ref={r.split("  ",1)[1]:r.split("  ",1)[0] for r in (base/'SHA256.txt').read_text().splitlines()}
for v in ['frame/retain13.py','frame/retain.step','frame/retain.csv','frame/balance.csv','frame/wing.csv','frame/stops.csv','frame/balance13.py']:
 assert hashlib.sha256((base/v).read_bytes()).hexdigest().upper()==ref[v]
