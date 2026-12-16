from pathlib import Path
import math,csv
p=Path(__file__).resolve().parent
def rd(name):return list(csv.DictReader((p/name).open(encoding='utf-8-sig')))
A=math.pi*(16-3.44**2);c=(16+3.44**2)/16
rows=[]
for q in rd('seat_summary.csv'):
 P=float(q['lift'])
 # Uniform target. Test the same residual +/- extreme signs, including installation scatter.
 initial=P/(.85*.95)
 peak=initial*1.05
 rows.append({**{k:q[k]for k in ('group','tag','K')},'Pmin':P,'initial':initial,'initial_hi':peak,'residual_edge_upper':2*P/A,'loaded_edge_upper':(peak+P)/A,'rear_head_avg_initial':peak/(math.pi*(2.8**2-1.7**2))})
 if q['group']=='challenge' and q['tag']=='single': print(q['K'],*[round(v,3) for v in list(rows[-1].values())[3:]])
with (p/'preload.csv').open('w',encoding='utf-8-sig',newline='')as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

