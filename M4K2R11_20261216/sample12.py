"""Conditional 11-tooth engineering screen only. No fitting, interpolation or assembly approval."""
import csv,sys,math
from pathlib import Path
p=Path(__file__).resolve().parent
cols='id Y read_N uncertainty_N G_um R_um Z_um temp_K set_um play_deg extra_Nmm'.split()
def parse(name):
 with open(name,encoding='utf-8-sig',newline='') as f:
  r=csv.DictReader(f)
  if r.fieldnames!=cols:raise ValueError('wrong fields')
  return list(r)
def inspect(r):
 if set(r)!=set(cols) or any(not v or not v.strip() for v in r.values()):raise ValueError('missing field')
 Y,P,m,G,R,Z,t,s,theta,T=[float(r[j])for j in cols[1:]]
 if not all(math.isfinite(x) and x>=0 for x in [Y,P,m,G,R,Z,t,s,theta,T])or P<=m or Y not in (940,1100):raise ValueError('invalid value')
 with (p/'thread/influence.csv').open(encoding='utf-8-sig')as file: b=list(csv.DictReader(file))
 if len(b)!=11:raise ValueError('tooth count')
 u=19.451753100968347;B=P+m;F=B+.385*t*u+226.50220462885977
 vm=math.hypot(F/(math.pi*2.38**2/4),math.sqrt(3)*(.4*B+T)/(math.pi*2.38**3/16))
 forces=[float(x['qF'])*F+abs(float(x['qG']))*G+float(x['qR'])*R+300*Z for x in b]
 tooth=.8*math.pi*.25*min(2.38*Y,3*900)/math.sqrt(3)-max(forces)
 cold=P-m-u*(.385*t+s+500*theta/360)-1200
 ans='outside' if min(cold,tooth,.8*Y-vm)<0 else 'within_model_only'
 return r['id'],ans,cold,tooth,.8*Y-vm
def main():
 if len(sys.argv)!=2:raise SystemExit('supply one CSV file or --selftest')
 if sys.argv[1]=='--selftest':
  r=dict(zip(cols,'demo 940 1890 20 2 .2 .2 30 10 0 0'.split()))
  assert inspect(r)[1]=='outside'
  r.update(Y='1100',read_N='1805',play_deg='4.94962359')
  assert inspect(r)[1]=='within_model_only'
  for k,v in [('extra_Nmm','NaN'),('R_um',''),('read_N','-1'),('Y','950')]:
   try:inspect({**r,k:v})
   except ValueError:continue
   raise AssertionError
  print('synthetic only, 6 checks OK');return
 data=parse(sys.argv[1])
 if len(data)!=6 or len({r['id'].strip() for r in data})!=6:raise ValueError('need six unique ties')
 results=list(map(inspect,data))
 print('id,status,cold_margin_N,tooth_margin_N,shaft_margin_MPa')
 for a in results:print(*a,sep=',')
if __name__=='__main__':main()
