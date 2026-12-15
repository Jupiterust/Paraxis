"""Check data and limits printed in M4-G V1.0. No geometry evaluation."""
from pathlib import Path
import csv,hashlib,sys,math,json
from decimal import Decimal as D
from xml.etree import ElementTree as ET
d=Path(__file__).parent
def table(n):
 with (d/'data'/(n+'.csv')).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
assert __debug__
axes=['L1','L2','R1','R2']
J=table('J_O_96');G=table('G2_S_68')
assert len({(r['case'],r['axis']) for r in J})==96 and len({(r['case'],r['axis']) for r in G})==68
def check(T,a,specs):
 for r in T:
  if r['axis']!=a:continue
  for key,(lo,hi) in specs.items():
   if lo!=None:assert D(str(lo))<=D(r[key+'_lo'])<=D(r[key+'_hi'])<=D(str(hi)),(a,r['case'],key)
   else:assert D(r[key])<=D(str(hi)),(a,r['case'],key)
for i,a in enumerate(axes):
 x,y,m,n,u,v=([759.163,2.23881,1153.660,396.699,90.572,93.266],[455.422,.78262,741.460,287.676,31.744,32.627],[1.428,.00210,2.371,.944,-.006,.106],[1.898,.00591,2.896,1.007,-.263,.013])[i]
 check(J,a,dict(Fr_N=(None,x),Mt_Nm=(None,y),near_r_N=(None,m),far_r_N=(None,n),axial_N=(u,v),J_Nm=[(7.3447,7.5631),(-9.8708,-9.6031),(-.0034,.0316),(-.0218,.0014)][i],hold_Nm=(-9.881,9.881)))
 check(G,a,dict(A1_Nm=[(7.3548,7.5953),(-9.8807,-9.5923),(.0221,.0409),(-.0374,-.0068)][i],S_Nm=(-9.881,9.881),deg=[(20.938,20.9381),(17.9438,17.9439),(17.8593,18.1682),(20.3417,21.1432)][i],rpm_per_abs_sdot=(None,[1e-300,1e-300,.281,.534][i])))
for r in table('J_F_48'):
 for k,limit in zip(['Fx','Fy','Fz','Mx','My','Mz'],[560.516,59.834,1072.365,18.029,11.707,8.805] if r['foot']=='L' else [1.144,1.214,8.214,.045,.126,.036]):
  assert max(abs(float(v)) for t,v in r.items() if t.startswith('bridge_'+k))<=limit
for r in table('CAD_237'):
 if r['role'].endswith('_case'):
  x=json.loads(r['E_basis_X_Y_Z_origin_m'])
  assert math.dist(x[:3],[.999978293,0,-.006588949])<1e-9
 if r['role'].endswith('_shaft'):
  x=json.loads(r['E_basis_X_Y_Z_origin_m'])
  z=json.loads(next(t['E_basis_X_Y_Z_origin_m'] for t in table('CAD_237') if t['stage']==r['stage'] and t['role']==r['role'][:2]+'_U_fork'))
  assert math.dist(x[:3],[(v-w)/.024 for v,w in zip(x[9:],z[9:])])<1e-9
for r in table('H_angle_460'):
 if r['group']=='lift':continue
 for j in ('1','2'):
  v=float(r['theta'+j+'_deg'])
  if r['side']+j in ('R1','L2'):v=-v
  assert -60.130<=v<=21.228
assert len(table('dimensions'))==24 and len(table('pending'))==8
ET.parse(d/'datum.svg')
if len(sys.argv)>1:
 for r in table('sources'):
  p=Path(sys.argv[1])/r['file']
  assert hashlib.sha256(p.read_bytes()).hexdigest().upper()==r['sha256'],p
print('PASS: J O/F envelopes, G2 and S, history angles, CAD frame conventions, datum SVG, row counts. Source hashes checked:',len(table('sources')) if len(sys.argv)>1 else 0)

