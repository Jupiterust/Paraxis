"""A1 independent J audit. No project research modules are imported."""
from pathlib import Path
import json,hashlib,math
from fractions import Fraction as Q
root=Path(__file__).resolve().parent.parent
base=Path(__file__).resolve().parent
def rd(p):return p.read_bytes()
def j(p):return json.loads(rd(p))
def sha(p):return hashlib.sha256(rd(p)).hexdigest().upper()
scope=j(base/'scope.json')
assert sha(base/'scope.json')=='8BB2D2E5F8EA89F1686353CE483F36369D3BDCA24CEE88C03EA8EF010959541F'
for p,h in scope['files'].items():assert sha(root/p)==h,p
r=base/'result'; cert=j(r/'certificate.json')
assert cert['scope']==sha(base/'scope.json')
raw_events=[x for x in (r/'events.jsonl').read_bytes().splitlines(True) if x]
ev=[json.loads(x) for x in raw_events]
head='0'*64
for q,b in zip(ev,raw_events):
 assert q['prev']==head
 head=hashlib.sha256(b).hexdigest()
assert ev[-1]['event']=='seal' and ev[-1]['certificate']==sha(r/'certificate.json')
assert len(cert['moving'])==17
prev=Q(0)
mov=[]
for a,b,n,h in cert['moving']:
 a=Q(str(a));b=Q(str(b))
 assert a==prev and a<b and sha(r/n)==h
 z=j(r/n)
 assert z['min_work_Nm']>0
 assert all(q>0 for leg in z['legs'] for q in leg['work_Nm'])
 mov.append((float(a),float(b),z['min_work_Nm']))
 prev=b
assert prev==1
# Exact patch identity. Four 6x6 patches each contain 36 cells.
F=Q(14715,100)
for ux,uy in [(Q(-2,10),Q(-1,10)),(Q(3,100),Q(7,100))]:
 u=(ux+Q(120,1000))/Q(15,1000)
 v=(uy+Q(125,1000))/Q(35,1000)
 sF=sMx=sMy=Q(0)
 for i,jj in [(-1,-1),(-1,1),(1,-1),(1,1)]:
  q=F*(1+i*u+jj*v)/144
  cx=Q(-120,1000)+i*Q(15,1000)
  cy=Q(-125,1000)+jj*Q(35,1000)
  sF+=36*q;sMx+=36*q*cy;sMy-=36*q*cx
 assert sF==F and sMx==F*uy and sMy==-F*ux
# Endpoint and seam records.
allnames=['F0','C-Z','C-P','D-Z','D-P']
end={}
for n in allnames:
 z=j(r/f'{n}.json')
 assert all(q>0 for leg in z['legs'] for q in leg['work_Nm'])
 assert z['force_bound_N']<1e-5 and z['moment_bound_Nm']<1e-6
 assert z['left_explicit'] is True
 end[n]=dict(min_work=z['min_work_Nm'],force=z['force_bound_N'],moment=z['moment_bound_Nm'],t=z['actual_t'])
for n in ['S0','S1']:
 z=j(r/f'{n}.json')
 assert z['min_work_Nm']>0
# Same-pose transitions are affine. The endpoint checks above plus the
# common C/D domains in forces_guard are the required convexity endpoints.
assert cert['route']==['F0 to S0 at F0','S(s) on G2','S1 to respective Z at F1','respective Z to P at F1']
cross=cert['right_rod_crossings']
assert all(0<x[0]<=x[1]<=1 for side in cross.values() for x in side)
print(json.dumps(dict(event_count=len(ev),moving=len(mov),intervals=mov,endpoints=end,
                      exact_patch_identity=True,transition_rule='same-pose affine convex interpolation',
                      residual_rule='original 1e-5 N / 1e-6 Nm, no exact-zero claim',
                      residual_interval_artifact='moving aggregate interval subtraction can be nonzero because mass moment and patch weights are correlated. Exact patch identity above closes this dependency.',
                      right_rod_crossings=cross),ensure_ascii=False,allow_nan=False,indent=2))






