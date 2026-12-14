"""Read only. Run after screen.py. No CAD or solver."""
import csv,sys,json,math,hashlib,itertools
from pathlib import Path
from decimal import Decimal as D
from math import pi,cos,sin,radians,dist,hypot
e=Path(sys.argv[1]);w=Path(__file__).resolve().parent/'result'
get=lambda f:list(csv.DictReader((w/f).open(encoding='utf-8-sig')))
assert __debug__
for r in get('sources.csv'):
 assert hashlib.sha256((e/r['path']).read_bytes()).hexdigest().upper()==r['sha256']
g=json.loads((e/'F0F1_resume04/run/G0/context.json').read_bytes())['seeds']
dot=lambda u,v:sum(a*b for a,b in zip(u,v))
sub=lambda a,b:[x-y for x,y in zip(a,b)]
at=lambda a,v,t:[x+y*t for x,y in zip(a,v)]
mid=lambda pair:sum(pair)*.5
def segdist(a,b,c,d):
 u,v,w0=sub(b,a),sub(d,c),sub(a,c)
 A,B,C,D0,E=dot(u,u),dot(u,v),dot(v,v),dot(u,w0),dot(v,w0)
 cases=[(0,E/C),(1,(E+B)/C),(-D0/A,0),((B-D0)/A,1)]
 if A*C>B*B:
  i=(B*E-C*D0)/(A*C-B*B)
  j=(A*E-B*D0)/(A*C-B*B)
  if 0<=i<=1 and 0<=j<=1:cases.append((i,j))
 clamp=lambda z:min(1,max(0,z))
 return min(dist(at(a,u,clamp(i)),at(c,v,clamp(j))) for i,j in cases)
near=[];check=[]
for x in get('tilt.csv'):
 i='LR'.index(x['side']);j=int(x['channel'])-1
 seed=g[x['side']]
 Z=json.loads((e/'F0F1_G2_01/result'/x['leaf']).read_bytes())['drive'][i]
 p=json.loads((e/'F0F1_J_01/result'/x['leaf']).read_bytes())['legs'][i]['support']['outputs'][j]
 U,V=[[mid(a) for a in p[tag]] for tag in ('U_m','V_m')]
 eps=max(hypot(*[(b-a)/2 for a,b in p[tag]]) for tag in ('V_m','U_m'))
 for tag,y,axis,l,h,r,_ in seed['rail']:
  d=segdist(U,V,at(y,axis,l),at(y,axis,h))
  near.append(((d-eps-r)*1000,x['leaf'],x['side'],j+1,tag))
 # Alternate evaluation, rotate direction back to sole. Check box-corner directions.
 a,b=Z['roll_pitch_deg']
 for rr,pp in itertools.product(a,b):
  X,Y,Z0=sub(U,V)
  t=radians(rr);q=radians(pp)
  y=Y*cos(t)-(X*sin(q)+Z0*cos(q))*sin(t)
  angle=math.degrees(math.atan2(abs(y),math.sqrt(X*X+Y*Y+Z0*Z0-y*y)))
  assert angle<=float(x['V_bisector_screen_deg'])+1e-8
  check.append(angle)
assert len(check)==272 and len(near)==544
print('mid direction corner checks',len(check),max(check),'rail diagnostic',min(near))
# Reconstruct all part masses as separate cylinders with displaced holes.
circ=lambda d:pi*(d/2)**2
def estimate(od,id,mu,eye,wall,length,pad,web,neck,shaft=18):
 insert=id-.3
 end=circ(eye)*4-circ(12)*4+web*4*neck+circ(od)*pad+length*(circ(insert)-circ(insert-2*wall))
 al=2*end*2.7/1000
 steel=(2*circ(4)*shaft+4*(circ(5.5)-circ(4))*2.5)*7.85/1000
 carbon=mu*(315.706430880232-2*13)/1000
 return al,steel,carbon,al+steel+carbon+6+1.8
for x in get('budget.csv'):
 d=float(x['od']);assert abs(float(x['total_g'])-estimate(d,d-1,float(x['line_g_m']),18,1,18,2,10,4)[-1])<1e-10
for x in get('buckling.csv'):
 d=float(x['D_mm']);i=float(x['d_mm'])
 P=40000*float(x['A_mm2'])*(d*d+i*i)/16*(pi/315.706430880232)**2
 assert abs(P-float(x['P40_N']))<1e-8
for x in get('pin.csv'):
 assert abs(float(x['M_Nmm'])/float(x['bend_MPa'])-2*pi)<1e-9
forks=4*2.5*(10*12-circ(4))*.0027
print('forks',forks)
for dia in (16,17):
 al,steel,carbon,total=estimate(12,11,30.3,dia,.8,16,1.5,9,5)
 print('thin',dia,al,steel,carbon,total,total+forks,'max line mass',(30-total-forks+carbon)/.289706430880232)
print('fork axial room',5-9*sin(radians(16))-2*cos(radians(16)))
print('mean bond shear 16',765.8/(pi*10.7*16),'thin insert compression',765.8/(circ(10.7)-circ(9.1)))
print('16mm joint net',770/((16-12)*4),'ear',770/2/4/2.5,'neck',770/(4*9))
print('stability',765.8*(.315706430880232/pi)**2)
print('thin mass if line 5% high',estimate(12,11,30.3*1.05,16,.8,16,1.5,9,5)[-1]+forks)
