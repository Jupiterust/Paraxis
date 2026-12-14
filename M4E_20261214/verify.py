from pathlib import Path
import csv,json,itertools,numpy as np, math
from math import cos,sin,pi,hypot
d=Path(__file__).parent
G=json.loads((d/'geometry.json').read_bytes())
def rd(f):return list(csv.DictReader((d/f).open(encoding='utf-8-sig')))
def mx(f):return max(float(r[f]) for r in rd('drive.csv'))
st=[];mist=[]
for r in rd('support.csv'):
 k=r['key'];g=G[k]
 h=k[:-2];h=h if h.endswith('.json') else h+'.json'
 a=json.loads((d.parent/'F0F1_J_01/result'/h).read_bytes())['legs']['LR'.index(k[-1])]['support']
 def verts(k):return np.array(list(itertools.product(*a[k]))).T
 fx,fy,fz,l,m,n=verts('E_on_CPE')
 for sg,col in [(1,'pitch_plus_N'),(-1,'pitch_minus_N')]:
  res=np.hypot(.5*fx-sg*n/.042,.5*fz+sg*l/.042).max()
  mist.append(abs(res-float(r[col])))
 p=g['p'];t=g['r']
 X=np.array([cos(p),0,sin(p)])
 Y=np.array([0,cos(t),-sin(t)])
 Y=np.array([-sin(p)*Y[2],Y[1],cos(p)*Y[2]])
 R=np.stack([X,Y,np.cross(X,Y)])
 L=verts('roll_S_on_I')
 # projections onto the foot post axes, moment and force have different units
 F=np.abs(R@L[:3]).max(axis=1)+np.linalg.norm(L[:3],axis=0).max()*(g['dp']+g['dr'])+1e-7
 M=np.abs(R@L[3:]).max(axis=1)*1e3+np.linalg.norm(L[3:],axis=0).max()*1000*(g['dr']+g['dp'])+1e-7
 r0=dict(case=k)
 for half,w,b in [(13.5,5,12),(16,10,16)]:
  s='initial_' if w==5 else 'revised_'
  y,z=(F[1:]+M[[2,1]]/half)/2
  r0[s+'trans_N']=y;r0[s+'post_N']=z
  r0[s+'root_MPa']=z/(w*b)+56*y/(w*b*b/6)+56*F[0]/(b*w*w/6)
  r0[s+'post_radius_N']=hypot(y,z)
  r0[s+'post_p_MPa']=hypot(y,z)/(8*w)
  r0[s+'pin_MPa']=(np.linalg.norm(F[1:])*half/2+np.linalg.norm(M[1:])/2)*32/(pi*8**3)
  r0[s+'neck_MPa']=z/(w*b)+24*y/(w*b*b/6)+24*F[0]/(b*w*w/6)
 st.append(r0)
assert max(mist)<1e-7
with (d/'roll.csv').open('w',encoding='utf-8-sig',newline='') as f:
 q=csv.DictWriter(f,st[0]);q.writeheader();q.writerows(st)
r={k:max(x[k] for x in st) for k in st[0] if k!='case'}
r.update(pitch_corner_max_difference_N=max(mist),groove2_MPa=mx('far_N')*(30-15.1)*32/(pi*7.1**3), near_web_worst_MPa=(mx('near_N')*12+mx('far_N')*30)/(8*5**2/6),flat_10_mean_MPa=10000/(6.4*3**2),flat_10_peak_linear_MPa=15000/(6.4*3**2),flat_takeup_deg=math.degrees(math.asin(4.015/5)-math.asin(.8)),shaft_twist_proxy_MPa=16*10000/(pi*8**3))
# cut at motor face. Balance near/far as a vector without treating reactions as independent maxima
def peak(a):
 return np.linalg.norm(np.abs(a).max(axis=1))
terms=[]
for k,g in G.items():
 h=k[:-2];h=h if h.endswith('.json') else h+'.json'
 a=json.loads((d.parent/'F0F1_J_01/result'/h).read_bytes())['legs']['LR'.index(k[-1])]['support']
 for e in a['outputs']:
  near,far=[np.array(e[z]) for z in ('near_N','far_N')]
  sq=np.array([[0,-1],[1,0]])
  # root at X=-11.5 mm from axis in casing basis. envelope per-axis summed stress
  Fx=peak((near+far)[[0,2]]);Fy=peak((near+far)[[1]])
  M=peak((12*near+30*far)[[0,2]])
  terms.append((Fy/40+(M+11.5*Fy)*6/200+M*6/320,11.5*Fx,M,30*peak(far[[0,2]])-15*peak(far[[0,2]])))
r['case_root_envelope_MPa'],r['case_torsion_Nmm'],r['nearfar_net_M_Nmm'],r['case_mid_Nmm']=np.max(terms,axis=0)
(d/'crosscheck.json').write_text(json.dumps(r,indent=2))
print(r)
