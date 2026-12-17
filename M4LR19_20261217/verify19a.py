from audit17 import *
from math import acos,sqrt,pi,sin,cos
base=Path("E:/Paraxis/M4LR18_20261217")
def verify():
 lines=(base/'SHA256.txt').read_text().splitlines()
 for l in lines:
  h,k=l.split('  ',1);assert hashlib.sha256((base/k).read_bytes()).hexdigest().upper()==h
 print('prior',len(lines))
 for t in read('joint/cases'):
  a=next(q for q in read('hexAudit')if q['file'].endswith(t['file']))
  for i,j in zip(['toeRMS','ringRMS','lipRMS','stopPressure','axial_um'],['toeRMS','clipRMS','lipRMS','ringPmax','disp']):
   assert abs(N(t,j)-N(a,i))<1e-6,(i,j,t['file'],t[j],a[i])
 # verify area by angular clipping on concentric rings (Gaussian integration in u=r²)
 u,w=np.polynomial.legendre.leggauss(256)
 r=np.sqrt((u+1)/2*(49-6.01**2)+6.01**2)
 z=read('seat/loaded')+read('seat/edge')
 a=np.asarray([N(t,'z0')for t in z]);b=np.array([math.hypot(N(t,'ux'),N(t,'uy')) for t in z])
 ratio=np.arccos(np.clip(a[:,None]/(b[:,None]*r),-1,1))@w*(50/pi)
 print('area error pp',max(abs(ratio-[N(t,'openPct')for t in z])))
 assert max(abs(ratio-[N(t,'openPct')for t in z]))<.002
 p=np.array([N(t,'P')for t in z]);m=np.array([N(t,'root')for t in z])
 mismatch=(m/p>(49+6.01**2)/28)!=(ratio>0)
 print('discrete kern mismatches',sum(mismatch))
 rows=[]
 for s in read('seat/summary'):
  v=[t for t in z if t['mode']==s['mode']]
  assert min(N(t,'P')for t in v)==N(s,'Pmin')
  assert sum(N(t,'gap')>0 for t in v)==int(s['open'])
  for k in ['LC','LD','RC','RD']:
   a=[t for t in v if t['key']==k]
   rows.append(dict(mode=s['mode'],key=k,n=len(a),open=sum(N(t,'gap')>0 for t in a),pmin=min(N(t,'P')for t in a),gap=max(N(t,'gap')for t in a),peak=max(N(t,'maxp')for t in a)))
 write('stations',rows)
 with np.load(base.parent/'M4LR10_20261217'/'RE.npz')as rr:ref=rr['w'][1,:,45]
 out=[]
 for f in Path('seat').glob('*.npz'):
  with np.load(f)as d:
   assert np.array_equal(d['F'],ref)
   q,c,z=[d[a]*d[b]for a,b in [('da','p0'),('dc','pc'),('dA','pt')]]
   law=abs(d['p0']-5e4*np.maximum(0,d['z'][0]+d['y']@d['theta'][0])).max()
   er=max(abs(np.r_[np.array([sum(q),sum(c),sum(z)])-d['P'],d['rad'].sum(0)-d['f'].sum(0),d['x']@d['rad']-d['t']@d['f']+q@d['y']-z@d['Y'],c@d['yc']-z@d['Y']]))
   assert max(er,law)<2e-6
   out.append(dict(file=f.name,law=law,eq=er))
 write('shoulderAudit',out)
 b=read('tool/bounds');w=read('tool/sweep')
 for t in b:
  v=[r for r in w if all(t[k]==r[k] for k in ['sign','case','k'])]
  assert int(t['count'])==len(v)
  names=[r['i']for r in v if N(r,'v')>1e-6]
  assert '|'.join(names)==t['block']
  if t['sign']=='1'and t['case'] not in ('arm7','arm9'):assert not names
 print('seat audit',len(out),max(t['eq'] for t in out))
 print('tool bounds',len(b),len(w))
if __name__=='__main__':verify()
