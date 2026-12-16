from rays import *
from itertools import product
from math import hypot,sqrt,pi
import bands
from scipy.integrate import quad
def section(r,H):
 return np.array([4*quad(f,H,r)[0] for f in (lambda x:sqrt(r*r-x*x),lambda x:(r*r-x*x)**1.5/3)])
At,It=section(7,1.775)-section(5.5,1.775)
Ac,Ic=section(5.38,1.506)
wc=Ic/sqrt(5.38**2-1.506**2);wt=It/sqrt(49-1.775**2)
q=next(t for t in rows(e/'M4J2R2_20261216/insert/dogs.csv') if t['B']=='8' and t['relief']=='0.4')
R,kk,J=map(float,[q['r'],q['k'],q['I']])
def pair(M,V,T,N,k,dg,lead,S=35,X=22):
 F=T/R
 h=5.2/S
 o=np.array([V-(M-2.5*V)/S,(M-2.5*V)/S,.5*F,-.5*F])
 v=np.array([-1-h,h,.5,.5]);K=np.array([1/k,1/k,1/kk,1/kk]);free=np.array([dg/2,dg/2,.01,.01])
 t=-o/v;order=np.argsort(t);Q0=-(K*v@o+lead/2)/(K*v@v)
 A=abs(v)*free/(K*v@v)
 # Evaluate the 9 candidates of the piecewise quadratic dual, including each kink.
 cuts=t[order]
 u=np.r_[cuts,Q0+sum(A)-2*np.r_[0,np.cumsum(A[order])]]
 ff=o+np.outer(u,v);idx=np.argmin((ff*ff)@K/2+abs(ff)@free+u*lead/2)
 n,f,U,W=ff[idx]
 eq=max(abs(n+f+U+W-V),abs(2.5*n+(2.5+S)*f-2.7*(U+W)-M),abs(R*(U-W)-T))
 assert eq<1e-6
 drift=K*ff[idx]+[0,0,lead/2,lead/2]
 side=np.where(abs(ff[idx])<1e-6,0,np.sign(ff[idx]))
 assert abs(v@(drift+side*free))<=abs(v)@((side==0)*free)+1e-7
 mc=f*(2.5+S-X)
 return dict(near=n,far=f,ta=U,tb=W,reverse=int(U*W>1e-6),share=max(abs(U),abs(W))/abs(F) if abs(T)>1 else None,core=abs(mc)/wc+abs(N)/Ac,tube=abs(M-X*V-mc)/wt+abs(N)/At,tongue=10.8*max(abs(U),abs(W))/J,pressure=max(abs(n),abs(f))/54.8)
for q in rows(e/'M4J2R3_20261216/insert/contact.csv'):
 if q['L']!='5':continue
 z=pair(*[float(q[l]) for l in ['M','V','T','N','k','gap','lead','S','X']])
 for k1,k2 in [('core','core_MPa'),('tube','tube_MPa'),('near','near'),('far','far'),('tongue','tongue_MPa')]:
  assert abs(z[k1]-float(q[k2]))<1e-5,(q,z)
out=[];sub=[];cases=[];ax=[]
for i,r in enumerate(rows('wide.csv')):
 l=src[int(float(r['index']))];x=lambda k:float(l[k]);y=lambda k:float(r[k])
 d=np.array([x('de'),x('dt')]);b=np.array([-d[1],d[0]])
 kc=np.array([y('Kce'),y('Kct')]);kp=1000*(y('T')*d+y('Bp')*b);kd=1000*(y('T')*d+y('Bd')*b)
 assert np.linalg.norm(kc+kp+[1000*x('Me_Nm'),1000*x('Mt_Nm')-a*y('Pn')])<1e-6
 assert np.linalg.norm(kd-kp+L*(y('Pn')-x('h'))*b)<1e-6
 assert abs(y('Cn')+y('Dn')+x('Qn')+2*x('h'))<1e-7
 assert max(y(k+'_gap_error') for k in 'CPD')<1e-8 and y('stationary')<1e-8
 def vm(j,u,D,I):
  dr=np.array([y(j+'r'),y(j+'s')]);dt=np.array([-dr[1],dr[0]])
  F=np.array([x('Ce'),x('Ct')]) if j=='C' else d*x('Dax')-b*x('Ptrans')
  Y=kc if j=='C' else kd
  A=pi*(D*D-I*I)/4;Z=pi*(D**4-I**4)/(32*D)
  return hypot(abs(F@dr)/A+hypot(Y@dt+u*y(j+'n'),u*(F@dt))/Z,sqrt(3)*abs(Y@dr)/(2*Z))
 sub.append(dict(id=i,case=l['case'],side=l['side'],Croot=vm('C',381.295425-105,22,19),Droot=vm('D',48,14,0),D12=vm('D',12,12,0),D16=vm('D',16,14,0),D32=vm('D',32,14,0),D32_old_same_force=vm('D',32,12,0)))
 for j in 'DP':
  V=y('Dn') if j=='D' else -y('Pn')
  M=-y('B'+j.lower())*1000-50*V
  N=-x(j+'ax');T=y('T')*1000
  assert abs(M-22*V+1000*y('Mpin'+j))<1e-6
  for k,g,t in product([20000,100000,500000],[.03,.04],[-.01,-.002,0,.002,.01]):
   out.append(dict(id=i,end=j,k=k,gap=g,lead=t,M=M,V=V,T=T,N=N,**pair(M,V,T,N,k,g,t)))
  if abs(M)<1e-4:continue
  for k,g,t in product([20000,100000],[.03,.04],[-.005,.005]):
   cases.append(dict(id=i,end=j,gap=g,band_k=k,lead=t,M=abs(M),b=sqrt(5.38**2-1.506**2)/2,span=35,wall_k=50000,core_k=100000,wall_c=.025,core_c=.006));ax.append(N)
write('wide_feedback.csv',out);write('wide_sections.csv',sub)
stops=[]
for t in [-.01,0,.01]:
 for r in bands.run(cases,ax,100000,t):
  z=cases[r['row0']]
  assert max(abs(r['N']+r['shoulderA']+r['shoulderB']-r['wallA']-r['wallB']),abs(r['band']+r['stop_Nmm']+7*(r['shoulderA']-r['shoulderB'])-r['M']))<1e-6
  stops.append({**r,**z})
write('wide_shoulder.csv',stops)
for s,ks in [(sub,list(sub[0])[3:]),(stops,['stop_MPa','residual'])]+[([r for r in out if r['end']==j],['core','tube','tongue','pressure']) for j in 'DP']:
 print(len(s),[(k,max((round(r[k],6),r['id']) for r in s)) for k in ks])
for j in 'DP':
 for k in [20000,100000]:
  print(j,k,max((v['stop_MPa'],v['id']) for v in stops if v['end']==j and v['band_k']==k))
 print('share',j,[(i,max(v['share'] for v in out if v['end']==j and v['id']==i)) for i in (92,93)],sum(v['reverse'] for v in out if v['end']==j))

