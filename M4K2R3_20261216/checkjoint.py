from common4 import *
s=[];flags=[]
for h,j,k,f,F,M in loads():
 V=np.linalg.norm(F[::2]);T=abs(M[1]);B=np.linalg.norm(M[::2])
 # force and moment over an annular patch minus holes. symmetric groups of 6 and 3
 for name,holeset in [('K04',[(6,2.15,16)]),('K04T',[(6,2.15,16),(3,1.78,18.25)])]:
  A=np.pi*(22**2-10.3**2-sum(n*r*r for n,r,L in holeset))
  I=np.pi/4*(22**4-10.3**4-sum(n*(r**4+2*r*r*L*L) for n,r,L in holeset))
  N=abs(F[1])/6+A*B*22/(6*I)
  shear=(V+T*22*A/(2*I))/6
  s.append(dict(id=h,j=j,k=k,share=f,group=flag(h),mode=name,seat=N,mu_needed=shear/(1200-N) if 1200>N else float('inf'),friction18=N+shear/.18))
write4('clamp.csv',s)
for v in ('K04','K04T'):
 for label in ['foot','challenge','450','Q1']:
  x=[r for r in s if r['group']==label and r['mode']==v]
  print(v,label,*[round(max(r[k]for r in x),4) for k in ('seat','mu_needed','friction18')])
for tag in ['K04','K04T']:
 for k in ['C','D']:
  print(k,'plate head center to bore',16-10.3-3.75,'ligament',16-10.3-2.15)
print('boss distances',22-18.25-1.78,np.hypot(18.25-16*np.cos(np.pi/10),16*np.sin(np.pi/10))-1.78-2.15)
# radial and circumferential registration sensitivity, angular backlash full reversal
for err in (0,.01,.02,.03):print('err',err,'radial remaining',.03-err,'reversal deg',np.degrees(2*np.arcsin(.03/18.25)))
for group in ('foot','Q1','450','challenge'):
 arr=[r for r in readcsv('fixed/loads.csv') if r['plane']=='frame' and flag(int(r['i']))==group]
 Y=max(float(r['Y']) for r in arr)
 for length in [8.941,2.,1.]:
  print('support',group,length,round(Y*length*6/(4.1*4**2),2))

