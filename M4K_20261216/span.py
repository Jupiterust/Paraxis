from src import *
from math import hypot,pi
def rows(p):return list(csv.DictReader(open(p,encoding='utf-8-sig')))
beams=rows('bridge_pose.csv')[:4]
loads=rows('shaft/affine.csv');wide=rows('wide.csv');w=[]
for k in range(2):
 j='CD'[k]
 for left,right in [(69,85),(69,89),(69,93),(69,97),(73,93),(67,91)]:
  for i,z in enumerate(wide):
   x=loads[2*(i//2)+k];F,V,m,L=map(float,[x[n] for n in ['axial','tangent','M_O_j','L']]);N=float(z[j+'n'])
   g=(L-left)*V/(right-left);h=(m-left*N)/(right-left)
   R=[hypot(g,h),hypot(V-g,N-h)]
   s=dict(id=i,arm=j,near=left,far=right,end=left-5,heavy=max(R),stress=32*14*hypot((L-right)*V,m-right*N)/pi/(14**4-8**4)+4*abs(F)/pi/132,gap=.02+.04*(L-right)/(right-left))
   for n,ctr in enumerate([right,left]):
    offset=abs(ctr-float(beams[k*2+n]['x']))
    s['M'+str(n+2)]=offset*R[n]/1000
    s['sigma'+str(n+2)]=24*abs(F)*6/1400+R[n]*hypot(offset*6/1400+1/140,24*6/1960)
   w.append(s)
  region=w[-176:];print(j,left,right,*[round(max(r[n] for r in region),3) for n in ['heavy','stress','gap','M2','M3','sigma2','sigma3']])
save('span.csv',w)
