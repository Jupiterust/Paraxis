from load7 import *
from math import pi
A=pi*(4**2-2.9**2);I=pi*(4**4-2.9**4)/4;L=27.6
print('A,I,kern',A,I,I/(4*A))
out=[];tube=[]
for a in (0,.5,1):
 # moment arm aL measured from front to the equivalent force plane
 Y=-4.5-a*L
 Q=group(F,M+np.cross(e,(-.5-Y)*F),6,53,0)
 N=abs(Q[:,:,1]);S=np.linalg.norm(Q[:,:,[0,2]],axis=2)
 B=S*L*max(a,1-a)
 p=N+B*4*A/I+S/.18
 openp=N+B*4*A/I
 for idx,x in enumerate(ids):
  j=p[idx].argmax()
  tube.append(dict(**x,a=a,ear=j,N_at_peak=N[idx,j],S_at_peak=S[idx,j],B_at_peak=B[idx,j],P=p[idx,j],P_lift=openp[idx].max(),nominal=max(N[idx]/A+4*B[idx]/I),Smax=S[idx].max(),Nmax=N[idx].max(),peak_pressure=max((p[idx,j]+N[idx])/A+4*B[idx]/I)))
 if a==1:
  assert max(abs((N+S/.18).max(1)-[float(r['shellP18']) for r in oldR]))<1e-6
 for tag in ('foot','Q1','450','challenge'):
  ss=[p for p in tube if p['a']==a and p['group']==tag]
  print(tag,a,'P/lift/stress/s/n/pressure',*[round(max(v[q]for v in ss),3)for q in ('P','P_lift','nominal','Smax','Nmax','peak_pressure')])
 for name in ['P7A','P7W']:
  rows=readcsv('light/'+name+'box.csv')
  for v in rows:
   j=int(v['j'])
   r,y,z,A0,Iy,Iz,Iyz,yl,yh,zl,zh=(float(v[i]) for i in ('r','y','z','A','Iy','Iz','Iyz','yl','yh','zl','zh'))
   if r>49:continue
   c=math.cos(j*pi/3);s=math.sin(j*pi/3)
   fg=Q[:,j]@np.array([[c,0,-s],[0,1,0],[s,0,c]])
   mo=np.cross([53-r,Y-y,-z],fg)
   sy=(-mo[:,2]*Iy+mo[:,1]*Iyz)/(Iy*Iz-Iyz**2)
   sz=(mo[:,1]*Iz-mo[:,2]*Iyz)/(Iy*Iz-Iyz**2)
   stress=abs(fg[:,0])/A0+abs(sy)*max(yh-y,y-yl)+abs(sz)*max(zh-z,z-zl)
   for cat in ('foot','Q1','450','challenge'):
    idx=np.argmax(np.where([v['group']==cat for v in ids],stress,-1))
    out.append(dict(**ids[idx],name=name,a=a,ear=j,r=r,stress=stress[idx]))
  for tag in ['foot','challenge']:
   t=max((p for p in out if p['a']==a and p['name']==name and p['group']==tag),key=lambda x:x['stress'])
   print(name,tag,t['r'],t['stress'])
   if a==1 and name=='P7A':
    assert abs(max(float(v['peak'])for v in readcsv('light/'+name+tag+'.csv'))-t['stress'])<1e-6
save7('tube.csv',tube);save7('spokes.csv',out)
