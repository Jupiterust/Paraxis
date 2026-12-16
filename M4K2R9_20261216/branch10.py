from core10 import *
from cuts10 import angles
import sys,itertools
sys.path.insert(0,str(k9/'interfaces'))
import strip
sects=json.loads(Path('sections.json').read_text())
data=list(loads())
results=[];raw=[];force=[];equils=[]
for i in (2,3):
 S=sects[str(i)]
 A=np.array(S['face']);heads=np.array(S['heads']);T=np.array(S['T'])[:3,:3]
 tags=[v for v in data if v[1]=='C' and v[2]==i]
 cases=[(h,k,sg) for h,_,_,k,*_ in tags for sg in (1,-1)]
 n=len(cases)
 f0=np.array([v[4]*sg for v in tags for sg in (1,-1)])
 m0=np.array([v[5]*sg for v in tags for sg in (1,-1)])
 fl=f0@T.T;mo=m0@T.T+np.cross([0,54.5,0],fl)
 phi=np.radians([90,210,330]);ut=np.c_[np.sin(phi),phi*0,-np.cos(phi)]@T.T;rr=np.c_[np.cos(phi),phi*0,np.sin(phi)]@T.T
 m=strip.m=16
 dx=3.48*((np.arange(m)+.5)/m-.5)
 strip.L=np.c_[np.repeat(np.c_[np.sin(phi),-np.cos(phi)],m,axis=0),np.tile(1+dx/17.62,3)]
 strip.errors=np.zeros((len(fl),3*m))
 _,key,_,_=strip.solve(80000*3.48/3.6,0,np.full(3*m,.017),.02,np.zeros(2),np.c_[f0[:,0],f0[:,2],m0[:,1]/17.62])
 keys=key.reshape(n,3,m)
 R0=(17.62+dx)[None,:,None]*rr[:,None,:]+np.array([0.,56.7,0.])
 v=keys[:,:,:,None]*ut[None,:,None,:]
 mom=np.cross(R0,v)
 transfer=mo-mom.sum((1,2))
 assert max(abs(transfer[:,1]))<2e-5
 dim=np.c_[fl[:,1],transfer[:,2],-transfer[:,0]]
 contact=heads[:,0]/heads[:,0,:1]
 for P0 in [0,700,1250,1600]:
  dist=dim+P0*contact.sum(0)
  co=dist@np.linalg.inv(A)
  pmin=co[:,0]-22*np.linalg.norm(co[:,1:],axis=1)
  minimum=(22*np.linalg.norm(co[:,1:],axis=1)*A[0,0]-fl[:,1])/6
  for h,q in enumerate(cases):force.append(dict(i=i,h=q[0],k=q[1],sg=q[2],group=flag(q[0]),p=P0,minP=pmin[h],need=minimum[h]))
  if P0 and min(pmin)<0:
   print('not all closed',i,P0,min(pmin),sum(pmin<0))
  for cut in S['cuts']:
   x=cut['x'];segments=cut['section']
   a=np.array(cut['disk']);bs=np.array(cut['heads'])/heads[:,0,:1]
   normal=co@a-P0*bs.sum(0)
   # midpoint of loaded flat on slot wall, nominal +/-2.23
   points=R0[None,:,:,0]+np.sign(keys)*ut[None,:,None,0]*2.23
   take=points<x
   F=(take[:,:,:,None]*v).sum((1,2));F[:,1]+=normal[:,0]
   M=(take[:,:,:,None]*mom).sum((1,2));M[:,2]+=normal[:,1];M[:,0]-=normal[:,2]
   if x>22:
    err=max(np.max(abs(F-fl)),np.max(abs(M-mo)));equils.append(err);assert err<2e-5
   mats=np.array([s['mat'] for s in segments]);K=mats.sum(0)
   load=np.c_[F[:,0],x*F[:,1]-M[:,2],M[:,1]+x*F[:,2]]
   whole=np.c_[fl[:,0],x*fl[:,1]-mo[:,2],mo[:,1]+x*fl[:,2]]
   for mode,D in [('joint',load),('remote',whole)]:
    if mode=='remote' and P0:continue
    if mode=='joint' and not P0:continue
    coeff=D@np.linalg.inv(K)
    parts=np.einsum('ij,bjk->ibk',coeff,mats)
    assert abs(parts.sum(1)-D).max()<1e-6
    corners=np.array([[1,y,z]for s in segments for y in [s['box'][1],s['box'][4]]for z in [s['box'][2],s['box'][5]]])
    sig=abs(coeff@corners.T).max(1)
    for grp in ('foot','Q1','450','challenge'):
     select=[j for j,(h,k,sg)in enumerate(cases) if flag(h)==grp and (P0==0 or pmin[j]>=0)]
     if not select:continue
     j=max(select,key=lambda j:sig[j]);h,k,sg=cases[j]
     res=dict(i=i,group=grp,p=P0,x=x,mode=mode,valid=len(select),sig=sig[j],h=h,k=k,sg=sg,net=D[j,0],My=D[j,2],Mz=-D[j,1],b1=parts[j,0,0],b2=parts[j,1,0]if len(parts[j])>1 else '',minP=pmin[j] if P0 else '')
     results.append(res)
     if P0:raw.append(dict(**res,F=F[j].tolist(),M=M[j].tolist(),face=co[j].tolist(),key=keys[j].tolist(),coeff=coeff[j].tolist()))
 print(i,'P needed',max(minimum),'contact',A[0,0])
print('res',max(equils))
out10('sections.csv',results);out10('face.csv',force);Path('branch_raw.json').write_text(json.dumps(raw))
for grp in ['foot','challenge']:
 for pp in (0,700,1250,1600):
  r=[v for v in results if v['group']==grp and v['p']==pp]
  print(grp,pp,[(x,round(max([v['sig']for v in r if v['x']==x],default=-1),2)) for x in angles])

