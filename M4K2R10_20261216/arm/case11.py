from base11 import read
exports={}
from core10 import *
from cuts10 import angles
import sys,itertools

import strip
sects=json.loads(read('sections.json'))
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
 exports[i]=(cases,dim,fl,mo,keys,R0,v,mom,ut)
