from pilots8 import *
# Y=-33 reference at rear pilot centre. positive slope along -Y, shoulder spring moment at Y=-32.1 only.
at=x<27.6;slope=.05*((L-x[at])/EI[at]).sum();c=.05*(1/EI[at]).sum();loc=53*np.c_[np.cos(ang),np.sin(ang)]
h=M+32.5*np.cross(e,F)
H=np.c_[h[:,2],-h[:,0]]
T=F[:,[0,2]]
area=math.pi*(ro**2-ri**2)
kn=1/(.05*sum(1/area[x<27.6])/69000)
Aend=math.pi*(16-3.44**2);kern=(16+3.44**2)/16
print(c,kn,Aend,kern)
boxes=readcsv(k7/'light/P7Adensebox.csv')
tabout=[];result=[]
for tag,gap,dev in [('nom',.04,0),('single',.04,.02),('tight',.02,.01)]:
 for k in (0,1e5,5e5,2e6,1e9):
  kr=k/(1+k*c);beta=kr*slope
  fp=flex-beta*slope
  ks=1/(fp+1/20000)
  off=t*(dev*np.array([1,-1,-1,-1,-1,-1]))[:,None]
  u,Q=solve(ks,gap,off,np.ones(6))
  P0=(H+beta*T)/(3*53**2*kn+6*kr)
  N=kn*P0@loc.T+F[:,1:2]/6
  m=kr*P0[:,None,:]-beta*Q
  assert np.max(abs(N@loc+m.sum(1)-H))<1e-5 and np.max(abs(N.sum(1)-F[:,1]))<1e-6
  for j,phi in enumerate(ang):
   w=np.array([[math.cos(phi),0,-math.sin(phi)],[0,1,0],[math.sin(phi),0,math.cos(phi)]])
   force=np.c_[Q[:,j,0],N[:,j],Q[:,j,1]]@w
   moment=np.c_[-m[:,j,1],np.zeros(len(N)),m[:,j,0]]@w
   for b in boxes:
    if int(b['j'])!=j%2:continue
    r,y,z,a,iy,iz,iyz,yl,yh,zl,zh=(float(b[q])for q in ('r','y','z','A','Iy','Iz','Iyz','yl','yh','zl','zh'))
    H0=np.cross([53-r,-33-y,-z],force)+moment
    stress=abs(force[:,0])/a+abs(np.c_[-H0[:,2],H0[:,1]]@np.linalg.inv([[iz,-iyz],[-iyz,iy]]))@np.array([max(yh-y,y-yl),max(zh-z,z-zl)])
    for g0 in ('foot','challenge'):
     i=np.argmax(np.where([v['group']==g0 for v in ids],stress,-1))
     result.append(dict(**ids[i],tag=tag,K=k,r=r,j=j,peak=stress[i],torque=H0[i,0]))
  for cat in ('foot','challenge'):
   q=max([b for b in result if b['group']==cat and b['K']==k and b['tag']==tag],key=lambda r:r['peak'])
   print(cat,tag,k,q['r'],q['j'],round(q['peak'],3));tabout.append(q)
save8('webpeaks.csv',tabout);save8('web.csv',result)
