from armE import *
P=e/'M4K2_20261216'
check(P/'SHA256.txt','CC7AF9A2F3CFDF45E8106922A446D1E6D81CDDC50E9A1B78B1FF38DA9A35B27D')
motor=Path('D:/下载/joint motor.step')
assert sha(motor)=='53081DDA6B658D335CDD0239FF37F549FC382D89BBE9FB9F06E28BFE05F64AE2'
def readmotor():
 a=list(g.walk(g.read(motor),g.TopAbs_SOLID));assert len(a)==4
 return a
def make():
 a=readmotor()
 for i,t in enumerate(a):
  print(i,g.box(t),g.mass(t),g.BRepCheck_Analyzer(t).IsValid())
  vv=np.array(g.mesh(t)).reshape(-1,3);np.save('part%d.npy'%i,vv)
  print(len(vv),np.linalg.norm(vv[:,[0,2]],axis=1).max())
def ms(t,side,i,phase=0,recess=1.,spin=False):
 # front plane shifted back from archived output-face reference to miss driven plates
 sign=1 if i in [2,3] else -1
 s0={1:-56,2:56,3:-75,4:75}[i]
 o=frame(t,side)[0]
 b=rot(t,'Body.hip_reference')
 n=-b[:,2];x=b[:,0];y=sign*n;z=np.cross(x,y)
 a=np.deg2rad(phase);c,h=np.cos(a),np.sin(a)
 r=np.array([x*c+z*h,y,-x*h+z*c]).T
 if spin:
  code=side+'.'+['','L1','L4','G2_L1','G2_L4'][i]
  r=rot(t,code)@rot(ref,code).T@rot(ref,'Body.hip_reference')@b.T@r
 return xf(r,o+n*(s0-sign*recess))
def mim(t,side,j):
 return basis(t,side,j)@xf(np.diag([-1.,-1.,1.]),[381.29542519976 if j=='C' else 150,0,0])
def xyz(T,pts):return pts@T[:3,:3].T+T[:3,3]
if __name__=='__main__':make()
