from loads import *
from itertools import product
def zz(x,t,w):return np.array([[a*t/2,b*w/2] for a,b in [(1,1),(1,-1),(-1,-1),(-1,1)]])+np.array([x,0])
def torsion(t,w):
 # Prandtl rectangle series, maximum on midpoint of long side
 a,b=sorted([t,w]);n=np.arange(1,60,2)*pi
 J=a**3*b/3*(1-192*a/b*sum(np.tanh(n*b/(2*a))/n**5))
 return J,a*(1-8*sum(1/(n*n*np.cosh(n*b/(2*a)))))/J
def matrices(branch,p,t,w):
 arr=[]
 tri=points(p)
 for r in [24,32,44,56,64]:
  poly,=slice_at(tri,r)
  arr.append((r,poly,'old',*np.ptp(poly,axis=0)))
 arr.extend([(24,zz(float(p['x']),h,b),name,h,b) for name,h,b in [('target',t,w),('thin',6,10),('plus2',t+2,w+2)]])
 return arr
def stress():
 geo=[];table=[];eyes=[];bend=[]
 E=69000;G=E/2.66
 for p,(t,w) in zip(profiles,[(12,16),(10,14),(10,14),(8,12)]):
  key=p['k'][2:];rows=[r for r in csv.DictReader((P/'forces.csv').open(encoding='utf-8-sig')) if r['key']==key]
  g=np.array([[float(r[k]) for k in ('s','Fx','Fy','Fz','My','Mz')] for r in rows])
  s,fx,fy,fz,my,mz=g.T
  # axial thrust all in this eye or all carried by the other one
  for r,poly,mode,h,b in matrices(key,p,t,w):
   A,c,I=section(poly)
   J,f=torsion(h,b)
   geo.append(dict(key=key,u=r,mode=mode,A=A,x=c[0],z=c[1],Ixx=I[0,0],Izz=I[1,1],Ixz=I[0,1],t=h,w=b,Jbox=J))
   dx=s-c[0];dz=-c[1]
   m1= -r*fz-dz*fy; torque=my+dz*fx-dx*fz;m2=mz+dx*fy+r*fx
   # Mx=-sum(z*sigma), Mz=sum(x*sigma)
   sc=np.linalg.solve(I,[m2,-m1]);normal=abs((poly-c)@sc+fy/A).max(0)
   sig2=abs((poly-c)@np.linalg.solve(I,[m2-r*fx,-m1])+fy/A).max(0)
   normal=np.maximum(normal,sig2)
   for i,row in enumerate(rows):
    item=dict(i=row['i'],key=key,model=row['model'],mode=mode,u=r,normal=normal[i],torque_Nm=max(abs(torque[i]),abs(torque[i]-dz*fx[i]))/1000,tau=None,vm_screen=None)
    if mode!='old':
     shear=f*abs(torque[i])+1.5*hypot(fx[i],fz[i])/A
     item.update(tau=shear,vm_screen=hypot(normal[i],sqrt(3)*shear))
    table.append(item)
   if mode=='old':continue
   # straight equivalent from r11 to 24, radial prismatic proxy, rigid tip offset 11
   u=24;Z=np.zeros((6,6));B0=np.eye(6)
   for rr in [17.5+v*6.5/sqrt(3) for v in [-1,1]]:
    D=B0.copy();D[3:,:3]=np.array([cross([dx[0]*(rr-11)/13,-rr,0],q) for q in np.eye(3)]).T
    Z+=6.5*D.T@np.diag([1/(.85*G*A),1/(E*A),1/(.85*G*A),1/(E*I[1,1]),1/(G*J),1/(E*I[0,0])])@D
   Y=np.array([fx,fy,fz,fx*0,my,mz]);y=Z@Y
   for i,row in enumerate(rows):
    bend.append(dict(i=row['i'],key=key,model=row['model'],mode=mode,du=np.linalg.norm(y[:3,i]),mrad=1e3*np.linalg.norm(y[3:,i]),U=.5*Y[:,i]@y[:,i]))
  for row in rows:
   if row['model']!='minimax':continue
   M=1000*float(row['M']);F=float(row['F']);T=abs(float(row['My']));Y=abs(float(row['Mz']))
   for D,h in [(24,6),(24,10),(26,12),(24,14),(28,14)]:
    d=18;A=(D-d)*h;Z=A*h/6;Zy=(D**3-d**3)*h/12/(D/2)
    # two rectangles on either side of bore as parallel terminal ligaments 
    bendxz=abs(float(row['Fy']))/A+Y/Z
    tau=T/Zy
    eyes.append(dict(i=row['i'],key=key,D=D,h=h,A=A,shearout=F/A,net_normal=bendxz,shear_Z=tau,peak14_min=4*M/(14*h*h),edge_h=M/h,quasi_linear=6*M/(14*h*h)+F/(14*h)))
 put('slices.csv',geo);put('stress.csv',table);put('flex.csv',bend);put('eye.csv',eyes)
 def peak(a,n,**v):return round(max(float(r[n]) for r in a if (int(r['i'])<96)==foot and all(r[k]==b for k,b in v.items())),3)
 for key in ['L2','L3','G2_L2','G2_L3']:
  for foot in [True,False]:
   kwargs=dict(key=key,model='minimax')
   print(key,foot,'normal24,all',peak(table,'normal',mode='old',u=24,**kwargs),peak(table,'normal',mode='old',**kwargs),'target',*[peak(table,n,mode='target',**kwargs) for n in ('normal','tau','vm_screen')], 'plus',peak(table,'vm_screen',mode='plus2',**kwargs),'flex',*[peak(bend,n,mode='target',**kwargs) for n in ('du','mrad')],'eye',*[peak(eyes,n,key=key,D=24,h=6) for n in ('shearout','net_normal','shear_Z','peak14_min')])
if __name__=='__main__':stress()
