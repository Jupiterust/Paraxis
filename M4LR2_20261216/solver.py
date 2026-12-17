import numpy as np,json,csv,math
from pathlib import Path
def rd(f):
 with open(f+'.csv',encoding='utf-8-sig')as h:return list(csv.DictReader(h))
def wr(f,rows):
 with open(f+'.csv','w',encoding='utf-8-sig',newline='')as h:w=csv.DictWriter(h,list(rows[0]));w.writeheader();w.writerows(rows)
def shift(p):
 x,y,z=p;M=np.eye(6);M[:3,3:]=[[0,z,-y],[-z,0,x],[y,-x,0]];return M
def mech(l,b,t,w,d):
 # beam coordinates y-world, transverse tangent, radial
 E=69000.;G=E/2.66
 A=d*w-(d-2*t)*(w-2*t)
 J=2*t*(d-t)**2*(w-t)**2/(d+w-2*t)
 K=np.zeros((12,12))
 for j,a in [(0,E*A),(3,G*J)]:
  v=np.zeros(12);v[j]=1;v[j+6]=-1;K+=np.outer(v,v)*a/l
 for j,m,s,breadth,depth in [(1,5,1,d,w),(2,4,-1,w,d)]:
  I=(breadth*depth**3-(breadth-2*t)*(depth-2*t)**3)/12
  v=np.zeros(12);v[[j,m,j+6,m+6]]=[1,s*l/2,-1,s*l/2]
  u=np.zeros(12);u[m]=1;u[m+6]=-1
  K+=12*E*I/(l**3*(1+12*E*I/(G*2*t*(depth-t)*l*l)))*np.outer(v,v)+E*I/l*np.outer(u,u)
 T=np.kron(np.eye(4),[[0,1,0],[-np.sin(b),0,np.cos(b)],[np.cos(b),0,np.sin(b)]])
 return T.T@K@T,A
mot=list(json.load(open('E:/Paraxis/M4L_20261216/motors.json')))
v=rd('E:/Paraxis/M4L_20261216/load/cases')
assert all(r['motor']==mot[j%8] and int(r['case_id'])==j//8 for j,r in enumerate(v))
P=np.array([[float(r[k])for k in 'xyz']for r in v[:8]])
loads=np.array([[float(r[k])for k in ('Fx','Fy','Fz','Mx','My','Mz')]for r in v]).reshape(-1,48).T
args=np.deg2rad([110,170])
directions=np.array([np.cos(args),[0,0],np.sin(args)]).T
