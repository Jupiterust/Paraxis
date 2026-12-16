from shop10 import *
forces=json.loads((k9/'forces.json').read_bytes())
loads=readcsv(k9/'chain.csv')
assert len(forces)==len(loads)==960
q=np.array([v['Q']for v in forces]);m=np.array([v['m']for v in forces]);n=np.array([v['N']for v in forces])
rows=readcsv('slices.csv');out=[]
for j in range(6):
 alpha=j*pi/3;X=math.cos(alpha);Z=math.sin(alpha)
 rot=np.array([[X,0,-Z],[0,1,0],[Z,0,X]])
 F=np.c_[q[:,j,0],n[:,j],q[:,j,1]]@rot
 M=np.c_[-m[:,j,1],np.zeros(len(m)),m[:,j,0]]@rot
 for b in rows:
  if int(b['j'])!=j:continue
  r,y,z,a,iy,iz,iyz,yl,yh,zl,zh=(float(b[w])for w in ('r','y','z','A','Iy','Iz','Iyz','yl','yh','zl','zh'))
  H=np.cross([53-r,-33-y,-z],F)+M;P=np.linalg.inv([[iz,-iyz],[-iyz,iy]])
  C=np.c_[-H[:,2],H[:,1]]@P
  sig=abs(F[:,0])/a+abs(C)@np.array([max(yh-y,y-yl),max(zh-z,z-zl)])
  for grp in ['foot','challenge']:
   i=max([k for k,v in enumerate(loads)if v['group']==grp],key=lambda k:sig[k])
   out.append(dict(name=b['name'],r=r,j=j,grp=grp,peak=sig[i],index=i,control=loads[i]['idx'],torsion=H[i,0],Iy=iy,Iz=iz,A=a))
tab('stress10.csv',out)
for grp in ['foot','challenge']:
 for name in ['P9','A','B']:
  rows1=[r for r in out if r['name']==name and r['grp']==grp]
  for x in ([37.5],[45.99],[46.01],list(np.unique([r['r']for r in rows1 if 44.45<=r['r']<46]))):
   b=max([r for r in rows1 if r['r']in x],key=lambda v:v['peak'])
   print(name,grp,b['r'],b['j'],round(b['peak'],3),round(b['torsion'],2),b['index'])
for d in [2.5,3.,4.]:
 ds=[2.5,2.4,3.1] if d==2.5 else [d,d-.2,d+.6]
 for E in [200000,550000]:
  c=sum((x2**3-x1**3)*64/(3*pi*E*d0**4)for x1,x2,d0 in zip([0,3.2,6.2],[3.2,6.2,30],ds))
  print('test',d,E,c,.05/c)

