from solver import *
import hashlib
base='E:/Paraxis/'
r4=base+'M4LR4_20261216/'
r3=base+'M4LR3_20261216/'
r1=base+'M4L_20261216/'
files=[]
for root,paths in [(r4,['precision/I_gains.csv','precision/I_cases.csv','motor/meshstock.step','motor/meshP3.step','motor/mapP3.csv','motor/flexrear.py','motor/flexrear.csv']),(r3,['budget.csv','Isol.npz']),(r1,['motors.json','load/cases.csv']),(base+'M4LR2_20261216/',['solver.py'])]:
 hashes={k:h for h,k in [line.split('  ',1) for line in Path(root+'SHA256.txt').read_text(encoding='utf-8-sig').splitlines()]}
 for path in paths:
  data=Path(root+path).read_bytes()
  h=hashlib.sha256(data).hexdigest().upper()
  assert hashes[path]==h
  files.append(dict(path=(root+path)[len(base):],bytes=len(data),sha256=h))
wr('source',files)
T=json.loads(Path(r1+'motors.json').read_bytes())
gains=rd(r4+'precision/I_gains')
W=rd(r4+'precision/I_cases')
g=np.zeros((8,832,6,3))
for i,key in enumerate(mot):
 for p,lo,hi in [('II_L_080',0,768),('Q1_K012',768,800),('Wheel_450',800,832)]:
  data=[t for t in gains if t['motor']==key and t['pose']==p]
  assert [t['input']for t in data]==['tx','ty','tz','rx','ry','rz']
  g[i,lo:hi]=[[float(t[x])for x in 'xyz']for t in data]
D=np.load(r3+'Isol.npz')['D'][:48].T.reshape(-1,8,6).transpose(1,0,2)
ve=np.array([[[float(row['E_'+x]) for x in 'xyz']for row in W if row['side']==s]for s in 'LR'])
def project(d):return np.einsum('mki,mkij->mkj',d,g)
def byside(v):return v.reshape(2,4,832,3).sum(1)
assert abs(byside(project(D))-ve).max()<1e-8
mat=np.array([np.kron(np.eye(2),np.array(T[k])[:3,:3]) for k in mot])
F=loads.reshape(8,6,832).transpose(0,2,1)
assert abs(mat@mat.transpose(0,2,1)-np.eye(6)).max()<1e-10
V=F@mat
norm=lambda t:np.linalg.norm(t,axis=-1)
calc=lambda x:(x*V).sum(2)
p3=rd(r4+'motor/mapP3')
assert [q['T']for q in p3]==mot
mass=np.array([float(q['grams_saved'])for q in p3])
cent=np.array([[float(q[k])for k in 'xyz']for q in p3])
old={210+int(t['N16add'])//4:float(t['remaining'])for t in rd(r3+'budget') if t['model']=='I' and t['prior']=='A' and t['allocation']=='allow_frame_etc'}
print(old)
single=[];mix=[];allcases=[]
for h in (3.2,2.2):
 H=np.load('H'+str(h)+'.npz')
 X=V@H['stock'];Y=V@H['P3'];d=Y-X
 W0=calc(X);W3=calc(Y);dw=W3-W0
 print('eig',h,np.linalg.eigvalsh(H['P3']-H['stock']))
 assert dw.min()>0
 delta=d@mat.transpose(0,2,1);inc=project(delta)
 diff=np.degrees(norm(delta[:,:,3:]))
 O=project(X@mat.transpose(0,2,1))
 et=ve+byside(O)
 for name,z in [('stock',X),('P3',Y)]:
  prev=next(r for r in rd(r4+'motor/flexrear')if r['name']==name and float(r['h'])==h)
  for key,val in [('U',norm(z[:,:,:3]).max()),('R',np.degrees(norm(z[:,:,3:])).max()),('work',calc(z).max())]:
   assert abs(float(prev[key])-val)<1e-9
 for i,m in enumerate(mot):
  for group,a,b in [('all',0,832),('foot',0,768),('Q1',768,800),('wheel',800,832)]:
   metrics=dict(work0=W0,workP3=W3,dwork=dw,dtrans=norm(delta[:,:,:3]),ddeg=diff,dE=norm(inc))
   row=dict(h=h,key=m,group=group)
   for key,x in metrics.items():
    j=a+np.argmax(x[i,a:b]);row[key]=x[i,j];row[key+'_id']=j
   single.append(row)
  if h==2.2:
   allcases.extend(dict(key=m,id=j,work0=W0[i,j],workP3=W3[i,j],dwork=dw[i,j],ddeg=diff[i,j],dE=norm(inc[i,j]))for j in range(832))
 for mask in range(16):
  idx=[i for i in range(8)if mask&(1<<(i%4))]
  sel=np.array([i in idx for i in range(8)])
  subset=''.join(mot[i][-1]for i in idx if i<4)or 'stock'
  a=(dw*sel[:,None]).sum(0)
  b=byside(inc*sel[:,None,None])
  q=(mass[sel,None]*cent[sel]).sum(0)
  massdelta=mass[sel].sum()
  h2,j=np.unravel_index(norm(b).argmax(),(2,832))
  mix.append(dict(h=h,set=subset,plates=len(idx),credit_g=massdelta,max_dwork=a.max(),work_id=a.argmax(),max_single_dwork=(dw*sel[:,None]).max(),max_ddeg=(diff*sel[:,None]).max(),max_dE=norm(b).max(),E_side='LR'[h2],E_id=j,Epeak=norm(et+b).max(),**{'rem'+str(m):x+massdelta for m,x in old.items()},**{'Q'+k:v for k,v in zip('xyz',q)}))
wr('slot',single);wr('mix',mix);wr('cases',allcases)
for t in single:
 if t['h']==2.2 and t['group']=='all':print(t['key'],*[round(t[q],7)for q in ('work0','workP3','dwork','ddeg','dE')],t['dwork_id'],t['dE_id'])
for t in mix:
 if t['h']==2.2:print(t['set'],*[round(t[q],7)for q in ('max_dwork','max_ddeg','max_dE','Epeak')])
# Geometric axial mirror is a separate rule from homologous numbering.
alternates=[]
pairings=[('same',[0,1,2,3]),('Ymirror',[1,0,3,2])]
for h in (3.2,2.2):
 H=np.load('H'+str(h)+'.npz')
 delta=(V@(H['P3']-H['stock']))@mat.transpose(0,2,1)
 dw=(F*delta).sum(2); inc=project(delta)
 for method,rt in pairings:
  for mask in range(16):
   choice=[j for j in range(4) if mask&(1<<j)]
   idx=choice+[rt[j]+4 for j in choice]
   sel=np.array([i in idx for i in range(8)])
   keys='+'.join([mot[i]for i in idx])or 'stock'
   q=(mass[sel,None]*cent[sel]).sum(0)
   if method=='Ymirror':assert abs(q[1])<1e-6
   credit=mass[sel].sum()
   b=norm(byside(inc*sel[:,None,None]))
   work=(dw*sel[:,None]).sum(0)
   # reassign removed mass at reference XYZ=(0,0,75)
   cg=(credit*np.array([0,0,75])-q)/15000
   alternates.append(dict(h=h,rule=method,key=keys,plates=len(idx),credit=credit,max_dwork=work.max(),max_dE=b.max(),max_ddeg=(np.degrees(norm(delta[:,:,3:]))*sel[:,None]).max(),Qy=q[1],dx=cg[0],dy=cg[1],dz=cg[2]))
wr('pair',alternates)
for r in alternates:
 if r['h']==2.2 and r['rule']=='Ymirror' and r['plates'] in (2,4):
  print(r['key'],*[round(r[k],6)for k in ('max_dwork','max_dE','max_ddeg','dy')])
from scipy.linalg import eigvalsh
for h in (3.2,2.2):
 a=np.load('H'+str(h)+'.npz')
 eigen=eigvalsh(a['P3'],a['stock'])
 print('ratio',h,eigen)
 assert eigen.min()>1
for rule in ['same','Ymirror']:
 for n in [2,4]:
  for h in (3.2,2.2):
   rr=[q for q in alternates if q['rule']==rule and q['plates']==n and q['h']==h]
   print(h,rule,n,*[min(rr,key=lambda t:t[k])['key'] for k in ['max_dwork','max_ddeg','max_dE']])
