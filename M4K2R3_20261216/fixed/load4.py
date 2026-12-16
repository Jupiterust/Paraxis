from clear import *
old=e/'M4K2R2_20261216'
check(old/'SHA256.txt','462FECF3C9D0B4F98A5C475832B397124829A577816B4D5A3B09BA97153D2AFC')
labels=readcsv(P/'final.csv');res=[]
for v in readcsv(old/'flange.csv'):
 i=int(v['i']);m=int(v['m']);s=labels[i]['side']
 t=scenes[labels[i]['case'] if i>=96 else 'II_L_080']
 U=ms(t,s,m,phase[m])[:3,:3].T@ms(t,s,m,phase[m],spin=True)[:3,:3]
 L=U@np.array([float(v['F'+z]) for z in 'xyz']);M=1000*U@np.array([float(v['M'+z])for z in 'xyz'])
 for nm,y,R,ang in [('shell',32.1,53,0),('plate',40.1,53,0),('frame',44.1,49,9)]:
  N=M+np.cross([0,y-.5,0],L)
  X=np.array([[x,0,z]for x,z in [a.point(R,j+ang)for j in range(0,360,60)]])
  G=L/6+np.cross([0,N[1],0],X)/(6*R*R)
  G[:,1]+=(X[:,0]*N[2]-X[:,2]*N[0])/(3*R*R)
  assert np.linalg.norm(np.cross(X,G).sum(0)-N)<1e-7 and np.linalg.norm(G.sum(0)-L)<1e-7
  res.append(dict(i=i,m=m,frac=v['share'],plane=nm,group='foot' if i<96 else 'challenge' if 98<=i<170 else 'normal',Y=max(abs(G[:,1])),V=max(np.linalg.norm(G[:,::2],axis=1)),tilt=np.linalg.norm(N[::2])/1000))
store('loads.csv',res)
for nm in ('shell','plate','frame'):
 for group in ('foot','normal','challenge'):
  rows=[r for r in res if r['plane']==nm and r['group']==group]
  print(nm,group,*[round(max(r[z]for r in rows),4)for z in ['Y','V','tilt']])
plate=a.motor4()[1]
for r in [45,47]:
 b=g.cut(plate,g.cyl(r,0,11,0,-42,(0,1,0)))
 print(r,g.mass(b),len(list(g.walk(b,g.TopAbs_SOLID))),g.BRepCheck_Analyzer(b).IsValid())
print('chord',math.hypot(*np.subtract(a.point(53,0),a.point(49,9))))
