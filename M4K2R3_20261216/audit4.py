from common4 import *
# independent inverse map equal stiffness rear groups and static drive boss
b=readcsv('fixed/loads.csv');tab=readcsv(P/'final.csv');err=[];local=[];H=[]
for radius,y,deg in [(53,-32.1,0),(53,-40.1,0),(49,-44.1,9)]:
 w=[]
 for a in np.radians(np.arange(6)*60+deg):
  x,z=radius*np.cos(a),radius*np.sin(a)
  w.append(np.vstack([np.eye(3),np.array([[0,-z,0],[z,0,-x],[0,x,0]])]))
 L=np.hstack(w);H.append((np.linalg.pinv(L),y))
for m0,(h,j,k,f,F,M) in enumerate(loads()):
 t=scenes['II_L_080' if h<96 else tab[h]['case']];side=tab[h]['side'];n=mnum(j,k)
 U=ms(t,side,n,phase[n])[:3,:3].T@ms(t,side,n,phase[n],spin=True)[:3,:3]
 for i,(G,y) in enumerate(H):
  W=np.r_[U@F,U@M+np.cross([0,-.5-y,0],U@F)];v=(G@W).reshape(-1,3)
  r=b[3*m0+i];assert int(r['i'])==h and int(r['m'])==n and int(r['frac'])==f
  err.append(max(abs(max(abs(v[:,1]))-float(r['Y'])),abs(max(np.linalg.norm(v[:,::2],axis=1))-float(r['V']))))
 for ct in [1,2,3]:
  T=abs(M[1]);V=np.linalg.norm(F[::2]);q=T/(18.25*ct)+V/ct
  local.append(dict(h=h,j=j,k=k,f=f,group=flag(h),effective=ct,load=q,mean=q/7,nominal_shear=4*q/(math.pi*3.5**2),bend=32*q/(math.pi*3.5**3)))
write4('dog_load.csv',local)
print('fixed rows',len(err),max(err))
for a in ['foot','Q1','450','challenge']:
 for n in (1,2,3):
  print(a,n,*(round(max(r[v] for r in local if r['group']==a and r['effective']==n),3) for v in ['load','mean','nominal_shear','bend']))
for v in ('loose','retained','retained_40'):
 print(v,min(float(z['head']) for z in readcsv('locks/oc.csv') if z['mode']==v and z['k']=='20000'))
for f in ('True','False'):
 z=[r for r in readcsv('locks/relief.csv') if r['foot']==f and r['kind']=='end' and r['share']=='pair' and float(r['err'])==.002]
 print(f,len(z),*(max(float(v[key]) for v in z) for key in ['peak','edge','root']))
for r in (6.6,10.3):
 print('center',r,math.pi*r*r*7.5*.0027)
P0=readcsv('K04_parts.csv')
for keys in ['B','ABHCD','R','S','ABHCDRS']:
 print(keys,sum(float(v['grams']) for v in P0 if v['key'][0] in keys))
print('changed part',[(f,sha(Path(f))) for f in ['arms/belt4.py','locks/lock4.py','fixed/fixed4.py','K04.step']])
