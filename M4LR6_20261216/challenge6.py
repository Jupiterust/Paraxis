from flex6 import *
rows=[];snaps=[]
S=base()[0]+plate('')
for scale in [.1,.2,.25,.5,1]:
 for label,loc,free in [('nom',.05,.30),('tight',.07616,.25384),('wide',.02384,.34616)]:
  for pose,i,j in poses:
   for mir in [0,1]:
    D=arms(pose,mir)*scale
    a=run(S+D,pose,mir,12,loc,free)
    y=a['f'];du=D@y
    r=a['r'];k0=np.array([xyz(t,'u')for t in axes if t['pose']==pose])
    if mir:k0=k0[perm]@Y
    energy=np.zeros(y.shape[1])
    for k in range(8):
     x=r[k//2];b0=unit(k0[k]-x*(x@k0[k]));n=np.cross(x,b0)
     p0=np.r_[0,125 if k>3 else -125,0];f=y[k*6:k*6+3];M=y[k*6+3:k*6+6]+np.cross(P[k]-p0,f.T).T
     table=tables[('G2_' if k%4>=2 else '')+'L'+str(k%2+2)]
     for p,q in zip(table,table[1:]):
      dl=np.hypot(p[0]-q[0],p[1]-q[1])
      for t in [.5-np.sqrt(1/12),.5+np.sqrt(1/12)]:
       yy,xx,w,h=(1-t)*np.array(p)+t*np.array(q)
       m=M-np.cross(xx*x+yy*b0,f.T).T
       l,g=sorted([w,h]);jt=g*l**3*(1/3-.21*l/g*(1-l**4/(12*g**4)))
       energy+=scale*dl/138000*((2.66/.85*((x@f)**2+(n@f)**2)+(b0@f)**2)/(w*h)+12*(x@m)**2/w/h**3+2.66*(b0@m)**2/jt+12*(n@m)**2/h/w**3)
    e=abs(energy-(du*y).sum(0)).max();assert e<1e-6
    if label=='nom' and scale==1:snaps.append(a)
    for k,key in enumerate(['LC','LD','RC','RD']):
     rows.append(dict(scale=scale,label=label,pose=pose,flip=mir,pair=key,hit=(a['spare'][k]<1e-8).sum(),spare=a['spare'][k].min(),b2=abs(a['W'][k]-a['q'][k]).max(),b3=abs(a['q'][k]).max(),E=norm(a['tip']).max(),work_err=e))
wr('challenge',rows)
np.savez_compressed('12flex',**{k:np.hstack([s[k] for s in snaps])for k in ('a','b','W','u','f','q','z')},tip=np.concatenate([s['tip']for s in snaps],axis=2),X=base()[2],D=base()[4]@np.hstack([s['f']for s in snaps]),ix=np.concatenate([a['ix']for a in snaps]),flip=np.concatenate([np.full(len(a['ix']),i%2)for i,a in enumerate(snaps)]))
for s in [.1,.2,.25,.5,1]:
 for lab in ['nom','tight','wide']:
  a=[r for r in rows if r['scale']==s and r['label']==lab]
  print(s,lab,round(max(r['E']for r in a),4),[sum(t['hit']for t in a if t['pair']==k) for k in ['LC','LD','RC','RD']],round(min(t['spare']for t in a),5))

