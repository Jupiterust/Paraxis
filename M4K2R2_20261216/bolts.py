from design import *
# Centered circular equal stiffness fastener group. Kinematic trial only.
rows=[];table=readcsv(P/'final.csv')
for row in readcsv('flange.csv'):
 n=int(row['m']);F=np.array([float(row['F'+q]) for q in 'xyz']);M=1000*np.array([float(row['M'+q]) for q in 'xyz'])
 t=scenes['II_L_080' if int(row['i'])<96 else table[int(row['i'])]['case']]
 side=table[int(row['i'])]['side'];U=ms(t,side,n,phase[n],spin=True);V=ms(t,side,n,phase[n])
 for label,R in [('flange',16),('rear',53)]:
  H=V[:3,:3].T@U[:3,:3] if label=='rear' else np.eye(3)
  f=H@F;mm=H@M+np.cross([0,39.6 if label=='rear' else 0,0],f)

  ang=np.arange(6)*np.pi/3;pos=R*np.stack([np.cos(ang),np.zeros(6),np.sin(ang)],axis=1)
  L=f/6+mm[1]*np.cross([0,1,0],pos)/(6*R**2)
  L[:,1]+=(mm[2]*pos[:,0]-mm[0]*pos[:,2])/(3*R**2)
  assert np.linalg.norm(np.cross(pos,L).sum(0)-mm)<1e-7 and np.linalg.norm(L.sum(0)-f)<1e-7
  rows.append(dict(i=row['i'],j=row['j'],m=n,frac=row['share'],plane=label,peak_abs_y=max(abs(L[:,1])),peak_shear=max(np.linalg.norm(L[:,::2],axis=1)),tilt_Nm=np.linalg.norm(mm[::2])/1000))
save('groups6.csv',rows)
for label in ['flange','rear']:
 for s in ['foot','normal','challenge']:
  rr=[r for r in rows if r['plane']==label and ('foot' if int(r['i'])<96 else 'challenge' if 98<=int(r['i'])<170 else 'normal')==s]
  print(label,s,*(round(max(v[k] for v in rr),3)for k in ['peak_abs_y','peak_shear','tilt_Nm']))
