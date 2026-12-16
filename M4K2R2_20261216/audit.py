from design import *
q=readcsv(P/'final.csv');raw=json.loads((P/'final.json').read_bytes());aff=readcsv(K/'shaft/affine.csv')
old=json.loads((P/'final_profile.json').read_bytes())
checks={(int(v['i']),v['arm'],int(v['k']),int(v['frac'])):v for v in readcsv('shift/bands.csv') if v['tag']=='D10'}
rows=[];slots=[];fl=[];pl=[]
def stress(F,M,t,w):
 return abs(F[1])/(t*w)+6*abs(M[0])/(t*w*w)+6*abs(M[2])/(w*t*t)
for h,z in enumerate(q):
 side=z['side'];t=scenes[z['case'] if h>=96 else 'II_L_080']
 for b,j in enumerate('CD'):
  data=raw[h*2+b];s=np.array(data['s']);R=np.column_stack((np.zeros(len(s)),data['R']));A=float(aff[2*(h//2)+b]['axial'])
  o=frame(t,side)[0];U=basis(t,side,j)[:3,:3]
  for i in (2,3):
   pick=s>81 if i==2 else s<81
   a=frameS(t,side,j,i)[:3,0];n=mnum(j,i);T=ms(t,side,n,phase[n],spin=True)
   V=place(t,j,i,side)[:3,:3];Rin=frameM(t,side,j,i)[:3,:3]@flat(j)[:3,:3]
   same=np.linalg.inv(frameM(t,side,j,i))@T
   base0=np.linalg.inv(frameM(ref,'L',j,i))@ms(ref,'L',n,phase[n])
   C=T[:3,3]-.5*T[:3,1]-o
   M=U@np.cross(np.outer(s[pick],[1,0,0]),R[pick]).sum(0)
   for f in (0,1):
    F=U@(R[pick].sum(0)-[f*A,0,0])
    rad=F-a*(a@F);mom=M-a*(a@M)
    r=[]
    for x in pair(j):
     couple=mom-np.cross((x+10)*a,F)
     d=np.cross(couple,a)/20
     r.append(max(np.linalg.norm(rad/2-d),np.linalg.norm(rad/2+d)))
    cr=checks[h,j,i,f];err=max(abs(r[0]-float(cr['BR'])),abs(r[1]-float(cr['AR'])))
    L=T[:3,:3].T@F;B=T[:3,:3].T@(M-np.cross(C,F))
    y=Rin.T@F;mm=Rin.T@M-np.cross([26,59 if j=='C' else 72,0],y)
    plate=abs(y[0])/96+6*abs(mm[1])/6/16**2+6*abs(mm[2])/16/6**2
    for v,w,dy,mode in [(6,16,0,'K03'),(9,22,1.5,'K03R') if j=='C' else (8,20,-1,'K03R')]:
     for x in [23.1,26,35,48.9,49.1,50.9]:
      dh,ww,off=(v,w,dy) if x<49 else (6,16,0)
      m=Rin.T@M-np.cross([x,(59 if j=='C' else 72)+off,0],y)
      sig=abs(y[0])/(dh*ww)+6*abs(m[1])/dh/ww**2+6*abs(m[2])/ww/dh**2
      pl.append(dict(i=h,j=j,k=i,frac=f,foot=h<96,mode=mode,x=x,sigma=sig))
    fl.append(dict(i=h,foot=h<96,j=j,k=i,m=n,share=f,Fx=L[0],Fy=L[1],Fz=L[2],Mx=B[0]/1000,My=B[1]/1000,Mz=B[2]/1000,radial=np.linalg.norm(L[::2]),axial=abs(L[1]),overturn=np.linalg.norm(B[::2])/1000,torque=abs(B[1])/1000,plate=plate,trans_err=abs(same-base0).max(),ear_err=err,free=abs(a@M)))
    for d,x,u,w in old[name(j,i)[2:]][1:5]:
     m=V.T@M-np.cross([x,d,0],V.T@F)
     slots.append(dict(i=h,foot=h<96,j=j,k=i,d=d,share=f,orig=stress(V.T@F,m,u,w),new=stress(V.T@F,m,u,w-1.5*(d>12))))
save('station.csv',pl);save('flange.csv',fl);save('arm_sections.csv',slots)
for key in ['trans_err','ear_err','free']:print(key,max(r[key] for r in fl))
for j in 'CD':
 for foot in (True,False):
  data=[r for r in fl if r['j']==j and r['foot']==foot];sec=[r for r in slots if r['j']==j and r['foot']==foot]
  print(j,foot,*[(k,round(max(x[k] for x in data),3)) for k in ['radial','axial','overturn','torque','plate']],*[round(max(x[k] for x in sec),3) for k in ['orig','new']])
for r in readcsv("retention/OC.csv"):
 if r['k']=='20000' and r['mode']=='adjust_fit':
  x=float(r['angle_mrad'])*.001;v=float(r['offset']);B=11.01
  a=.135-np.hypot(x*B,v)-.014*B/9.3-.01;b=.29-(.1465+.014*B/9.3+.01)-x*B;c=.085-v-2.41*(x+.014/9.3)-.02
  rows.append([a,b,c])
  assert np.allclose([a,b,c],[float(r[k]) for k in ['centered','shoulder','head_drift20']])
print(len(rows),np.min(rows,axis=0))
for z in [0,.0022]:
 for f in ['True','False']:
  data=[r for r in readcsv('retention/combo.csv') if r['foot']==f and float(r['slope'])==z and float(r['err'])==.002 and float(r['rel'])==(.003 if z else 0)]
  print(z,f,len(data),max(float(r['peak']) for r in data))
for f in ['fit','fitB','fitC','fitD']:
 rr=readcsv(f+'.csv');print(f,len(rr),sum(float(r['gap'])<=0 for r in rr))


for j in 'CD':
 for foot in [True,False]:
  for mode in ['K03','K03R']:
   rr=[r for r in pl if r['foot']==foot and r['j']==j and r['mode']==mode]
   print(j,foot,mode,[round(float(max(r['sigma'] for r in rr if r['x']==x)),1) for x in sorted(set(y['x'] for y in rr))])
