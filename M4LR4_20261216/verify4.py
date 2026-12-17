from solver import *
z=np.load('Rsol.npz')
Q=z['ear'][:,:,:,:,2,:].sum(axis=3)
L=np.max(abs(Q));print('axial',L,abs(Q.sum(2)).max(),abs(Q).sum(2).max(),np.unravel_index(abs(Q).argmax(),Q.shape))
r=2.01;R=2.25
a=.5*np.pi*(R*R-r*r)+R*R*math.acos(r/R)-r*math.sqrt(R*R-r*r)
print('key area,press,stress, defl',a,L/a,6*L*3.75/6.9/.6**2,4*L*3.75**3/200000/6.9/.6**3)
print('sleeve',L/(np.pi*(3.4**2-3.01**2)),L/(np.pi*(3.4**2-2.7**2)))
print('sensitivity',*[max(float(t[v])for t in rd('transfer'))for v in ['pressure','bend']])
A=rd('precision/L04R_axes')
rows=rd('precision/L04R_cases')
d=z['D'][:48].T.reshape(-1,8,6)
norm=lambda v:np.linalg.norm(v,axis=-1)
unit=lambda v:v/norm(v)
xyz=lambda y,k:np.array([float(y[k+b]) for b in 'xyz'])
cross=np.cross
errors=[]
for side,j in [('L',0),('R',4)]:
 for pose in ['II_L_080','Q1_K012','Wheel_450']:
  sub=[t for t in rows if t['side']==side and t['pose']==pose]
  i=[int(t['id'])for t in sub];mv=d[i,j:j+4]
  O=np.array([0,-125 if not j else 125,0])
  x=mv[:,:,:3]+cross(mv[:,:,3:],O-P[j:j+4])
  rays=[];v=[]
  for label,k,l in [('C',0,381.2954252),('D',2,150)]:
   axes=[t for t in A if t['group']==label and t['side']==side and t['pose']==pose]
   u1,u2=[xyz(t,'u') for t in axes];r=xyz(axes[0],'r')
   p=x[:,k]-x[:,k+1];w1,w2=mv[:,k,3:],mv[:,k+1,3:]
   for name,y in [('O',norm(p)),('J3_radial',norm(cross(p,r))),('axis_deg',np.degrees(norm((w1-w2)[:,[0,2]])))]:
    errors.append(max(abs(y-[float(t[label+'_'+name])for t in sub])))
   # two independent passive rotation vectors, projected least squares
   B=np.array([cross(u1,r),-cross(u2,r)]).T
   beta=cross(w2-w1,r)@np.linalg.pinv(B).T
   rays.append(l*r);v.append(l*cross(w1+beta[:,0,None]*u1,r))
  c,g=rays;vc,vg=v
  b=g-c;db=vg-vc;L=norm(b);e=b/L;dl=db@e;de=(db-dl[:,None]*e)/L
  h=(L*L+200.54955038**2-418.50420416**2)/(2*L)
  y=math.sqrt(200.54955038**2-h*h);dh=(1-h/L)*dl;dy=-h*dh/y
  h0=cross(c,g);n=unit(h0);dn0=cross(vc,g)+cross(c,vg);dn=(dn0-(dn0@n)[:,None]*n)/norm(h0)
  perp=cross(n,e);dv=cross(dn,e)+cross(n,de)
  raw=next(r for r in rd('precision/L04R_source') if r['file'].endswith('_'+pose+'.json'))
  model=json.loads((Path('E:/Paraxis')/raw['file']).read_bytes())
  pos=lambda k:np.array(model[side+'.'+k]['T'][9:12])*1000
  c0,g0,p0=[pos(name)-pos('OD') for name in ['C','DP','P']]
  assert (p0-c0)@cross(cross(c0,g0),g0-c0)<0
  options=[]
  for s in [-1,1]:
   dext=vc+(dh[:,None]*e+h*de+s*(dy[:,None]*perp+y*dv))*533.8577669/200.54955038+x.mean(axis=1)
   options.append(np.max(abs(dext-[xyz(t,'E_') for t in sub])))
  print(side,pose,'both branch errors',*options)
  errors.append(options[0])
print('max error',max(errors))
assert max(errors)<1e-6
for pose in ['II_L_080','Q1_K012','Wheel_450']:
 q=[t for t in rows if t['pose']==pose]
 for k in ['C_O','D_O','D_axis_deg','D_J3_radial','E_tip','E_diff']:
  a=max(q,key=lambda t:float(t[k]));print(pose,k,round(float(a[k]),6),a['side'],a['id'])
print(max(rd('precision/L04R_parts'),key=lambda t:float(t['E'])))

