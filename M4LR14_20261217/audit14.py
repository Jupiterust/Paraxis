from joint12 import *
import hashlib
s=p.parent/'M4LR12_20261217'
for row in (p.parent/'M4LR13_20261217'/'SHA256.txt').read_text().splitlines():
 h,k=row.split('  ',1);assert hashlib.sha256((p.parent/'M4LR13_20261217'/k).read_bytes()).hexdigest().upper()==h
def mat(k,cols):return np.array([[float(v[j])for j in cols.split()]for v in table(k)])
# Independent force, moment, section, clearance and pressure checks.
def audit(k):
 t=next(a for a in table('hub/'+k) if a['key']=='LC'and a['tag']=='RS'and a['P0']=='500')
 w=np.load(p/'RS.npz')['w'][1,:,int(t['j'])]
 def q(i):return float(t[i])
 def vec(i):return np.array([q(i+'y'),q(i+'z')])
 def m(i,b):return mat('hub/'+k+'_'+i,b)
 X=m('radial','x dy dz Ry Rz');x=X[:,0];d=X[:,1:3];R=X[:,3:]
 Y=m('applied','t fy fz');u=Y[:,0];f=Y[:,1:]
 Z=m('faces','y z area root cap');y=Z[:,:2];da=Z[:,2]
 delta=Z[:,3:].T*da
 C=(delta@y)*np.array([[1],[-1]])
 err=max(abs(np.r_[R.sum(0)-w[1:3],f.sum(0)-w[1:3],x@R+C.sum(0)-u@f,u@f-(q('b')-73)*w[1:3]+[w[5],-w[4]],delta.sum(1)-(q('delta')-q('cap_z')-q('root_z'))/q('ca')]))
 pr=max(abs(Z[:,3+j]-q('k')*np.maximum(q(h+'_z')+(-1)**j*(y@vec(h+'_t')),0)).max()for j,h in enumerate(['root','cap']))
 norm=np.linalg.norm(d,axis=1)
 line=abs(R-q('K')*2*x[0]*d*np.maximum(0,1-q('g')/norm[:,None])).max()
 a=m('sections','u shaftY shaftZ tubeY tubeZ')
 pos=a[:,0,None]
 shaft=np.maximum(0,x-pos)@R+C[1]
 tube=np.maximum(0,u-pos)@f-shaft
 mom=abs(a[:,1:]-np.c_[shaft,tube]).max()
 assert max(pr,line,err,mom)<2e-6,(pr,line,err,mom)
 return dict(k=k,bal=err,p=pr,line=line,moment=mom)
r=[audit(k) for k in ('j14','j14_rigid')]
write('jointCheck',r);print(r)
l=p.parent/'M4LR11_20261217';v=np.load(l/'arm/normal.npz')
def G(P):
 u=P.copy();u[:,0]=0.;u/=np.linalg.norm(u,axis=1)[:,None]
 return np.c_[u,np.cross(P,u)][:,[1,2,4,5]]
D=G(v['P']);arm=np.load('arm/fields.npz')['ub'];r=[]
for nt in [24,32,40]:
 z=dict(np.load(s/f'arm/C{nt}.npz'));raw=dict(np.load(f'arm/raw{nt}.npz'))
 di=G(z['Pi']);n=len(di)
 for i,t in enumerate(table('arm/contact%d'%nt)):
  fi,fo,wi,q=[raw[k][i]for k in ('fi','fo','w','q')]
  w=wi[[1,2,4,5]]
  F=np.r_[fi,fo]
  sleeve=z['B']@F
  sh=z['S'][:n]@np.r_[-fi,w]
  def relief(P,a,b):return (float(t[a])+float(t[b])*np.maximum(0,1-(7-abs(P[:,0]))/float(t['L']))**2)*.001
  gap=sleeve+np.r_[relief(z['Pi'],'ci','b')-sh-di@q[:4],relief(v['P'],'co','a')+arm[:,len(r)]-D@q[4:]]
  err=max(abs(np.r_[fi@di-w,fo@D-w]))
  pk=max(abs((fi/z['Ai']).max()-float(t['in_peak'])),abs((fo/(v['A']*9/7)).max()-float(t['out_peak'])))
  r.append(dict(n=nt,i=i,eq=err,gap=max(abs(gap-raw['gap'][i])),comp=max(abs(gap*F)),pk=pk,minG=min(gap),minF=min(F)))
write('audit',r)
for k in ('eq','gap','comp','pk','minG','minF'):
 v=max(abs(t[k])for t in r);print(k,v);assert v<1.e-7
A=mat('frame/balance','T A_force B_force A_cx B_cx A_cy B_cy Kax Kay K ax ay')
t,a,b,x,y,u,v,l,h,K,z,w=A.T
err=abs(np.c_[t-a,t-b,t*(x-y)-l,t*(u-v)-h,K*z-l,K*w-h]).max()
print('frame',len(A),err);assert err<1e-6
Z=mat('zones','x f width V M');r=[];i=0
for t in table('catch'):
 n=4*int(t['n']);x,f,b,v,m=Z[i:i+n].T;i+=n
 j=np.diff(x);q=f.cumsum()[:-1];M=np.r_[0,(j*q).cumsum()]
 U=.5*((j*((M[:-1]**2+M[:-1]*M[1:]+M[1:]**2)/3/(210000*np.pi*1.6**4/64)+q*q/(.9*210000/2.6*np.pi*1.6**2/4))).sum()+sum(f*f/(float(t['K'])*b)))
 err=max(abs(np.r_[M-m,q-v[:-1],x@f,f.sum(),f[abs(x)>5.19].sum()-float(t['P']),U-float(t['U'])]))
 r.append(dict(case=len(r),err=err,U=U))
assert max(t['err']for t in r)<1e-7
write('pinCheck',r);print('pin',len(r),max(t['err']for t in r))


