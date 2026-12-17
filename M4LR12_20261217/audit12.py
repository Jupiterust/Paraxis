from joint12 import *
import hashlib
l=p.parent/'M4LR11_20261217'
for s in (l/'SHA256.txt').read_text().splitlines():
 h,f=s.split('  ',1);assert hashlib.sha256((l/f).read_bytes()).hexdigest().upper()==h
print('L11 verified',len((l/'SHA256.txt').read_text().splitlines()))
# independent contact reconstruction on two meshes
v=np.load(l/'arm/normal.npz');arm=np.load('arm/fields.npz')
r=[];j=0
def G(P):
 u=P.copy();u[:,0]=0.;u/=np.linalg.norm(u,axis=1)[:,None]
 return np.c_[u,np.cross(P,u)][:,[1,2,4,5]]
D=G(v['P']);b0=table(l/'arm/contact')
for nt in [32,24,40]:
 z=np.load('arm/C%d.npz'%nt);q=np.load('arm/map%d.npz'%nt)
 di=G(z['Pi']);m=len(di)
 for i,t in enumerate(table('arm/contact%d'%nt)):
  wi=q['w'][i];w=wi[[1,2,4,5]]
  fi,fo=q['fi'][i],q['fo'][i];u=q['q'][i];F=np.r_[fi,fo]
  assert np.max(abs(wi-np.load(l/'arm/map.npz')['w'][int(t['i11'])]))<1e-8
  b=z['B']@F*(15000/float(t['eb']))
  s=(z['S']@np.r_[-fi,w])[:m]*float(t['shaftFactor'])
  a=arm['ub'][:,j]
  gap=np.r_[float(t['ci'])+b[:m]-s-di@u[:4],float(t['co'])+a+b[m:]-D@u[4:]]
  row=dict(grid=nt,i=i,column=j,inEq=abs(fi@di-w).max(),outEq=abs(fo@D-w).max(),qerr=abs(q['gap'][i]-gap).max(),fmin=min(F),gmin=min(gap),comp=max(abs(F*gap)),pk1=max(fi/z['Ai']),pk2=max(fo/(v['A']*9/7)),VM=arm['Y'][:,j].max())
  assert max(abs(row['pk1']-float(t['in_peak'])),abs(row['pk2']-float(t['out_peak'])))<1e-7
  r.append(row);j+=1
write('audit',r)
print('eye',len(r),[max(abs(t[k])for t in r)for k in ('inEq','outEq','qerr','comp','pk1','pk2','VM')])
# Independent pin virtual-work audit, piecewise-linear moments, integrated elastic energy
b=table('hub/beam');q=table('hub/zones');pcheck=[]
for i,t in enumerate(b[:36]):
 seg=q[i*128:(i+1)*128]
 x,F,c,w=np.array([[float(y['x']),float(y['f']),float(y['zone']=='cap'),float(y['width'])]for y in seg]).T
 d=float(t['d']);v=F.cumsum()[:-1];dx=np.diff(x);m=np.r_[0,(v*dx).cumsum()]
 EI=210000*np.pi*d**4/64;GA=.9*210000/2.6*np.pi*d*d/4
 U=.5*((dx*((m[:-1]**2+m[1:]**2+m[1:]*m[:-1])/3/EI+v*v/GA)).sum()+sum(F*F/(float(t['K'])*w)))
 err=max(abs(U-float(t['U'])),abs(F.sum()),abs(F@x),abs(F@c-float(t['P'])),abs(max(abs(m))*32/(np.pi*d**3)-float(t['bend'])))
 pcheck.append(dict(i=i,err=err,U=U))
write('pinCheck',pcheck)
assert max(t['err']for t in pcheck)<1e-7
force=max(float(x['ring'])+float(x['washer'])for x in table(p/'hub/ring10'))
print('pin',force,max(t['err']for t in pcheck))
assert all(abs(force*float(t['travel'])-float(t['U']))<1.e-6 for t in table('hub/impact'))
we=[]
for t in table('frame/wing'):
 d=float(t['maxForkWidth'])-float(t['minGrooveRadius']);b=float(t['b']);span=float(t['band'])
 y=(2.245**2-d*d)**.5 if t['mode']=='biased'else b/2
 A=b*np.mean(np.sqrt(2.245**2-(y-(np.arange(8000)+.5)*b/8000)**2)-d)
 T=float(t['T'])/(2 if t['mode']=='pair' else 1)
 we.append(max(abs(T/A-float(t['p'])),abs(T/b/span-float(t['pad_nom']))))
print('wing',len(we),max(we));assert max(we)<1e-5
print('passed')

