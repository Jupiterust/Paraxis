from audit17 import *
from math import sqrt,pi,cos,sin,asin,degrees,tan
src=Path('E:/Paraxis/M4LR17_20261217')
def verify():
 lines=(src/'SHA256.txt').read_text().splitlines()
 for l in lines:
  h,k=l.split('  ',1);assert hashlib.sha256((src/k).read_bytes()).hexdigest().upper()==h
 print('prior hashes',len(lines))
 with np.load(src.parent/'M4LR10_20261217/RE.npz')as r:load=r['w'][1,:,45]
 audit=[]
 for f in sorted(Path('.').rglob('*.npz')):
  with np.load(f)as u:
   assert np.array_equal(u['F'],load if f.name.startswith('load') else load*0)
   x=u['x'];F=u['f'];R=u['rad'];P=float(u['P']);t=u['t']
   q=u['da']*u['p0'];c=u['dc']*u['pc'];z=u['dA']*u['pt']
   def m(a,b):return a@(b[:,0]+1j*b[:,1])
   eq=max(abs(q.sum()-P),abs(c.sum()-P),abs(z.sum()-P),abs(m(np.ones(len(x)),R)-m(np.ones(len(t)),F)),abs(m(x,R)+m(q,u['y'])-m(z,u['Y'])-m(t,F)),abs(m(c,u['yc'])-m(z,u['Y'])),abs((u['delta']-u['z'].sum())/u['ca']-P),*[abs(sum(z[u['j']>=i+1])-u['shrink'][i]/float(u['D'])) for i in range(2)])
   depth=u['z'][2]+u['Y']@u['chi']-u['leadGap']
   for i in [1,2]:depth[u['j']>=i]-=u['shrink'][i-1]
   law=max(abs(u['pt']-5e4*depth.clip(min=0)).max(),abs(u['p0']-5e4*(u['z'][0]+u['y']@u['theta'][0]).clip(min=0)).max(),abs(u['pc']-u['kc']*(u['z'][1]-u['yc']@u['theta'][1]).clip(min=0)).max())
   audit.append(dict(file=f.as_posix(),eq=eq,law=law))
 print(len(audit),'NPZ',max(r['eq']for r in audit),max(r['law']for r in audit))
 assert max(max(t['eq'],t['law'])for t in audit)<2e-6
 write('audit',audit)
 for t in read('keys/nom'):assert abs(N(t,'F')/N(t,'w')/N(t,'h')-N(t,'mean'))<1e-7
 for t in read('keys/pad'):assert max(abs(N(t,k)-N(t,'T'))for k in ('key_M','dog_M'))<1e-6
 for t in read('ring/seat'):assert abs((N(t,'groove')-N(t,'free')-N(t,'set_diam'))/2-N(t,'radial_interference'))<1e-8
 F=N(read(src/'lock/catch')[0],'P_N');K=N(next(t for t in read(src/'lock/catch') if N(t,'kRatio')==1),'k_N_mm')
 for t in read('ring/lip'):
  p=N(t,'peak');assert abs((p*p/2-p*F)/(K*N(t,'ratio'))-N(t,'energy'))<1e-7
  assert abs(p/N(t,'A')-N(t,'bear'))<1e-6
 for t in read('runout'):
  v=N(t,'V');a=N(t,'A')
  w=math.acos(1-2*sqrt(3)/v);z=w*a/pi
  h=.36-N(t,'delay')-z-.03125-(.345-v*a*(w-sin(w))/(2*pi))/sqrt(3)
  assert abs(h-N(t,'exactMargin'))<1e-8
 tables=['spring/loaded','spring/loadedReset','spring/loadedFine','loadedCouple']
 out=[]
 for name in tables:
  data=read(name)
  for typ,mode in dict.fromkeys((t['typ'],t['mode']) for t in data):
   r=[t for t in data if (t['typ'],t['mode'])==(typ,mode)]
   def edge(k,fn=min):return fn(N(t,k) for t in r)
   a=dict(source=name,typ=typ,mode=mode,n=len(r),back=edge('back'),h=edge('h'),lowR=edge('ret'),lowP=edge('P'),highP=edge('P',max),drift=edge('dr',max),tilt=edge('theta',max),rootOpen=sum(N(t,'rootSign_um')<0 for t in r))
   if name!='loadedCouple':
    ref=next(t for t in read('spring/summary')if (t['typ'],t['mode'])==(typ,mode))
    assert all(abs(a[i]-N(ref,j))<1e-7 for i,j in zip(['lowR','lowP','highP','rootOpen'],['freeMin','loadedMin','loadedMax','rootOpen']))
   out.append(a)
 write('joint',out)
 e=6+2350*tan(max(t['tilt']for t in out));print('shift',e,'fit',22-e-6220*sin(pi/1800)-.1)
 peak=[]
 for name in ('spring/initFine','spring/init'):
  r=read(name)
  for typ in sorted(set(t['typ']for t in r)):
   U=max(N(t,'U')for t in r if t['typ']==typ)
   for mult in (1,4):
    for eta in (0,.05,1):
     p=F+sqrt(F**2+2*mult*K*(F*.113+eta*U))
     peak.append(dict(ref=name,typ=typ,U=U,mult=mult,eta=eta,P=p))
 write('shock',peak)
 print([(t['typ'],round(t['P'],1))for t in peak if t['eta']==.05])
def mass():
 vol=lambda d:sum(N(t,'V')for t in d)
 base=read(src/'J17W_fitted');budget=read(src/'budget')[2:4]
 out=[]
 for tag in 'CND':
  local=read('J18'+tag+'_fitted')
  diff=vol(local)-vol(base)
  if tag!='D':assert abs(diff-vol(read('L18'+tag+'_E0'))+vol(read(src/'L17W_E0')))<1e-5
  m=vol([t for t in local if t['id'].endswith('_clip')])*.00785
  dm=diff*.00785+1.2-m
  c=dict(tag=tag,cad_vsW=diff*.00785,clip4Cad=m,vsW=dm,vsT=dm+N(budget[0],'vsT'),m220=dm-N(budget[0],'m220'),m230=dm-N(budget[0],'m230'),integrated220=dm-N(budget[1],'m220') if tag!='D' else '')
  out.append(c);print(c)
 write('budget',out)
if __name__=='__main__':verify();mass()

