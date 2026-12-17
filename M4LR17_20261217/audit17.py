import numpy as np,math,csv,hashlib
from pathlib import Path
prev=Path('E:/Paraxis/M4LR16_20261217')
def read(k):return list(csv.DictReader(open(str(k)+'.csv',encoding='utf-8-sig')))
def write(k,a):
 with open(k+'.csv','w',newline='',encoding='utf-8-sig')as f:
  w=csv.DictWriter(f,a[0]);w.writeheader();w.writerows(a)
N=lambda t,k:float(t[k])
def main():
 lines=(prev/'SHA256.txt').read_text().splitlines()
 for l in lines:
  h,k=l.split('  ',1);assert hashlib.sha256((prev/k).read_bytes()).hexdigest().upper()==h
 print('previous verified',len(lines))
 a=[]
 for f in sorted(Path('wall').glob('raw*.npz')):
  with np.load(f)as z:
   x=z['X'];t=z['t'];V=z['V'];F=z['F'];u=z['U'];r=z['R'];nu=z['nu'];E=z['E']
   A=x[t[:,1:]]-x[t[:,0:1]]
   B=u[t[:,1:]]-u[t[:,0:1]]
   d=np.linalg.solve(A,B)
   ep=(d+d.transpose(0,2,1))/2
   div=np.trace(ep,axis1=1,axis2=2)
   stress=E/(1+nu)*(ep+np.eye(3)[None]*div[:,None,None]*nu/(1-2*nu))
   values=np.linalg.eigvalsh(stress)
   vm=np.sqrt(((values-np.roll(values,1,axis=1))**2).sum(1)/2)
   # weak form from per-tet shape gradients, verify nodal reactions independently
   G=np.linalg.inv(A).transpose(0,2,1)
   inner=V[:,None,None]*(G@stress)
   p=np.zeros_like(x)
   np.add.at(p,t[:,0],-inner.sum(1))
   for i in range(1,4):np.add.at(p,t[:,i],inner[:,i-1])
   law=max(abs(np.linalg.det(A)/6-V).max(),abs(vm-z['vm']).max())
   eq=max(abs(p-F-r).max(),abs(abs(F[:,2].sum())-50),abs(np.cross(x,F+r).sum(0)).max(),abs((F*u).sum()-np.sum(V*np.sum(stress*ep,axis=(1,2)))))
   a.append(dict(file=f.as_posix(),eq=eq,law=law))
 for f in sorted([*Path().glob('new*.npz'),*Path().glob('check*.npz'),*Path().glob('extra*.npz')]):
  with np.load(f)as u:
   x=u['x'];t=u['t'];F=u['f'];R=u['rad'];P=u['P'];y=u['y'];yc=u['yc'];Y=u['Y']
   q=u['da']*u['p0'];c=u['dc']*u['pc'];z=u['dA']*u['pt'];H=(u['j'][:,None]>=[1,2]).astype(float)
   with np.load(prev.parent/'M4LR10_20261217'/'RE.npz')as raw:assert np.array_equal(raw['w'][1,:,45],u['F'])
   eq=max(abs(np.r_[q.sum()-P,c.sum()-P,z.sum()-P,R.sum(0)-F.sum(0),q@y-c@yc+x@R-t@F,c@yc-z@Y,(u['delta']-u['z'].sum())/u['ca']-P,H.T@z-u['shrink']/u['D']]))
   law=max(abs(u['pt']-5e4*np.maximum(0,u['z'][2]+Y@u['chi']-H@u['shrink']-u['leadGap'])))
   a.append(dict(file=str(f),eq=eq,law=law))
 write('audit',a)
 for k in ['wall','']:
  v=[t for t in a if t['file'].startswith('wall')==bool(k)]
  print(k,len(v),max(r['eq']for r in v),max(r['law']for r in v))
 assert max(t['eq']for t in a)<2e-6 and max(t['law']for t in a)<1e-6
 for t in read('tool/exit'):
  r=N(t,'bore')/2-.005;A=N(t,'A');v=N(t,'V')
  phi=math.acos(1-2*math.sqrt(3)/v)
  z=phi*A/math.pi
  y=v*A*(phi-math.sin(phi))/(2*math.pi)
  h=.24-z-.5/16-(5.51-r-y)/math.sqrt(3)
  assert abs(h-N(t,'exactMargin'))<1e-9
 t=next(t for t in read('tool/residual')if t['name']=='TP_old'and t['edge']=='0'and t['grid']=='1440')
 r=5.505-5*math.sqrt(3)*.5/16
 gap=5.485-math.sqrt(3)*(N(t,"c")-N(t,"t")-.5/16)+.020-max(r,5.505-2.4*(N(t,'c')-2.04-.006)-math.sqrt(3)*(N(t,'c')-N(t,'t')-.5/16))
 assert abs(gap-N(t,'interference'))<1e-9
 for t in read('tool/roots'):
  if N(t,'roll')!=.01:continue
  e=N(t,'edge');ri=5.505+.005*e;ro=5.485-.005*e;root=ro-17*math.sqrt(3)/96
  L=(.1+.02*e)*(5.51-ri)/(5.51-ri+5*math.sqrt(3)/32)+11/32-(ri-ro-.01)/math.sqrt(3)
  U=2.05-.01*e-(.1+.02*e)*(root-5.15)/(ro-5.15)-1/3
  assert abs(N(t,'length')-U+L)<1e-8
 for t in read('lock/flanks'):
  assert abs(N(t,'oneFlank_N')/(N(t,'w_mm')*N(t,'h_mm'))-N(t,'mean_MPa'))<1e-7
 for t in read('lock/catch'):
  assert abs(N(t,'P_N')/N(t,'bear_mm2')-N(t,'lip_MPa'))<1e-7
 for name in ['S','W']:
  val=lambda v:sum(N(t,'V') for t in v)
  u=val(read('L17'+name+'_E0'))-val(read(prev/'L16T_E0'))
  v=val(read('J17'+name+'_fitted'))-val(read(prev/'J16T_fitted'))
  assert abs(u-v)<1e-5
  print(name,'aggregate',u*.00785,'local',v*.00785)
 out=[]
 for tab in ['cases17','bias']:
  data=read(tab)
  for label in dict.fromkeys(t['mode']for t in data):
   v=[t for t in data if t['mode']==label]
   m=lambda key,fn=min:fn(N(t,key)for t in v)
   out.append(dict(mode=label,n=len(v),loadedMin=m('P'),loadedMax=m('P',max),minP=m('ret'),maxP=m('ret',max),room=m('W'),clear=m('guide'),slot1=m('S1'),slot15=m('S15'),root=len(set((t['tag'],t['key'])for t in v if N(t,'rootSign_um')<0)),cap=len(set((t['tag'],t['key'])for t in v if N(t,'capSign_um')<0)),peak=m('peak',max),line=m('line',max),res=m('res',max)))
 write('summary',out)
if __name__=='__main__':main()

