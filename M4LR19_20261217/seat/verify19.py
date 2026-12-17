from run19 import *
source=Path('E:/Paraxis/M4LR18_20261217')
z=lambda r,x:float(r[x])
modes+=[('edge102',2550,1.20,1.02),('edge090',2550,1.2,.9)]
allr=read('loaded.csv')+read('edge.csv')
assert len(allr)==1152*9
def exact(t):
 a=z(t,'z0');b=hypot(z(t,'ux'),z(t,'uy'));x=-a/b
 def disk(r):
  ang=acos(min(1,max(-1,x/r)))
  return np.array([segment(r,x),2/3*max(0,r*r-x*x)**1.5,r**4/4*(ang-.25*sin(4*ang))])
 u,v,w=disk(R)-disk(ri)
 assert abs(z(t,'openPct')/100-(1-u/area))<1e-11
 return 5e4*(a*u+b*v)-z(t,'P'),5e4*(a*v+b*w)-z(t,'root')
summary=[];sectors=[];phases=[]
def stats(q):
 a=max(q,key=lambda x:z(x,'gap'))
 return dict(n=len(q),open=sum(z(i,'gap')>0 for i in q),areaMax=max(z(i,'openPct')for i in q),outer=z(a,'outerDeg'),centre=a['centreDeg'],worst=a['tag']+'_'+a['key'],atAz=a['az'],atPhase=a['clock'],g=z(a,'gap'),pmax=max(z(i,'maxp')for i in q),Pmin=min(z(i,'P')for i in q),Pmax=max(z(i,'P')for i in q),retMin=min(z(i,'ret')for i in q),retMax=max(z(i,'ret')for i in q))
for pars in modes:
 label,p,h,turn=pars
 q=[t for t in allr if t['mode']==label]
 assert len(q)==1152
 d=np.array([exact(t) for t in q])
 summary.append(dict(mode=label,p=p,h=h,turn=turn,**stats(q),Fdiff=abs(d[:,0]).max(),Mdiff=abs(d[:,1]).max()))
 for c,F in cat:
  group=[t for t in q if t['tag']==c['tag']and t['key']==c['key']]
  assert len(group)==48
  sectors.append(dict(mode=label,tag=c['tag'],key=c['key'],**stats(group)))
 for az in range(0,360,45):
  group=[t for t in q if t['az']==str(az)]
  phases.append(dict(mode=label,az=az,**stats(group)))
for k,data in [('summary',summary),('sectors',sectors),('directions',phases)]:write(k,data)
print('quadrature',max(x['Fdiff']for x in summary),max(x['Mdiff']for x in summary))
mkey=lambda r:(r['tag'],r['key'],r['clock'],r['az'],float(r['h']),float(r['P0']),float(r.get('turn',r.get('back'))))
sub=[r for r in allr if r['mode']in('nom','hi','loss','back')]
prior=read(source/'loadedCouple.csv')+[r for r in read(source/'spring/loadedFine.csv')if r['mode']=='setmax']
known={mkey(t):t for t in prior}
assert len(known)==len(sub)==4608
diff=max(abs(z(t,k)-z(known[mkey(t)],k))for t in sub for k in ['P','ret','rootPeak','rootSign_um','line','cap','root'])
print('L18',len(sub),diff)
assert diff<1e-6
m=[]
for pars in modes:
 c,F=cat[0]
 assert c['tag']=='RE' and c['key']=='LC'
 for n in (48,96,192):
  path='seat_'+pars[0]+'_'+str(n) if n==192 or pars[0]=='nom' else None
  t=run(c,F,pars,240,0,n,path)
  f0,m0=exact(t)
  m.append(dict(file=path+'.npz' if path else '',Fdiff=f0,Mdiff=m0,**t))
  if path:
   with np.load(path+'.npz')as u:
    assert abs(u['F']-F).max()<1e-10
    assert abs(u['p0']-5e4*(u['z'][0]+u['y']@u['theta'][0]).clip(min=0)).max()<1e-7
    assert abs(norm((u['da']*u['p0'])@u['y'])-t['root'])<1e-8
  if pars[0] in ('nom','clamp','fixed'):print(pars[0],n,t['gap'],t['openPct'],t['maxp'])
write('grid',m);write('gridInitial',init);write('gridRest',rest)
print('extra',len(m),len(init),len(rest))
