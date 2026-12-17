from hold18 import *
a=read('loaded.csv')+read('loadedReset.csv')+read('loadedFine.csv')
n=read('init.csv')+read('initReset.csv')+read('initFine.csv')
free=read('free.csv')+read('freeReset.csv')+read('freeFine.csv')
assert len(a)==35*576 and len(n)==288 and len(free)==35*48
z=lambda t,k:float(t[k])
assert max(z(r,'res')for r in a+n+free)<2e-6
assert max(z(r,'kin')for r in a+n+free)<1e-9
sets=[]
for typ,mode in dict.fromkeys((t['typ'],t['mode'])for t in a):
 g=[r for r in a if r['typ']==typ and r['mode']==mode]
 assert len(g)==(1152 if mode in ('bedded','setmax')else 576)
 def m(key,fn=min):return fn(z(t,key)for t in g)
 sets.append(dict(typ=typ,mode=mode,n=len(g),P0=g[0]['P0'],h=g[0]['h'],back=g[0]['back'],freeMin=m('ret'),freeMax=m('ret',max),loadedMin=m('P'),loadedMax=m('P',max),dr=m('dr',max),theta=m('theta',max),guide=m('guide'),line=m('line',max),tube=m('tube_abs',max),peak=m('peak',max),capOpen=sum(z(t,'capSign_um')<0 for t in g),rootOpen=sum(z(t,'rootSign_um')<0 for t in g)))
 print(typ,mode,*[round(v,2)for v in list(sets[-1].values())[6:11]],round(m('guide'),2),round(m('line',max),2),round(m('tube_abs',max),2))
write('summary',sets)
old={(r['tag'],r['key'],r['clock'],r['az']):r for r in read(base/'cases17.csv') if r['mode']=='upper'and r['e']=='4'}
match=[max(abs(z(old[r['tag'],r['key'],r['clock'],r['az']],k)-z(r,k))for k in ['ret','P','rootPeak','line','kin'])for r in a if r['typ']=='R'and r['mode']=='high']
assert len(match)==576 and max(match)<1e-6
print('match',len(match),max(match))
out=[]
for typ,Et,s in configs:
 for side,L in [('L',16.53),('R',15.47)]:
  c=min(z(r,'C')for r in n if r['typ']==typ and r['side']==side)
  c0=min(z(r,'C')for r in n if r['typ']=='R'and r['side']==side)
  theo=c0+L/area*(1/Et-1/E)*1e6+s
  print(typ,side,round(c,5),round(theo,5))
  for p,h,back,therm in product([2.55,2.73],[1,2,5],[.9,1.1],[0,3,10]):
   loss=h+back*500/360+therm*L*.02
   need=loss/(p-2)
   out.append(dict(typ=typ,side=side,Et=Et,C=c,simpleC=theo,p=p,h=h,back=back,alpha=therm,loss=loss,need=need,extraFromRigid=need-c0,reserveUm=c*(p-2)-loss,est=p-loss/c))
write('simple',out)
aud=[]
for f in sorted(Path().glob('*.npz')):
 with np.load(f)as u:
  x=u['x'];t=u['t'];F=u['f'];R=u['rad'];P=u['P'];y=u['y'];yc=u['yc'];Y=u['Y']
  q=u['da']*u['p0'];c=u['dc']*u['pc'];z=u['dA']*u['pt'];H=(u['j'][:,None]>=[1,2]).astype(float)
  eq=max(abs(np.r_[q.sum()-P,c.sum()-P,z.sum()-P,R.sum(0)-F.sum(0),q@y-c@yc+x@R-t@F,c@yc-z@Y,(u['delta']-u['z'].sum())/u['ca']-P,H.T@z-u['shrink']/u['D']]))
  law=max(abs(u['pt']-5e4*np.maximum(0,u['z'][2]+Y@u['chi']-H@u['shrink']-u['leadGap'])))
  extra=max(abs(u['pc']-u['kc']*np.maximum(0,u['z'][1]-yc@u['theta'][1])))
  aud.append(dict(file=f.name,eq=eq,law=law,cap=extra,P=float(P)))
assert len(aud)==16 and max(max(t['eq'],t['law'],t['cap'])for t in aud)<2e-6
write('audit',aud)
print('audit',len(aud),max(max(t['eq'],t['law'],t['cap']) for t in aud))

