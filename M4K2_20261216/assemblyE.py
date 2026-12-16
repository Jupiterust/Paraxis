from armE import *
from hub import hubmodel as hm
def checkstep(n,its):
 f=base/(n+'.step');sh=g.compound(list(its.values()))
 w=g.STEPControl_Writer();assert int(w.Transfer(sh,g.STEPControl_AsIs))==1
 assert int(w.Write(str(f)))==1
 r=g.read(f);a=list(g.walk(r,g.TopAbs_SOLID));diff=g.mass(r)-g.mass(sh)
 print(n,len(a),diff,flush=True)
 assert g.BRepCheck_Analyzer(r).IsValid() and len(a)==len(its) and abs(diff)<.01
def local():
 arms={};fixed=hm.local(True)
 for j in 'CD':
  for i in [2,3]:
   k=name(j,i)[2:]
   arms[k]=build(j,i)[0]
   l=82 if i==2 else 66
   fixed[j+'_b'+str(i)]=g.tx(g.cut(ax(l,l+14,9),ax(65,97,7.02)),xf(np.diag([-1.,-1.,1.]),[hm.H[j],0,0]))
  fixed[j+'_thrust']=g.tx(g.cut(ax(80.2,81.8,10),ax(80,82,7.1)),xf(np.diag([-1.,-1.,1.]),[hm.H[j],0,0]))
 return arms,fixed
def transform(t,side,j):
 return basis(t,side,j)@xf(np.diag([-1.,-1.,1.]),[hm.H[j],0,0])
def matrices(t,side,arms,fixed):
 T={k:transform(t,side,k[0]) for k in fixed}
 for j in 'CD':
  for i in (2,3):T[name(j,i)[2:]]=place(t,j,i,side)
 return T
def localize(T,arms,fixed):
 return {k:g.tx(s,T[k]) for k,s in {**arms,**fixed}.items()}
def checks(items,host):
 pairs=[];b={k:g.box(t) for k,t in {**items,**host}.items()}
 for i,(k,t) in enumerate(items.items()):
  for l,v in list(items.items())[i+1:]+list(host.items()):
   x,y=b[k],b[l]
   if max(max(x[h]-y[h+3],y[h]-x[h+3]) for h in range(3))>2:continue
   z=g.BRepAlgoAPI_Common(t,v);assert z.IsDone()
   vol=sum(abs(g.mass(sh)) for sh in g.walk(z.Shape(),g.TopAbs_SOLID))
   pairs.append(dict(a=k,b=l,volume=vol,gap=g.dist(t,v)))
   if vol>1e-6:print('ISSUE',pairs[-1],flush=True)
 save('pairsE.csv',pairs)
 print('pairs',len(pairs),max(v['volume'] for v in pairs),flush=True)
 assert max(v['volume'] for v in pairs)<1e-6
if __name__=='__main__':
 arms,fixed=local()
 a=list(g.walk(g.read(K/'K01_F0_L.step'),g.TopAbs_SOLID))
 assert len(a)==167
 host={k:p for k,p in enumerate(a) if k<148 and k not in (126,127,128,139)}
 host['C_pilot']=a[158]
 dp=list(g.walk(g.read(base/'dogs/DP05.step'),g.TopAbs_SOLID))
 poses=json.loads((K/'K01.html').read_text().split(',poses=')[1].split(',cent=')[0])
 m=g.matrix([0,0]+next(u[1] for u in poses['C'] if u[0]=='P_NewFork'))
 items={k:g.tx(p,m) for k,p in zip(['P_NewFork','D_NewFork','Tube'],dp)}
 t=scenes['II_L_080'];T=matrices(t,'L',arms,fixed);H=hm.frames()['C']@np.linalg.inv(T['C_beam'])
 for k in T:T[k]=H@T[k]
 assert np.max(abs(T['D_monobloc']-hm.frames()['D']))<1e-6
 for k in fixed:T[k]=hm.frames()[k[0]]
 for j in 'CD':
  for i in (2,3):
   k=name(j,i)[2:];R=T[k][:3,:3];x=-T[j+'_monobloc'][:3,0];y=unit(np.cross(R[:,2],x))
   T[k]=xf(np.array([x,y,np.cross(x,y)]).T,T[j+'_monobloc'][:3,3]-hm.H[j]*x)
 u=localize(T,arms,fixed)
 mass=[]
 for k,m0 in {**arms,**fixed}.items():
  rho=2.70 if k in arms or k=='C_beam' else 7.85
  mass.append(dict(name=k,rho=rho,volume=g.mass(m0),grams=g.mass(m0)*rho*.001))
 save('massE.csv',mass)
 print('grams',sum(r['grams'] for r in mass),flush=True)
 checks({**items,**u},host)
 checkstep('K02E',u)
 checkstep('K02E_II_L_080', {**u,**items,**host})
 (base/'meshE.json').write_text(json.dumps({k:g.mesh(t) for k,t in {**arms,**fixed}.items()},separators=(',',':')))
