from testfit import *
def kit(j):
 l=min(pair(j))
 def tube(a,b,r,q):return g.cut(ax(l+a,l+b,r),ax(l+a-1,l+b+1,q))
 out={'pin':tube(-5,31.4,5,3),'mid':tube(9.725,16.675,8.5,5.1)}
 for k,x in enumerate((0,6.4,20,26.4)):out['b'+str(k)]=tube(x-3,x+3,6,5.02)
 for k,x in enumerate((3.075,9.475,16.675,23.075)):out['w'+str(k)]=tube(x,x+.25,8.5,5.1)
 return out
def allparts():
 m=readmotor();s=items()
 for j in 'CD':
  for i in (2,3):
   for k,v in kit(j).items():s['H'+j+str(i)+k]=v
 for i in range(1,5):
  for q,v in enumerate(m):s['M%d_%d'%(i,q)]=v
 a=list(g.walk(g.read(P/'K02E.step'),g.TopAbs_SOLID));assert len(a)==16
 # undo previous export by known geometry using separate original local shapes
 import sys
 sys.path.insert(0,str(P))
 from hub import hubmodel as hm
 host=hm.local(True)
 for j in 'CD':
  for i in (2,3):
   l=82 if i==2 else 66
   host[j+'_b'+str(i)]=g.tx(g.cut(ax(l,l+14,9),ax(65,97,7.02)),xf(np.diag([-1.,-1.,1.]),[hm.H[j],0,0]))
  host[j+'_thrust']=g.tx(g.cut(ax(80.2,81.8,10),ax(80,82,7.1)),xf(np.diag([-1.,-1.,1.]),[hm.H[j],0,0]))
 for k,v in host.items():assert abs(g.mass(v)-float(readcsv(P/'massE.csv')[4+list(fixed).index(k)]['volume']))<1e-6,k
 s.update(host);return s
def tr(t,side,sh):
 d=trans(t,side)
 for k in sh:
  if k.startswith('H'):d[k]=d['B'+k[1:3]]
 return d
def assemble(sh):
 d=tr(ref,'L',sh);O,R,_=frame(ref,'L');H=np.linalg.inv(xf(R,O))
 return {k:g.tx(v,H@d[k]) for k,v in sh.items()}
def vol(v):
 z=g.GProp_GProps();g.BRepGProp.VolumeProperties_s(v,z,1e-10);return z.Mass()
def output(a,tag):
 for k,v in a.items():assert valid(v)[:2]==(1,True),k
 rows=[]
 for k,v in a.items():
  rho=None if k.startswith('M') else 2.7 if k.startswith(('A','B')) or k.endswith('mid') or k=='C_beam' else 7.85
  rows.append(dict(key=k,volume=g.mass(v),rho=rho,grams=g.mass(v)*rho*.001 if rho else None))
 save(tag+'_parts.csv',rows)
 w=g.STEPControl_Writer();f=tag+'.step';sh=g.compound(list(a.values()))
 assert int(w.Transfer(sh,g.STEPControl_AsIs))==1 and int(w.Write(f))==1
 r=g.read(f);delta=vol(r)-vol(sh)
 rows=[]
 for k,v in zip(a,g.walk(r,g.TopAbs_SOLID)):
  rows.append(dict(key=k,pre=vol(a[k]),post=vol(v),delta=vol(v)-vol(a[k])))
 save(tag+'_compare.csv',rows)
 print(len(a),delta,flush=True)
 print(tag,'per-solid sum',sum(x['delta'] for x in rows),'volume_gate',abs(delta)<.01,flush=True)
 if tag=='K03_structure':assert abs(delta)<.01
 assert len(list(g.walk(r,g.TopAbs_SOLID)))==len(a) and g.BRepCheck_Analyzer(r).IsValid()
def pairs(a):
 rows=[];bb={k:g.box(v) for k,v in a.items()}
 for k,l in combinations(a,2):
  x,y=bb[k],bb[l];b=max(max(x[h]-y[h+3],y[h]-x[h+3]) for h in range(3))
  if b>0.01:continue
  z=g.BRepAlgoAPI_Common(a[k],a[l]);assert z.IsDone(),(k,l)
  v=sum(abs(g.mass(i)) for i in g.walk(z.Shape(),g.TopAbs_SOLID))
  if v>1e-6:print('HIT',k,l,v,flush=True)
  rows.append(dict(a=k,b=l,volume=v))
 save('pairs.csv',rows);print(len(rows),max(r['volume'] for r in rows))
if __name__=='__main__':
 a=assemble(allparts());output({k:v for k,v in a.items() if k[0]!='M'},'K03_structure');output(a,'K03')

