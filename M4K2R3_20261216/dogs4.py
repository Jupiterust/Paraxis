from cad4 import *
# external alternate on rotating flange, solid bosses; all new material y>=-.5
def variant():
 ang=np.radians([18,138,258]);pos=18.25*np.column_stack((np.cos(ang),np.zeros(3),np.sin(ang)))
 m=readmotor();orig=m[0];fl=orig
 arms=list(g.walk(g.read('K04.step'),g.TopAbs_SOLID))
 a={r['key']:v for r,v in zip(readcsv('K04_parts.csv'),arms)}
 for p in pos:fl=g.union(fl,bolt(1.75,p,-.5,1.5))
 assert valid(fl)[:2]==(1,True)
 print('delta',vol(fl)-vol(orig),'casing',g.dist(fl,m[2]),flush=True)
 q={};o,R,_=frame(ref,'L')
 for j in 'CD':
  for i in (2,3):
   n=mnum(j,i);u=np.linalg.inv(xf(R,o))@ms(ref,'L',n,phase[n])
   key='B'+j+str(i);b=g.tx(a[key],np.linalg.inv(u))
   for p in pos:b=g.cut(b,bolt(1.78,p,-.6,1.7))
   r=g.BRepAlgoAPI_Common(b,fl);assert r.IsDone() and valid(b)[:2]==(1,True)
   v=sum(abs(vol(x)) for x in g.walk(r.Shape(),g.TopAbs_SOLID));print(key,vol(b),v,flush=True);assert v<1.e-6
   q[key]=g.tx(b,u)
 integrate.save=write4;output(q,'K04T_arms')
 # local master and relative template
 w=g.STEPControl_Writer();assert int(w.Transfer(fl,g.STEPControl_AsIs))==1 and int(w.Write('K04T_flange.step'))==1
 r=g.read('K04T_flange.step');print('flange diff',vol(r)-vol(fl),flush=True)
 assert g.BRepCheck_Analyzer(r).IsValid() and abs(vol(r)-vol(fl))<.01
if __name__=='__main__':variant()
