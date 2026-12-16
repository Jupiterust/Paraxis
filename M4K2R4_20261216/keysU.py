from datum import *
import integrate
def roundpad(w,h,r,lo,hi):
 x=17.4
 a=g.union(g.block(x-w/2+r,lo,-h/2,w-2*r,hi-lo,h),g.block(x-w/2,lo,r-h/2,w,hi-lo,h-2*r))
 for u in (-1,1):
  for v in (-1,1):a=g.union(a,bolt(r,[x+u*(w/2-r),0,v*(h/2-r)],lo,hi))
 return a
def make():
 a=get('K05.step');b={r['key']:v for r,v in zip(readcsv('K05_parts.csv'),a)}
 old=readmotor()[0];fl=g.tx(old,xf(np.eye(3),[0,1,0]));cuts=[]
 for ang in np.deg2rad([90,210,330]):
  c,s=np.cos(ang),np.sin(ang);t=xf(np.array([[c,0,-s],[0,1,0],[s,0,c]]))
  fl=g.union(fl,g.tx(roundpad(4.6,4.4,.5,.5,2.9),t))
  cuts.append(g.tx(roundpad(4.96,4.46,.4,.3,3.1),t))
 assert valid(fl)[:2]==(1,True)
 print('add',vol(fl)-vol(old),'bolt gap',min(g.dist(t,bolt(2.15,p,-1,7))for t in cuts for p in boltgroup()),flush=True)
 w=g.STEPControl_Writer();assert int(w.Transfer(fl,g.STEPControl_AsIs))==1 and int(w.Write('K05U_flange.step'))==1
 fr=get('K05U_flange.step')[0];assert valid(fr)[:2]==(1,True) and abs(vol(fr)-vol(fl))<.01
 q={};o,R,_=frame(ref,'L');tt={}
 for j in 'CD':
  for i in (2,3):
   n=mnum(j,i);key='B'+j+str(i);U=tt[key]=np.linalg.inv(xf(R,o))@ms(ref,'L',n,phase[n])
   v=b[key]
   for t in cuts:v=g.cut(v,g.tx(t,U))
   q[key]=v
 integrate.save=save5;output(q,'K05U_arms')
 for k,v in zip(q,get('K05U_arms.step')):
  z=g.BRepAlgoAPI_Common(v,g.tx(fr,tt[k]));assert z.IsDone()
  V=sum(abs(vol(i))for i in g.walk(z.Shape(),g.TopAbs_SOLID));print(k,'removed',vol(b[k])-vol(v),'overlap',V);assert V<1e-6
if __name__=='__main__':make()


