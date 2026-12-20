from pathlib import Path
import sys
f64=Path('E:/Paraxis/M5F64_20261220/lift')
c=(f64/'elastic64.py').read_text('utf-8-sig')
exec(c[:c.index('qplan=[]')])
from scipy.interpolate import CubicSpline
g64=np.load(f64/'right300.npz')['F']
qs=rows(f64/'program.csv')
def xyz(r):return np.array([float(r['q'+str(i)])for i in range(9)])
G0=templ[where['S079']]
def smooth(u):return u**3*(10-15*u+6*u*u)
def smooth7(u):return u**4*(35-84*u+70*u*u-20*u**3)
v0,v1,v2,v3,v4=map(lambda i:xyz(qs[i]),[4,5,9,14,49])
seeds={}
for i in [*range(4,15),*range(16,50,3)]:
 with np.load(f64/f'QS/{i}.npz')as fv:seeds[i]=np.r_[fv['x'].ravel(),fv['b']]
sched=[];start=[];normal65=[]
for label,L,lo,hi,ids65,us in [
 ('back',120,v0,v1,[4,5],[0,1]),('move',38,v1,v2,[5,6,7,8,9],[0]+[smooth7(t/38)for t in [7,17,27,38]]),('probe',50,v2,v3,[9,10,11,12,13,14], [smooth(k/5)for k in range(6)]),('load',300,v3,v4,[14,*range(16,50,3)],np.arange(13)/12)]:
 spline=CubicSpline(us,[seeds[i]for i in ids65])
 for h65 in range(-3 if label=='back'else 1,L+(4 if label=='load'else 1)):
  t65=max(0,min(h65,L))
  u=(smooth7 if label in ('back','move')else smooth)(t65/L)
  z=(1-u)*lo+u*hi
  if label=='back':G=(1-u)*G0+u*Q[0][0]
  elif label=='move':G=(1-u)*Q[0][0]+u*Q[1][0]
  elif label=='probe':G=Q[1][0]
  else:G=(1-u)*Q[1][0]+u*Q[2][0]
  j=len(sched);a=u if label=='load'else 0.
  p.append(('S'+str(j),j,0,0.,False,G,None,None))
  plan.append(dict(tick=j,footZdelta=0.,RN=a*1.5));coords45.append(z)
  sched.append(dict(tick=j,label=label,k=h65,u=u,RN=a*1.5,**{'q'+str(k):q for k,q in enumerate(z)}))
  start.append(spline(u));normal65.append(g64[t65]/a if a else flatw)
if mode=='QS' and not batch:save(project/'plan.csv',sched)
install_env()
if mode!='QS':given=dict(np.load(project/f'{mode}_input.npz'))
for j in range(batch,len(sched),batches):
 if (project/mode/f'{j}.npz').exists():continue
 rfgrid=normal65[j]
 try:
  if mode=='QS':solve(j,mode,start[j][:482].reshape(2,241),start[j][482:])
  else:
   with np.load(project/f'QS/{j}.npz')as v:solve(j,mode,v['x'],v['b'],*[given[h][j]for h in ('F','B','T')])
 except Exception:
  print('FAILED',j,flush=True);traceback.print_exc();os.chdir(project);b55.drop(j)
