import os
from support14 import *
schedule['rot02']=np.roll(np.arange(12)*500.,2)
schedule['lateLN2']=np.eye(12)[5]*5500
schedule['LN2only']=np.where(np.arange(12)==5,0,1e9)
schedule['LM3only']=np.where(np.arange(12)==2,0,1e9)
def jobs():
 for case in ['F_drop','R_miss','F_black','R_black','F_deep','R_deep']:
  pol='lateLN2'if case=='R_miss' else 'rot02'
  for tag,opts in [('none',dict(rate=0,damping=0)),('nom',{}),('early',dict(free_mm=.25)),('late',dict(free_mm=3.)),('soft',dict(rate=12.5,damping=150.)),('hard',dict(rate=50.,damping=600.)),('cap60',dict(cap_N=60)),('Aoff',dict(dead=0)),('Boff',dict(dead=1)),('Coff',dict(dead=2)),('R2',dict(limb='R2')),('ankle',dict(limb='ankle')),('left',dict(limb='left')),('all',dict(limb='all')),('alldelay',dict(limb='all',lag_us=5000,slack_deg=.02)),('fade',dict(fade_us=5000))]:
   yield dict(case=case,tag=tag,policy=pol,**opts)
 for case,pol in [('F_black','LM3only'),('R_deep','LN2only')]:
  for tag,opts in [('solo',{}),('soloClose',dict(free_mm=.25)),('soloShaft',dict(limb='all')),('soloShaftPlay',dict(limb='all',slack_deg=.02))]:
   yield dict(case=case,tag=tag,policy=pol,**opts)
def run(tag,jobs):
 target=Path(os.getenv('OUT14',str(root)))
 rows=[];path=target/(tag+'.csv');zpath=target/(tag+'.npz')
 import zipfile,io
 if '--write'in sys.argv:
  fp=path.open('x',encoding='utf-8',newline='');zf=zipfile.ZipFile(zpath,'x',zipfile.ZIP_DEFLATED,compresslevel=1)
 else:records=list(csv.DictReader(path.open(encoding='utf-8-sig')));zf=np.load(zpath)
 for i,job in enumerate(jobs):
  r,x=simulate(**job);rows.append(r)
  if '--write'in sys.argv:
   if not i:wr=csv.DictWriter(fp,list(r));wr.writeheader()
   wr.writerow(r);fp.flush()
   buf=io.BytesIO();np.save(buf,x,allow_pickle=False);zf.writestr(r['id']+'.npy',buf.getvalue())
  else:
   assert records[i]=={j:str(v)for j,v in r.items()}and np.array_equal(zf[r['id']],x)
  if (i+1)%8==0:print(i+1,r['id'],flush=True)
 if '--write'in sys.argv:fp.close()
 else:assert len(rows)==len(records)
 zf.close();print(tag,len(rows),sum(r['steps']for r in rows),zpath.stat().st_size)
if __name__=='__main__':
 run('support',jobs())

