import csv,os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):os.environ[k]='1'
import numpy as np
from pathlib import Path
def save(name,rows):
 with open(name+'.csv','w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,rows[0].keys());w.writeheader();w.writerows(rows)

def numeric(x):
 try:return float(x)
 except:return x
n=324
cases=[{k:numeric(v) for k,v in r.items()}for r in csv.DictReader(open('cases.csv'))]
assert len(cases)==7*n
summaries=[];overall=[]
for i in range(7):
 rows=cases[i*n:(i+1)*n];name=rows[0]['name']
 assert all(r['name']==name and r['index']==j for j,r in enumerate(rows))
 for group in np.arange(4):
  sl=rows[-n:][group*81:group*81+81];good=[s for s in sl if s['status']=='go']
  summary=dict(name=name,delay=sl[0]['delay'],gain=sl[0]['gain'],count=len(sl),completed=len(good),**{reason:sum(s['status']==reason for s in sl)for reason in ['estimate','trip','timeout','fast_trip','probe_trip','stroke']})
  for key in 'probe_peak_N level_peak_N peak_N maxstep_N post_probe_step_um peak_kPa max_compression_um'.split():summary[key]=max(s[key] for s in sl)
  for key in 'end_tick review_tick maxerr_N maxerr_Mx_Nmm maxerr_My_Nmm err_N err_Mx_Nmm err_My_Nmm'.split():summary[key]=max((abs(s[key])for s in good),default='')
  summary["min_N"]=min((s["min_N"] for s in good),default="")
  summaries.append(summary)

 good=[s for s in rows if s['status']=='go']
 stats=dict(name=name,completed=len(good),loss=sum(s['min_N']<=1e-12 for s in good))
 for key in 'probe_peak_N level_peak_N peak_N maxstep_N post_probe_step_um peak_kPa max_compression_um'.split():stats[key]=max(s[key] for s in rows)
 for key in 'end_tick review_tick maxerr_N maxerr_Mx_Nmm maxerr_My_Nmm err_N err_Mx_Nmm err_My_Nmm'.split():stats[key]=max((abs(s[key])for s in good),default='')
 stats['min_N']=min((s["min_N"] for s in good),default='')
 stats['Kerr']=max((abs(r['est_K']/r['K']/r['ratio']-1)for r in good),default='')
 stats['berr']=max((abs(r['est_b_um']-r['bias_um'])for r in good),default='')
 stats['herr']=max((abs(r['est_slope_deg']-r['slope_deg'])for r in good),default='')
 overall.append(stats)
save('summary',summaries);save('overall',overall)
print(len(cases),len(summaries))
R=Path('E:/Paraxis/M5F64_20261220/lift')
raw=np.load(R/'right300.npz');X=raw['Pxy'];a=raw['area'];w=a/a.sum()
D=np.c_[np.ones(len(a)),(X-w@X)/[90,50]]
S=np.c_[np.ones(len(a)),X[:,1],-X[:,0]]
Z=np.load('nominal.npz')
assert len(Z['start_tick'])==324
checks=[]
for i,r in enumerate(cases[:324]):
 z=Z['z'][:int(r['brake_tick'])+1]
 K=r['K']*r['ratio']
 ground=(X[:,0]-115)*np.tan(np.radians(r['slope_deg']))*1000+r['bias_um']
 rawload=(np.maximum(0,ground-z[:,None])*w*K)@S
 late=(np.maximum(0,ground+Z['commands'][:,i]@D.T)*w*K)@S
 error1=abs(rawload-Z['vertical'][i,:len(z)]).max()
 error2=abs(late-Z['load'][:,i]).max()
 assert max(error1,error2)<1e-9 and abs(rawload[:,0].max()-r['probe_peak_N'])<1e-10
 assert np.argmax(rawload[:,0]>0)==r['first_tick']
 assert abs(late[-1,0]-1.5)<1e-9
 checks.append(dict(index=i,pre_residual=error1,post_residual=error2))
save('checks',checks)
print('errors',max(r['pre_residual']for r in checks),max(r['post_residual']for r in checks))
save('meter',[dict(group='touch',calls=0,steps=0,fail=0,explicit=0,logged=0,lp=0,robot=0,CAD=0,replay=324,servo=len(cases),complete=sum(r['completed']for r in overall),audit=len(checks),scan_grid=2871,post_grid=401,trial_replays=3,trial_scans=324*(1+5+5),trial_post=324*(5+5),trial_aborted_post=324)])
