from joint7 import *
out=[]
for tag in ['original','both','round','soft','mu02','mu05','P3']:
 for pose,*_ in poses:
  for m in (0,1):
   # omit floating hard stops only. Phi and D from saved condensed model.
   y,a,S=trial(pose,m,free=5.,**options7[tag])
   assert y['hit']==0
   for k,key in enumerate(['LC','LD','RC','RD']):
    gap=np.maximum(0,5-a['spare'][k]);i=int(gap.argmax());delta=.04616
    out.append(dict(tag=tag,pose=pose,mirror=m,k=key,ix=a['ix'][i],gap=max(gap),margin=.3-max(gap),loc=.05,play=.02,cupL=1.16-.03-.04-.025-2*(max(gap)+2*delta)if k<2 else '',peakF=float(y['F'])))
wr('travel',out)
for tag in ['original','both','soft','mu02','mu05']:
 print(tag,[round(max(x['gap']for x in out if x['tag']==tag and x['k']==k),6)for k in ['LC','LD','RC','RD']])
# independent thermal displacement fit by QR directly from solved beam translation and local rotation
thermal=[]
for label in ['original','both','soft','mu02','mu05','P3']:
 sol=np.load(label+'_tray.npz');X=sol['X'];V=sol['D'].reshape(len(X),6,-1)
 D=[];G=[];w=[];lim=[]
 for angle in [110,170]:
  n=np.array([np.cos(np.deg2rad(angle)),0,np.sin(np.deg2rad(angle))])
  e=np.array([0.,1,0]);t=np.cross(n,e)
  for yc,p,q,s in product([-88,88],[-1,1],[-1,1],[-1,1]):
   b=72*n+e*(yc+6*p);off=q*11*n+s*13*t
   j=np.argmin(np.linalg.norm(X-b,axis=1));assert np.max(abs(X[j]-b))<1e-7
   u=V[j,:3]+np.cross(V[j,3:].T,off).T
   pos=b+off+[0,88,0]
   for d,wt,gap in [(n*q,1,.18),(t*s,10,.065 if yc<0 else .10),(e,4 if yc<0 else 0,0)]:
    if wt:
     D.append(np.r_[d,np.cross(pos,d)])
     G.append(d@u+23e-6*60*(d@pos))
     w.append(wt);lim.append(gap)
 D=np.array(D);w=np.array(w)[:,None];lim=np.array(lim);G=np.array(G)
 z=np.linalg.lstsq(w*D,w*G,rcond=None)[0]
 g=(lim[:,None]-.03+D@z-G)[lim>0]
 for m in (0,1):
  val=g[:,sol['flip']==m].min()
  old=next(float(r['rad'])for r in rd('frame/thermal_now')if r['label']==label and int(r['flip'])==m and float(r['dt'])==-60)
  assert abs(val-old)<1e-10
  thermal.append(dict(label=label,mirror=m,cold=val,diff=val-old))
wr('qr',thermal)
data=rd('L07A_E0')
orig=next(r for r in rd('E:/Paraxis/M4LR6_20261216/budget')if r['tag']=='M'and r['key']=='stock')
add=sum(float(r['change_g'])for r in data)
budget=[]
for key,extra in [('L06M',0),('L07A',add),('A_only',sum(float(r['change_g'])for r in data if r['id'][1:3]=='AC')),('A_roof',add+sum(float(x['g'])for x in rd('frame/roof'))-sum(float(x['g'])for x in rd('frame/guide'))),('retain_original_arms',add-sum(float(r['change_g'])for r in data if r['id'][1:3]=='AC'))]:
 for board,save in [('stock',0.),('L1R2',7.678102935354076)]:
  net=float(orig['net'])+extra-save
  budget.append(dict(key=key,board=board,extra=extra,net=net,**{'m'+str(m):651.4067310517646-net-4*(m-210) for m in (210,220,230,250)}))
wr('budget',budget)
print('thermal',min(x['cold']for x in thermal));print(budget[2])
for row in rd('hub/load'):
 if row['tag'] not in ('both','mu05'):continue
 A=np.pi*(13**2-8**2)/4;Z=np.pi*(13**4-8**4)/32/13
 f=float(row['F3']);V=float(row['V']);M=float(row['M'])
 assert abs(np.hypot(M/Z+max(abs(f),abs(f+float(row['F2'])))/A,np.sqrt(3)*2*V/A)-float(row['nom']))<1e-8
for row in rd('retention'):
 ref=next(x for x in rd('frame/wing')if x['tag']==row['tag']and x['state']=='tol'and x['mode']==('one' if float(row['width'])==1.2 else 'half_contact'))
 assert float(row['stress'])<float(ref['VM'])+1e-6 and float(row['p'])<float(ref['P'])+1e-6
print('groove and wing checked')

