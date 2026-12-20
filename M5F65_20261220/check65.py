from audit65 import *
plan=rows(c/'plan.csv');summary=[];out=[]
for n in [17,19]:
 V=flat(np.load(c/f'R{n}_input.npz'));X=[];U=[];Q=[];Tau=[];grp=[]
 tab=rows(f'whole{n}.csv')
 for j,r in enumerate(plan):
  k=next(k for k in 'RVX' if(c/f'{k}{n}/{j}.npz').exists())
  z=dict(np.load(c/f'{k}{n}/{j}.npz'));P=z['P'];W=z['W'];D=W-z['W0']
  X.append(z['center']);U.append(z['R']);Q.append(z['q']);Tau.append(z['tau'])
  rat=lambda x:1000*max(x[:1440,2]/np.maximum(1e-12,area))
  h=peak(np.cross(P,D).sum(0));err=test(z,r,V[j])
  assert peak(D.sum(0))<1e-8 and min(W[:,2])>=-1.e-9 and peak(W[1440:])==0 and h<1e-6 and abs(W[720:,2].sum()-float(r['RN']))<1e-9
  grp.append(dict(n=n,tick=j,source=k,pk0=rat(z['W0']),pk=rat(W),preserved=h,railErr=err,wheel=min(P[1440:,2]),normal=W[720:,2].sum(),cell=int(sum(W[720:,2]>1e-10)),rightGap=min(P[720:1440,2]),port=float(z['rx_w0']+z['rx_w3']-z['rx_w1'])))
 X,U,Q,Tau=map(np.array,(X,U,Q,Tau));dif=ret(X,U,n)[1:-1]-V[1:-1]
 a=np.diff(np.deg2rad(Q),n=2,axis=0)*10000;G=guard(n,Tau[1:-1],a)
 assert peak(G-[[float(r[k]) for k in axes]for r in tab])<1e-9
 dmin=(1.01*(abs(Tau[1:-1,cols])+(.799*1.1*n*n*JR+.00024091)*abs(a[:,cols]))/(.99*n*.799*.93)).max()
 out.extend(grp)
 q=lambda k:max(i[k]for i in grp)
 info=dict(n=n,valid=sum(int(r['ok'])for r in tab),minM2=min(G[:,1]),minM3=min(G[:,2]),minN16=G[:,ank].min(),dmin=dmin,rpm=peak(np.diff(Q[:,cols],axis=0))*n*100/6,peak=q('pk'),raw=q('pk0'),over=sum(i['pk0']>80 for i in grp),dh_pres=q('preserved'),rail=q('railErr'),dfGroup=peak(dif[:,:135]),dbGroup=peak(dif[:,135:270]),minWheel=min(i['wheel'] for i in grp),port=min(i['port'] for i in grp),limb=peak(Q[:,cols]))
 print(info,flush=True);summary.append(info)
save('summary.csv',summary);save('distribution.csv',out)
v=dict(np.load('touch/nominal.npz'));tab=rows('touch/cases.csv')
for r in rows('touch/overall.csv'):
 a=[i for i in tab if i['name']==r['name']];assert len(a)==324 and sum(i['status']=='go'for i in a)==int(r['completed'])
 assert abs(max(float(i['probe_peak_N'])for i in a)-float(r['probe_peak_N']))<1e-10
for i,r in enumerate([r for r in tab if r['name']=='nominal']):
 z=v['vertical'][i,:,0];stop=int(r['brake_tick']);dly=int(r['delay'])
 assert np.where(z>=.04)[0][0]+dly+2==stop and abs(max(z)-float(r['probe_peak_N']))<1e-10
 assert peak(v['load'][-1,i]-v['target'][-1])<1e-9
print('touch ok')
ans=[]
for n in [17,19]:
 for shift in [0,-3.5]:
  cand=sorted([r for r in rows('physical.csv') if int(r['n'])==n and float(r['shift'])==shift and int(r['m'])==39],key=lambda x:int(x['k']))
  assert len(cand)==5
  raw=[dict(np.load('joint/'+r['label']+'/'+r['j']+'.npz'))for r in cand]
  X,U,Q,Tau,W,P=map(np.array,zip(*[[z[k] for k in ['center','R','q','tau','W','P']]for z in raw]))
  f=ret(X,U,n);G=guard(n,Tau[1:-1],np.diff(np.deg2rad(Q),axis=0,n=2)*10000)
  for j in (1,2,3):
   df=peak(W[j].sum(0)-f[j,:135].reshape(45,3).sum(0)-[0,0,9.81*M]);dh=peak(np.cross(P[j]-mass@X[j]/M,W[j]).sum(0)-f[j,270:])
   ans.append(dict(n=n,shift=shift,i=28+j,df=df,dh=dh,margin=min(G[j-1]),axis=axes[G[j-1].argmin()]))
save('neighbor.csv',ans);print(ans[0:3])
