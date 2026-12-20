from audit65 import *
import physics
physics.JR=JR*1.1
p=Path('joint');z=np.load(p/'V_in.npz');out=[]
for l in range(4):
 n=17 if l<2 else 19
 raw=[dict(np.load(p/(f'V/{5*l+k}.npz' if 0<k<4 else f'J/{4*l+(3 if k else 0)}.npz'))) for k in range(5)]
 X,U,Q,Tau,W,P=map(np.array,zip(*[[z[k] for k in ['center','R','q','tau','W','P']]for z in raw]))
 f=ret(X,U,n);G=guard(n,Tau[1:-1],np.diff(np.deg2rad(Q),axis=0,n=2)*10000)
 for j in (1,2,3):
  df=peak(W[j].sum(0)-f[j,:135].reshape(45,3).sum(0)-[0,0,9.81*M]);dh=peak(np.cross(P[j]-mass@X[j]/M,W[j]).sum(0)-f[j,270:])
  i=5*l+j;r=rows(p/'V_plan.csv')[i];a=z['input'][i]
  out.append(dict(n=n,shift=r['shift'],i=28+j,df=df,dh=dh,ok=int(df<=1e-4 and dh<.01),margin=min(G[j-1]),axis=axes[G[j-1].argmin()],m2=G[j-1,1],m3=G[j-1,2],ank=min(G[j-1,ank]),peak=max(W[j,:1440,2]/np.maximum(area,1))*1000,tau=Tau[j,1],rail=test(raw[j],r,a),group=peak(a-f[j]),gap=min(P[j,720:1440,2]),port=raw[j]['rx_w0']+raw[j]['rx_w3']-raw[j]['rx_w1']))
save('highspin.csv',out)
for r in out:print(*(r[k]for k in 'n shift i df dh margin group'.split()))
