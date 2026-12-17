"""Run here with python -B -X utf8 flank15.py. N mm MPa."""
import csv, math
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
pi=np.pi
p=.50
q=1/math.sqrt(3)
H=q*1.5*p
K=50000.
src=Path('E:/Paraxis/M4LR14_20261217/coupled.csv')
def out(name,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.DictWriter(f,rows[0]); w.writeheader();w.writerows(rows)

def shape(ID,edge=0):
    # edge = 1: smaller area, taller transition, less machining room; -1 reverse
    a,b,G,s={'A':(.30,2.,2.20,.16),'B':(.20,2.05,2.30,.16),'C':(.20,2.05,5.,.45)}[ID]
    w=.10+.02*edge
    ext=.03+.01*edge; inn=.01+.01*edge
    R=(11-ext)/2; re=R-3*H/8; rb=R-17*H/24
    Ri=(11+inn)/2; ri=Ri-3*H/8; r=Ri-5*H/8
    d=q*(ri-re)
    # end t of both gears, entrance of internal flank nominal zero. G is relief end
    a+=.01*edge; b-=.01*edge; s-=.01*edge
    X=(6+.005*edge-rb)*q+p/12
    Y=(Ri-(5.2-.005*edge))*q+p/16
    stop=G-.01*edge if ID!='C' else 99.
    # linear end cuts at both sides, in the actual axial station t
    def limits(u):
        U=w*(u-5.15)/(R-5.15)
        V=w*(5.51-u)/(5.51-r)
        W=w*(5.58-u)/(5.58-r)
        dt=q*(u-re)
        return np.maximum(a+U,V)-dt,np.minimum(b-U,b-W)-dt
    lo,hi=limits(np.array([r,R]))
    j,k=max(lo),min(hi)
    # full paired flat-root support and, separately, tool-accessible support
    l=max(j,a+p/6,11*p/16-d)
    h=min(k,b-2*p/3,b-3*p/16-d)
    L=max(l,X-s+p/4)
    U=min(h,stop-Y-p/4-d)
    assert U>L
    # piecewise exact integration by locating end-line crossings in r
    cross=[r,R]
    for c in [5.51,5.58]:
        z=(5.15*(c-r)+c*(R-5.15))/(R-5.15+c-r)
        if c==5.51:z-=a/w*(c-r)*(R-5.15)/(R-5.15+c-r)
        if r<z<R:cross.append(z)
    area=0
    cuts=sorted(cross)
    for v1,v2 in zip(cuts,cuts[1:]):
        rr=(v1+v2)/2+(v2-v1)/2*np.array([-q,q])
        m,n=limits(rr)
        area+=pi*(v2-v1)*((n-m)@rr)/p
    unit=pi*(R*R-r*r)
    D=p/210000*(1/(pi*(rb**2-3.5**2))+1/(pi*(6.60**2-Ri**2)))
    return dict(ID=ID,edge=edge,a=a,b=b,s=s,w=w,R=R,r=r,re=re,ri=ri,rb=rb,Ri=Ri,d=d,X=X,Y=Y,
      xRoom=a+s-X,yRoom=G-.01*edge-b-Y if ID!='C' else '',j=j,k=k,l=l,h=h,L=L,U=U,
      overlap=b-a,straight=b-a-2*w,flankTurns=(k-j)/p,pairTurns=(h-l)/p,cutTurns=(U-L)/p,
      unit=unit,taperArea=area,equiv=area/unit,pairArea=(h-l)/p*unit,cutArea=(U-L)/p*unit,D=D)

def mesh(g,mode='cut',nt=72,nr=4):
    a,b={'cut':('L','U'),'pair':('l','h'),'flank':('j','k')}[mode]
    start=g[a]; turns=(g[b]-start)/p
    u,w=leggauss(nr);R=g['R'];r=g['r']
    radii=(r+R+(R-r)*u)/2
    items=[]
    for i in range(math.ceil(turns)):
        width=min(1,turns-i)
        n=math.ceil(width*nt)
        ang=(np.arange(n)+.5)*width*2*pi/n
        for rad,ww in zip(radii,w):
            area=ww*rad*(R-r)*width*pi/n
            items.append(np.array([np.full(n,i),start+p*(i+ang/(2*pi)),np.full(n,rad),rad*np.cos(ang),rad*np.sin(ang),np.full(n,area)]).T)
    return np.vstack(items)
def solve(g,pts,F,M,deg,lead=0,elastic=True,raw=None):
    i,t,r,x,y,A=pts.T
    ang=deg*pi/180
    # cumulative load downstream of inter-turn spring b. b starts at 1
    B=(i[:,None]>=np.arange(1,max(i)+1)) if elastic else np.empty((len(i),0))
    T=np.column_stack((np.ones(len(i)),x/5.4,y/5.4,-B.astype(float)))
    force=np.zeros(T.shape[1]);force[:3]=[F,M*np.cos(ang)/5.4,M*np.sin(ang)/5.4]
    diag=np.zeros_like(force);diag[3:]=1/g['D']
    gap=lead*.001*(t-t.min())/p
    z=np.zeros_like(force);z[0]=F/K/sum_fast(A)+max(gap)
    for it in range(30):
        v=T@z-gap
        pr=K*v.clip(min=0)
        err=T.T@(pr*A)+diag*z-force
        if abs(err).max()<1e-8:break
        H=T.T@((A*K*(v>0))[:,None]*T)+np.diag(diag)
        z-=np.linalg.solve(H,err)
    else:raise ValueError((deg,F,M,lead))
    loads=np.bincount(i.astype(int),weights=pr*A,minlength=4)
    if raw is not None:np.savez_compressed(raw,pts=pts,pr=pr,z=z,gap=gap,force=force,diag=diag)
    return dict(deg=deg,lead=lead,elastic=int(elastic),peak=pr.max(),first=loads[0]/F,
      f0=loads[0],f1=loads[1],f2=loads[2],f3=loads[3],z=z[0],gx=z[1]/5.4,gy=z[2]/5.4,
      active=A@(pr>0)/A.sum(),err=abs(err[:3]*[1,5.4,5.4]).max(),springErr=max(abs(err[3:]),default=0))
sum_fast=np.sum
if __name__=='__main__':
    gs=[shape(ID,e) for ID in 'ABC' for e in [0,1,-1]]
    out('geometry',gs)
    with src.open(encoding='utf-8-sig') as f:
        cases=[dict(row=i,tag=a['tag'],key=a['key'],ix=a['ix'],P0=int(a['P0']),P=float(a['P']),M=float(a['cap']),old=float(a['pThr'])) for i,a in enumerate(csv.DictReader(f),2) if float(a['gap'])==.005 and float(a['pilot'])==0]
    assert len(cases)==144
    rows=[];grid=[];tests=[]
    for g in gs:
        if g['edge']==-1:continue
        m=mesh(g)
        assert abs(m[:,-1].sum()-g['cutArea'])<1e-10
        pref=dict(ID=g['ID'],edge=g['edge'])
        for a in cases:
            for deg in range(0,360,30):
                rows.append({**pref,**a,**solve(g,m,a['P'],a['M'],deg)})
        for P0 in [500,2000,4000]:
            peak=max((x for x in rows if x['ID']==g['ID'] and x['edge']==g['edge'] and x['P0']==P0),key=lambda x:x['peak'])
            a=next(x for x in cases if x['row']==peak['row'])
            for mode,lead,elas in [('cut',0,True),('pair',0,True),('flank',0,True),('cut',0,False),('cut',2,True),('cut',-2,True)]:
                mm=mesh(g,mode)
                for deg in range(0,360,30):
                    tests.append({**pref,**a,'mode':mode,**solve(g,mm,a['P'],a['M'],deg,lead,elas)})
            for nt,nr in [(72,4),(288,8),(720,12)]:
                name=f"raw_{g['ID']}_{g['edge']}_{P0}" if nt==72 else None
                grid.append({**pref,**a,'nt':nt,'nr':nr,**solve(g,mesh(g,nt=nt,nr=nr),a['P'],a['M'],peak['deg'],raw=name)})
        print(pref,len(rows),max(x['peak'] for x in rows),flush=True)
    out('solve',rows);out('test',tests);out('grid',grid)
