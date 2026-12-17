"""Service screening. All CSV distances um, force kN, angles deg except explicit units."""
from pathlib import Path
import csv,math as m
from itertools import product
old=Path('E:/Paraxis/M4LR14_20261217')
def put(name,rows):
    with open(name+'.csv','w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)
def area(d,b):return m.pi*(d*d-b*b)/4
E=210000
A=area(10.3,7)
I=m.pi*(10.3**4-7**4)/64
T=3*area(11,11-5*m.sqrt(3)/16)
def flex(side):
    L={'L':16.53,'R':15.47}[side]
    return 1e6*((L/area(14,12.02)+(L-.16)/area(12,8)+1.66/A)/E+2/(50000*area(14,12.02))+1/(50000*T))
lead=500/360
# conservative fixed parallel pin, shift towards cap hole axis at x=0 by up to shaft gap minus reserve
def fit(deg,D=0,tilt=0,tol=5,y=5,z=5,reserve=1):
    err=m.hypot(y,z+lead*abs(deg))
    r=800+tol/2
    q=m.radians(abs(deg))+tilt
    excess=(max(0,err-((15-tol)-reserve))+D)/m.cos(q)+7600*m.tan(q)+r*(1/m.cos(q)-1)
    return 20-tol-reserve-excess
def bound(**kwargs):
    lo,hi=0,.5
    if fit(0,**kwargs)<0:return None
    for _ in range(60):
        b=(lo+hi)/2
        if fit(b,**kwargs)>=0:lo=b
        else:hi=b
    return lo
# slope-only necessary condition from opposing full bore planes
def ceiling(tol):
    return m.degrees(m.atan((15-tol)/5050)+m.atan((20-tol)/7400))
pin=[]
for tol,y,z in [(0,0,0),(5,5,5),(5,10,10),(5,20,5),(0,40,0),(10,10,10)]:
    for deg in (0,.05,.1,.2,.32,.36,.72):
        kwargs=dict(tol=tol,y=y,z=z)
        pin.append(dict(**kwargs,deg=deg,lead=lead*deg,margin=fit(deg,**kwargs),fixedLimit=bound(**kwargs),anyUpper=ceiling(tol),
            impossible=int(deg>ceiling(tol) or (deg==0 and m.hypot(y,z)>35-2*tol))))
put('insert',pin)
rows=[]; grades=[]
for side,h in product('LR',[0,2,5]):
    C=flex(side)
    for d in (-3,-1,0,.1,.2,.25,.5,1,2,3,5):
        deg=d/lead
        rows.append(dict(side=side,C=C,h=h,d=d,deg=deg,atTargetMargin=fit(deg),beyond=int(abs(deg)>ceiling(5)),
            atIndex=max(0,2.5-d/C),afterIndex=max(0,2.5-(d+h)/C),afterTarget=max(0,2.5-h/C)))
    for mode,scat,step in product(('original','center'),(0,.1),(0,.25,.5,1,2,3,5)):
        target=2.5+(h/(2*C) if mode=='center' else 0)
        allowance=C*min(target-2-scat-h/C,3-target-scat)
        eta=.20
        minimum=target-scat-(h+eta+.5*step)/C
        maximum=target+scat+(eta+.5*step)/C
        grades.append(dict(side=side,C=C,h=h,mode=mode,target=target,scatter=scat,eta=eta,step=step,
            maxAbsResidual=allowance,maxStep=2*(allowance-eta),minimum=minimum,maximum=maximum,ok=int(minimum>=2 and maximum<=3)))
put('repeat',rows);put('grades',grades)
drifts=[]
for group in ('coupled','trade','settled'):
    with open(old/(group+'.csv'),encoding='utf-8-sig') as f:
        for row in csv.DictReader(f):
            p,P,h,c,kt,N,gap,Q,z,phi,M=[float(row[k]) for k in 'P0 P settle extraC kt N gap Q zThr phi cap'.split()]
            if gap!=.005 or N!=3 or c or p not in (2000,2500,3000):continue
            C=flex(row['key'][0])
            assert abs(C-1e6*float(row['C']))<1e-10 and Q==0
            tilt=phi/1000+M*1.5/(E*I)
            axial=1000*(abs(z-p/(kt*T))+abs(P-p)*1.66/(E*A)+h)
            D=axial+2300*tilt
            limit=bound(D=D,tilt=tilt)
            drifts.append(dict(group=group,key=row['key'],tag=row['tag'],ix=row['ix'],P0=p/1000,h=h*1000,C=C,retained=max(0,p/1000-h*1000/C),
                tilt_rad=tilt,axial=axial,D=D,drift14=axial+7600*tilt,limit=limit,m05=fit(.05,D,tilt),m10=fit(.10,D,tilt)))
put('motion',drifts)
assert len(drifts)==216
summary=[]
for p,h in product([2,2.5,3],[0,2,5]):
    v=[r for r in drifts if r['P0']==p and r['h']==h]
    assert len(v)==24
    summary.append(dict(P0=p,h=h,retained=min(r['retained'] for r in v),drift14=max(r['drift14'] for r in v),
                        minLimit=min(r['limit'] for r in v),min05=min(r['m05'] for r in v),
                        fail05=sum(r['m05']<0 for r in v),fail10=sum(r['m10']<0 for r in v)))
put('summary',summary)
tips=[]
for wear,loss,indent in product((0,10,25,50,100),(0,10,30),(0,25,100)):
    # All dimensions in um, +/-5um initial size/position challenge
    a=327.5+wear;u=177.5-loss;v=197.5-loss
    lam=m.sqrt(a*a-v*v)-u
    travel=8255-u-(7965-indent)+lam
    margin=7965-indent-7505+u-lam-a
    tips.append(dict(wear=wear,loss=loss,indent=indent,lam=lam,travel=travel,margin=margin,zeroIndentThreshold=margin+indent))
put('strip',tips)
print('limits',bound(),ceiling(5),ceiling(0))
# Total transverse error includes clocked-hole position, center runout and post-fixture shift.
def ylimit(deg,D,tilt):
    lo,hi=0,100
    if fit(deg,D,tilt,y=0)<0:return None
    for _ in range(55):
        mid=(lo+hi)/2
        if fit(deg,D,tilt,y=mid)>=0:lo=mid
        else:hi=mid
    return lo
centering=[]
for deg in (0,.03,.05,.1):
    for h in (None,0,2,5):
        cases=([dict(D=0,tilt_rad=0,tag='setup',key='all')] if h is None else
               [r for r in drifts if r['P0']==2.5 and r['h']==h])
        caps=[ylimit(deg,r['D'],r['tilt_rad']) for r in cases]
        if any(x is None for x in caps):i=caps.index(None)
        else:i=caps.index(min(caps))
        boundY=caps[i]
        for label,gap in [('AB',50),('C',430)]:
            centering.append(dict(variant=label,boreRadiusGap=gap,h=h,deg=deg,maxY=boundY,
              fixtureBudget=None if boundY is None else boundY-5,tag=cases[i]['tag'],key=cases[i]['key']))
put('center',centering)
# ideal circular wear only, zero axes error; two-sided clearance enables angular and axial lost motion.
lost=[]
for wa,wb,wp in product((0,5,10),(0,5,10),(0,5,10)):
    a=15+wa+wp;b=20+wb+wp
    angle=m.degrees(m.atan(a/5050)+m.atan(b/7400))
    lost.append(dict(shaftRad=wa,capRad=wb,pinRadLoss=wp,centeredFree=a+b,fullStroke=2*(a+b),yawUpper=angle,leadUpper=angle*lead))
put('wear',lost)
