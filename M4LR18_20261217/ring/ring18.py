from math import pi,asin,sqrt
from itertools import product
from pathlib import Path
import csv,hashlib
root=Path('E:/Paraxis/M4LR17_20261217')
def source(k):
    p=root/(k+'.csv')
    assert hashlib.sha256(p.read_bytes()).hexdigest().upper()+'  '+k+'.csv' in (root/'SHA256.txt').read_text()
    return list(csv.DictReader(p.open(encoding='utf-8-sig')))
def save(k,rows):
    with open(k+'.csv','w',encoding='utf-8-sig',newline='')as fp:
        f=csv.DictWriter(fp,rows[0]);f.writeheader();f.writerows(rows)
    print(k,len(rows))
R=next(r for r in source('lock/catch')if float(r['kRatio'])==1)
F,K,U=float(source('lock/catch')[0]['P_N']),float(R['k_N_mm']),float(source('clip')[0]['U0'])
fit=[];path=[];catch=[];beam=[]
for tag,s,l,h,S,tip,hole,bore,seat in [('N',9,8.22,8.46,1.70,.9,1.2,10.36,5.29),('C',9,8.22,8.46,1.70,.9,1.2,9.20,5.64),('D',10,8.94,9.40,1.80,1.3,1.5,10.36,5.29)]:
    ds=s-.01;D=s-.4;d=s-.46
    for df,dg,shift,setdiam in product([l,h],[d,D],[.01,.03],[0,.04,.08]):
        fit.append(dict(tag=tag,free=df,groove=dg,shift=shift,set_diam=setdiam,radial_interference=(dg-df-setdiam)/2,gauge=s*1.01,open_diam=1.01*s-df,side_gap=.005*s-shift,tip=tip,tip_gap=(hole-tip)/2,lip_depth=(ds-dg)/2,wall=(dg-7.01)/2))
    for thick,dz,move,tilt in product([.94,.96,.98,1.,1.05],[.005,.010],[.013,.025],[0,.03,.05,.10]):
        from math import radians,sin,cos
        angle=radians(tilt)
        room=1.04-4*dz-move
        proj=thick*cos(angle)+(s*1.01+6.6)*sin(angle)
        path.append(dict(tag=tag,seat=seat,thick=thick,delta=dz,move=move,tilt=tilt,room=room,projection=proj,spare=room-proj,limit=1.04+4*dz+move-thick,front=.06-3*dz-move if tag=='C' else ''))
    # Worst independent dimensions. Non-bearing arcs of lug gap and keyways counted separately, no overlap benefit.
    for gap,dead in product([2,4,6],[0,.04]):
        r0=D/2
        arc=2*pi-2*asin(gap/d)-(4*asin(.79/(d/2)) if tag=='D' else 0)
        rb=ds/2-dead
        A=arc*(rb**2-(r0+dead)**2)/2
        As=arc*(d/2)*.79
        for ratio,eta,g in product([.25,1,4],[0,.05,1],[.04,.113,.133,.173]):
            v=g*F+U*eta
            peak=F+sqrt(F*F+2*K*ratio*v)
            assert abs(peak**2/2/(K*ratio)-peak*F/(K*ratio)-v)<1e-10
            catch.append(dict(tag=tag,gap=gap,dead=dead,arc=arc,A=A,As=As,ratio=ratio,eta=eta,travel=g,energy=v,peak=peak,bear=peak/A,quarter=peak/A*4,shear=peak/As))
    # Radial strip model. P spread along contact circumference at lip. Midpoint follower and near-outer edge stress
    for width,gap,eta,ratio,fraction in product([1,1.25,S],[2,4,6],[.05],[1,4],[1,.25]):
        m=next(r for r in catch if r['tag']==tag and r['gap']==gap and r['eta']==eta and r['ratio']==ratio and r['dead']==.04 and r['travel']==.133)
        left=bore/2+.005+.035
        right=min(d/2+width,6.4-.005-.035)
        for point in ['middle','outer']:
            r=(left+right)/2 if point=='middle' else right
            q=m['peak']/(m['arc']*(ds/2)*fraction)
            L=r-(ds/2+D/2)/2
            beam.append(dict(tag=tag,width=width,gap=gap,ratio=ratio,fraction=fraction,location=point,span=L,overlap=right-left,sigma=6*q*L/.94**2 if right>left else '',q=q))
for k,v in [('seat',fit),('access',path),('lip',catch),('lever',beam)]:save(k,v)
for t in 'NCD':
    a=next(r for r in catch if r['tag']==t and r['gap']==4 and r['eta']==.05 and r['ratio']==1 and r['dead']==.04 and r['travel']==.133)
    print(a)
    print([tuple(round(v[k],3)for k in ('width','span','overlap','sigma'))for v in beam if v['tag']==t and v['location']=='middle'and v['fraction']==1 and v['gap']==4 and v['ratio']==1])
    print([round(v['spare'],6)for v in path if v['tag']==t and v['thick']==1 and v['delta']==.005 and v['move']==.013])

