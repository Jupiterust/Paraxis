"""Rigid cylinder fit, edge screens, axial pin reach. Units mm N MPa."""
from pin12 import F,spec,write,pi,hypot,asin,sqrt,radians,degrees,brentq,cos,tan
def fit():
    rows=[]
    # T is symmetric diametric deviation for each of the three sizes. z is each bore axial location deviation.
    for tag,T,z,y in [('nom',0,0,0),('loose',.010,.010,0),('match',.005,.005,0),('offset',.005,.005,.010),('offset5',.005,.005,.005)]:
        A=.015-T;B=.020-T
        d=(1.60+T)/2
        def budget(theta):
            # Fixed pin yaw partition. At x=0 pin crosses shaft center, cap transverse center offset bounded by y.
            a=theta*(A/5.5)/(A/5.5+(B-y)/7.60)
            h=0
            for g,r,e,angle in [(A,5.50,0,a),(B,7.60,y,theta-a)]:
                radial=g-d*(1/cos(angle)-1)
                side=e/cos(angle)+r*tan(angle)
                if radial<side:return -1
                h+=sqrt(radial**2-side**2)
            return h
        for pitch in (0,.50,.75,1.0):
            def reserve(theta):return budget(theta)-2*z-pitch*theta/(2*pi)
            limit=brentq(reserve,0,radians(1))if reserve(0)>=0 else None
            rows.append(dict(tag=tag,T=T,z=z,y=y,pitch=pitch,minGap=A+B,maxGap=.035+2*T,
                             pureRetreatUpper=.035+2*T+2*z,axialMargin=reserve(0),marginAt005deg=reserve(radians(.05)),
                             marginAt010deg=reserve(radians(.10)),trialAngleDeg=degrees(limit)if limit else '',
                             trialScrewTravel=pitch*limit/(2*pi) if limit else ''))
    write('fit12',rows)
def strip(R,a):
    return 2*(a*sqrt(R*R-a*a)+R*R*asin(a/R))
def edge():
    rows=[]
    for key,(d,e)in spec.items():
        for body,R,r,s,L in [('shaft',5.5,4,.03,e+.35),('cap',7.6,5.51,.04,e)]:
            for t in (0,.005,.01):
                a=(d+s+t)/2
                land=L-t-a
                far=6-e-1.2-t-a if body=='cap'else None
                net=pi*(R*R-r*r)-strip(R,a)+strip(r,a)
                for frac in (1.,.25):
                    w=frac*(R-r)
                    rows.append(dict(key=key,body=body,t=t,widthFraction=frac,land=land,flangeLand=far,
                                     netArea=net,netRatio=net/(pi*(R*R-r*r)),axialStress=F/net,
                                     bearing=F/((d-t)*w),tipShear=F/(2*w*land),
                                     flangeShear=F/(2*w*far)if far else ''))
    write('edges',rows)
if __name__=='__main__':fit();edge()
