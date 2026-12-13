"""G2 transmission on an already enclosed solution. Angles in rad unless marked."""
import math
import numpy as np
from flint import arb as A, ctx


def require(test, msg):
    if not test:
        raise ValueError("drive: "+msg)


def lower(x):
    return math.nextafter(float(x.lower()),-math.inf)


def upper(x):
    return math.nextafter(float(x.upper()),math.inf)


def pair(x):
    require(x.is_finite(), 'nonfinite')
    return [lower(x),upper(x)]


def ball(x, eps):
    return np.array([A(float(t),eps) for t in x],object)


def cross(a,b):
    return np.array([a[j]*b[k]-a[k]*b[j] for j,k in ((1,2),(2,0),(0,1))],object)


def prove(z,W,T,B,i,k,lo,hi,D):
    require(ctx.prec==192 and 0<=lo<=hi<=1 and i in (0,1) and k in range(9),'input')
    pi=A.pi()
    des=z['des']
    C,Q,P=D['xyz'][:3]
    sep=Q-C
    signed=cross(sep,P-C)@D['n']*int(des['side'][2])
    require(signed>A('1e-10') and signed**2>(sep@sep)*A('1e-9'),'P branch')
    ce,dp=[A(float(x),2e-14) for x in des['lengths'][2:]]
    eta=A(float(des['row'][4]),2e-14)
    sine=signed/(ce*eta*dp)
    require(sine>A('.012') and sine/3>A('1e-8'),'passive')
    cert=dict(leg_deg=[],sphere=[],passive_sine=pair(sine),P_signed_m2=pair(signed),
              crank_deg=[],cranks=[],side_whole_rod_m=[])
    for j,(alpha,beta,zero) in enumerate(((60,50,-70),(65,45,65))):
        ph,th=D['u'][2*j:2*j+2]
        aa=pi*alpha/180
        bb=pi*beta/180
        require(abs(th-pi/2)<=pi/18 and abs(ph)<pi,'sphere chart')
        den=bb.sin()*th.sin()
        require(den>A('1e-10'),'sphere denominator')
        gains=[]
        roots=[]
        for sg in (-1,1):
            c=(-aa.cos()-sg*bb.cos()*th.cos())/den
            c0=-aa.cos()/bb.sin()
            margin=1-c*c
            require(margin>A('1e-10') and abs(c0)<1,'sphere branch')
            gain=(sg*bb.cos()+aa.cos()*th.cos())/(den*th.sin()*margin.sqrt())
            gains.append(gain)
            angle=(ph-pi*zero/180-c.acos()+c0.acos())*180/pi
            require(abs(angle)<51,'leg window')
            cert['leg_deg'].append(pair(angle))
            roots.append(pair(c))
        gap=abs(gains[1]-gains[0])
        smin=gap/(2+sum(t*t for t in gains)).sqrt()
        require(gap>A('1e-9') and smin>A('.001'),'upper gain')
        cert['sphere'].append(dict(theta_deg=pair(th*180/pi),phi_deg=pair(ph*180/pi),
            cosines=roots,gains=[pair(t) for t in gains],gain_gap=lower(gap),smin=lower(smin)))
    maxdeg=max(max(abs(l),abs(h)) for l,h in cert['leg_deg'])
    cert['margin49_deg']=lower(A(49)-A(maxdeg))
    cert['margin51_deg']=lower(A(51)-A(maxdeg))
    side='LR'[i]
    g=z['seeds'][side]
    sig=1-2*i
    require(g['branch']==[1,1] and g['axis_sign']==[sig,-sig] and
            g['rho_m']==.024 and g['side']==side and g['seed']=='N16','seed')
    r,p=D['u'][4:]
    require(abs(r)<pi/6 and abs(p)<pi/2,'ankle chart')
    cert['roll_pitch_deg']=[pair(q*180/pi) for q in (r,p)]
    X,Y,Z=np.eye(3,dtype=object)
    Ry=np.array([[p.cos(),0,-p.sin()],[0,1,0],[p.sin(),0,p.cos()]],object)
    Rx=np.array([[1,0,0],[0,r.cos(),r.sin()],[0,-r.sin(),r.cos()]],object)
    height=Z*A('.014')
    eyes,pins,rows,trans=[],[],[],[]
    for j in range(2):
        sign=int(g['axis_sign'][j])
        require(g['a'][j]==[0,1,0] and g['physical_outward'][j]==[0,sign,0]
                and g['e'][j][1]==0,'axis')
        pt=Ry@(Rx@(ball(g['sole_points'][j],1e-16)-height)+height)
        o=ball(g['o'][j],2e-14)
        e=ball(g['e'][j],2e-14)
        axis=ball(g['a'][j],2e-14)
        v=cross(axis,e)
        L=A(float(g['L'][j]),2e-14)
        rho=A('.024')
        delta=pt-o
        U,V=delta@e,delta@v
        K=(delta@delta+rho*rho-L*L)/2
        mass=U*U+V*V
        disc=mass-K*K
        require(mass>A('1e-27') and disc>0 and U>0 and V>0 and L>0,'N16 roots')
        ratio=K/mass.sqrt()
        require(abs(ratio)<1,'N16 acos')
        alpha=ratio.acos()
        arg=A.atan2(V,U)
        t,other=arg-alpha,arg+alpha
        anchor=B['transmission'][i]['cranks'][j]
        require(anchor['turn']==anchor['other_turn']==0 and abs(t)<pi and abs(other)<pi,'turn')
        sepangle=2*min(alpha.lower(),(pi-alpha).lower())
        require(sepangle>0,'N16 separation')
        crank=e*t.cos()+v*t.sin()
        pin=o+crank
        vec=pt-pin
        # U cos t + V sin t = K identically on the negative acos lift.
        # | |vec| - L | <= | |crank|^2 - rho^2 | / L, no decorrelation of delta.
        err=(abs(e@e-rho**2)+abs(v@v-rho**2)+2*abs(e@v))/L
        require(err<A('1e-6') and (U*t.cos()+V*t.sin()-K).contains(0)
                and (vec@vec-L*L).contains(0),'N16 length')
        unit=vec/L
        row=[unit@cross(-Y,pt),unit@cross(-(Ry@X)*sig,pt-Ry@height)]
        bj=unit@cross(axis,crank)
        require(bj>A('1e-11'),'N16 B sign')
        rows.append(row)
        # Relative coordinates (r,p) -> (p,sig*r), then one physical motor sign.
        trans.append([sign*sig*row[1]/bj,sign*row[0]/bj])
        eyes.append(pt)
        pins.append(pin)
        ax=ball(g['aw'],1e-11)
        base=ball(g['neutral_joints']['W'],1e-10)
        station=min(((q-base)@ax*sign).lower() for q in (pt,pin))-A('.01825')
        require(station>0,'rod side')
        cert['side_whole_rod_m'].append(lower(station))
        cert['crank_deg'].append(pair(t*sign*180/pi))
        cert['cranks'].append(dict(axis_sign=sign,turn=0,other_turn=0,angle=pair(t),
            other=pair(other),separation_min=lower(sepangle),disc=pair(disc),B=pair(bj),
            UVK=[pair(q) for q in (U,V,K)],rod_error_m=upper(err)))
    det=rows[0][0]*rows[1][1]-rows[1][0]*rows[0][1]
    amin=abs(det)/sum(x*x for row in rows for x in row).sqrt()
    require(amin>A('1e-11'),'N16 A')
    cert.update(A_smin=lower(amin),A_det=pair(det),A=[[pair(q) for q in row] for row in rows],
                transmission=[[pair(q) for q in row] for row in trans])
    return dict(cert=cert,eyes=np.array(eyes,object),pins=np.array(pins,object))
