from math import pi, sin, cos, sqrt
import numpy as np
n=np.array([0.,0.,1.]);t=np.array([-1.,0.,0.]);l=np.array([0.,-1.,0.])
def unit(v):return v/np.linalg.norm(v)
def feature(S,T,g,i):
    angle=2*pi*(i+g['eta'])/g['N']
    R=g['R'];r=R*g['r_frac'];L=g['length'];d=g['delta'];h=g['hand']
    c=S+(R-r)*(T@(-cos(angle)*n+sin(angle)*t))
    e=T@(cos(d)*l+h*sin(d)*(sin(angle)*n+cos(angle)*t))
    u=unit(n-(n@e)*e);p=c-r*u
    return c,e,p,np.array([p-L/2*e,p+L/2*e])
def local_right(O,g,i):
    # Polar coordinates from the axle ray. The exact nominal center is level R.
    R=g['R'];r=g['r_frac']*R;L=g['length'];d=g['delta'];h=g['hand']
    a=pi*i/4;S=np.r_[O[:2],R]
    e=np.array([-h*sin(d)*cos(a),-cos(d),h*sin(d)*sin(a)])
    C=S+(R-r)*np.array([-sin(a),0.,-cos(a)])
    f=sqrt(1-e[2]**2)
    p=C+(r*e[2]/f)*e-n*r/f
    return C,e,p,np.stack((p-L/2*e,p+L/2*e))
