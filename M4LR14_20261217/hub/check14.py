"""Independent postprocessing of saved rows. Exact azimuth integration of a pressure wedge."""
import csv
from math import pi,acos,hypot,sin
import numpy as np

def read(path):
    with open(path+'.csv',encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))
q,w=np.polynomial.legendre.leggauss(96)
def integrate(z,t,k):
    # Split the radial integral at the first partially loaded ring.
    points=sorted(set([6.01,7.,min(7.,max(6.01,abs(z)/t)) if t else 7.]))
    P=C=0.
    for lo,hi in zip(points,points[1:]):
        r=(hi+lo+(hi-lo)*q)/2
        half=np.arccos(np.clip(-z/(t*r),-1.,1.)) if t else np.full_like(r,pi if z>0 else 0.)
        s=np.sin(half)
        P+=k*(hi-lo)*np.dot(w*r,z*half+t*r*s)
        C+=k*(hi-lo)/2*np.dot(w*r*r,2*z*s+t*r*(half+s*np.cos(half)))
    return P,C

def verify(name):
    rows=read(name)
    data=[]
    for row in rows:
        x={k:float(v) for k,v in row.items() if k not in ('tag','key')}
        At=pi*(10.30**2-7**2)/4
        It=pi*(10.30**4-7**4)/64
        Ab=pi*(12**2-8**2)/4
        As=pi*(14**2-12.02**2)/4
        ca=((x['L']-.16)/Ab+x['L']/As+1.66/At)/210000
        assert abs(x['ca']-ca)<1.e-15
        rot=0. if 'rigid' in name else 1.5/(210000*It)
        assert abs(x['rot']-rot)<1.e-15
        d=x['P0']*(ca+2/(x['k']*As))-x['play']
        P=(d-x['cap_z']-x['root_z'])/ca
        assert abs(x['delta']-d)<1.e-14 and abs(P-x['cap_P'])<1.e-7
        assert abs(x['neck_abs']-P/At-5.15*x['cap_C']/It)<1.e-7
        assert max(abs(x['radM'+i]+x['root_C'+i]+x['cap_C'+i]-x['M'+i]) for i in 'yz')<2.e-6
        record=dict(file=name,**{i:row[i] for i in ('tag','key','P0','n','play')})
        for h in ('root_', 'cap_'):
            t=hypot(x[h+'ty'],x[h+'tz'])
            assert abs(1000*t-x[h+'tilt_mrad'])<1.e-10
            z=x[h+'z']
            assert abs(max(7*t-z,0)-x[h+'open'])<1.e-12
            p,c=integrate(z,t,x['k'])
            record[h+'dP']=p-x[h+'P']
            record[h+'dC']=c-x[h+'C']
        data.append(record)
    return data

if __name__=='__main__':
    data=[]
    for name,count in [('j14',144),('j14_extra',48),('j14_rigid',144),('j14_rigid_extra',48),('j14_set',288),('j14_mesh',8)]:
        batch=verify(name)
        assert len(batch)==count
        data+=batch
    with open('j14_check.csv','w',encoding='utf-8',newline='') as f:
        out=csv.DictWriter(f,fieldnames=list(data[0]))
        out.writeheader()
        out.writerows(data)
    for k in ('root_dP','root_dC','cap_dP','cap_dC'):
        print(k,max(data,key=lambda r:abs(r[k])))
