"""Independent section integration of elastic energy and equilibrium from saved loads."""
import csv
from math import pi,sqrt
from itertools import groupby
def read(name):
    with open(name+'.csv',encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def key(a):return tuple(float(a[k])for k in ('d','K','tilt'))
tab={key(v):v for v in read('beam') if v['n']=='32'}
rows=[]
for k,g in groupby(read('zones'),key):
    d,K,theta=k
    t=tab[k];P=float(t['P'])
    N=M=U=Q=T=peak=0.;last=-7.6
    for v in g:
        x,f,w=map(float,(v['x'],v['f'],v['width']))
        h=x-last
        M1=M+h*N
        U+=.5*h*((M*M+M*M1+M1*M1)/3/(210000*pi*d**4/64)+N*N/(.9*210000/2.6*pi*d*d/4))+.5*f*f/(K*w)
        M=M1;N+=f;last=x;peak=max(peak,abs(M))
        if v['zone']=='cap':Q+=f;T+=x*f
    rows.append(dict(d=d,K=K,theta=theta,balance=max(abs(N),abs(M),abs(Q-P),abs(T-float(t['capMoment']))),Uerr=abs(U-float(t['U'])),Merr=abs(peak-float(t['Mmax']))))
assert len(rows)==36
for col in ('balance','Uerr','Merr'):
    err=max(r[col]for r in rows)
    print(col,err)
    assert err<1e-8
for t in read('impact'):
    v=next(r for r in tab.values() if r['K']==t['K'] and r['d']=='1.6' and r['tilt']=='0.0')
    factor=1+sqrt(1+2*float(t['gap'])/(float(v['withdraw'])-.035))
    assert abs(factor-float(t['factor']))<1e-8
with open('check.csv','w',newline='')as f:
    a=csv.DictWriter(f,fieldnames=rows[0]);a.writeheader();a.writerows(rows)
