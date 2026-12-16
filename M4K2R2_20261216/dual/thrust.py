from pathlib import Path
import csv,math
p=Path(__file__).resolve().parent
def read(k):return list(csv.DictReader((p/k).open(encoding='utf-8-sig')))
src=read('wrench.csv');out=[]
for meta in read('mass.csv'):
 j=meta['j'];tag=meta['tag'];w,S,D,d=map(float,[meta[k] for k in ('w','S','outer','D')])
 # two thin wear washers plus central thrust spacer and washers
 r=d/2+.1;R=D/2-.5
 area=math.pi*(R**2-r**2);active=math.pi*(R**2-(r+1.1)**2)
 nc=S-2*w-.4
 L=nc-.5-.15
 meanR=2/3*(R**3-(r+1.1)**3)/(R**2-(r+1.1)**2)
 for foot in [True,False]:
  ss=[z for z in src if (int(z['i'])<96)==foot and z['arm']==j]
  for sign in [1,-1]:
   T=max([sign*float(z['thrust']) for z in ss]+[0])
   out.append(dict(tag=tag,j=j,foot=foot,sign=sign,T=T,r=r,R=R,active=active,spacer=L,g_add=area*(.00785+L*.0027),p_mean=T/active,p_quarter=4*T/active,friction100=T*meanR*.1/1e3,free=.15))
with (p/'thrust.csv').open('w',encoding='utf-8-sig',newline='') as f:
 a=csv.DictWriter(f,out[0]);a.writeheader();a.writerows(out)
for j in 'CD':
 print(j,max((z['T'],z['p_mean'],z['friction100'],z['g_add']) for z in out if z['j']==j and z['tag']=='D10'))
