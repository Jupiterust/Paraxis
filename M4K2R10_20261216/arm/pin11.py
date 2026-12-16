from base11 import *
import beam10 as m
from math import pi
from itertools import product
def calc(r,slopes):
 w=5.156
 z=np.array([-5.16,.004])
 pos=z+w*(.5+np.array(slopes)/6)
 W=np.linalg.solve(np.array([[1.,1.],pos]),np.array([[-1.,-1.],[r,-r]]))
 def beam(x):
  M=np.outer(x+r,[1.,0.]);S=np.tile([1.,0.],(len(x),1))
  for l,a,R in zip(z,slopes,W):
   u=np.clip((x-l)/w,0.,1.)
   s=(1-a)*u+a*u**2
   v=(x-l)*s-w*((1-a)*u**2/2+2*a*u**3/3)
   M+=np.outer(v,R);S+=np.outer(s,R)
  return M,S
 g,h=np.polynomial.legendre.leggauss(4)
 c=np.zeros((2,2));nodes=np.array([-r,-5.16,-.004,.004,5.16,r])
 for a,b in zip(nodes,nodes[1:]):
  M,S=beam(a+(b-a)*(g+1)/2.)
  c+=(M.T@(h[:,None]*M)/(2e5*pi*81/64)+S.T@(h[:,None]*S)/(.9*2e5/2.6*pi*2.25))*(b-a)/2.
 M,S=beam(np.array([r]))
 assert np.max(abs(M))<1e-10 and np.max(abs(S+[0,1]))<1e-10
 return c,W,beam(np.r_[np.linspace(-5.16,-.004,65),np.linspace(.004,5.16,65)])[0]
if __name__=='__main__':
 old=data('interfaces/pin10');out=[];ctrl=[]
 for name,r,l,h,dy,kw in [('ref',6.25,.25,.025,0,2e4),('hard',6.25,.25,.025,0,1e5),('offset',7,.24,.0225,.03,2e4)]:
  for side,slopes in [('flat',(0,0)),('inside',(1,-1)),('outside',(-1,1)),('left',(-1,-1)),('right',(1,1))]:
   C,W,B=calc(r,slopes);m.integral=lambda *a:C;m.ax=m.skew=0;m.width=5.156
   for dual,sign in product([1,0],[1,-1]):
    q=m.run(sign,kw,r,l,h,kw,kw*5,2e4,dy,2.582,bool(dual),True)
    assert q['err'].max()<1e-6
    F=np.array([q['X1'],q['X2']]);G=np.array([q['Y1'],q['Y2']])
    R=np.hypot(W@F,W@G);v=np.hypot(F,G).max(0)
    pressure=(R*(1+np.abs(slopes))[:,None]).max(0)/(3*m.width)
    torque=abs(q['pinT'])
    sigma=np.hypot(B@F,B@G).max(0)*32/(27*pi)
    bound=pressure*3*(m.width/64)**2/8*32/(27*pi)
    for group in ['foot','challenge']:
     idx=np.array([(a['group']==group and (not dual or float(a['side'])==1))for a in m.a])
     row=dict(name=name,slope=side,dual=dual,sign=sign,group=group,n=idx.sum(),nT=(idx&(torque>1e-5)).sum())
     for kind,val in dict(bend=sigma,upper=sigma+bound,press=pressure,wall=v,torque=torque,res=q['err']).items():
      j=np.argmax(np.where(idx,val,-1));row[kind]=val[j]
      if kind in ('upper','press','torque'):
       ctrl.append(dict(**{k:row[k]for k in ('name','slope','dual','sign','group')},metric=kind,i=j,axial=m.N[j],torsion=m.T[j],side=m.s[j],peak=val[j],r=r,**{k:q[k][j]for k in ['dog','dog2','sh1','sh2','X1','X2','Y1','Y2','w1','w2','t1','t2']}))
     if side=='flat':
      a=next(a for a in old if a['name']==name and a['group']==group and int(a['dual'])==dual and int(a['sign'])==sign and float(a['width'])==m.width)
      assert all(abs(row[k]-float(a[k]))<1e-5 for k in ['press','wall','torque'])
      assert float(a['bend'])-1e-5<=row['bend']<=float(a['upper'])+1e-5
     out.append(row)
   save('pin11',out);save('pinCheck',ctrl)

