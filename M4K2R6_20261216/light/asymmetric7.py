from base7 import *
P=[53,0,0]
def mask(h):
 a=bolt(36+h,[0,0,0],-4.5-h,1)
 for j in range(6):
  rib=g.block(32,-4.5-h,-11-h,29,6,22+2*h)
  zs=-1 if j%2==0 else -17.5
  rib=g.union(rib,g.block(33,-7.5-h,zs-h,13,8,18.5+2*h))
  a=g.union(a,g.tx(rib,turn(j)))
 return a
def mk():
 s=readmotor()[2]
 a=share(s,mask(0));print('spider',vol(a),valid(a),flush=True)
 b=share(s,g.block(-66,-31.98,-66,132,33,132));b=cut(b,mask(.12))
 for j in range(6):
  a=cut(a,g.tx(bolt(3.5,P,-2.1,1),turn(j)))
  b=cut(b,g.tx(bolt(4.10,P,-33,1),turn(j)))
 print('done',vol(a),valid(a),vol(b),valid(b),flush=True)
 t=cut(bolt(4,P,-32.1,-4.5),bolt(2.9,P,-33,-4))
 print('tube',vol(t),V(share(t,s)),valid(t),flush=True)
 return [a,b,*get(k6/'path/P6F.step')[2:],*[g.tx(t,turn(j))for j in range(6)]]
if __name__=='__main__':
 parts=mk()
 arr=export('P7A.step',parts)
 tab('P7A.csv',[dict(i=i,name=('spider' if i==0 else 'PA' if i==1 else 'tube' if i>=14 else 'nut' if i%2==0 else 'screw'),volume=vol(q),rho_trial=(d:=1.4 if i==1 else 7.85 if 2<=i<14 else 2.7),grams=vol(q)*d/1000)for i,q in enumerate(arr)])


