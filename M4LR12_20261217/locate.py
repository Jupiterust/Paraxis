from j12 import *
from baseL import trans,inv,scenes
def move(t,s='L',k='C'):
 def m(x):return inv(x)@trans(x,s)[k+'_monobloc']
 return m(t)@np.linalg.inv(m(ref))@axis(s,k)
if __name__=='__main__':
 f=loadset('L12M_E0')
 for k,t in scenes.items():
  if 'II_L_064'!=k:continue
  T=move(t);U=np.linalg.inv(T)
  print('xf',np.max(abs(inv(t)@trans(t,'L')['M1_1']-inv(ref)@trans(ref,'L')['M1_1'])) if 'M1_1'in trans(t,'L')else 'fixed')
  for i in ['LC_cap','LC_pull','LC_monobloc','LC_tab']:
   a=g.tx(f[i][0],T@np.linalg.inv(axis('L','C')));b=f['LM1_1'][0]
   print(i,g.dist(a,b),common6(a,b),flush=True)
   c=g.BRepAlgoAPI_Common(a,b).Shape()
   for v in g.walk(c,g.TopAbs_SOLID):
    w=g.tx(v,U);print('bounds local',g.box(w),'centroid',precision(w))

