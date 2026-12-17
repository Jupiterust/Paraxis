from makeL import *
src=Path("E:/Paraxis/M4L_20261216")
def snapshots():
 d=sims();m={k:np.array(g.mesh(v)).reshape(-1,3) for k,v in d.items()if k[0]!='R'}
 w=[]
 for key,t in scenes.items():
  for side in 'LR':
   for k,T in poses(t,side,d).items():
    if k[0]=='R':continue
    q=pts(m[k],T);w.append(dict(scene=key,part=side+k,**{l:float(x)for l,x in zip('xyzXYZ',np.r_[q.min(0),q.max(0)])}))
 for r,v in zip(readcsv(src/'frameB.csv'),get(src/'L01B_frame.step'),strict=True):
  w.append(dict(scene='frameB',part=r['id'],**{l:float(x)for l,x in zip('xyzXYZ',g.box(v))}))
 out10('bounds.csv',w)
 print(len(w),max(w,key=lambda x:x['Z']))
 print([r for r in w if r['part'].startswith('rail')])
if __name__=='__main__':snapshots()
