from retain13 import *
e=Path("E:/Paraxis/M4LR12_20261217")
src={r['id']:v for r,v in zip(readcsv(e/'L12S_E0.csv'),get(e/'L12S_E0.step'),strict=True)}
new={r['id']:v for r,v in zip(readcsv('retain.csv'),get('retain.step'),strict=True)}
src.update(new)
boxes={k:np.array(g.box(v)).reshape(2,3)for k,v in src.items()}
out=[]
for b in angles:
 for k,y in zip(A,stations):
  t=16.15-(.8 if strong(k[-1],b)else 0)
  tsgn=1 if b==110 else -1
  d=1 if k[0]=='L' else -1
  m=xf(np.diag([d*tsgn,d,tsgn]),[72,y,tsgn*t])
  for mode,x1,x2,y1,y2,z1,z2 in [('keyout',-8.65,8.65,-10.04,3.45,.29,1.17),('shoelift',-8.65,8.65,-5.32,3.5,.001,2.4),('form',-8.6,8.6,-5.9,-3.11,.001,3)]:
   sh=g.tx(g.tx(g.block(x1,y1,z1,x2-x1,y2-y1,z2-z1),m),orient(b))
   a=np.array(g.box(sh)).reshape(2,3)
   counted=0
   for name,z in boxes.items():
    if '_'+k+'_'+str(b) in name and name.startswith(('key','shoe','pin')):continue
    if max(max(a[0]-z[1]),max(z[0]-a[1]))>1e-4:continue
    counted+=1
    v=common6(sh,src[name])
    out.append(dict(mode=mode,k=k,b=b,name=name,V=v))
   if not counted:out.append(dict(mode=mode,k=k,b=b,name='none',V=0))
out10('access.csv',out)
print(len(out),[r for r in out if r['V']>1e-6])




