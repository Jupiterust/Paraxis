from plate12 import *
full=readcsv('plate12.csv')
for label,y in [('L11',read11('Lock11')),('L12',get('lock/Lock12.step'))]:
 full+=section(y[15],label)
out10('net.csv',full)
out=[]
for r in full:
 name=r['name']
 if name not in ['orig','H','R']:continue
 pts=[(x,y)for x in (46,57.4)for y in (-42.1,-40.1)]
 if name=='R':pts+=[(x,y)for y,b in [(-42.1,4),(-44,3.6)]for x in (53-b,53+b)]
 A,X,Y,Ix,Iy,J=[float(r[h]) for h in ('A','r','y','Ir','Iy','J')]
 m=np.array([[Iy,J],[J,Ix]])
 p=np.array(pts)-[X,Y]
 for case,N,dr,dy in [('mean',1,0,0),('rim',1,51.7-X,-41.1-Y),('back',1,51.7-X,-40.1-Y),('My',0,1,0),('Mr',0,0,1)]:
  s=N/A+p@np.linalg.solve(m,[dr,dy])
  out.append(dict(name=name,j=r['j'],load=case,lo=min(s),hi=max(s),peak=max(abs(s)),equiv=1/max(abs(s))))
  if int(r['j'])==0:print(name,case,1/max(abs(s)))
out10('modes.csv',out)
print(full[-1])
