from shell11 import *
a=get('head/Head11.step')[0]
r=[]
for L in [28,28.75,29,30]:
 for j in range(6):
  q=move(j,bolt(13,[53,0,0],-75,-4.5-L))
  r.append(dict(L=L,j=j,clear=g.dist(q,a),v=common6(q,a)))
 print(r[-1],flush=True)
out10('holder.csv',r)
rows=[]
for j in range(6):
 for dt in [0,.04,.06,.10]:
  for label,r0,r1,limit in [('neck',4.5,7.4,-7.7),('shank',4.1,7.8,-10.7)]:
   d=move(j,g.cut(bolt(r1+dt,[53,0,0],-70,limit),bolt(r0-dt,[53,0,0],-71,limit+1)))
   rows.append(dict(j=j,part=label,error=dt,v=common6(d,a),gap=g.dist(d,a)))
 print(j,rows[-2:],flush=True)
out10('tool.csv',rows)
d=[]
for dia in [3.6,3.5,3.4]:
 for L in [28.75,29,30]:
  c=sum(64*(y**3-x**3)/(3*pi*550000*w**4) for x,y,w in [(0,3.2,3),(3.2,6.2,2.8),(6.2,L,dia)])
  d.append(dict(stem=dia,L=L,c=c,force03=.03/c,gap=4.4+1.5-dia/2-4))
out10('bend.csv',d)

