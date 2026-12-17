from hub10 import *
if __name__=="__main__":
 h=80.58
 got=halfs(h)+[band(h,j) for j in [0,1]]
 names=["half1","half2","thrust","thrust2"]
 # release through guide: axial expansion at R10.70, polar clearance, guided shift then closure
 rows=[]
 for j in [1,0]:
  for case,points in [('axial',[(10.70,0.,u) for u in np.linspace(-1.5,0,16)]),('center',[(r,0.,0.)for r in np.linspace(10.70,9.90,16)]),('shift',[(9.90,x,0.)for x in np.linspace(0,.288,13)]),('close',[(9.6+x,.96*x,0.)for x in np.linspace(.30,0,31)]),('bad_center',[(9.6+x,0.,0.)for x in [.20,.15,.10,.05]])]:
   for r,d,u in points:
    part=g.tx(band(h,j,r,d),xf(np.eye(3),[0.,0.,u]))
    for n in ([0,1]if j else [0,1,3]):
     dist=g.dist(part,got[n]);V=common6(part,got[n])if dist<1e-6 else 0
     rows.append(dict(band=j,mode=case,r=r,d=d,u=u,against=names[n],gap=dist,V=V))
   print(j,case,max(x['V']for x in rows if x['mode']==case and x['band']==j),flush=True)
   out10('path10.csv',rows)
 assert max(x['V']for x in rows if x['mode']!='bad_center')<1e-6
 assert max(x['V']for x in rows if x['mode']=='bad_center')>1e-4


