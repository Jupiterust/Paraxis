from gdatum7 import *
C=Path('E:/Paraxis/M4LR3_20261216')
frame={r['id']:v for r,v in zip(readcsv(C/'readI.csv'),get(C/'L03I.step'),strict=True)}
rows=[]
for mode in ['guide','roof']:
 d={r['id']:v for r,v in zip(readcsv(mode+'.csv'),get(mode+'.step'),strict=True)}
 for b in [110,170]:
  rail=frame['rail'+str(b)]; key=('cap' if b==110 else 'under')+'-1_'+str(b)
  for n,sg in ([(74.75,-1),(74.75,1)]if b==110 else [(63,1),(74,1)]):
   for j in [-1,1]:
    # Isolate the zone which can actually encounter the axial shoulder, then measure it to the beam
    clip=box(b,n,-88+(6 if j>0 else -8.1),12.55 if sg>0 else -12.98,7.5,2.1,.43)
    z=g.BRepAlgoAPI_Common(d[key],clip).Shape()
    A=np.array(g.box(g.tx(z,np.linalg.inv(orient(b))))).reshape(2,3)
    gap=g.dist(z,rail)
    topslice=box(b,n+.1,-88+(5.9 if j>0 else -6),12.99 if sg>0 else -13,7.3,.1,.01)
    tongue=box(b,n+.1,-88+(6.01 if j>0 else -6.11),12.305 if sg>0 else -12.315,7.3,.1,.01)
    assert abs(gap-(.16 if b==110 else .28))<1e-5
    assert abs(common6(topslice,rail)-.0073)<1e-6 and common6(tongue,rail)<1e-6
    rows.append(dict(mode=mode,key=key,n=n,sg=sg,j=j,axial=j*(A[0 if j>0 else 1,1]+88)-6,tip=sg*A[0 if sg>0 else 1,2],closest=gap))
out10('asbuilt.csv',rows)
print(rows[0],rows[-1])