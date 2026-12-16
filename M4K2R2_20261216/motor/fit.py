from scan import *
pairs=[]
for i,t in enumerate(parts):
 for j,v in enumerate(parts[:i]):
  if i==3 and j in (0,2):continue
  overlap=BRepAlgoAPI_Common(t,v);assert overlap.IsDone()
  a=[(mass(w),box(w)) for w in walk(overlap.Shape(),TopAbs_SOLID)]
  pairs.append(dict(i=i,j=j,gap=dist(t,v),overlap=sum(y for y,z in a),details=str(a)))
  print('pair',pairs[-1],flush=True)
save('fit.csv',pairs)

