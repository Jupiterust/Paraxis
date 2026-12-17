from link import *
f=dict(zip(map(low,nums),get(str(lo))[16:]))
v=[];names=[]
for scene in ('Q1_K012','Wheel_450'):
 t=scenes[scene];M=axes(t,'L')
 region={i:g.tx(f[low(i)],M[i])for i in (18,19,82,83,84,85,86,87,88,89,91,104,105,109,110)}
 for i,j in [(18,105),(18,110),(89,110)]:
  a,b=region[i],region[j];op=g.BRepAlgoAPI_Common(a,b);assert op.IsDone()
  comp=list(g.walk(op.Shape(),g.TopAbs_SOLID))
  if comp:
   assert len(comp)==1
   v.append(g.tx(comp[0],xf(np.eye(3),[0,0,0 if scene=='Q1_K012' else 100])))
   names.append(dict(scene=scene,i=i,j=j,common=integral(comp[0])[0]))
 def step(name,ls):
  w=g.STEPControl_Writer();w.Transfer(g.compound(ls),g.STEPControl_AsIs);assert int(w.Write(name+'.step'))==1
  b=get(name+'.step');assert len(b)==len(ls)
  for a,x in zip(ls,b):assert g.BRepCheck_Analyzer(x).IsValid() and abs(integral(x)[0]-integral(a)[0])<.001
 step(scene+'_L',list(region.values()))
dump('sections',names)
step('conflicts',v)

