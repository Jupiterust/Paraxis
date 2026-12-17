from make4 import *
def group(k):
 if k.endswith('_clip'):return 21
 if k.endswith('_washer'):return 20
 for j,s in enumerate(['sleeve','tab','pull','cap','peen']):
  if k.endswith('_'+s):return 19+j
 if k.endswith('_guard'):return 17
 if k.startswith(('bolt','bay_bolt')):return 15
 if k=='bay_BAT':return 9
 if k.startswith('bay_'):return 10
 for i,key in enumerate(['pin','key','shoe','sleeve']):
  if k.startswith(key):return i+11
 if k.startswith('seat'):return 1
 if k.startswith('rail'):return 0
 if k[1]=='W':return 2
 if k[1]in 'ABH':return 3
 if k.endswith('_b3'):return 16
 if '_half' in k:return 17
 if k.endswith(('_b2','_b3')):return 18
 if k[1]in 'CD':return 4
 if k[1]=='M'and k[-1]=='3':return 5
 if k[1]=='X'and k.endswith('_1'):return 6
 if k[1]=='X'and k.endswith('_0') or k[1]=='M':return 7
 return 8
if __name__=='__main__':
 import base64
 from OCP.BRepMesh import BRepMesh_IncrementalMesh
 data=[]
 for tag in ('R','P3','N','P'):
  if tag=='R':sh=get('L18C_E0.step');rows=readcsv('L18C_E0.csv')
  elif tag in ('N','P'):
   f='J18C_fitted' if tag=='N' else 'E:/Paraxis/M4LR12_20261217/J12S_fitted'
   z=[(x,v)for x,v in zip(readcsv(f+'.csv'),get(f+'.step')) if x['id'].startswith('LD_') and not x['id'].endswith(('_pull','_tab'))]
   z+=[(x,v)for x,v in zip(readcsv('E:/Paraxis/M4LR12_20261217/J12T.csv'),get('E:/Paraxis/M4LR12_20261217/J12T.step'))if x['id'].startswith('LD_')]
   if tag=='N':z=[(x,v)for x,v in zip(readcsv('J18C_fitted.csv'),get('J18C_fitted.step'))if x['id'].startswith('LD_')and x['id'].endswith(('_clip','_washer','_cap'))]
   if False:z+=[(x,v)for x,v in zip(readcsv('J12G.csv'),get('J12G.step'))if x['id'].startswith('LD_')]
   rows,sh=zip(*z)
  else:
   sample=get('E:/Paraxis/M4LR4_20261216/motor/'+tag+'.step')[0]
   sh=[g.tx(sample,A[k])for k in A];rows=[{'id':k[0]+'M'+k[1]+'_1'} for k in A]
  for r,v in zip(rows,sh,strict=True):
   k=r['id'];i=group(k)
   BRepMesh_IncrementalMesh(v,.14,False,.4,False)
   coords=[];tris=[]
   for face in g.walk(v,g.TopAbs_FACE):
    l=g.TopLoc_Location();q=g.BRep_Tool.Triangulation_s(g.TopoDS.Face(face),l)
    if q is None:continue
    t=l.Transformation();n=len(coords)-1
    for j in range(1,q.NbNodes()+1):coords.append(q.Node(j).Transformed(t).Coord())
    for j in range(1,q.NbTriangles()+1):tris.append([n+x for x in q.Triangle(j).Get()])
   b64=lambda v:base64.b64encode(v.tobytes()).decode()
   c=np.rint(np.array(coords)*100);assert abs(c).max()<32767
   data.append([k,i,tag,b64(c.astype('<i2')),b64(np.array(tris,dtype='<u4'))])
 print(len(data),sum(len(r[3])+len(r[4])for r in data),flush=True)
 Path('meshC.tmp').write_text(json.dumps(data,separators=(',',':')))






