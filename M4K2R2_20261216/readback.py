from integrate import *
r=g.read('K03.step');b=list(g.walk(r,g.TopAbs_SOLID));orig=readcsv('K03_parts.csv');assert len(b)==len(orig)
a={};rows=[]
for z,v in zip(orig,b):
 k=z['key'];a[k]=v
 rows.append(dict(k=k,valid=g.BRepCheck_Analyzer(v).IsValid(),delta=g.mass(v)-float(z['volume']),rel=g.mass(v)/float(z['volume'])-1))
print(len(a),g.BRepCheck_Analyzer(r).IsValid(),sorted(rows,key=lambda t:-abs(t['delta']))[:5],flush=True)
save('readback.csv',rows);pairs(a)
