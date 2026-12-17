from scan import *
T=poses()['E0']
f=data()
a={k:g.tx(f[native(k)],p) for k,p in T.items()}
w=g.STEPControl_Writer()
assert int(w.Transfer(g.compound(list(a.values())),g.STEPControl_AsIs))==1
assert int(w.Write('M01_E0.step'))==1
print('exported',flush=True)
del w,a,f
q=get('M01_E0.step');out=[]
rows={r['id']:r for r in readcsv('integrals.csv')}
for i,((k,p),v) in enumerate(zip(T.items(),q,strict=True)):
 d=integral(v)
 r=rows[native(k)]
 c=(p@np.array([float(r[j])for j in 'xyz']+[1]))[:3]
 out.append(dict(index=i,id=k,valid=int(g.BRepCheck_Analyzer(v).IsValid()),V=d[0],deltaV=d[0]-float(r['V']),centroid_error=np.linalg.norm(d[1:4]-c)))
dump('readback',out);print(len(out),sum(1-r['valid']for r in out),max(abs(r['deltaV'])for r in out),max(r['centroid_error']for r in out))

