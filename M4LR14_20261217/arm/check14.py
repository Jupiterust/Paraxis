from contact14 import *
q=np.load(prev/'mesh.npz')
fields=np.load('fields.npz')
report=[]
def width(f,p,n):
    # angular RMS spread around the force resultant on each half
    h=0
    for mask in [p[:,0]<0,p[:,0]>=0]:
        v=f[mask]@n[mask]
        a=np.arccos(np.clip(n[mask]@v/np.linalg.norm(v),-1,1))
        h+=f[mask]@(a*a)
    return np.degrees(np.sqrt(h/sum(f)))
U=fields['ub']
for nt in [24,32,40]:
    src=np.load(old/('C%d.npz'%nt))
    mp=dict(np.load('raw%d.npz'%nt))
    pi,ni,ai=[src[k]for k in ['Pi','Ni','Ai']]
    for i,row in enumerate(read('contact%d.csv'%nt)):
        w,fi,fo,bi,bo,shaft=[mp[k][i]for k in ['w','fi','fo','bi','bo','shaft']]
        ub=U[:,len(report)]
        auxiliary=(q['wrhs']@w[[0,3]]).reshape(-1,3)
        errors=[]
        for f,p,d in [(fi,pi,ni),(fo,P,n)]:
            loads=f[:,None]*d
            force=loads.sum(0)+auxiliary.sum(0)
            moment=np.cross(p,loads).sum(0)+np.cross(P,auxiliary).sum(0)
            errors.append(abs(np.r_[force,moment]-w).max())
        g=np.r_[bi-shaft,ub-bo]+mp['delta'][i]
        f=np.r_[fi,fo]
        out=dict(column=len(report),grid=nt,i=i,innerBal=errors[0],outerBal=errors[1],recon=max(abs(g-mp['gap'][i])),gapmin=min(g),fmin=min(f),comp=max(abs(f*g)),rmsAngleIn=width(fi,pi,ni),rmsAngleOut=width(fo,P,n),depthIn=fi@(7-abs(pi[:,0]))/sum(fi),depthOut=fo@(7-abs(P[:,0]))/sum(fo))
        assert max(errors)<1e-6 and min(g)>-1e-9 and min(f)>-1e-7 and out['comp']<1e-7
        report.append(out)
save('audit',report)
for x in ['innerBal','outerBal','comp','recon','gapmin','fmin']:
    print(x,max(abs(t[x])for t in report) if x not in ('gapmin','fmin') else min(t[x]for t in report))

rows=read('stress.csv')
assert len(rows)==len(report)==990
keys=('in_peak','out_peak','angle','out_rimFrac','out_eff','bore','boreP99','R5')
summary=[]
for r in rows:
 if int(r['idx'])!=3:continue
 if r['grid']=='40':
  print(*[r[k]for k in ('column','grid','ci','co','L','a','b')],*[round(float(r[k]),4)for k in keys])
 filt=[s for s in rows if all(s[k]==r[k] for k in ('grid','ci','co','L','a','b'))]
 x={k:r[k]for k in ('grid','ci','co','L','a','b')}
 x['count']=len(filt)
 for k in keys:
  p=max(filt,key=lambda s:float(s[k]))
  x[k]=p[k]
  x[k+'_col']=p['column']
 summary.append(x)
save('envelope',summary)
for t in summary:
 if t['grid']=='40':
  print('max',*[t[k]for k in ('ci','co','L','a','b','count')],*[f"{float(t[k]):.3f}/{t[k+'_col']}" for k in keys])


