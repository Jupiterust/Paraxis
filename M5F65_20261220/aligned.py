from setup65 import *
q=base/'align';q.mkdir(exist_ok=True)
raw={r['uid']:(root/r['ref']).resolve()for r in rows(root/'M5F35_20261219/guarded/raw28.csv')}
def load(a):return dict(np.load(a))
if __name__=='__main__':
 plan=rows(p/'plan.csv');g=np.load(p/'grid.npy')
 out=[];xx=[];gg=[];v=load(p/'stat_in.npz')
 for j,r in enumerate(plan[:221]):
  t=int(r['tick'])
  if min(abs(t-u)for u in [1733,4657])>3 and float(r['h']) not in (0.,1.):continue
  for offset in (0,-3.5):
   if offset:
    if min(abs(t-u)for u in [1733,4657])>3:continue
    if (p/f'stat/{j}.npz').exists():z=load(p/f'stat/{j}.npz')
    else:z={k:v[k][j]for k in ('x','b')}
   else:
    u,w=[load(raw[r[x]])for x in ('lo','hi')];h=float(r['h'])
    z={k:u[k]+h*(w[k]-u[k])for k in ('x','b')}
   z0=dict(r,j=j,shift=offset)
   for k in ('q1','q7'):z0[k]=float(r[k])+3.5+offset
   out.append(z0);xx.append([z[k]for k in ('x','b')]);gg.append(g[j])
 save(q/'plan.csv',out);np.save(q/'grid.npy',gg)
 np.savez(q/'A_in.npz',input=np.zeros((len(out),273)),x=np.stack([z[0]for z in xx]),b=np.stack([z[1]for z in xx]))
 (q/'run.py').write_bytes((p/'run.py').read_bytes())
 (base/'aligned.ps1').write_text((base/'solve.ps1').read_text('utf-8-sig').replace('/joint','/align'))
 print(len(out))
