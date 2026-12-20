from predict import *
for n in [17,19]:
 label='V'+str(n)
 inp=flat(np.load(f'{label}_input.npz'));out=inp.copy()
 ids=[];log=[]
 for a,b in [(113,163),(194,218)]:
  ix=np.arange(a,b+1)
  z=read(label,ix)
  given=inp[ix]
  raw=ret(z['center'],z['R'],n)
  # Preserve both end returns, increment interior loads from measured nonlinear residual.
  s=Path('predict.py').read_text('utf-8-sig')
  s=s[s.index('def calc('):s.index('def pack(')]
  s=s.replace('sched[:len(X)]',f'sched[{a}:{b+1}]').replace(' u=ret(X,R,n);',' u=ret(X,R,n)-given;u[[0,-1]]=0;').replace('  return ret(X+','  res=ret(X+').replace('U,n)\n u=','U,n)-given;res[[0,-1]]=0;return res\n u=')
  exec(s)
  u,dy,de=calc(n,z)
  out[ix]+=dy
  for k,j in enumerate(ix[1:-1],1):
   log.append(dict(tick=j,df=peak(u[k,:135].reshape(45,3).sum(0)),dh=peak(u[k,270:]),update=peak(dy[k]),err=peak(de[k])))
   ids.append(j)
 np.savez_compressed(f'R{n}_input.npz',**pack(out),ids=ids)
 save(f'update{n}.csv',log)

