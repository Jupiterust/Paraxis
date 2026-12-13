"""J: finite interval restriction of the existing G2 endpoint fibres.
No pose solver: every step applies mean-value inclusion to an already proved root.
"""
from pathlib import Path
import hashlib,time,os,sys,json
home=Path(__file__).resolve().parent
root=home.parent
g=root/'F0F1_G2_01'
s=root/'F0F1_S_01'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest().upper()
def j(p):return json.loads(p.read_bytes())
def enc(x):return json.dumps(x,allow_nan=False,separators=(',',':')).encode()
def check(x,name):
 if not x:raise ValueError(name)
def main():
 start=time.perf_counter_ns()
 check(__debug__ and sys.dont_write_bytecode and sys.flags.isolated,'-I -B')
 check(sha(g/'lock.json')=='FD07694762207D743862F29A30A7A727E4C04ABE3C4793BE44479CDC15A648C6','G2 lock')
 check(sha(s/'scope.json')=='72A3925A5A115296DC09E3A5BF13C88EC8BB65EEC33D33A5ABF5989ADA768742','S lock')
 files={**j(g/'lock.json')['files'],**j(s/'scope.json')['files']}
 for rel,digest in files.items():check(sha(root/rel)==digest,rel)
 spec=j(g/'scope.json')
 for rel,digest in spec['inputs'].items():check(sha(root/rel)==digest,rel)
 source=g/'result'
 cover=j(source/'cover.json')
 check(cover['covered'] and len(cover['leaves'])==17 and not cover['holes'],'cover')
 out=home/'endpoint_data'
 out.mkdir()
 def log(event,**props):
  with (out/'events.jsonl').open('ab') as f:
   f.write(enc(dict(event=event,elapsed_ns=time.perf_counter_ns()-start,**props))+b'\n')
   f.flush();os.fsync(f.fileno())
 log('start',entry=sha(Path(__file__)),scope=sha(s/'scope.json'),lock=sha(g/'lock.json'))
 sys.path[:0]=[str(g),str(s),str(root/'F0F1_resume05/lib')]
 import numpy as np
 import core,drive,mass
 from flint import arb as A,ctx
 check(ctx.prec==192,'precision')
 z=mass.context
 results={}
 try:
  for k,index in ((0,0),(8,16)):
   t=k//8
   a,b,fn,h=cover['leaves'][index]
   old=j(source/fn)
   check(sha(source/fn)==h and old['lo']==a and old['hi']==b and (a,b)[t]==t,'endpoint')
   B=j(root/('F0F1_resume05/run/K%02d/bounds.json'%k))
   check(B['passed'],'anchor')
   kin=[];dr=[]
   for i in range(2):
    log('fibre',endpoint=t,side=i)
    c=old['kinematics'][i]
    check(c['side']==i and c['plane_sign']==1 and c['k']==old['k'],'source')
    anchor,=[v for v in old['anchors'] if v['side']==i and v['s']==t]
    check(anchor['inj']<1,'anchor injectivity')
    Y=core.arr(c['preconditioner'])
    S=A(t)
    m=core.arr(c['anchor_u'])+core.arr(c['anchor_du'])*(S-A(c['k'])/8)
    box=np.array([v+mass.span(d) for v,d in zip(m,c['delta_K'],strict=True)],object)
    X=box.copy()
    f=core.frame(z,i)
    trail=[]
    # Each known root x* in X satisfies x* = u-Y H(u) + (I-Y J(X))(x*-u).
    # The same old preconditioner Y is used throughout, with no new solve.
    for n in range(5):
     u=np.array([x.mid() for x in X],object)
     H=core.evalH(f,u,S,1,False)
     _,J,_,_,tr=core.evalH(f,X,S,1,True)
     M=core.I6-Y@J[:,:6]
     q=core.up(core.inf(M))
     check(q<1 and tr>0,'same chart')
     T=u-Y@H+M@(X-u)
     X=np.array([v.intersection(w) for v,w in zip(X,T,strict=True)],object)
     trail.append(dict(center=core.box(u),q=q,image=core.box(T),enclosure=core.box(X)))
    H,J,xyz,normal,tr=core.evalH(f,X,S,1,True)
    check(all(x.contains(0) for x in H),'residual')
    chart=core.check_chart(f,X,xyz,normal)
    check(all(x.overlaps(mass.span(w)) for x,w in zip(X,B['protected'][i]['u'],strict=True)),'G1')
    D=dict(u=X,xyz=xyz+f[1],n=normal)
    tx=drive.prove(z,None,None,B,i,k,t,t,D)['cert']
    for p,w in zip(tx['cranks'],old['drive'][i]['cranks'],strict=True):
     check(p['turn']==w['turn']==0 and mass.span(p['angle']).overlaps(mass.span(w['angle'])),'angle branch')
    dr.append(tx)
    kin.append(dict(k=old['k'],side=i,lo=t,hi=t,anchor_u=c['anchor_u'],anchor_du=c['anchor_du'],plane_sign=1,
                    preconditioner=c['preconditioner'],delta_K=core.box(X-m),K=core.box(X),chart=chart,
                    initial=core.box(box),history=trail,G1=anchor))
    log('included',side=i,endpoint=t,steps=len(trail),drive=1)
   leaf=dict(lo=t,hi=t,k=old['k'],kinematics=kin,drive=dr,source=fn,source_sha=h)
   log('mass',endpoint=t)
   sides=[mass.side(leaf,i) for i in (0,1)]
   moments=mass.total(*sides)
   leaf.update(first_kgm=core.box(moments),side_first_kgm=[core.box(x['first']) for x in sides])
   name='F%d.json'%t
   with (out/name).open('xb') as fo:fo.write(enc(leaf))
   check(j(out/name)==leaf,'write')
   results[name]=sha(out/name)
   log('wrote',name=name,first=leaf['first_kgm'],sha=results[name])
   print(name,leaf['first_kgm'],flush=True)
  log('sealed',files=results)
 except BaseException as exc:
  log('failure',reason=repr(exc))
  raise
if __name__=='__main__':main()
